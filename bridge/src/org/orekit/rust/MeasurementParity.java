package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.estimation.measurements.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/** Compares the values of measurements with Orekit, bit for bit. */
public final class MeasurementParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = Constants.EIGEN5C_EARTH_MU;

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 4000;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        ObservableSatellite satellite = new ObservableSatellite(0);
        for (ParameterDriver d : satellite.getParametersDrivers()) d.setReferenceDate(start);
        long failures = 0;
        try (RustContext ctx = new RustContext(data)) {
            for (Kind kind : Kind.values()) for (int way = 0; way < (kind.ordinal() < 2 ? 2 : 1); way++) {
                SplittableRandom r = new SplittableRandom(10 * kind.ordinal() + way);
                List<Measurement> all = new ArrayList<>();
                List<ObservedMeasurement<?>> same = new ArrayList<>();
                List<SpacecraftState> states = new ArrayList<>();
                for (int i = 0; i < n; i++) {
                    CartesianOrbit orbit = new CartesianOrbit(PropagationParity.orbit(r, start.shiftedBy(1e7 * r.nextDouble()), MU));
                    PVCoordinates state = new PVCoordinates(orbit.getPosition(), orbit.getPVCoordinates().getVelocity());
                    // every tenth orbit is hyperbolic, and every tenth date is that of the state
                    if (i % 10 == 3) state = new PVCoordinates(state.getPosition(), state.getVelocity().scalarMultiply(1.5));
                    orbit = new CartesianOrbit(state, GCRF, orbit.getDate(), MU);
                    AbsoluteDate date = i % 10 == 7 ? orbit.getDate() : orbit.getDate().shiftedBy((r.nextDouble() - 0.5) * Math.pow(10, 1 + 4 * r.nextDouble()));
                    var point = new GeodeticPoint(i % 50 == 0 ? Math.PI / 2 : Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble());
                    var station = new GroundStation(new TopocentricFrame(earth, point, "station"));
                    for (ParameterDriver d : station.getParametersDrivers()) d.setReferenceDate(orbit.getDate());
                    double near = 20 * r.nextDouble() - 10;
                    double[] observed = {near, 0}, one = {1, 1};
                    Frame reference = r.nextBoolean() ? GCRF : FramesFactory.getEME2000();
                    boolean twoWay = way == 1;
                    same.add(switch (kind) {
                        case RANGE -> new Range(station, twoWay, date, 0, 1, 1, satellite);
                        case RANGE_RATE -> new RangeRate(station, date, 0, 1, 1, twoWay, satellite);
                        case AZIMUTH_ELEVATION -> new AngularAzEl(station, date, observed, one, one, satellite);
                        case RA_DEC -> new AngularRaDec(station, reference, date, observed, one, one, satellite);
                    });
                    all.add(new Measurement(kind, twoWay, date, orbit.getDate(), state, point, near, GCRF.getStaticTransformTo(reference, date).getRotation()));
                    states.add(new SpacecraftState(orbit));
                }
                double[][] got = RustMeasurements.values(ctx, earth, MU, all);
                long bad = 0, none = 0;
                int width = kind.ordinal() < 2 ? 1 : 2;
                for (int i = 0; i < n; i++) {
                    double[] expected;
                    try { expected = same.get(i).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {states.get(i)}).getEstimatedValue(); }
                    catch (RuntimeException e) { expected = new double[] {Double.NaN, Double.NaN}; if (none++ == 0) e.printStackTrace(System.out); }
                    for (int j = 0; j < width; j++) if (got[i][j] != expected[j] && !(Double.isNaN(got[i][j]) && Double.isNaN(expected[j]))) {
                        if (bad++ < 3) System.out.printf("  %s %d, value %d: Orekit %s, Rust %s%n", kind, i, j, expected[j], got[i][j]);
                    }
                }
                failures += bad;
                System.out.printf("%-4s %s%s: %,d values, %,d differ (Orekit throws for %d of %,d)%n", bad == 0 ? "PASS" : "FAIL", kind, way == 1 ? ", two-way" : "", (long) width * n, bad, none, n);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
