package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.IntFunction;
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

/**
 * Compares measurements and their derivatives with Orekit, bit for bit. Run it with 60000 cases (some minutes) after a change to the
 * derivatives: how often their iterations repeat shows in a few values out of a million only.
 */
public final class MeasurementParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = Constants.EIGEN5C_EARTH_MU;

    static long compare(String name, int width, int each, double[][] got, IntFunction<double[]> orekit) {
        long bad = 0, none = 0;
        for (int i = 0; i < got.length; i++) {
            double[] expected;
            try { expected = orekit.apply(i); } catch (RuntimeException e) { expected = null; none++; }
            for (int j = 0; j < width * each; j++) {
                double x = expected == null ? Double.NaN : expected[j], y = got[i][j];
                if (x != y && !(Double.isNaN(x) && Double.isNaN(y)) && bad++ < 3) System.out.printf("  %s %d, value %d: Orekit %s, Rust %s%n", name, i, j, x, y);
            }
        }
        System.out.printf("%-4s %s: %,d values, %,d differ (Orekit throws for %d of %,d)%n", bad == 0 ? "PASS" : "FAIL", name, (long) width * each * got.length, bad, none, got.length);
        return bad;
    }

    /** An orbit for number {@code i} of a test, with or without other forces. */
    static CartesianOrbit orbit(SplittableRandom r, int i, AbsoluteDate date) {
        CartesianOrbit orbit = new CartesianOrbit(PropagationParity.orbit(r, date, MU));
        PVCoordinates state = new PVCoordinates(orbit.getPosition(), orbit.getPVCoordinates().getVelocity());
        // every tenth orbit is hyperbolic, and every tenth date is that of the state
        if (i % 10 == 3) state = new PVCoordinates(state.getPosition(), state.getVelocity().scalarMultiply(1.5));
        // half of the satellites have other forces, from much stronger than real ones to weaker than Orekit takes notice of
        if (i % 2 == 1) {
            Vector3D p = state.getPosition(), other = new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5).scalarMultiply(Math.pow(10, -9 * r.nextDouble()));
            state = new PVCoordinates(p, state.getVelocity(), new Vector3D(-MU / (p.getNorm2Sq() * p.getNorm()), p, 1, other));
        }
        return new CartesianOrbit(state, GCRF, date, MU);
    }

    /** The same without the acceleration if there are no other forces. */
    static TimeStampedPVCoordinates given(int i, CartesianOrbit o) {
        var s = o.getPVCoordinates();
        return i % 2 == 1 ? s : new TimeStampedPVCoordinates(s.getDate(), s.getPosition(), s.getVelocity());
    }

    static SpacecraftState[] both(List<CartesianOrbit> orbits) { return orbits.stream().map(SpacecraftState::new).toArray(SpacecraftState[]::new); }

    /** Measurements between two satellites. */
    static long links(int n, AbsoluteDate start) {
        long failures = 0;
        for (Link kind : Link.values()) for (int way = 0; way < 2; way++) {
            boolean twoWay = way == 1;
            SplittableRandom r = new SplittableRandom(1000 + 10 * kind.ordinal() + way);
            List<Between> all = new ArrayList<>();
            List<ObservedMeasurement<?>> same = new ArrayList<>();
            List<List<CartesianOrbit>> orbits = new ArrayList<>();
            ObservableSatellite local = new ObservableSatellite(0), remote = new ObservableSatellite(1);
            for (var s : List.of(local, remote)) for (ParameterDriver d : s.getParametersDrivers()) d.setReferenceDate(start);
            for (int i = 0; i < n; i++) {
                AbsoluteDate date = start.shiftedBy(1e7 * r.nextDouble());
                double apart = Math.pow(10, 3 * r.nextDouble());
                List<CartesianOrbit> two = List.of(orbit(r, i, i % 10 == 7 ? date : date.shiftedBy(apart * (r.nextDouble() - 0.5))), orbit(r, i / 2, i % 10 == 7 ? date : date.shiftedBy(apart * (r.nextDouble() - 0.5))));
                orbits.add(two);
                all.add(new Between(kind, twoWay, date, List.of(given(i, two.get(0)), given(i / 2, two.get(1)))));
                same.add(new InterSatellitesRange(local, remote, twoWay, date, 0, 1, 1));
            }
            String name = "BETWEEN SATELLITES " + kind + (twoWay ? ", two-way" : "");
            failures += compare(name, 1, 1, RustMeasurements.links(MU, all, false), i -> same.get(i).estimateWithoutDerivatives(0, 0, both(orbits.get(i))).getEstimatedValue());
            failures += compare(name + ", with derivatives", 1, 13, RustMeasurements.links(MU, all, true), i -> {
                EstimatedMeasurement<?> e = same.get(i).estimate(0, 0, both(orbits.get(i)));
                double[] row = new double[13];
                row[0] = e.getEstimatedValue()[0];
                for (int k = 0; k < 2; k++) System.arraycopy(e.getStateDerivatives(k)[0], 0, row, 1 + 6 * k, 6);
                return row;
            });
        }
        return failures;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 4_000;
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
                    CartesianOrbit orbit = orbit(r, i, start.shiftedBy(1e7 * r.nextDouble()));
                    PVCoordinates state = given(i, orbit);
                    AbsoluteDate date = i % 10 == 7 ? orbit.getDate() : orbit.getDate().shiftedBy((r.nextDouble() - 0.5) * Math.pow(10, 1 + 4 * r.nextDouble()));
                    var point = new GeodeticPoint(i % 50 == 0 ? Math.PI / 2 : Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble());
                    var station = new GroundStation(new TopocentricFrame(earth, point, "station"));
                    for (ParameterDriver d : station.getParametersDrivers()) d.setReferenceDate(orbit.getDate());
                    boolean pair = kind.ordinal() > 3;
                    // the second station is up to some 100 km away or anywhere
                    double far = i % 3 == 0 ? 3 : 0.05;
                    var other = pair ? new GeodeticPoint(Math.clamp(point.getLatitude() + far * (r.nextDouble() - 0.5), -1.5, 1.5), point.getLongitude() + far * (r.nextDouble() - 0.5), 4000 * r.nextDouble()) : null;
                    var second = pair ? new GroundStation(new TopocentricFrame(earth, other, "second")) : null;
                    if (pair) for (ParameterDriver d : second.getParametersDrivers()) d.setReferenceDate(orbit.getDate());
                    double near = 20 * r.nextDouble() - 10, frequency = pair ? 1e9 * r.nextDouble() : 0;
                    double[] observed = {near, 0}, one = {1, 1};
                    Frame reference = r.nextBoolean() ? GCRF : FramesFactory.getEME2000();
                    boolean twoWay = way == 1;
                    same.add(switch (kind) {
                        case RANGE -> new Range(station, twoWay, date, 0, 1, 1, satellite);
                        case RANGE_RATE -> new RangeRate(station, date, 0, 1, 1, twoWay, satellite);
                        case AZIMUTH_ELEVATION -> new AngularAzEl(station, date, observed, one, one, satellite);
                        case RA_DEC -> new AngularRaDec(station, reference, date, observed, one, one, satellite);
                        case TURN_AROUND_RANGE -> new TurnAroundRange(station, second, date, 0, 1, 1, satellite);
                        case BISTATIC_RANGE -> new BistaticRange(second, station, date, 0, 1, 1, satellite);
                        case BISTATIC_RANGE_RATE -> new BistaticRangeRate(second, station, date, 0, 1, 1, satellite);
                        case ARRIVAL_TIME -> new TDOA(station, second, date, 0, 1, 1, satellite);
                        case ARRIVAL_FREQUENCY -> new FDOA(station, second, frequency, date, 0, 1, 1, satellite);
                    });
                    all.add(new Measurement(kind, twoWay, date, orbit.getDate(), state, point, near, GCRF.getStaticTransformTo(reference, date).getRotation(), other, frequency));
                    states.add(new SpacecraftState(orbit));
                }
                String name = kind + (way == 1 ? ", two-way" : "");
                int width = kind == Kind.AZIMUTH_ELEVATION || kind == Kind.RA_DEC ? 2 : 1;
                failures += compare(name, width, 1, RustMeasurements.values(ctx, earth, MU, all),
                    i -> same.get(i).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {states.get(i)}).getEstimatedValue());
                failures += compare(name + ", with derivatives", width, 7, RustMeasurements.valuesWithDerivatives(ctx, earth, MU, all), i -> {
                    EstimatedMeasurement<?> e = same.get(i).estimate(0, 0, new SpacecraftState[] {states.get(i)});
                    double[] row = new double[7 * width];
                    for (int j = 0; j < width; j++) {
                        row[7 * j] = e.getEstimatedValue()[j];
                        System.arraycopy(e.getStateDerivatives(0)[j], 0, row, 7 * j + 1, 6);
                    }
                    return row;
                });
            }
        }
        failures += links(n, start);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
