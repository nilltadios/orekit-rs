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

    /** What {@code ElevationFilter} and {@code ResidualFilter} keep, also right at the limits. */
    @SuppressWarnings({"unchecked", "rawtypes"})
    static long filters(RustContext ctx, OneAxisEllipsoid earth, String name, List<Measurement> all, List<ObservedMeasurement<?>> same, List<SpacecraftState> states, SplittableRandom r) {
        int n = all.size();
        double[][] values = RustMeasurements.values(ctx, earth, MU, all), observed = new double[n][2], limits = new double[n][2];
        double threshold = r.nextDouble() * 5, elevation = r.nextDouble() - 0.5;
        double[] own = new double[n];
        int[] wantAbove = new int[n], wantClose = new int[n];
        List<Measurement> changed = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            Measurement m = all.get(i);
            int width = same.get(i).getDimension();
            double[] sigma = {0.1 + r.nextDouble(), 0.1 + r.nextDouble()};
            for (int j = 0; j < width; j++) observed[i][j] = values[i][j] + (r.nextInt(8) == 0 ? 0 : r.nextInt(5) == 0 ? threshold * sigma[j] : (r.nextDouble() - 0.5) * 3 * threshold * sigma[j]);
            boolean scaling = r.nextBoolean();
            for (int j = 0; j < 2; j++) limits[i][j] = scaling ? threshold * sigma[j] : threshold;
            var station = new GroundStation(new TopocentricFrame(earth, m.station(), "station"));
            for (ParameterDriver d : station.getParametersDrivers()) d.setReferenceDate(m.stateDate());
            ObservableSatellite satellite = new ObservableSatellite(0);
            for (ParameterDriver d : satellite.getParametersDrivers()) d.setReferenceDate(m.stateDate());
            double[] one = {1, 1};
            ObservedMeasurement o = switch (m.kind()) {
                case RANGE -> new Range(station, m.twoWay(), m.date(), observed[i][0], sigma[0], 1, satellite);
                case RANGE_RATE -> new RangeRate(station, m.date(), observed[i][0], sigma[0], 1, m.twoWay(), satellite);
                case AZIMUTH_ELEVATION -> new AngularAzEl(station, m.date(), observed[i], sigma, one, satellite);
                case RA_DEC -> new AngularRaDec(station, ((AngularRaDec) same.get(i)).getReferenceFrame(), m.date(), observed[i], sigma, one, satellite);
            };
            // angles are given near the observed one
            changed.add(new Measurement(m.kind(), m.twoWay(), m.date(), m.stateDate(), m.state(), m.station(), m.kind().ordinal() < 2 ? m.near() : observed[i][0], m.axes()));
            try { new org.orekit.estimation.measurements.filtering.ResidualFilter(threshold, scaling).filter(o, states.get(i)); wantClose[i] = o.isEnabled() ? 1 : 0; } catch (RuntimeException e) { wantClose[i] = -1; }
            o.setEnabled(true);
            // every eighth is right at the limit
            own[i] = i % 8 == 0 ? earthElevation(station, states.get(i)) : elevation;
            new org.orekit.estimation.measurements.filtering.ElevationFilter(station, own[i]).filter(o, states.get(i));
            wantAbove[i] = o.isEnabled() ? 1 : 0;
        }
        int[] close = RustMeasurements.close(ctx, earth, MU, changed, observed, limits), above = RustMeasurements.above(ctx, earth, MU, changed, elevation);
        long bad = 0, kept = 0, high = 0;
        for (int i = 0; i < n; i++) {
            if (own[i] != elevation) above[i] = RustMeasurements.above(ctx, earth, MU, List.of(changed.get(i)), own[i])[0];
            if (close[i] != wantClose[i]) bad++;
            if (above[i] != wantAbove[i]) bad++;
            kept += close[i] == 1 ? 1 : 0;
            high += above[i];
        }
        System.out.printf("%-4s %s, filters: %,d of %,d near the expected values, %,d above the elevation, %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, kept, n, high, bad);
        return bad;
    }

    static double earthElevation(GroundStation station, SpacecraftState s) { return s.getPosition(station.getBaseFrame()).getDelta(); }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 10_000;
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
                    // half of the satellites have other forces, from much stronger than real ones to weaker than Orekit takes notice of
                    if (i % 2 == 1) {
                        Vector3D p = state.getPosition(), other = new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5).scalarMultiply(Math.pow(10, -9 * r.nextDouble()));
                        state = new PVCoordinates(p, state.getVelocity(), new Vector3D(-MU / (p.getNorm2Sq() * p.getNorm()), p, 1, other));
                    }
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
                String name = kind + (way == 1 ? ", two-way" : "");
                int width = kind.ordinal() < 2 ? 1 : 2;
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
                failures += filters(ctx, earth, name, all.subList(0, n / 2), same, states, r);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
