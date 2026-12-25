package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.exception.Localizable;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares the Brouwer-Lyddane and Eckstein-Hechler models with Orekit, bit for bit: mean elements, states and rejected orbits. */
public final class AnalyticalParity {
    static final double RADIUS = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, MU = Constants.EIGEN5C_EARTH_MU;
    static final double[] C = {Constants.EIGEN5C_EARTH_C20, Constants.EIGEN5C_EARTH_C30, Constants.EIGEN5C_EARTH_C40, Constants.EIGEN5C_EARTH_C50, Constants.EIGEN5C_EARTH_C60};
    static final double CRITICAL = Math.acos(Math.sqrt(0.2));
    static final Frame FRAME = FramesFactory.getGCRF();
    static final int DATES = 43;
    static int ORBITS = 6000;
    static long failures = 0;

    /** What Orekit gives for one orbit; states are null where it throws. */
    record Expected(RustAnalytical.Status status, double[] mean, double[][] states) { }

    static RustAnalytical.Status reason(RuntimeException e) {
        Localizable l = e instanceof OrekitException o ? o.getSpecifier() : ((OrekitIllegalArgumentException) e).getSpecifier();
        return switch ((OrekitMessages) l) {
            case TRAJECTORY_INSIDE_BRILLOUIN_SPHERE -> RustAnalytical.Status.BELOW_REFERENCE_RADIUS;
            case TOO_LARGE_ECCENTRICITY_FOR_PROPAGATION_MODEL -> RustAnalytical.Status.TOO_ECCENTRIC;
            case UNABLE_TO_COMPUTE_MEAN_PARAMETERS -> RustAnalytical.Status.NOT_CONVERGED;
            case ALMOST_EQUATORIAL_ORBIT -> RustAnalytical.Status.ALMOST_EQUATORIAL;
            case ALMOST_CRITICALLY_INCLINED_ORBIT -> RustAnalytical.Status.ALMOST_CRITICAL_INCLINATION;
            case HYPERBOLIC_ORBIT_NOT_HANDLED_AS -> RustAnalytical.Status.NOT_ELLIPTIC;
            case ORBIT_A_E_MISMATCH_WITH_CONIC_TYPE -> RustAnalytical.Status.CONIC_MISMATCH;
            case INVALID_PARAMETER_RANGE -> RustAnalytical.Status.NEGATIVE_ECCENTRICITY;
            case ORBIT_ANOMALY_OUT_OF_HYPERBOLIC_RANGE -> RustAnalytical.Status.ANOMALY_OUT_OF_RANGE;
            case UNABLE_TO_COMPUTE_ECCENTRIC_LATITUDE_ARGUMENT -> RustAnalytical.Status.ECCENTRIC_LATITUDE;
            default -> throw e;
        };
    }

    static double inclination(SplittableRandom r) {
        double small = Math.pow(10, -11 + 10 * r.nextDouble()) * (r.nextBoolean() ? 1 : -1);
        return switch (r.nextInt(8)) {
            case 0 -> Math.abs(small);
            case 1 -> Math.PI - Math.abs(small);
            case 2 -> CRITICAL + small;
            case 3 -> Math.PI - CRITICAL + small;
            case 4 -> Math.PI / 2 + small;
            case 5 -> r.nextInt(3) * Math.PI / 2;
            default -> Math.PI * r.nextDouble();
        };
    }

    static Orbit orbit(SplittableRandom r, boolean circular, AbsoluteDate date) {
        double e = switch (r.nextInt(circular ? 3 : 6)) {
            case 0 -> 0.005 * r.nextDouble();
            case 1 -> r.nextInt(4) == 0 ? 0 : Math.pow(10, -12 * r.nextDouble()) * 0.1;
            case 2 -> 0.11 * r.nextDouble();
            case 3 -> 1 - Math.pow(10, -6 * r.nextDouble());
            default -> 0.9 * r.nextDouble();
        };
        // one in ten starts below the surface, some deep below, where the terms of the field are large
        double low = r.nextInt(40) == 0 ? RADIUS * (0.2 + 0.6 * r.nextDouble()) : RADIUS + (r.nextInt(10) == 0 ? -1e6 * r.nextDouble() : 1e5 + 1e6 * r.nextDouble() + (r.nextInt(3) == 0 ? 3.5e7 * r.nextDouble() : 0));
        PositionAngleType type = PositionAngleType.values()[r.nextInt(3)];
        // a few leave the Earth, which the model with any eccentricity refuses
        if (!circular && r.nextInt(30) == 0) {
            e = 1 + Math.pow(10, 1 - 4 * r.nextDouble());
            var away = new KeplerianOrbit(low / (1 - e), e, inclination(r), 7 * r.nextDouble() - 3.5, 7 * r.nextDouble() - 3.5, 0.9 * Math.acos(-1 / e) * r.nextDouble(-1, 1), PositionAngleType.TRUE, FRAME, date, MU);
            return r.nextBoolean() ? away : OrbitParamsType.CARTESIAN.convertType(away);
        }
        KeplerianOrbit k = new KeplerianOrbit(low / (1 - e), e, inclination(r), 7 * r.nextDouble() - 3.5, 7 * r.nextDouble() - 3.5,
            r.nextInt(20) == 0 ? 0 : 7 * r.nextDouble() - 3.5, type, FRAME, date, r.nextInt(4) == 0 ? Constants.WGS84_EARTH_MU : MU);
        return switch (r.nextInt(4)) {
            case 0 -> OrbitParamsType.CARTESIAN.convertType(k);
            case 1 -> OrbitParamsType.CIRCULAR.convertType(k);
            case 2 -> k.getI() > 3.14 ? k : OrbitParamsType.EQUINOCTIAL.convertType(k);
            default -> k;
        };
    }

    static Expected expected(boolean circular, Orbit orbit, PropagationType type, double m2, double tolerance, int limit, List<AbsoluteDate> dates) {
        AbstractAnalyticalPropagator p;
        double[] mean = new double[6];
        try {
            FrameAlignedProvider attitude = new FrameAlignedProvider(FRAME);
            if (circular) {
                p = limit < 0 ? new EcksteinHechlerPropagator(orbit, attitude, 1000, RADIUS, MU, C[0], C[1], C[2], C[3], C[4], type)
                    : new EcksteinHechlerPropagator(orbit, attitude, 1000, RADIUS, MU, C[0], C[1], C[2], C[3], C[4], type, tolerance, limit);
                CircularOrbit c = (CircularOrbit) OrbitParamsType.CIRCULAR.convertType(orbit);
                if (type == PropagationType.OSCULATING) c = limit < 0 ? EcksteinHechlerPropagator.computeMeanOrbit(c, RADIUS, MU, C[0], C[1], C[2], C[3], C[4], 1e-11, 100)
                    : EcksteinHechlerPropagator.computeMeanOrbit(c, RADIUS, MU, C[0], C[1], C[2], C[3], C[4], tolerance, limit);
                OrbitParamsType.CIRCULAR.mapOrbitToArray(c, c.getCachedPositionAngleType(), mean, null);
            } else {
                p = limit < 0 ? new BrouwerLyddanePropagator(orbit, attitude, 1000, RADIUS, MU, C[0], C[1], C[2], C[3], type, m2)
                    : new BrouwerLyddanePropagator(orbit, attitude, 1000, RADIUS, MU, C[0], C[1], C[2], C[3], type, m2, tolerance, limit);
                KeplerianOrbit k = (KeplerianOrbit) OrbitParamsType.KEPLERIAN.convertType(orbit);
                if (type == PropagationType.OSCULATING) k = BrouwerLyddanePropagator.computeMeanOrbit(k, RADIUS, MU, C[0], C[1], C[2], C[3], m2,
                    limit < 0 ? BrouwerLyddanePropagator.EPSILON_DEFAULT : tolerance, limit < 0 ? BrouwerLyddanePropagator.MAX_ITERATIONS_DEFAULT : limit);
                OrbitParamsType.KEPLERIAN.mapOrbitToArray(k, k.getCachedPositionAngleType(), mean, null);
            }
        } catch (OrekitException | OrekitIllegalArgumentException e) { return new Expected(reason(e), null, null); }
        double[][] states = new double[dates.size()][];
        for (int j = 0; j < states.length; j++) {
            try { states[j] = KeplerParity.state(p.propagateOrbit(dates.get(j)).getPVCoordinates()); }
            catch (OrekitIllegalArgumentException e) { reason(e); }
        }
        return new Expected(RustAnalytical.Status.OK, mean, states);
    }

    static void report(String name, long bad, String detail) {
        failures += bad;
        System.out.printf("%-4s %s: %s, %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, detail, bad);
    }

    static void compare(boolean circular, PropagationType type, boolean drag, double tolerance, int limit) {
        SplittableRandom r = Seeds.random(type.ordinal() + (drag ? 10 : 0) + limit);
        AbsoluteDate epoch = AbsoluteDate.J2000_EPOCH;
        List<Orbit> orbits = new ArrayList<>();
        double[] m2 = new double[ORBITS];
        for (int i = 0; i < ORBITS; i++) {
            orbits.add(orbit(r, circular, epoch.shiftedBy(1e6 * r.nextDouble())));
            if (drag) m2[i] = Math.pow(10, -15 + 4 * r.nextDouble()) * (r.nextInt(5) == 0 ? -1 : 1);
        }
        List<AbsoluteDate> dates = new ArrayList<>();
        // before, during and after the span of epochs, the first orbit's own epoch, and years away
        for (int j = 0; j < DATES - 3; j++) dates.add(epoch.shiftedBy(-1e6 + 3e6 * r.nextDouble()));
        dates.addAll(List.of(orbits.getFirst().getDate(), epoch.shiftedBy(-1e8), epoch.shiftedBy(3e8)));
        String name = (circular ? "Eckstein-Hechler" : "Brouwer-Lyddane") + " from " + type.toString().toLowerCase() + " elements"
            + (drag ? " with drag" : "") + (limit < 0 ? "" : ", tolerance " + tolerance + " and " + limit + " iterations");
        Expected[] java = new Expected[ORBITS];
        IntStream.range(0, ORBITS).parallel().forEach(i -> java[i] = expected(circular, orbits.get(i), type, m2[i], tolerance, limit, dates));
        try (Arena arena = Arena.ofShared();
             RustAnalytical rust = new RustAnalytical(circular ? 1 : 0, orbits, type, new double[] {RADIUS, MU, C[0], C[1], C[2], C[3], C[4]}, m2, tolerance, limit, 4)) {
            MemorySegment out = arena.allocate(48L * ORBITS * DATES, 8);
            long nans = rust.states(RustTles.epochs(arena, dates), DATES, out, 4);
            long[] bad = new long[4];
            long finite = 0, thrown = 0, undefined = 0;
            Map<RustAnalytical.Status, Integer> reasons = new TreeMap<>();
            for (int i = 0; i < ORBITS; i++) {
                RustAnalytical.Mean mean = rust.mean(i);
                Expected want = java[i];
                reasons.merge(want.status, 1, Integer::sum);
                if (want.status != mean.status() && bad[0]++ == 0) System.out.println("first: " + orbits.get(i) + " java=" + want.status + " rust=" + mean.status());
                boolean ok = want.status == RustAnalytical.Status.OK;
                if (ok) for (int k = 0; k < 6; k++) if (!MathParity.same(want.mean[k], mean.elements()[k])) bad[1]++;
                for (int j = 0; j < DATES; j++) {
                    long at = 6L * (i * (long) DATES + j);
                    boolean nan = Double.isNaN(out.getAtIndex(JAVA_DOUBLE, at));
                    if (nan) nans--;
                    double[] s = ok ? want.states[j] : null;
                    if (s == null) { if (ok) thrown++; if (!nan) bad[2]++; continue; }
                    if (Double.isNaN(s[0])) undefined++; else finite++;
                    for (int k = 0; k < 6; k++) if (!MathParity.same(s[k], out.getAtIndex(JAVA_DOUBLE, at + k)) && bad[2]++ == 0)
                        System.out.println("first: " + orbits.get(i) + " " + dates.get(j) + " component " + k + " java=" + s[k] + " rust=" + out.getAtIndex(JAVA_DOUBLE, at + k));
                }
            }
            report(name + ", accepted or why not", bad[0], reasons.toString());
            report(name + ", mean elements", bad[1], String.format("%,d values", 6L * reasons.getOrDefault(RustAnalytical.Status.OK, 0)));
            report(name + ", states", bad[2], String.format("%,d values, %,d states thrown on, %,d NaN", 6 * finite, thrown, undefined));
            report(name + ", count of NaN states", Math.abs(nans), "1 value");
        }
    }

    public static void main(String[] args) {
        if (args.length > 0) ORBITS = Integer.parseInt(args[0]);
        Setup.orekitData();
        for (boolean circular : new boolean[] {false, true}) {
            for (PropagationType type : PropagationType.values()) compare(circular, type, false, 0, -1);
            compare(circular, PropagationType.OSCULATING, false, 1e-9, 5);
        }
        for (PropagationType type : PropagationType.values()) compare(false, type, true, 0, -1);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
