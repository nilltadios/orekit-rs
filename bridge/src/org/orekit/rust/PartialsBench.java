package org.orekit.rust;

import java.util.*;
import java.util.stream.IntStream;
import org.orekit.bodies.*;
import org.orekit.forces.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Arguments: [0, 1 or 2 for one of the three sets of forces, or plain]. Times one-day propagations with the state transition matrix (and derivatives for mu, Cd and Cr) of low orbits, and counts what Orekit allocates. */
public final class PartialsBench {
    static final int THREADS = 8;
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING;

    static NumericalPropagator orekit(CartesianOrbit o, double[][] tol, Frame body, NormalizedSphericalHarmonicsProvider field, boolean all) {
        List<ForceModel> more = new ArrayList<>();
        if (all) {
            CelestialBody sun = CelestialBodyFactory.getSun();
            var earth = new OneAxisEllipsoid(RADIUS, FLATTENING, body);
            more.add(new ThirdBodyAttraction(CelestialBodyFactory.getMoon()));
            more.add(new ThirdBodyAttraction(sun));
            more.add(new Relativity(o.getMu()));
            more.add(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(5, 1.3)));
            more.add(new DragForce(new HarrisPriester(sun, earth), new IsotropicDragBuilder(5).addDragCoeff(2.2).build()));
        }
        return PropagationParity.java(o, tol, body, field, more.toArray(new ForceModel[0]));
    }

    /**
     * Rust without derivatives, on one thread: the best of many runs, to compare two builds. Put the other library in
     * target/other/release and set OREKIT_RS_CPU=other for tools/java.sh.
     */
    static void plain() throws Throwable {
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var field = GravityFieldFactory.getConstantNormalizedProvider(36, 36, date);
        double mu = field.getMu();
        StringBuilder line = new StringBuilder("ms per satellite-day:");
        try (RustContext ctx = new RustContext(data); RustGravity g = new RustGravity(field, date);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-5 * 86400), date.shiftedBy(9 * 86400))) {
            for (OrbitParamsType type : new OrbitParamsType[] {OrbitParamsType.CARTESIAN, OrbitParamsType.EQUINOCTIAL, OrbitParamsType.CIRCULAR, OrbitParamsType.KEPLERIAN}) for (int kind = 0; kind < 3; kind++) {
                double area = kind == 2 ? 5 : 0;
                List<RustPropagation.Job> jobs = new ArrayList<>();
                for (int i = 0; i < 4; i++) {
                    var o = new KeplerianOrbit(6.9e6 + 1e5 * i, 0.01, 1 + 0.3 * i, i, 1, 2, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, mu);
                    jobs.add(new RustPropagation.Job(date, o.getPVCoordinates(), 500, ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(o, type, PositionAngleType.TRUE), date.shiftedBy(86400), area, 1.3, area, 2.2));
                }
                Set<RustEphemeris.Body> bodies = kind == 2 ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : EnumSet.noneOf(RustEphemeris.Body.class);
                var settings = new RustPropagation.Settings(kind == 0 ? null : g, planets, bodies, kind == 2, null, 4, mu, RADIUS, FLATTENING, 0.001, 1000, true, 1, null).integrating(type, PositionAngleType.TRUE, false);
                double best = 1e9;
                for (long begin = System.nanoTime(); System.nanoTime() - begin < 700_000_000L;) {
                    long s = System.nanoTime();
                    RustPropagation.run(ctx, settings, jobs, List.of());
                    best = Math.min(best, (System.nanoTime() - s) * 1e-6 / jobs.size());
                }
                line.append(String.format(" %s %s %.4f;", type.name().substring(0, 4).toLowerCase(), kind == 0 ? "two-body" : kind == 1 ? "36x36" : "all", best));
            }
        }
        System.out.println(line);
    }

    public static void main(String[] args) throws Throwable {
        if (args.length > 0 && args[0].equals("plain")) { plain(); System.exit(0); }
        System.setProperty("java.util.concurrent.ForkJoinPool.common.parallelism", String.valueOf(THREADS - 1));
        int sats = 16;
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame usual = FramesFactory.getITRF(IERSConventions.IERS_2010, true), exact = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        var memory = (com.sun.management.ThreadMXBean) java.lang.management.ManagementFactory.getThreadMXBean();
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-5 * 86400), date.shiftedBy(9 * 86400))) {
            for (int kind = 0; kind < 3; kind++) {
                if (args.length > 0 && Integer.parseInt(args[0]) != kind) continue;
                int degree = kind == 0 ? 0 : 36;
                boolean all = kind == 2;
                var field = GravityFieldFactory.getConstantNormalizedProvider(Math.max(degree, 2), Math.max(degree, 2), date);
                double mu = field.getMu();
                List<Parameter> parameters = all ? List.of(Parameter.CENTRAL_ATTRACTION, Parameter.DRAG_COEFFICIENT, Parameter.REFLECTION_COEFFICIENT) : List.of();
                SplittableRandom r = new SplittableRandom(1);
                List<CartesianOrbit> orbits = new ArrayList<>();
                List<RustPropagation.Job> jobs = new ArrayList<>();
                for (int i = 0; i < sats; i++) {
                    CartesianOrbit o = new CartesianOrbit(new KeplerianOrbit(6.778e6 + r.nextDouble() * 1e6, 0.001, r.nextDouble() * 3, r.nextDouble() * 6, r.nextDouble() * 6,
                        r.nextDouble() * 6, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, mu));
                    orbits.add(o);
                    double area = all ? 5 : 0;
                    jobs.add(new RustPropagation.Job(date, o.getPVCoordinates(), 500, ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(o, OrbitParamsType.CARTESIAN), date.shiftedBy(86400), area, 1.3, area, 2.2));
                }
                System.out.println((kind == 0 ? "two-body" : kind == 1 ? "gravity 36x36" : "gravity 36x36, Moon, Sun, relativity, sunlight, Harris-Priester drag, with mu, Cd and Cr") + ", ms per satellite-day on " + THREADS + " threads");
                try (RustGravity g = degree == 0 ? null : new RustGravity(field, date)) {
                    for (boolean fast : kind == 0 ? new boolean[] {false} : kind == 1 ? new boolean[] {false, true} : new boolean[] {true}) {
                        Frame body = degree == 0 ? null : fast ? usual : exact;
                        double[][] want = new double[sats][];
                        long[] garbage = new long[sats];
                        TleBench.Job java = () -> IntStream.range(0, sats).parallel().forEach(i -> {
                            long before = memory.getCurrentThreadAllocatedBytes();
                            NumericalPropagator p = orekit(orbits.get(i), jobs.get(i).tolerances(), body, field, all);
                            var h = PartialsParity.harvester(p, parameters);
                            want[i] = PartialsParity.values(h, parameters, p.propagate(jobs.get(i).end()));
                            garbage[i] = memory.getCurrentThreadAllocatedBytes() - before;
                        });
                        // without matrices
                        TleBench.Job bare = () -> IntStream.range(0, sats).parallel().forEach(i -> orekit(orbits.get(i), jobs.get(i).tolerances(), body, field, all).propagate(jobs.get(i).end()));
                        Set<RustEphemeris.Body> bodies = all ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : EnumSet.noneOf(RustEphemeris.Body.class);
                        var settings = new RustPropagation.Settings(g, planets, bodies, all, null, 4, mu, RADIUS, FLATTENING, 0.001, 1000, fast, THREADS, null);
                        double[] t = TleBench.inTurn(() -> TleBench.seconds(java), () -> TleBench.seconds(() -> RustPartials.run(ctx, settings, jobs, List.of(), parameters)));
                        double[] t0 = TleBench.inTurn(() -> TleBench.seconds(bare), () -> TleBench.seconds(() -> RustPropagation.run(ctx, settings, jobs, List.of())));
                        double a = t[0] * 1e3 / sats, b = t[1] * 1e3 / sats, a0 = t0[0] * 1e3 / sats, b0 = t0[1] * 1e3 / sats;
                        var got = RustPartials.run(ctx, settings, jobs, List.of(), parameters);
                        double apart = 0, relative = 0;
                        for (int i = 0; i < sats; i++) {
                            for (int j = 0; j < 3; j++) apart = Math.max(apart, Math.abs(want[i][j] - got.states().last()[i][j]));
                            // each column against its largest entry among positions and among velocities
                            for (int k = 0; k < 6 + parameters.size(); k++) for (int half = 0; half < 6; half += 3) {
                                double size = 0, error = 0;
                                for (int l = half; l < half + 3; l++) {
                                    double x = k < 6 ? want[i][6 + 6 * l + k] : want[i][42 + 6 * (k - 6) + l], y = k < 6 ? got.transition(i, 0).getEntry(l, k) : got.jacobian(i, 0).getEntry(l, k - 6);
                                    size = Math.max(size, Math.abs(x)); error = Math.max(error, Math.abs(x - y));
                                }
                                // no drag above 1000 km: a column of zeros
                                if (error != 0) relative = Math.max(relative, error / size);
                            }
                        }
                        if (!fast && (apart != 0 || relative != 0)) throw new IllegalStateException("results differ by " + apart + " m, matrices by " + relative);
                        System.out.printf("  %-28s with matrices: Orekit %.3f, Rust %.3f (%.1fx); without: Orekit %.3f, Rust %.3f (%.1fx); Orekit allocates %,.1f MB per satellite-day; apart by %.1e m, matrices by %.1e%n",
                            degree == 0 ? "" : fast ? "Orekit usual, Rust fast" : "both exact", a, b, a / b, a0, b0, a0 / b0, Arrays.stream(garbage).average().orElse(0) * 1e-6, apart, relative);
                    }
                }
            }
        }
        System.exit(0);
    }
}
