package org.orekit.rust;

import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.hipparchus.optim.nonlinear.vector.leastsquares.LevenbergMarquardtOptimizer;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.osc2mean.*;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Times mean elements in Orekit and Rust on one thread: 30 days with derivatives for the elements and all parameters of the forces, filters, least squares, and the mean orbit of an osculating one. */
public final class MeanBench {
    /** Milliseconds for each of {@code n}, the best of some rounds. */
    static double time(int n, IntConsumer one) {
        double best = Double.POSITIVE_INFINITY;
        for (int round = 0; round < 4; round++) {
            long start = System.nanoTime();
            for (int i = 0; i < n; i++) one.accept(i);
            best = Math.min(best, (System.nanoTime() - start) / 1e6 / n);
        }
        return best;
    }

    static void print(String what, int n, IntConsumer java, IntConsumer rust) {
        double[] t;
        try { t = TleBench.inTurn(() -> time(n, java), () -> time(n, rust)); } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
        System.out.printf("%s: Orekit %.2f ms, Rust %.3f ms, %.0f times as fast%n", what, t[0], t[1], t[0] / t[1]);
    }

    /** Orbit determination with the random cases of the comparisons that Orekit finishes. */
    static void estimation(RustContext ctx, MeanElementsParity.World world, String name, boolean named) {
        Settings set = world.settings(name);
        String what = name + (named ? " with parameters" : "");
        for (boolean extended : new boolean[] {true, false}) {
            if (named && !extended) continue;
            var r = new SplittableRandom(1);
            List<MeanEstimationParity.Case> cases = IntStream.range(0, 12).mapToObj(i -> MeanEstimationParity.make(r, i, name, extended, named, false, false, false, false, world, set)).filter(c -> MeanEstimationParity.orekit(c, set, world.models(name, c.guess())).code() == 0).toList();
            print((extended ? "extended" : "unscented") + " filter, " + what, cases.size(), i -> MeanEstimationParity.orekit(cases.get(i), set, world.models(name, cases.get(i).guess())), i -> {
                var c = cases.get(i);
                RustEstimation.filterMean(ctx, set.elements(c.kind(), PropagationType.MEAN), c.guess(), c.scale(), c.parameters(), c.numbers(), c.rust(), c.spread(), c.covariance(), c.noise(), c.growing());
            });
        }
        var r = new SplittableRandom(2);
        ToDoubleFunction<MeanBatchParity.Case> orekit = c -> EstimationParity.orekit(MeanBatchParity.builder(c, set, world.models(name, c.guess())), c.java().get(), c.method(), c.threshold(), s -> MeanElementsParity.elements(s.getOrbit()))[0];
        List<MeanBatchParity.Case> cases = IntStream.range(0, 10).mapToObj(i -> MeanBatchParity.make(r, i, name, named, false, world, set)).filter(c -> !Double.isNaN(orekit.applyAsDouble(c))).toList();
        print("least squares, " + what, cases.size(), i -> orekit.applyAsDouble(cases.get(i)), i -> {
            var c = cases.get(i);
            RustEstimation.fitMean(ctx, set.elements(c.given(), c.kind()), c.guess(), c.scale(), c.parameters(), c.others(), c.rust(), c.method(), c.threshold(), 30, 50);
        });
    }

    /** The mean orbit of an osculating one. */
    static void conversion(RustContext ctx, MeanElementsParity.World world, String name) {
        boolean tle = name.equals("SGP4");
        var orbit = new CartesianOrbit(MeanElementsParity.orbit(new Mean(world.date(), new double[] {7.0e6, 0.005, 0.008, 0.5, 0.3, 1}, 500)));
        Job job = MeanElementsParity.job(new SplittableRandom(3), new Mean(world.date(), new double[6], 500), 1, new double[2][7], tle ? "zonal 6" : name);
        Supplier<MeanTheory> theories = () -> tle ? new TLETheory(TimeScalesFactory.getUTC(), FramesFactory.getTEME()) : new DSSTTheory(world.models(name, job), new FrameAlignedProvider(MeanElementsParity.GCRF), 500);
        var place = theories.get().preprocessing(orbit);
        var given = new RustConversion.Place(orbit.getDate(), place.getPVCoordinates(), place.getMu());
        Settings set = tle ? null : world.settings(name);
        print("mean orbit by least squares, " + name, 200, i -> new LeastSquaresConverter(theories.get(), new LevenbergMarquardtOptimizer(), 1e-4, 100).convertToMean(orbit),
            i -> { if (tle) RustConversion.mean(ctx, given, 1e-4, 100); else RustConversion.mean(ctx, set, job, given, 1e-4, 100); });
    }

    public static void main(String[] args) throws Throwable {
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        for (int v = 0; v <= 40; v++) for (int w = 0; w <= 40; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(MeanElementsParity.GCRF, new ExactEarth(false), "exact ITRF"));
            var world = new MeanElementsParity.World(date, earth.getBodyFrame(), earth, planets, null, new HarrisPriester(CelestialBodyFactory.getSun(), earth), null);
            for (String name : List.of("SGP4", "zonal 6", "sunlight", "Harris-Priester drag", "all 6x6")) conversion(ctx, world, name);
            for (String name : List.of("zonal 6", "sunlight", "Harris-Priester drag", "all 6x6")) for (boolean named : new boolean[] {false, true}) estimation(ctx, world, name, named);
            for (String name : List.of("zonal 6", "sunlight", "Harris-Priester drag", "all 8x8")) {
                Settings set = world.settings(name);
                int n = name.startsWith("all") ? 1 : 3;
                List<Job> jobs = new ArrayList<>();
                for (int i = 0; i < n; i++) {
                    double u = 1 + 0.4 * i;
                    var m = new Mean(date, new double[] {7.0e6 + 1e5 * i, 0.01 * Math.cos(u), 0.01 * Math.sin(u), 0.5, 0.3, i}, 500);
                    double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(MeanElementsParity.orbit(m), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
                    jobs.add(MeanElementsParity.job(new SplittableRandom(i), m, 30 * 86400, tolerances, name));
                }
                var parameters = MeanPartialsParity.parameters(MeanPartialsParity.models(world, name, jobs.get(0)), 0, null);
                print("30 days with derivatives, " + name + ", " + parameters.size() + " parameters", n, i -> {
                    Job j = jobs.get(i);
                    var p = new DSSTPropagator(new DormandPrince853Integrator(set.minStep(), set.maxStep(), j.tolerances()[0], j.tolerances()[1]), PropagationType.MEAN);
                    for (var m : world.models(name, j)) p.addForceModel(m);
                    p.setInitialState(new SpacecraftState(MeanElementsParity.orbit(j.start())).withMass(500), PropagationType.MEAN);
                    for (var m : p.getAllForceModels()) for (var d : m.getParametersDrivers()) d.setSelected(true);
                    p.setupMatricesComputation("stm", null, null);
                    p.propagate(j.end());
                }, i -> RustMeanElements.propagate(ctx, set, List.of(jobs.get(i)), List.of(), parameters));
            }
        }
    }
}
