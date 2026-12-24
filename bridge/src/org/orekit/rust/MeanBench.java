package org.orekit.rust;

import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Times mean elements in Orekit and Rust on one thread: 30 days with derivatives for the elements and all parameters of the forces. */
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

    static void print(String what, double java, double rust) { System.out.printf("%s: Orekit %.2f ms, Rust %.3f ms, %.0f times as fast%n", what, java, rust, java / rust); }

    public static void main(String[] args) throws Throwable {
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        for (int v = 0; v <= 40; v++) for (int w = 0; w <= 40; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(MeanElementsParity.GCRF, new ExactEarth(false), "exact ITRF"));
            var world = new MeanElementsParity.World(date, earth.getBodyFrame(), earth, planets, null, new HarrisPriester(CelestialBodyFactory.getSun(), earth), null);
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
                print("30 days with derivatives, " + name + ", " + parameters.size() + " parameters", time(n, i -> {
                    Job j = jobs.get(i);
                    var p = new DSSTPropagator(new DormandPrince853Integrator(set.minStep(), set.maxStep(), j.tolerances()[0], j.tolerances()[1]), PropagationType.MEAN);
                    for (var m : world.models(name, j)) p.addForceModel(m);
                    p.setInitialState(new SpacecraftState(MeanElementsParity.orbit(j.start())).withMass(500), PropagationType.MEAN);
                    for (var m : p.getAllForceModels()) for (var d : m.getParametersDrivers()) d.setSelected(true);
                    p.setupMatricesComputation("stm", null, null);
                    p.propagate(j.end());
                }), time(n, i -> RustMeanElements.propagate(ctx, set, List.of(jobs.get(i)), List.of(), parameters)));
            }
        }
    }
}
