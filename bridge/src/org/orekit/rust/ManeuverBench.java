package org.orekit.rust;

import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.attitudes.LofOffset;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.DateDetector;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Times one-day propagations with three burns of an hour along the velocity and two impulses, on the same exact forces. */
public final class ManeuverBench {
    public static void main(String[] args) throws Throwable {
        var data = Setup.orekitData();
        int sats = 64, cores = Runtime.getRuntime().availableProcessors();
        Frame gcrf = FramesFactory.getGCRF(), exact = new Frame(gcrf, new ExactEarth(false), "exact ITRF");
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        LofOffset along = new LofOffset(gcrf, LOFType.TNW);
        Law law = Law.of(along);
        var cost = Control3DVectorCostType.TWO_NORM;
        List<Maneuver> plan = new ArrayList<>();
        for (int k = 0; k < 3; k++) plan.add(Maneuver.burn(date.shiftedBy(10000 + 25000 * k), 3600, 0.5, 1500, Vector3D.PLUS_I, law, cost));
        for (int k = 0; k < 2; k++) plan.add(Maneuver.impulse(date.shiftedBy(5000 + 60000 * k), Vector3D.PLUS_J, 300, law, cost));
        try (RustContext ctx = new RustContext(data)) {
            for (int degree : new int[] {0, 36}) {
                var field = GravityFieldFactory.getConstantNormalizedProvider(Math.max(degree, 2), Math.max(degree, 2), date);
                SplittableRandom r = new SplittableRandom(1);
                List<CartesianOrbit> orbits = new ArrayList<>();
                List<RustPropagation.Job> jobs = new ArrayList<>();
                for (int i = 0; i < sats; i++) {
                    CartesianOrbit o = new CartesianOrbit(new KeplerianOrbit(6.778e6 + r.nextDouble() * 1e6, 0.001, r.nextDouble() * 3, r.nextDouble() * 6, r.nextDouble() * 6,
                        r.nextDouble() * 6, PositionAngleType.MEAN, gcrf, date, field.getMu()));
                    orbits.add(o);
                    jobs.add(new RustPropagation.Job(date, o.getPVCoordinates(), 500, ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(o, OrbitParamsType.CARTESIAN), date.shiftedBy(86400)));
                }
                try (RustGravity gravity = new RustGravity(field, date)) {
                    var settings = RustPropagation.Settings.of(degree == 0 ? null : gravity, field.getMu(), false, cores);
                    double[][] want = new double[sats][];
                    TleBench.Job java = () -> IntStream.range(0, sats).parallel().forEach(i -> {
                        NumericalPropagator p = PropagationParity.java(orbits.get(i), jobs.get(i).tolerances(), degree == 0 ? null : exact, field);
                        p.setAttitudeProvider(along);
                        p.setInitialState(new SpacecraftState(orbits.get(i), along.getAttitude(orbits.get(i), date, gcrf)).withMass(500));
                        for (int k = 0; k < 3; k++) p.addForceModel(new ConstantThrustManeuver(plan.get(k).date(), 3600, 0.5, 1500, Vector3D.PLUS_I));
                        for (int k = 3; k < 5; k++) p.addEventDetector(new ImpulseManeuver(new DateDetector(plan.get(k).date()), Vector3D.PLUS_J, 300));
                        want[i] = ManeuverParity.result(p.propagate(jobs.get(i).end()));
                    });
                    double plain = TleBench.seconds(() -> RustPropagation.run(ctx, settings, jobs, List.of())) * 1e3 / sats;
                    var all = Collections.nCopies(sats, plan);
                    double[] t = TleBench.inTurn(() -> TleBench.seconds(java), () -> TleBench.seconds(() -> RustManeuvers.run(ctx, settings, jobs, all, List.of())));
                    double orekit = t[0] * 1e3 / sats, rust = t[1] * 1e3 / sats;
                    double[][] got = RustManeuvers.run(ctx, settings, jobs, all, List.of()).last();
                    if (!Arrays.deepEquals(want, got)) throw new IllegalStateException("results differ");
                    System.out.printf("%s, ms per satellite-day on %d threads: Orekit %.3f, Rust %.3f (%.1fx); Rust without manoeuvres %.4f%n",
                        degree == 0 ? "two-body" : "gravity 36x36, exact frames", cores, orekit, rust, orekit / rust, plain);
                }
            }
        }
        System.exit(0);
    }
}
