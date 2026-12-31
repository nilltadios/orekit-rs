package org.orekit.rust;

import java.lang.foreign.Arena;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.DateDetector;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

/** Revisit the two sides of a discontinuity, first by integrating and then in a stored orbit. */
public final class ReuseParity {
    private static void flight(World w, Arena arena, int when, boolean matrices, boolean fixed) {
        Script s = new Script(w, new SplittableRandom(7), Kind.NUMERICAL);
        s.frame = w.frames().getFirst();
        AbsoluteDate at = ForceParity.DATE, start = at.shiftedBy(120), kick = at.shiftedBy(when);
        double mu = EventParity.MU;
        var pv = new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 7500, 900));
        var orbit = new CartesianOrbit(pv, s.frame, at, mu);
        var type = OrbitParamsType.CARTESIAN;
        var angle = PositionAngleType.TRUE;
        var tol = ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(orbit, type, angle);
        if (fixed) s.method = new IntegratorParity.Method(IntegratorParity.Name.CLASSICAL, 0, 60);
        var law = new FrameAlignedProvider(s.frame);
        var axes = RustManeuvers.Law.of(law);
        var cost = Control3DVectorCostType.TWO_NORM;
        Vector3D dv = new Vector3D(1, 2, 3);
        var burn = Maneuver.burn(start, 120, 10, 300, Vector3D.PLUS_I, axes, cost);
        var impulse = Maneuver.impulse(kick, dv, 300, axes, cost).inOwnAttitude();
        var settings = ForceParity.settings(w.planets(), null, mu).integrating(type, angle, false)
            .with(List.of(RustForces.More.of(axes, List.of())));
        var job = arena.allocate(RustPropagation.JOB, 8);
        RustPropagation.write(arena, new RustPropagation.Job(at, pv, 500, tol, at, 0, 1.3, 0, 2.2), job);
        s.header = RustEvents.code(1, RustPropagation.write(arena, settings).address(), job.address(), 2,
            RustManeuvers.write(arena, List.of(List.of(burn, impulse))).address());
        var provider = RustGuidance.Provider.of(RustAttitudes.Law.fixed(Rotation.IDENTITY));
        s.add("numerical", s.integrated(RustEvents.code(s.kind, 0, provider, 0.0)), () -> {
            var p = new NumericalPropagator(s.integrator(0.001, 1000, tol));
            p.setMu(mu);
            p.setOrbitParamsType(type);
            p.setPositionAngleType(angle);
            p.setAttitudeProvider(law);
            p.addForceModel(new ConstantThrustManeuver(start, 120, null,
                new BasicConstantThrustPropulsionModel(10, 300, Vector3D.PLUS_I, cost, "burn 0")));
            p.addEventDetector(new ImpulseManeuver(new DateDetector(kick), null, ImpulseProvider.of(dv), 300, cost));
            s.p = p;
        });
        var m = PropagatorParity.made(s.r, orbit, type, false);
        var q = AngularCoordinates.IDENTITY;
        s.reset(new Start("reset", RustEvents.code(true, at, 0, false, m.code(), RustGuidance.numbers(q), 500.0,
            1, 2, "tag".chars().boxed().toList(), List.of(4.0, 5.0)),
            x -> new SpacecraftState(m.orbit(), new Attitude(at, s.frame, q)).withMass(500).addAdditionalData("tag", new double[]{4, 5})));
        if (matrices) PropagatorMatricesParity.ask(s);
        for (int i = 0; i < 4; i++) {
            for (int t : new int[]{360, 360, 240, 120, 0, 0, 120, 240, 360, 0}) {
                s.propagate(at.shiftedBy(t));
                s.initial();
                if (matrices) PropagatorMatricesParity.read(s);
            }
        }
        s.keep(at.shiftedBy(360));
        s.ephemeris();
        for (int t : new int[]{360, 240, 120, 0, 120, 240, 360, 0}) {
            s.propagate(at.shiftedBy(t));
            s.velocity(at.shiftedBy(t), PropagatorParity.GROUND);
            if (matrices) PropagatorMatricesParity.read(s);
        }
        Count n = new Count();
        String diff = s.compare(n);
        boolean ok = diff == null && n.refused == 0 && n.calls == s.code.size() && (!matrices || n.harvested > 0);
        System.out.printf("%s kick at %d s, matrices %b, fixed step %b, %d calls, %d refused, %d matrices, %d values%n",
            ok ? "PASS" : "FAIL", when, matrices, fixed, n.calls, n.refused, n.harvested, n.values);
        if (!ok) ForceParity.failures++;
        if (diff != null) System.out.println(diff);
    }

    public static void main(String[] args) throws Exception {
        PropagatorParity.instead = w -> {
            for (boolean fixed : List.of(true, false)) for (boolean matrices : List.of(false, true))
                for (int t : new int[]{0, 120, 180, 240, 360}) try (var arena = Arena.ofConfined()) {
                    flight(w, arena, t, matrices, fixed);
                }
        };
        PropagatorParity.main(args);
    }
}
