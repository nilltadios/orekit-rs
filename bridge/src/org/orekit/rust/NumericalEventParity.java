package org.orekit.rust;

import java.lang.foreign.Arena;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.maneuvers.*;
import org.orekit.propagation.events.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel;
import org.orekit.forces.radiation.*;
import org.orekit.frames.LOFType;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares event detectors in numerical propagation with Orekit, bit for bit: the detectors of {@link EventParity} on random satellites with and without
 * manoeuvres, in all variables, with their final states.
 * Arguments: number of propagations, and a number for other random cases. With -Dcase=7 only that one, with Orekit's errors.
 */
public final class NumericalEventParity {
    private static final OrbitParamsType[] VARIABLES = OrbitParamsType.values();

    record Outcome(List<Event> events, double[] last, String error) { }

    /** Counts by what is integrated. */
    static final class Count { long cases, events, stops, failed, maneuvers, bad; String first; }

    /** Looks for the nodes of an orbit in the equator, where that is zero for ever. Orekit goes on far beyond the first step to find a sign, but fails where a short and strong burn would have used up the whole mass if it had not ended. */
    static final int EMPTY = -1;

    static EventParity.Asked nodes(EventParity.Satellite s, AbsoluteDate from, AbsoluteDate to) {
        var w = new EventParity.World(null, s, List.of(), List.of(), from, to, new EventDetectionSettings(600, 1e-5, 100), Interval.constant(600));
        return new EventParity.Asked("node", w, new EventParity.Both(h -> new NodeDetector(w.s(), h, EventParity.gcrf), Measure.node(RustEvents.Frame.GCRF)), Response.CONTINUE);
    }

    static ManeuverParity.Both shortAndStrong(AbsoluteDate from, AttitudeProvider law) {
        double duration = 0.1, thrust = 1e6, isp = 40;
        return new ManeuverParity.Both(RustManeuvers.Maneuver.burn(from, duration, thrust, isp, Vector3D.PLUS_I, Law.of(law), Control3DVectorCostType.TWO_NORM),
            new ConstantThrustManeuver(from, duration, null, new BasicConstantThrustPropulsionModel(thrust, isp, Vector3D.PLUS_I, Control3DVectorCostType.TWO_NORM, "burn")), null);
    }

    static void one(EventParity.Tools t, RustGravity gravity, NormalizedSphericalHarmonicsProvider field, int i, boolean turned, long seed, Count[] counts, boolean atImpulse) throws Exception {
        SplittableRandom r = Seeds.random(seed);
        double mu = EventParity.MU;
        var gcrf = EventParity.gcrf;
        AbsoluteDate from = EventParity.epoch.shiftedBy(43200.25 * r.nextInt(3)), to = from.shiftedBy(i == EMPTY ? 1e6 : (r.nextBoolean() ? 1 : -1) * (5000 + 25000 * r.nextDouble()));
        CartesianOrbit o = i == EMPTY ? new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 7600, 0)), gcrf, from, mu) : PropagationParity.orbit(r, from, mu);
        boolean forces = i % 8 == 7;
        OrbitParamsType set = i == EMPTY ? OrbitParamsType.CARTESIAN : VARIABLES[r.nextInt(VARIABLES.length)];
        PositionAngleType angle = PositionAngleType.values()[r.nextInt(3)];
        double length = to.durationFrom(from);
        var s = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(o));
        var others = Stream.generate(() -> EventParity.satellite(r, EventParity.Motion.values()[1], s, EventParity.epoch)).limit(1 + r.nextInt(2)).toList();
        Rotation q = new Rotation(new Vector3D(6 * r.nextDouble(), 3 * r.nextDouble() - 1.5), r.nextDouble() * 6, RotationConvention.VECTOR_OPERATOR);
        AttitudeProvider law = i == EMPTY ? new FrameAlignedProvider(Rotation.IDENTITY, gcrf) : switch (atImpulse ? 0 : r.nextInt(4)) {
            case 0 -> new FrameAlignedProvider(q, gcrf);
            case 1 -> new NadirPointing(gcrf, EventParity.earth);
            case 2 -> new BodyCenterPointing(gcrf, EventParity.earth);
            default -> new LofOffset(gcrf, LOFType.values()[r.nextInt(LOFType.values().length)]);
        };
        List<EventParity.Asked> asked = new ArrayList<>();
        List<ManeuverParity.Both> maneuvers = List.of();
        if (atImpulse) {
            // Enable the detector briefly around a change of state. A reset makes it forget the last value.
            AbsoluteDate impulse = from.shiftedBy(Math.copySign(100, length));
            var cost = Control3DVectorCostType.TWO_NORM;
            var change = Vector3D.PLUS_I;
            var burn = RustManeuvers.Maneuver.impulse(impulse, change, 300, Law.of(law), cost);
            maneuvers = List.of(new ManeuverParity.Both(burn, null, new ImpulseManeuver(new DateDetector(impulse), change, 300)));
            double delta = r.nextDouble(-25, 25), width = r.nextDouble(1, 80);
            AbsoluteDate a = impulse.shiftedBy(delta), b = impulse.shiftedBy(1000);
            AbsoluteDate lo = impulse.shiftedBy(-width), hi = impulse.shiftedBy(width);
            double check = r.nextDouble(1, 300);
            var ds = new EventDetectionSettings(check, 1e-6, 100);
            var world = new EventParity.World(r, s, others, List.of(), from, to, ds, Interval.constant(check));
            var both = new EventParity.Both(h -> new EventEnablingPredicateFilter(ds, new TimeIntervalDetector(ds, h, TimeInterval.of(a, b)),
                (state, d, g) -> state.getDate().isAfter(lo) && state.getDate().isBefore(hi)), Measure.between(a, b).when(Measure.between(lo, hi)));
            asked.add(new EventParity.Asked("enabled at impulse", world, both, Response.CONTINUE));
        } else {
            List<String> kinds = EventParity.common().stream().filter(k -> !k.equals("position angle") && !k.equals("later or earlier")).toList();
            if (i == EMPTY) asked.add(nodes(s, from, to));
            else do {
                if (!asked.isEmpty() && r.nextInt(4) == 0) { var a = asked.getFirst(); asked.add(new EventParity.Asked(a.kind(), a.world(), a.both(), a.response())); }
                else asked.add(EventParity.asked(r, s, others, from, to, asked.isEmpty() ? turned ? EventParity.ENABLED_TURN : kinds.get(i % kinds.size()) : r.nextInt(3) == 0 ? "date" : kinds.get(r.nextInt(kinds.size()))));
            } while (r.nextInt(5) < 2);
            // many at the same time, whose order depends on how the queue moves them
            if (r.nextInt(6) == 0) for (int k = r.nextInt(3, 8); k > 0; k--) { var a = asked.get(r.nextInt(asked.size())); asked.add(new EventParity.Asked(a.kind(), a.world(), a.both(), Response.values()[r.nextInt(3)])); }
        }
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.01 : 10).getTolerances(o, set, angle);
        if (!atImpulse) {
            // an impulse in the attitude of the propagator takes it with its rate, which rounds laws that point to the Earth in another way than RustManeuvers does
            maneuvers = i == EMPTY ? List.of(shortAndStrong(from, law)) : law instanceof GroundPointing || !turned && r.nextInt(3) == 0 ? List.<ManeuverParity.Both>of() : ManeuverParity.draw(r, turned ? 5 * r.nextInt(20) + 4 : r.nextInt(100), from, length, law, EventParity.earth, o.getKeplerianPeriod(), 200);
        }
        double area = forces ? 1 + 20 * r.nextDouble() : 0, drag = forces ? 1 + 5 * r.nextDouble() : 0;

        List<Event> log = new ArrayList<>();
        boolean[] stopped = {false};
        Outcome want;
        RuntimeException why = null;
        try {
            NumericalPropagator p = PropagationParity.java(o, tol, forces ? EventParity.itrf : null, field, forces ? PropagationParity.extra(mu) : new ForceModel[0]);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            p.setAttitudeProvider(law);
            p.setInitialState(new SpacecraftState(o, law.getAttitude(o, from, gcrf)).withMass(500));
            if (forces) {
                p.addForceModel(new SolarRadiationPressure(EventParity.sun, EventParity.earth, new IsotropicRadiationSingleCoefficient(area, 1.3)));
                p.addForceModel(new DragForce(new HarrisPriester(EventParity.sun, EventParity.earth), new IsotropicDragBuilder(drag).addDragCoeff(2.2).build()));
            }
            for (var m : maneuvers) if (m.burn() != null) p.addForceModel(m.burn()); else p.addEventDetector(m.impulse());
            for (int k = 0; k < asked.size(); k++) p.addEventDetector(EventParity.recording(asked.get(k), k, log, stopped));
            SpacecraftState last = p.propagate(to);
            if (stopped[0]) log.add(new Event(0, log.getLast().detector(), last.getDate(), Change.STOPPED));
            want = new Outcome(log, ManeuverParity.result(last), null);
        } catch (ManeuverParity.Endless e) { return;
        } catch (OrekitException | OrekitIllegalArgumentException | OrekitInternalError | org.hipparchus.exception.MathRuntimeException e) {
            if (EventParity.ONE >= 0) e.printStackTrace(System.out);
            if (EventParity.refused(law, e.getMessage())) return;
            want = new Outcome(List.of(new Event(0, 0, from, Change.FAILED)), ElementsParity.nan(7), e.getMessage());
            why = e;
        }

        var settings = new RustPropagation.Settings(forces ? gravity : null, t.planets(), forces ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), forces, null, 4, mu,
            EventParity.earth.getEquatorialRadius(), EventParity.earth.getFlattening(), 0.001, 1000, false, 1).integrating(set, angle, false);
        var job = new RustPropagation.Job(from, o.getPVCoordinates(), 500, tol, to, area, 1.3, drag, 2.2);
        RustEvents.Watched got;
        String error;
        try (Arena arena = Arena.ofConfined(); var models = EventParity.Models.of(t.ctx(), arena, others)) {
            Scene scene = new Scene(t.ctx(), EventParity.earth, t.planets()).with(models.fleet()).with(Law.of(law));
            got = RustEvents.propagate(scene, settings, List.of(job), List.of(maneuvers.stream().map(ManeuverParity.Both::rust).toList()), asked.stream().map(EventParity.Asked::rust).toList(), List.of());
            error = RustErrors.noted(t.ctx()).get(0);
        }
        List<Event> a = want.events, b = got.events();
        double[] end = want.last, last = got.result().last()[0];
        String wrong = !a.equals(b) ? EventParity.describe(a, b) : IntStream.range(0, 7).allMatch(k -> MathParity.same(end[k], last[k])) ? null
            : ", final state\n  java=" + Arrays.toString(end) + "\n  rust=" + Arrays.toString(last);
        Count n = counts[set.ordinal()];
        String other = why == null ? null : RustErrors.difference(RustErrors.line(why), error);
        if (wrong == null && other != null) wrong = ", " + other;
        synchronized (n) {
            n.cases++;
            n.maneuvers += maneuvers.size();
            if (want.error != null) n.failed++; else n.events += a.size();
            if (stopped[0]) n.stops++;
            if (wrong != null) {
                String text = "case " + i + (forces ? " all forces" : "") + (length > 0 ? " forward, " : " backward, ") + asked.stream().map(EventParity.Asked::kind).toList() + ", " + maneuvers.size() + " manoeuvres"
                    + wrong + (want.error == null ? "" : " (" + want.error + ")");
                if (n.bad++ == 0) n.first = text;
                if (EventParity.VERBOSE) System.out.println(text);
            }
        }
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 1000, only = EventParity.ONE;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        Path data = Setup.orekitData();
        EventParity.frames();
        EventParity.epoch = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, TimeScalesFactory.getUTC());
        Count[] counts = Stream.generate(Count::new).limit(VARIABLES.length).toArray(Count[]::new);
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, EventParity.epoch);
        try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(field, EventParity.epoch); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data),
            EnumSet.allOf(RustEphemeris.Body.class), EventParity.epoch.shiftedBy(-5 * 86400), EventParity.epoch.shiftedBy(5 * 86400))) {
            var t = new EventParity.Tools(ctx, planets, List.of());
            // some more in which impulses turn what is asked for
            IntStream.range(only < 0 ? EMPTY : only, only < 0 ? cases + cases / 10 : only + 1).parallel().forEach(i -> {
                try {
                    long seed = 7_000_003L * i + 1_000_000_007L * series;
                    one(t, gravity, field, i, i >= cases, seed, counts, false);
                    if (i >= 0 && i < 100) one(t, gravity, field, i, false, seed, counts, true);
                }
                catch (Exception | Error e) { synchronized (counts[0]) { if (counts[0].bad++ == 0) { counts[0].first = "case " + i + ": " + e; e.printStackTrace(); } } }
            });
        }
        long bad = 0;
        for (OrbitParamsType set : VARIABLES) {
            Count n = counts[set.ordinal()];
            bad += n.bad;
            System.out.printf("%-4s %s: %,d propagations with %,d manoeuvres (%,d stopped, %,d failed), %,d events, %,d propagations differ%n%s", n.bad == 0 ? "PASS" : "FAIL", set,
                n.cases, n.maneuvers, n.stops, n.failed, n.events, n.bad, n.bad == 0 ? "" : "  first: " + n.first + "\n");
        }
        System.out.println(RustErrors.compared());
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " PROPAGATIONS DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }
}
