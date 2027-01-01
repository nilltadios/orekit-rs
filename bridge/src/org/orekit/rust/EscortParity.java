package org.orekit.rust;

import java.lang.foreign.Arena;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.data.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.errors.OrekitInternalError;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.propagation.relative.AbstractRelativeProvider;
import org.orekit.propagation.relative.clohessywiltshire.ClohessyWiltshireProvider;
import org.orekit.propagation.relative.maneuver.*;
import org.orekit.propagation.relative.yamanakaankersen.YamanakaAnkersenProvider;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustFlights.*;
import org.orekit.rust.RustImpulses.Aim;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.rust.RustRelativeMotion.*;
import org.orekit.rust.StateChangeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares impulses of chasers that events of the propagation of their target set off with Orekit's RelativeManeuver, bit for bit: the chasers at dates on the way, how they
 * move after the last impulse, and the target at the end. Orekit's side is one propagation with the providers as additional data.
 * Arguments: cases for each kind of propagation, the start of its name (numerical, KEPLER, ...), and a number for other random cases; -Dcase=7 runs only that case.
 */
public final class EscortParity {
    static final class Count {
        long cases, chasers, impulses, turned, own, stopped, failed, left, values, bad;
        final Map<Theory, Long> theories = new EnumMap<>(Theory.class);
        final Set<String> kinds = new TreeSet<>();
        final List<String> first = new ArrayList<>();

        synchronized void report(String name) {
            for (String s : first.stream().limit(3).toList()) System.out.println(s);
            System.out.printf("%s %s: %,d propagations with %,d chasers %s, %,d impulses of these (%,d backward) by %d kinds of events, %,d of the target; %,d stopped, %,d failed in both, %,d left out, where events come back without end or the model has no state at the start; %,d values, %,d propagations differ%n",
                bad == 0 ? "PASS" : "FAIL", name, cases, chasers, theories, impulses, turned, kinds.size(), own, stopped, failed, left, values, bad);
            failures += bad;
        }
    }
    static long failures;

    /** A chaser on both sides. */
    record Pursuer(Theory theory, AbstractRelativeProvider java, Chaser rust) {
        static Pursuer of(SplittableRandom r, Orbit target, int number) {
            Theory theory = Theory.values()[r.nextInt(2)];
            var start = new TimeStampedPVCoordinates(target.getDate(), StateChangeParity.kick(r, Math.pow(10, 5 * r.nextDouble())), StateChangeParity.kick(r, Math.pow(10, 3 * r.nextDouble() - 2)));
            return new Pursuer(theory, theory == Theory.CLOHESSY_WILTSHIRE ? new ClohessyWiltshireProvider(target, start, "chaser " + number) : new YamanakaAnkersenProvider(target, start, "chaser " + number),
                new Chaser(theory, target, start, false));
        }
        EventDetector maneuver(EventDetector trigger, Vector3D change) {
            return theory == Theory.CLOHESSY_WILTSHIRE ? new ClohessyWiltshireManeuver(trigger, change, (ClohessyWiltshireProvider) java) : new YamanakaAnkersenManeuver(trigger, change, (YamanakaAnkersenProvider) java);
        }
    }

    /** What an event does: an impulse of a chaser, or of the target if there is none, or nothing without a change of velocity. */
    record Tied(EventParity.Asked asked, int chaser, Vector3D change, double isp) { }

    static List<Tied> tied(SplittableRandom r, EventParity.Satellite seen, List<EventParity.Satellite> others, int chasers, AbsoluteDate from, AbsoluteDate to, boolean own) {
        List<Tied> all = new ArrayList<>();
        List<String> usual = List.of("node", "apside", "date", "dates", "latitude"), any = EventParity.common();
        for (int k = 1 + r.nextInt(5); k > 0; k--) {
            String kind = r.nextInt(3) > 0 ? usual.get(r.nextInt(usual.size())) : EventParity.pick(new EventParity.World(r, seen, others, null, null, null, null, null), any);
            boolean kicks = own && r.nextInt(5) == 0;
            // the port has no states before or after an event for these models
            if (kind.equals("later or earlier") && !EventParity.shifts(seen.motion())) kind = "node";
            var asked = EventParity.asked(r, seen, others, from, to, kicks ? "date" : kind);
            Vector3D change = !kicks && r.nextInt(6) == 0 ? null : StateChangeParity.kick(r, Math.pow(10, 4 * r.nextDouble() - 3));
            // most events do not end the propagation, but set something off
            if (change != null && r.nextInt(3) > 0) asked = new EventParity.Asked(asked.kind(), asked.world(), asked.both(), Response.STOP);
            if (change == null && r.nextInt(3) > 0) asked = new EventParity.Asked(asked.kind(), asked.world(), asked.both(), Response.CONTINUE);
            all.add(new Tied(asked, kicks ? -1 : r.nextInt(chasers), change, 50 + 400 * r.nextDouble()));
            // two at the same event
            if (change != null && !kicks && r.nextInt(5) == 0) all.add(new Tied(asked, r.nextInt(chasers), StateChangeParity.kick(r, 1), 300));
        }
        return all;
    }

    /** Two other satellites, which some events are about. */
    static List<EventParity.Satellite> others(SplittableRandom r) {
        EventParity.Motion motion = EventParity.Motion.values()[r.nextInt(2)];
        return Stream.generate(() -> EventParity.satellite(r, motion, null, EventParity.epoch)).limit(2).toList();
    }

    record Way(SpacecraftState end, List<List<double[]>> states, RuntimeException error) { }

    /** Orekit's propagation. A date on the way counts for the step that begins there, so that a chaser has its new velocity at the date of an impulse. */
    static Way java(AbstractPropagator p, List<Pursuer> chasers, List<Tied> ties, AbsoluteDate from, AbsoluteDate to, List<AbsoluteDate> dates, Count n) {
        boolean[] stopped = {false};
        long[] met = new long[2];
        List<List<double[]>> states = chasers.stream().map(x -> Stream.generate(() -> RelativeMotionParity.NONE).limit(dates.size()).collect(Collectors.toCollection(ArrayList::new))).collect(Collectors.toList());
        // an event that comes back at once each time, or a function that is almost zero for long, would keep Orekit busy for minutes or for ever
        p.setAttitudeProvider(new ImpulseParity.Patient(p.getAttitudeProvider(), new int[1], 300_000));
        try {
            for (Pursuer x : chasers) p.addAdditionalDataProvider(x.java);
            for (int k = 0; k < ties.size(); k++) {
                Tied t = ties.get(k);
                List<Event> log = new ArrayList<>();
                EventDetector trigger = EventParity.recording(t.asked, k, log, t.change == null ? stopped : new boolean[1]);
                p.addEventDetector(t.change == null ? trigger : t.chaser < 0 ? new ImpulseManeuver(trigger, new FrameAlignedProvider(p.getFrame()), t.change, t.isp) : new Told(chasers.get(t.chaser).maneuver(trigger, t.change), met));
            }
            boolean forward = !to.isBefore(from);
            p.getMultiplexer().clear();
            p.getMultiplexer().add(new org.orekit.propagation.sampling.OrekitStepHandler() {
                public void handleStep(org.orekit.propagation.sampling.OrekitStepInterpolator step) { take(step, false); }
                public void finish(SpacecraftState s) { take(s); }
                void take(org.orekit.propagation.sampling.OrekitStepInterpolator step, boolean last) {
                    AbsoluteDate a = step.getPreviousState().getDate(), b = step.getCurrentState().getDate();
                    for (int j = 0; j < dates.size(); j++) {
                        AbsoluteDate d = dates.get(j);
                        if (d.equals(a) || (forward ? d.isAfter(a) && d.isBefore(b) : d.isBefore(a) && d.isAfter(b))) put(j, step.getInterpolatedState(d));
                    }
                }
                void take(SpacecraftState s) { for (int j = 0; j < dates.size(); j++) if (dates.get(j).equals(s.getDate())) put(j, s); }
                void put(int j, SpacecraftState s) { for (int i = 0; i < chasers.size(); i++) states.get(i).set(j, s.getAdditionalState(chasers.get(i).java.getName())); }
            });
            SpacecraftState end = p.propagate(from, to);
            synchronized (n) { n.impulses += met[0]; n.turned += met[1]; if (stopped[0]) n.stopped++; }
            return new Way(end, states, null);
        } catch (RuntimeException e) {
            if (ImpulseParity.cause(e) instanceof ImpulseParity.Endless endless) throw endless;
            if (!StateChangeParity.known(e) && !(e instanceof OrekitInternalError)) throw e;
            if (EventParity.ONE >= 0) e.printStackTrace(System.out);
            return new Way(null, null, e);
        }
    }

    /** No propagation may have more impulses of chasers. */
    static final int MOST = 1000;

    /** Counts what a manoeuvre does. */
    static final class Told implements DetectorModifier {
        final EventDetector of;
        Told(EventDetector of, long[] met) { this.of = of; this.met = met; }
        final long[] met;
        boolean forward;
        @Override public EventDetector getDetector() { return of; }
        @Override public void init(SpacecraftState s, AbsoluteDate t) { of.init(s, t); forward = !t.isBefore(s.getDate()); }
        @Override public org.orekit.propagation.events.handlers.EventHandler getHandler() {
            return new org.orekit.propagation.events.handlers.EventHandler() {
                public org.hipparchus.ode.events.Action eventOccurred(SpacecraftState s, EventDetector d, boolean increasing) { return of.getHandler().eventOccurred(s, of, increasing); }
                public SpacecraftState resetState(EventDetector d, SpacecraftState old) { if (++met[0] > MOST) throw new ImpulseParity.Endless(); if (!forward) met[1]++; return of.getHandler().resetState(of, old); }
            };
        }
    }

    static List<AbsoluteDate> dates(SplittableRandom r, AbsoluteDate from, AbsoluteDate to, int count) {
        double span = to.durationFrom(from);
        List<AbsoluteDate> dates = new ArrayList<>();
        for (int j = 0; j < count; j++) dates.add(j == 0 && count > 1 ? from : j == count - 1 ? to : from.shiftedBy(span * r.nextDouble()));
        dates.sort(span < 0 ? Comparator.reverseOrder() : Comparator.naturalOrder());
        return dates;
    }

    static void compare(RustContext ctx, Way want, Carried got, List<Pursuer> chasers, List<Tied> ties, List<AbsoluteDate> dates, String story, Count n) {
        synchronized (n) {
            n.cases++;
            n.chasers += chasers.size();
            for (Pursuer x : chasers) n.theories.merge(x.theory, 1L, Long::sum);
            for (Tied t : ties) if (t.change != null) { if (t.chaser < 0) n.own++; else n.kinds.add(t.asked.kind()); }
        }
        StringBuilder wrong = new StringBuilder();
        long values = 0;
        if (want.end == null || got == null) {
            if (want.end == null && got == null) {
                synchronized (n) { n.failed++; }
                String difference = RustErrors.difference(want.error, ctx, false);
                if (difference != null) wrong.append("\n  ").append(difference);
            } else wrong.append("\n  java: ").append(want.end == null ? want.error : "fine").append(", rust: ").append(got == null ? "failed" : "fine");
        } else {
            PVCoordinates pv = want.end.getPVCoordinates();
            double[] end = RelativeMotionParity.join(RelativeMotionParity.values(pv), new double[] {want.end.getMass()});
            values += 7;
            if (!same(end, got.end())) wrong.append("\n  end: ").append(Arrays.toString(end)).append("\n       ").append(Arrays.toString(got.end()));
            for (int i = 0; i < chasers.size(); i++) {
                TimeStampedPVCoordinates a = chasers.get(i).java.getInitialChaserPVTLof(), b = got.starts().get(i);
                values += 7;
                if (!a.getDate().equals(b.getDate()) || !same(RelativeMotionParity.values(a), RelativeMotionParity.values(b))) wrong.append("\n  chaser ").append(i).append(" at last from ").append(a).append("\n  rust: ").append(b);
                for (int j = 0; j < dates.size(); j++) {
                    double[] x = want.states.get(i).get(j), y = RelativeMotionParity.values(got.states().get(i).get(j));
                    // after a stop there is nothing
                    if (Double.isNaN(x[0]) && Double.isNaN(y[0])) continue;
                    values += 6;
                    if (!same(x, y)) wrong.append("\n  chaser ").append(i).append(" at date ").append(j).append(": ").append(Arrays.toString(x)).append("\n       ").append(Arrays.toString(y));
                }
            }
        }
        synchronized (n) { n.values += values; if (!wrong.isEmpty()) { n.bad++; n.first.add(story + ties.stream().map(t -> t.asked.kind() + (t.change == null ? "" : t.chaser < 0 ? " own" : " chaser " + t.chaser)).toList() + wrong); } }
    }

    static boolean same(double[] a, double[] b) { for (int i = 0; i < a.length; i++) if (Double.doubleToLongBits(a[i]) != Double.doubleToLongBits(b[i])) return false; return a.length == b.length; }

    static void numerical(EventParity.Tools t, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, int i, SplittableRandom r, Count n) throws Exception {
        double mu = field.getMu();
        boolean forces = i % 5 == 4;
        OrbitParamsType set = LambertCorrectionParity.SETS[i % 4];
        PositionAngleType angle = PositionAngleType.values()[r.nextInt(3)];
        AbsoluteDate from = EventParity.epoch.shiftedBy(43200.25 * r.nextInt(3));
        CartesianOrbit o = PropagationParity.orbit(r, from, mu);
        double length = (r.nextInt(3) == 0 ? -1 : 1) * Math.min(30000, o.getKeplerianPeriod() * 3 * r.nextDouble());
        AbsoluteDate to = from.shiftedBy(length);
        var seen = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(o));
        List<Pursuer> chasers = IntStream.rangeClosed(0, r.nextInt(3)).mapToObj(k -> Pursuer.of(r, o, k)).toList();
        var others = others(r);
        List<Tied> ties = tied(r, seen, others, chasers.size(), from, to, true);
        List<AbsoluteDate> dates = dates(r, from, to, 8);
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.01 : 10).getTolerances(o, set, angle);
        double mass = 100 + 900 * r.nextDouble();
        var settings = new RustPropagation.Settings(forces ? gravity : null, t.planets(), forces ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), forces, null, 4, mu,
            EventParity.earth.getEquatorialRadius(), EventParity.earth.getFlattening(), 0.001, 1000, false, 1).integrating(set, angle, false);
        NumericalPropagator p = PropagationParity.java(o, tol, forces ? EventParity.itrf : null, field, forces ? PropagationParity.extra(mu) : new ForceModel[0]);
        p.setOrbitParamsType(set);
        p.setPositionAngleType(angle);
        var law = new FrameAlignedProvider(EventParity.gcrf);
        p.setAttitudeProvider(law);
        p.setInitialState(new SpacecraftState(o, law.getAttitude(o, from, EventParity.gcrf)).withMass(mass));
        Way want;
        try { want = java(p, chasers, ties, from, to, dates, n); } catch (EventParity.Stalled | ImpulseParity.Endless e) { synchronized (n) { n.left++; } return; }
        List<RustManeuvers.Maneuver> plan = new ArrayList<>();
        for (int k = 0; k < ties.size(); k++) {
            Tied x = ties.get(k);
            if (x.change != null) plan.add(RustManeuvers.Maneuver.atEvents(k, x.chaser < 0 ? Aim.of(x.change) : Aim.chaser(x.chaser, x.change), x.isp, Law.of(law), Control3DVectorCostType.TWO_NORM));
        }
        Carried got;
        try (Arena arena = Arena.ofConfined(); EventParity.Models fleet = EventParity.Models.of(t.ctx(), arena, others)) {
            got = RustRelativeMotion.escort(t.ctx(), settings, new RustPropagation.Job(from, o.getPVCoordinates(), mass, tol, to), plan, new Scene(t.ctx(), EventParity.earth, t.planets()).with(fleet.fleet()).with(Law.of(law)),
                ties.stream().map(x -> x.asked.rust()).toList(), chasers.stream().map(Pursuer::rust).toList(), dates);
        }
        compare(t.ctx(), want, got, chasers, ties, dates, "case " + i + ", " + set + (forces ? ", all forces, " : ", ") + length + " s: ", n);
    }

    static void analytical(EventParity.Tools t, Model model, org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements<?> message, int i, SplittableRandom r, Count n) throws Exception {
        Pair s = StateChangeParity.pair(t.ctx(), model, r, message, TimeScalesFactory.getUTC(), EventParity.epoch.shiftedBy(43200.25 * r.nextInt(3)), true);
        try (RustFlights rust = s.rust()) {
            AbsoluteDate from = r.nextBoolean() ? s.start() : s.start().shiftedBy(20000 * (r.nextDouble() - 0.5)), to = from.shiftedBy((r.nextInt(3) == 0 ? -1 : 1) * 30000 * r.nextDouble());
            Orbit first;
            try { first = s.java().propagateOrbit(from); } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; synchronized (n) { n.left++; } return; }
            List<Pursuer> chasers = IntStream.rangeClosed(0, r.nextInt(3)).mapToObj(k -> Pursuer.of(r, first, k)).toList();
            var others = others(r);
            List<Tied> ties = tied(r, ImpulseParity.seen(s), others, chasers.size(), from, to, true);
            // a new state of a navigation satellite holds for all dates, so that only the end is left
            List<AbsoluteDate> dates = dates(r, from, to, model == Model.NAVIGATION ? 1 : 8);
            Way want;
            try { want = java(s.java(), chasers, ties, from, to, dates, n); } catch (EventParity.Stalled | ImpulseParity.Endless e) { synchronized (n) { n.left++; } return; }
            Law law = Law.of(new FrameAlignedProvider(EventParity.gcrf));
            List<Watch> watches = ties.stream().map(x -> new Watch(x.asked.rust(), x.change == null ? Effect.NONE
                : Effect.impulse(x.chaser < 0 ? Aim.of(x.change) : Aim.chaser(x.chaser, x.change), x.isp, Control3DVectorCostType.TWO_NORM, law))).toList();
            Carried got;
            try (Arena arena = Arena.ofConfined(); EventParity.Models fleet = EventParity.Models.of(t.ctx(), arena, others)) {
                got = RustRelativeMotion.escort(rust, new Scene(t.ctx(), EventParity.earth, t.planets()).with(fleet.fleet()).with(law), watches, from, to, chasers.stream().map(Pursuer::rust).toList(), dates);
            }
            compare(t.ctx(), want, got, chasers, ties, dates, "case " + i + ", from " + from.durationFrom(s.start()) + " to " + to.durationFrom(s.start()) + " s: ", n);
        }
    }

    interface Trial { void run(int i, SplittableRandom r) throws Exception; }

    static void all(String name, int cases, long seed, Count n, Trial trial) {
        IntStream.range(Math.max(EventParity.ONE, 0), EventParity.ONE < 0 ? cases : EventParity.ONE + 1).parallel().forEach(i -> {
            try { trial.run(i, Seeds.random(1_000_003L * seed + i)); } catch (Exception | Error e) { synchronized (n) { if (n.bad++ < 3) e.printStackTrace(System.out); n.first.add("case " + i + ": " + e); } }
        });
        n.report(name);
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        String part = args.length > 1 ? args[1] : "";
        long series = args.length > 2 ? Long.parseLong(args[2]) : 0;
        Path data = Setup.orekitData();
        EventParity.frames();
        StateChangeParity.strict = true;
        StateChangeParity.gcrf = EventParity.gcrf; StateChangeParity.teme = EventParity.teme; StateChangeParity.itrf = GnssParity.itrf = EventParity.itrf;
        EventParity.epoch = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, TimeScalesFactory.getUTC());
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, EventParity.epoch);
        try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(field, EventParity.epoch); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data),
                EnumSet.allOf(RustEphemeris.Body.class), EventParity.epoch.shiftedBy(-10 * 86400), EventParity.epoch.shiftedBy(10 * 86400))) {
            var t = new EventParity.Tools(ctx, planets, List.of());
            if ("numerical".startsWith(part)) { Count n = new Count(); all("numerical", cases, 100 * series + 1, n, (i, r) -> numerical(t, field, gravity, i, r, n)); }
            for (Model model : Model.values()) {
                if (model == Model.NAVIGATION_EME2000 || !model.name().startsWith(part)) continue;
                int own = model == Model.NAVIGATION ? Math.max(1, cases / 4) : cases;
                var messages = IntStream.range(0, own).mapToObj(i -> model == Model.NAVIGATION ? ImpulseParity.near(i, series) : null).toList();
                Count n = new Count();
                all("on " + model, own, 100 * series + 10 + model.ordinal(), n, (i, r) -> analytical(t, model, messages.get(i), i, r, n));
            }
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " PROPAGATIONS DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
