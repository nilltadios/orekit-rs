package org.orekit.rust;

import java.lang.foreign.Arena;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.events.Action;
import org.orekit.attitudes.Attitude;
import org.orekit.forces.maneuvers.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.functions.EventFunction;
import org.orekit.propagation.events.handlers.EventHandler;
import org.orekit.propagation.integration.IntegratedEphemeris;
import org.orekit.propagation.integration.AbstractIntegratedPropagator;
import org.orekit.propagation.sampling.*;
import org.orekit.rust.EventParity.*;
import org.orekit.rust.ImpulseParity.Tied;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.rust.RustEvents.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares events through the one interface of all propagators with Orekit, bit for bit: the detectors of {@link EventParity} with handlers that go on, stop, start anew, give another state or an impulse, several
 * at once and also exactly at the start or the end, on every kind of propagator, over several propagations with resets between them. Every state that a handler of events or steps sees is compared, in
 * the order of the calls. Arguments and -Dcase as for {@link PropagatorParity}.
 */
public final class PropagatorEventParity {
    /** What the detectors of one propagator share, and where events were. */
    static final class Hearing {
        /** No propagation may change the state or meet events more often: Orekit goes on for ever if an event comes back at once each time. */
        static final int PATIENCE = Integer.getInteger("patience", 1), MOST = 60 * PATIENCE, EVENTS = 400 * PATIENCE, VALUES = 30_000 * PATIENCE;
        /** How often detectors were asked for their values. */
        int values;
        final Script s;
        final Arena arena;
        final List<AutoCloseable> open;
        final List<AbsoluteDate> met = new ArrayList<>();
        /** Start and end of the last propagation; no end if it did not keep its way. */
        AbsoluteDate begun, kept;

        final StepHandlerParity.Company company;

        Hearing(Script s, Arena arena, List<AutoCloseable> open) { this.s = s; this.arena = arena; this.open = open; company = new StepHandlerParity.Company(s.log); }

        /** Puts the date of an event that was met on the way into the orders for Rust, or leaves the date that is there. */
        AbsoluteDate met(SplittableRandom r, int one, AbsoluteDate otherwise, double after, long[] orders, int at) {
            if (met.isEmpty() || r.nextInt(one) > 0) return otherwise;
            AbsoluteDate d = met.get(r.nextInt(met.size())).shiftedBy(after);
            orders[at] = d.getSeconds();
            orders[at + 1] = d.getAttoSeconds();
            return d;
        }

        /** One propagation, from a date or on from where the satellite is. */
        void with(AbsoluteDate start, AbsoluteDate from, AbsoluteDate to) {
            SplittableRandom r = s.r;
            // detectors of the port look at states in GCRF and TEME, and of bodies without a central attraction
            kept = null;
            if (s.kind != Kind.FREE && s.f != 0 && s.f != 2) { if (start == null) s.propagate(to); else s.propagate(start, to); return; }
            Satellite seen = seen();
            Motion other = Motion.values()[r.nextInt(2)];
            List<Satellite> others = Stream.generate(() -> EventParity.satellite(r, other, null, from)).limit(2).toList();
            List<Tied> ties = new ArrayList<>();
            List<String> usual = s.kind == Kind.FREE ? List.of("date", "dates", "time interval", "plane") : List.of("node", "apside", "altitude", "date", "dates", "latitude"), all = EventParity.common();
            // of laws for impulses
            var inertial = s.frame.isPseudoInertial() ? s.frame : EventParity.gcrf;
            // a change that leaves most satellites on orbits
            double powers = r.nextInt(4) > 0 ? 4.5 : 6;
            // sizes of impulses that are found from the state, for AimParity.on only
            Orbit near = null;
            if (AimParity.on) {
                // the propagator may not be made yet, or have no state
                SpacecraftState at = s.p == null ? null : s.p.getInitialState();
                near = at != null && at.isOrbitDefined() ? at.getOrbit() : EventParity.satellite(new SplittableRandom(1), Motion.KEPLER, null, from).orbit();
            }
            if (s.steep) powers = 6.5;
            for (int n = 1 + r.nextInt(4); n > 0; n--) {
                String kind = r.nextBoolean() ? usual.get(r.nextInt(usual.size())) : EventParity.pick(new EventParity.World(r, seen, others, null, null, null, null, null), all);
                if (!EventParity.common().contains(kind) || kind.equals("later or earlier") && !EventParity.shifts(seen.motion()) || !EventParity.allowed(seen, kind)) continue;
                ties.add(ImpulseParity.tied(r, inertial, powers, seen, others, from, to, kind, near));
                // two at one date: the same detector with another effect
                if (r.nextInt(5) == 0) { Tied a = ties.getLast(), b = ImpulseParity.tied(r, inertial, powers, seen, others, from, to, "date", near); ties.add(new Tied(a.kind(), a.asked(), b.effect(), b.how(), b.add(), b.mass(), b.isp(), b.cost(), b.law(), b.size())); }
                // exactly at the start or at the end
                if (r.nextInt(8) == 0) {
                    Tied a = ImpulseParity.tied(r, inertial, powers, seen, others, from, to, "date", near);
                    AbsoluteDate at = r.nextBoolean() ? from : to;
                    var w = a.asked().world();
                    Both b = new Both(h -> new SingleDateDetector(new org.orekit.propagation.events.functions.SingleDateEventFunction(at), w.s(), h), Measure.date(at));
                    ties.add(new Tied("end", new Asked("end", w, b, a.asked().response()), a.effect(), a.how(), a.add(), a.mass(), a.isp(), a.cost(), a.law(), a.size()));
                }
            }
            // laws that look at the Earth need a frame of its own, and Orekit's need one that is inertial
            if (s.kind == Kind.FREE && s.f != 0 && s.f != 2) ties.replaceAll(t -> t.how() != 3 || t.law() == null || inertial == s.frame && t.law().rust().id() != 1 && t.law().rust().id() != 2 ? t : new Tied(t.kind(), t.asked(), RustFlights.Effect.impulse(t.add()[1], t.isp(), t.cost(), null), 3, t.add(), t.mass(), t.isp(), t.cost(), null, ImpulseProvider.of(t.add()[1])));
            List<Boolean> own = ties.stream().map(t -> t.how() == 2 && r.nextBoolean() || t.how() == 0 && r.nextInt(3) == 0).toList();
            boolean keep = s.kind.integrates() && r.nextInt(3) == 0, steps = r.nextBoolean();
            meet(start, from, to, ties, others, own, keep, steps);
        }

        /** Numbers that nothing computes change on a kept way before its initial state, which then has the new ones. */
        void before(AbsoluteDate at) {
            var m = PropagatorParity.made(s.r, new CartesianOrbit(new PVCoordinates(new Vector3D(8e6, 1e5, 2e5), new Vector3D(-100, 5000, 5000)), s.frame, at, EventParity.MU), OrbitParamsType.CARTESIAN, true);
            var q = AngularCoordinates.IDENTITY;
            double[] numbers = {1, 2};
            s.reset(new PropagatorParity.Start("with numbers", RustEvents.code(true, at, s.f, false, m.code(), RustGuidance.numbers(q), 1000.0, 1, 2, "a".chars().boxed().toList(), DoubleStream.of(numbers).boxed().toList()),
                x -> new SpacecraftState(m.orbit(), new Attitude(at, s.frame, q)).withMass(1000).addAdditionalData("a", numbers)));
            AbsoluteDate from = at.shiftedBy(-3000), there = at.shiftedBy(-1000), to = at.shiftedBy(-100);
            s.propagate(from);
            s.ephemeris();
            List<Satellite> others = Stream.generate(() -> EventParity.satellite(s.r, Motion.KEPLER, null, from)).limit(2).toList();
            Tied some = ImpulseParity.tied(s.r, EventParity.gcrf, 4.5, seen(), others, from, to, "date", m.orbit());
            var w = some.asked().world();
            Both date = new Both(h -> new SingleDateDetector(new org.orekit.propagation.events.functions.SingleDateEventFunction(there), w.s(), h), Measure.date(there));
            Vector3D[] add = {Vector3D.ZERO, new Vector3D(1, 2, 3)};
            meet(from, from, to, List.of(new Tied("date", new Asked("date", w, date, Response.STOP), RustFlights.Effect.add(add[0], add[1], -1), 2, add, -1, some.isp(), some.cost(), null, some.size())), others, List.of(true), false, false);
            s.initial();
            s.propagate(at.shiftedBy(-500));
            s.propagate(at.shiftedBy(-2000));
        }

        private void meet(AbsoluteDate start, AbsoluteDate from, AbsoluteDate to, List<Tied> ties, List<Satellite> others, List<Boolean> own, boolean keep, boolean steps) {
            kept = keep ? to : null;
            begun = from;
            // the comparison closes these at its end
            Models o = Models.of(s.world.ctx(), arena, others);
            open.add(o);
            Scene scene = new Scene(s.world.ctx(), EventParity.earth, s.world.planets()).with(o.fleet());
            long watcher = RustEvents.watcher(arena, scene, RustEvents.code(ties.stream().map(Tied::rust).toList())).address();
            long[] code = RustEvents.code(11, start != null, start == null ? new long[0] : RustEvents.code(start), to, keep, steps, own, watcher);
            // others than those that were chosen before
            SplittableRandom again = new SplittableRandom(to.getAttoSeconds());
            s.add((start == null ? "on" : "from " + start) + " to " + to + " with " + ties.stream().map(t -> t.kind() + " " + t.asked().response() + " -> " + List.of("nothing", "restart", "new state", "impulse").get(t.how()) + (t.how() == 3 ? t.law() == null ? "" : " by law " + t.law().rust().id() : "")).toList()
                + (keep ? ", kept" : "") + (steps ? ", with steps" : ""), code, () -> {
                s.log.mark(1011);
                AbsoluteDate a = start == null || !s.returns ? start : met(again, 4, start, 0, code, 2), b = s.returns ? met(again, 4, to, 0, code, start == null ? 2 : 4) : to;
                s.attempt(11, () -> run(ties, own, keep, steps, a, b));
            });
        }

        /** Asks the ephemeris of the last propagation, if it kept its way, near the events too. */
        void recall() {
            if (kept == null) return;
            s.ephemeris();
            for (int n = 0; n < 6; n++) {
                AbsoluteDate d = begun.shiftedBy(s.r.nextDouble(-0.05, 1.05) * kept.durationFrom(begun));
                double after = n % 3 == 0 ? 0 : s.r.nextDouble(-60, 60);
                SplittableRandom r = s.r.split();
                long[] orders = RustEvents.code(4, d, 0);
                s.add("position at " + d + " or " + after + " s after an event", orders, () -> {
                    s.log.mark(1004);
                    s.attempt(4, () -> { AbsoluteDate at = met(r, 1, d, after, orders, 1); s.log.vectors(Script.numbers(ending(s.p, () -> s.p.getPosition(at, s.world.frames().getFirst())))); });
                });
            }
            for (int n = PropagatorParity.looked ? 3 : 0; n > 0; n--) {
                AbsoluteDate start = begun.shiftedBy(s.r.nextDouble() * kept.durationFrom(begun)), end = kept;
                SplittableRandom r = s.r.split();
                var first = List.of(new StepHandlerParity.Change(4, null, 0, 0, 0, false), new StepHandlerParity.Change(0, s.r.doubles(2).toArray(), 0, 0, 0, false));
                long[] orders = RustEvents.code(8, true, start, end, 2, first.get(0).code(), first.get(1).code(), 0);
                s.add("from " + start + " to an event or to " + end + " with " + first, orders, () -> {
                    // a question outside of the way leaves a state behind where Orekit would begin the next handler
                    s.p.getMultiplexer().finish(null);
                    StepHandlerParity.go(s, company, first, new java.util.TreeMap<>(), start, met(r, 1, end, 0, orders, 4));
                });
            }
        }

        /** Orekit's answer from an ephemeris, or an exception where it goes on for ever after the end (F183): a detector counts the steps by the questions for its threshold, as Orekit asks a step without length for nothing else, and leaves again. */
        private static <T> T ending(Propagator p, Supplier<T> ask) {
            if (!(p instanceof IntegratedEphemeris) || p.getAttitudeProvider() == null) return ask.get();
            List<EventDetector> before = new ArrayList<>(p.getEventDetectors());
            int[] count = new int[1];
            var settings = new org.orekit.propagation.events.EventDetectionSettings(1e9, 1e-10, 100);
            p.addEventDetector(new EventDetector() {
                public double g(SpacecraftState x) { return 1; }
                public org.orekit.propagation.events.handlers.EventHandler getHandler() { return new org.orekit.propagation.events.handlers.ContinueOnEvent(); }
                public org.orekit.propagation.events.EventDetectionSettings getDetectionSettings() { return settings; }
                public double getThreshold() {
                    if (++count[0] > 10_000) throw new org.orekit.errors.OrekitException(org.hipparchus.exception.LocalizedCoreFormats.SIMPLE_MESSAGE, "no end");
                    return settings.getThreshold();
                }
            });
            try { return ask.get(); } finally { p.clearEventsDetectors(); before.forEach(p::addEventDetector); }
        }

        private static boolean known(SpacecraftState x) { return !Double.isNaN(x.getPosition().getX()); }

        private Satellite seen() {
            if (s.kind == Kind.FREE) return new Satellite(Motion.NUMERICAL, null, null, s.trip.frame());
            return new Satellite(s.f == 2 ? Motion.TLE : Motion.KEPLER, null, null);
        }

        private void run(List<Tied> ties, List<Boolean> own, boolean keep, boolean steps, AbsoluteDate start, AbsoluteDate to) {
            Propagator p = s.p;
            // Orekit throws an UnsupportedOperationException for detectors without an attitude law (F398)
            if (p.getAttitudeProvider() == null) { s.stopped = true; return; }
            List<EventDetector> before = new ArrayList<>(p.getEventDetectors());
            p.clearEventsDetectors();
            if (s.ahead) before.forEach(p::addEventDetector);
            int[] count = new int[2];
            for (int k = 0; k < ties.size(); k++) p.addEventDetector(java(ties.get(k), k, own.get(k), count));
            if (!s.ahead) before.forEach(p::addEventDetector);
            var witness = new StepHandlerParity.Witness(s.log, 90, new double[0], 0);
            boolean[] over = {false};
            SpacecraftState[] first = {null};
            // the first of these sees whether the propagation begins at a state that is not numbers
            if (!s.kind.integrates()) p.getMultiplexer().add(Script.watch(true));
            // and this one whether an ephemeris never ends
            else if (!(p instanceof AbstractIntegratedPropagator)) p.getMultiplexer().add(Script.watch(false));
            if (!(p instanceof AbstractIntegratedPropagator)) p.getMultiplexer().add(new OrekitStepHandler() {
                @Override public void init(SpacecraftState x, AbsoluteDate t) { first[0] = x; }
                @Override public void handleStep(OrekitStepInterpolator i) {}
            });
            if (steps) p.getMultiplexer().add(new OrekitStepHandler() {
                @Override public void init(SpacecraftState x, AbsoluteDate t) { witness.init(x, t); }
                // the port refuses a step to a state that is not numbers before anyone hears of it
                @Override public void handleStep(OrekitStepInterpolator i) { if (s.kind.integrates() || known(i.getCurrentState())) witness.handleStep(i); }
                // it must not hear when it is removed after a failure
                @Override public void finish(SpacecraftState x) { if (!over[0] && (s.kind.integrates() || known(x))) witness.finish(x); }
            });
            try {
                EphemerisGenerator[] way = {null};
                // there is no ephemeris of a propagation without length (F353)
                boolean moves = keep && (start == null ? s.moves(to) : !start.equals(to));
                s.went(s.forget(() -> { if (keep) way[0] = p.getEphemerisGenerator(); return start == null ? p.propagate(to) : p.propagate(start, to); }));
                if (moves) s.way = way[0];
            } catch (RuntimeException e) {
                // in the search for a root it comes as the reason of another one
                for (Throwable why = e; why != null; why = why.getCause()) if (why instanceof ManeuverParity.Endless endless) throw endless;
                // Orekit repeats such a check for ever (F335)
                if (e instanceof EventParity.Stalled) throw new ManeuverParity.Endless();
                // the port has more patience with functions that stay 0
                if (e.getMessage() != null && e.getMessage().endsWith("a search without end")) throw new ManeuverParity.Endless();
                // such a search from a value that is no number, which the port leaves out (F77), may also leave an ephemeris before
                s.stopped |= !(p instanceof AbstractIntegratedPropagator) && first[0] != null && Arrays.stream(e.getStackTrace()).anyMatch(x -> x.getMethodName().equals("reinitializeBegin")) && p.getEventDetectors().stream().anyMatch(d -> mute(d, first[0]));
                throw e;
            } finally {
                p.clearEventsDetectors();
                before.forEach(p::addEventDetector);
                over[0] = true;
                p.getMultiplexer().clear();
                p.getMultiplexer().finish(null);
            }
        }

        private EventDetector java(Tied t, int k, boolean own, int[] count) {
            Response response = t.asked().response();
            PropagatorParity.Log log = s.log;
            boolean[] told = new boolean[3];
            EventHandler handler = new EventHandler() {
                private boolean forward;
                // filters and impulses pass these on more than once
                @Override public void init(SpacecraftState x, AbsoluteDate target, EventDetector d) { if (told[0]) return; PropagatorParity.Script.numbers(x.getPosition()); told[0] = true; forward = target.isAfterOrEqualTo(x.getDate()); log.begins(x); log.mark(5000 + k); log.state(x); log.date(target); }
                @Override public void finish(SpacecraftState x, EventDetector d) { if (told[1] || !s.kind.integrates() && !known(x)) return; told[1] = true; log.mark(7000 + k); log.state(x); }
                @Override public Action eventOccurred(SpacecraftState x, EventDetector d, boolean increasing) {
                    log.mark(6000 + k); log.mark(increasing ? 1 : 0); log.mark(forward ? 1 : 0); log.state(x);
                    met.add(x.getDate());
                    s.events++;
                    if (++count[0] > EVENTS) throw new ManeuverParity.Endless();
                    boolean stop = response == Response.STOP || response == (increasing ? Response.STOP_ON_INCREASING : Response.STOP_ON_DECREASING);
                    if (!stop) return Action.CONTINUE;
                    // the first time it only makes all detectors look again
                    if (own && t.how() == 0) { boolean first = !told[2]; told[2] = true; return first ? Action.RESET_EVENTS : Action.CONTINUE; }
                    if (t.how() > 0 && ++count[1] > MOST) throw new ManeuverParity.Endless();
                    return switch (t.how()) { case 1 -> Action.RESET_DERIVATIVES; case 2 -> Action.RESET_STATE; default -> Action.STOP; };
                }
                @Override public SpacecraftState resetState(EventDetector d, SpacecraftState old) {
                    if (t.how() != 2) return old;
                    PVCoordinates pv = old.getPVCoordinates();
                    var moved = new PVCoordinates(pv.getPosition().add(t.add()[0]), pv.getVelocity().add(t.add()[1]));
                    DataDictionary data = old.getAdditionalDataValues();
                    // the other way through the port leaves these numbers as they are
                    if (own && old.isOrbitDefined()) {
                        data = new DataDictionary();
                        for (var e : old.getAdditionalDataValues().getData()) data.put(e.getKey(), DoubleStream.of((double[]) e.getValue()).map(v -> v + 1).toArray());
                    }
                    double mass = old.getMass() + t.mass();
                    if (!old.isOrbitDefined()) return new SpacecraftState(new AbsolutePVCoordinates(old.getFrame(), old.getDate(), moved), old.getAttitude(), mass, data, old.getAdditionalStatesDerivatives());
                    return new SpacecraftState(new CartesianOrbit(moved, old.getFrame(), old.getDate(), old.getOrbit().getMu()), old.getAttitude(), mass, data, old.getAdditionalStatesDerivatives());
                }
            };
            EventDetector d = moving(FreeEventParity.patient(t.asked().both().java().apply(handler)), () -> { if (++values > VALUES) throw new ManeuverParity.Endless(); });
            return t.how() == 3 ? new ImpulseManeuver(d, t.law() == null ? null : t.law().java(), t.size(), t.isp(), t.cost()) : d;
        }
    }

    /** Whether a filter there looks at a function that is no number for a state. */
    static boolean mute(EventDetector d, SpacecraftState s) {
        return d instanceof EventSlopeFilter<?> f && (Double.isNaN(f.getDetector().g(s)) || mute(f.getDetector(), s)) || d instanceof DetectorModifier m && mute(m.getDetector(), s);
    }

    /** Refuses velocities that are not numbers. Orekit computes the acceleration with them and may fail there, which only counts for a detector that needs one of them. */
    static void moves(SpacecraftState s) {
        Vector3D v;
        try { v = s.getVelocity(); } catch (RuntimeException e) { return; }
        Script.numbers(v);
    }

    /** GLONASS almanacs have velocities that are not numbers at some dates, which the port does not let detectors look at. */
    static EventDetector moving(EventDetector d, Runnable asked) {
        EventFunction inner = d.getEventFunction();
        return new DetectorModifier() {
            @Override public EventDetector getDetector() { return d; }
            @Override public org.orekit.propagation.events.handlers.EventHandler getHandler() { return FreeEventParity.handler(d); }
            @Override public EventFunction getEventFunction() {
                return new EventFunction() {
                    @Override public double value(SpacecraftState s) { asked.run(); moves(s); return inner.value(s); }
                    @Override public <T extends CalculusFieldElement<T>> T value(FieldSpacecraftState<T> s) { return inner.value(s); }
                    @Override public boolean dependsOnTimeOnly() { return inner.dependsOnTimeOnly(); }
                    @Override public boolean dependsOnMainVariablesOnly() { return inner.dependsOnMainVariablesOnly(); }
                };
            }
        };
    }

    public static void main(String[] args) throws Exception { PropagatorParity.compare(args, Focus.EVENTS); }
}
