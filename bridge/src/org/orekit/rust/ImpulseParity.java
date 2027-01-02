package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.atomic.LongAdder;
import java.util.function.Function;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.ode.events.Action;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.AbstractAnalyticalPropagator;
import org.orekit.propagation.analytical.AdapterPropagator;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.EventHandler;
import org.orekit.propagation.events.intervals.AdaptableInterval;
import org.orekit.rust.EventParity.*;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustFlights.*;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.rust.StateChangeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares analytical propagations whose state changes at events with Orekit, bit for bit: impulses (ImpulseManeuver), states that a handler makes, and restarts, at the
 * events of all detectors, together with others that go on or stop. Each satellite is propagated several times, forwards and backwards, from where it is or from other
 * dates, also exactly from or to an event, and its events, its states and masses at the end and at dates before, between and after the changes are compared.
 * Arguments: cases for each model, the start of the names of the models, and a number for other random cases; -Dcase=7 runs only that case.
 */
public final class ImpulseParity {
    /** No propagation may change the state or meet events more often: Orekit goes on for ever if an event comes back at once each time. */
    static final int MOST = 60, EVENTS = 1000;
    static final int DATES = 8;
    static final String ATTITUDE = "no attitude";

    static final class Endless extends RuntimeException { }

    /** The same law, which stops Orekit after many states: where a function is almost zero for long, it goes from one chance crossing to the next, for minutes. */
    record Patient(AttitudeProvider law, int[] states, int limit) implements AttitudeProvider {
        @Override public Attitude getAttitude(PVCoordinatesProvider p, AbsoluteDate date, org.orekit.frames.Frame frame) {
            if (++states[0] > limit) throw new Endless();
            return law.getAttitude(p, date, frame);
        }
        // without the rate, as the law itself does it
        @Override public Rotation getAttitudeRotation(PVCoordinatesProvider p, AbsoluteDate date, org.orekit.frames.Frame frame) {
            if (++states[0] > limit) throw new Endless();
            return law.getAttitudeRotation(p, date, frame);
        }
        @Override public <T extends org.hipparchus.CalculusFieldElement<T>> FieldAttitude<T> getAttitude(FieldPVCoordinatesProvider<T> p, FieldAbsoluteDate<T> date, org.orekit.frames.Frame frame) {
            return law.getAttitude(p, date, frame);
        }
        @Override public Stream<EventDetector> getEventDetectors() { return law.getEventDetectors(); }
    }

    record Laws(AttitudeProvider java, Law rust) { }

    static Laws law(SplittableRandom r, org.orekit.frames.Frame f) {
        LOFType lof = LOFType.values()[r.nextInt(LOFType.values().length)];
        Rotation q = new Rotation(StateChangeParity.kick(r, 1), r.nextDouble() * 6, RotationConvention.VECTOR_OPERATOR);
        return switch (r.nextInt(6)) {
            case 0 -> new Laws(new FrameAlignedProvider(q, f), new Law(0, q));
            case 1 -> new Laws(new NadirPointing(f, EventParity.earth), new Law(1, Rotation.IDENTITY));
            case 2 -> new Laws(new BodyCenterPointing(f, EventParity.earth), new Law(2, Rotation.IDENTITY));
            default -> new Laws(new LofOffset(f, lof), Law.of(new LofOffset(EventParity.gcrf, lof)));
        };
    }

    /** A detector on both sides with what it does to the state. */
    record Tied(String kind, Asked asked, Effect effect, int how, Vector3D[] add, double mass, double isp, Control3DVectorCostType cost, Laws law, ImpulseProvider size) {
        Watch rust() { return new Watch(asked.rust(), effect); }

        EventDetector java(int index, List<Event> log, boolean[] stopped, int[] changes) {
            Response response = asked.response();
            EventHandler told = new EventHandler() {
                @Override public Action eventOccurred(SpacecraftState s, EventDetector d, boolean increasing) {
                    log.add(new Event(0, index, s.getDate(), increasing ? Change.INCREASING : Change.DECREASING));
                    if (log.size() > EVENTS) throw new Endless();
                    boolean stop = response == Response.STOP || response == (increasing ? Response.STOP_ON_INCREASING : Response.STOP_ON_DECREASING);
                    if (!stop) return Action.CONTINUE;
                    if (how > 0 && ++changes[0] > MOST) throw new Endless();
                    stopped[0] |= how == 0;
                    return switch (how) { case 1 -> Action.RESET_DERIVATIVES; case 2 -> Action.RESET_STATE; default -> Action.STOP; };
                }
                @Override public SpacecraftState resetState(EventDetector d, SpacecraftState old) {
                    if (how != 2) return old;
                    PVCoordinates pv = old.getPVCoordinates();
                    Orbit o = new CartesianOrbit(new PVCoordinates(pv.getPosition().add(add[0]), pv.getVelocity().add(add[1])), old.getFrame(), old.getDate(), old.getOrbit().getMu());
                    return new SpacecraftState(o, old.getAttitude(), old.getMass() + mass, old.getAdditionalDataValues(), old.getAdditionalStatesDerivatives());
                }
            };
            EventDetector d = asked.both().java().apply(told);
            return how == 3 ? new ImpulseManeuver(d, law == null ? null : law.java, size, isp, cost) : d;
        }
    }

    static Tied tied(SplittableRandom r, Pair s, Satellite seen, List<Satellite> others, AbsoluteDate from, AbsoluteDate to, String kind, boolean calm) {
        // changes that leave most orbits where the models work; the strongest ones turn even hyperbolas around, whose anomaly then changes by more than half a turn
        return tied(r, s.java().getFrame(), calm ? 4.5 : s.model() == Model.KEPLER ? 7 : 6, seen, others, from, to, kind, AimParity.on ? s.java().propagateOrbit(s.start()) : null);
    }

    /** With changes of the velocity (m/s) between 0.001 and that times so many powers of ten. */
    static Tied tied(SplittableRandom r, org.orekit.frames.Frame frame, double powers, Satellite seen, List<Satellite> others, AbsoluteDate from, AbsoluteDate to, String kind, Orbit near) {
        Asked a = EventParity.asked(r, seen, others, from, to, kind);
        int how = switch (r.nextInt(10)) { case 0, 1, 2 -> 0; case 3 -> 1; case 4 -> 2; default -> 3; };
        if (how > 0 && r.nextBoolean()) a = new Asked(a.kind(), a.world(), a.both(), Response.STOP);
        double size = Math.pow(10, -3 + powers * r.nextDouble()), isp = 50 + 400 * r.nextDouble(), mass = r.nextInt(3) == 0 ? 0 : -10 * r.nextDouble();
        Vector3D[] add = {r.nextBoolean() ? Vector3D.ZERO : StateChangeParity.kick(r, 100 * size), StateChangeParity.kick(r, size)};
        Laws law = r.nextInt(3) == 0 ? null : law(r, frame);
        var cost = Control3DVectorCostType.values()[r.nextInt(3)];
        // sizes that depend on the state, only for AimParity
        AimParity.Size chosen = how == 3 && AimParity.on ? AimParity.size(r, near, add[1]) : new AimParity.Size(ImpulseProvider.of(add[1]), RustImpulses.Aim.of(add[1]));
        Effect effect = switch (how) {
            case 0 -> Effect.NONE;
            case 1 -> Effect.RESTART;
            case 2 -> Effect.add(add[0], add[1], mass);
            default -> Effect.impulse(chosen.rust(), isp, cost, law == null ? null : law.rust);
        };
        return new Tied(kind, a, effect, how, add, mass, isp, cost, law, chosen.java());
    }

    /** The state at a date. An adapter would take the satellite below it there, where that starts for the next state. */
    private static SpacecraftState peek(AbstractAnalyticalPropagator p, AbsoluteDate date) {
        if (!(p instanceof AdapterPropagator a)) return p.basicPropagate(date);
        SpacecraftState s = ((AbstractAnalyticalPropagator) a.getPropagator()).basicPropagate(date);
        for (var effect : a.getEffects()) s = effect.apply(s);
        return s;
    }

    /** The same for the angle between the orbital plane and the Sun that the satellite has at a date: others are hardly ever met within a day. */
    static void beta(SplittableRandom r, Pair s, Tied like, AbsoluteDate date, List<Tied> ties) {
        World w = like.asked.world();
        EventParity.Looked f = r.nextBoolean() ? new EventParity.Looked(s.java().getFrame(), RustEvents.Frame.OWN) : EventParity.frame(w, true);
        double x;
        try { x = BetaAngleDetector.calculateBetaAngle(peek(s.java(), date), EventParity.sun, f.java()); }
        catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; return; }
        if (Double.isNaN(x)) return;
        Both b = new Both(h -> new BetaAngleDetector(x, EventParity.sun, f.java()).withDetectionSettings(w.s()).withHandler(h), Measure.beta(Target.SUN, f.rust(), x));
        ties.add(new Tied("beta on the way", new Asked("beta angle", w, b, like.asked.response()), like.effect, like.how, like.add, like.mass, like.isp, like.cost, like.law, like.size));
    }

    static final class Count { final LongAdder cases = new LongAdder(), propagations = new LongAdder(), events = new LongAdder(), changes = new LongAdder(), impulses = new LongAdder(), stops = new LongAdder(),
        failed = new LongAdder(), refused = new LongAdder(), endless = new LongAdder(), states = new LongAdder(), bad = new LongAdder(); String first;
        String line(String name, long began) {
            return String.format("%-4s %s: %,d satellites, %,d propagations (%,d failed, %,d stopped), %,d events, %,d changes of the state (%,d events with impulses), %,d states; left out %,d for their attitude and %,d without end; %,d differ%s%n%s",
                bad.sum() == 0 ? "PASS" : "FAIL", name, cases.sum(), propagations.sum(), failed.sum(), stops.sum(), events.sum(), changes.sum(), impulses.sum(), states.sum(), refused.sum(), endless.sum(), bad.sum(),
                began == 0 ? "" : String.format(", %.1f s", (System.nanoTime() - began) / 1e9), bad.sum() == 0 ? "" : "  first: " + first + "\n");
        }
    }

    static synchronized void bad(Count n, String text) { n.bad.increment(); if (n.first == null) n.first = text; if (EventParity.VERBOSE) System.out.println("  " + text); }

    /** A propagation in Orekit. */
    record Way(List<Event> events, SpacecraftState end, String error, boolean endless) { }

    static Way java(AbstractAnalyticalPropagator p, List<Tied> ties, AbsoluteDate from, AbsoluteDate to, Count n) {
        List<Event> log = new ArrayList<>();
        boolean[] stopped = {false};
        int[] changes = {0};
        try {
            p.clearEventsDetectors();
            ((Patient) p.getAttitudeProvider()).states[0] = 0;
            for (int i = 0; i < ties.size(); i++) p.addEventDetector(ties.get(i).java(i, log, stopped, changes));
            SpacecraftState end = from == null ? p.propagate(to) : p.propagate(from, to);
            if (stopped[0]) log.add(new Event(0, log.getLast().detector(), end.getDate(), Change.STOPPED));
            n.changes.add(changes[0]);
            return new Way(log, end, null, false);
        } catch (Endless | AttitudeFramesParity.TooFar e) { return new Way(log, null, null, true); }
        catch (RuntimeException e) {
            // the laws of AttitudeFramesParity have no derivatives of their own, which a navigation satellite needs for another state
            if (e instanceof UnsupportedOperationException && List.of(e.getStackTrace()).stream().anyMatch(s -> s.getClassName().contains("FieldGnssPropagator"))) return new Way(log, null, ATTITUDE, false);
            // inside the Earth the limb that Orekit looks for is missing
            if (!StateChangeParity.known(e) && !(e instanceof OrekitInternalError) && !(e instanceof NullPointerException)) throw e;
            if (EventParity.ONE >= 0) { e.printStackTrace(); }
            Throwable cause = cause(e);
            return new Way(log, null, attitude(cause) ? ATTITUDE : String.valueOf(cause.getMessage()), cause instanceof Endless || cause instanceof AttitudeFramesParity.TooFar);
        }
    }

    private static boolean lost(SpacecraftState s) {
        try { return s.getPosition().isNaN(); } catch (OrekitException e) { return true; }
    }

    /** What happened first, which the search for a root hides. */
    static Throwable cause(Throwable e) { while (e.getCause() != null) e = e.getCause(); return e; }

    /** Whether Orekit had no attitude: for it, it computes how the elements change, which some orbits do not allow, and to give a navigation satellite another state it
     * needs an attitude with derivatives, also from laws that cannot give one for that orbit. */
    static boolean attitude(Throwable cause) {
        List<StackTraceElement> where = List.of(cause.getStackTrace());
        return where.stream().anyMatch(s -> s.getMethodName().equals("nonKeplerianAcceleration"))
            || where.stream().anyMatch(s -> s.getClassName().contains("FieldGnssPropagator")) && where.stream().anyMatch(s -> s.getClassName().startsWith("org.orekit.attitudes."));
    }

    /** The satellite as the detectors of EventParity know it, which use states moved on in two-body motion only where Rust can do that. */
    static Satellite seen(Pair s) {
        boolean moves = s.model() == Model.TLE;
        if (s.model() == Model.KEPLER) { Orbit o = s.java().propagateOrbit(s.start()); moves = (o.getType() == OrbitParamsType.CARTESIAN || o.getType() == OrbitParamsType.KEPLERIAN); }
        return new Satellite(s.model() == Model.TLE ? Motion.TLE : moves ? Motion.KEPLER : Motion.BROUWER_LYDDANE, null, null);
    }

    /** What becomes of the satellite before it is propagated; null leaves it out. */
    interface Dress { Pair of(Pair s, StringBuilder story) throws Exception; }

    static void one(EventParity.Tools t, Model model, SplittableRandom r, org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements<?> message, TimeScale utc, Count n, String name) throws Exception { one(t, model, r, message, utc, n, name, null); }

    static void one(EventParity.Tools t, Model model, SplittableRandom r, org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements<?> message, TimeScale utc, Count n, String name, Dress dress) throws Exception { one(t, model, r, message, utc, n, name, dress, null); }

    /** Position and velocity, which are no numbers where Orekit has the elements but cannot solve Kepler's equation: then the port must not give any either. */
    private static double[] place(SpacecraftState s) {
        try { return KeplerParity.state(s.getPVCoordinates()); } catch (OrekitException e) {
            if (e.getSpecifier() != OrekitMessages.UNABLE_TO_COMPUTE_ECCENTRIC_LATITUDE_ARGUMENT && e.getSpecifier() != OrekitMessages.UNABLE_TO_COMPUTE_ECCENTRIC_LONGITUDE_ARGUMENT) throw e;
            double[] none = new double[6];
            Arrays.fill(none, Double.NaN);
            return none;
        }
    }

    /** Laws in the frames of a tree for one satellite. */
    record Elsewhere(AttitudeFramesParity laws, RustFrameTree tree) { }

    /** @param elsewhere where the laws come from if they work in any frame, or null */
    static void one(EventParity.Tools t, Model model, SplittableRandom r, org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements<?> message, TimeScale utc, Count n, String name, Dress dress, Function<AbsoluteDate, Elsewhere> elsewhere) throws Exception {
        AbsoluteDate wanted = EventParity.epoch.shiftedBy(43200.25 * r.nextInt(3));
        Pair plain = StateChangeParity.pair(t.ctx(), model, r, message, utc, wanted, true);
        Elsewhere framed = elsewhere == null ? null : elsewhere.apply(plain.start());
        var any = framed == null ? null : framed.laws.usable();
        // these restart the satellite below an adapter whenever that is asked for a state, which the port refuses
        while (dress != null && any != null && any.orekit() instanceof AggregateBoundedAttitudeProvider) any = framed.laws.usable();
        Laws law = any == null ? law(r, plain.java().getFrame()) : new Laws(any.orekit(), new Law(0, Rotation.IDENTITY));
        // an adapter computes each state several times
        Patient patient = new Patient(law.java, new int[1], dress == null ? 15_000 : 40_000);
        StringBuilder story = new StringBuilder(name + ", " + (any == null ? law.rust : any.kind()));
        // some laws and frames remember what they were asked for, so only the propagation itself may ask them
        boolean fresh = any != null;
        try { plain.java().setAttitudeProvider(fresh ? new FrameAlignedProvider(plain.java().getFrame()) : patient); plain.java().basicPropagate(plain.start()); }
        catch (OrekitException | org.hipparchus.exception.MathRuntimeException e) { n.refused.increment(); plain.rust().close(); return; }
        Pair s = dress == null ? plain : dress.of(plain, story);
        if (s == null) return;
        if (!fresh) s.java().setAttitudeProvider(patient);
        Satellite seen = dress == null ? seen(s) : new Satellite(model == Model.TLE ? Motion.TLE : Motion.BROUWER_LYDDANE, null, null);
        Motion other = Motion.values()[r.nextInt(2)];
        List<Satellite> others = Stream.generate(() -> EventParity.satellite(r, other, null, EventParity.epoch)).limit(2).toList();
        List<AbsoluteDate> met = new ArrayList<>(List.of(s.start()));
        n.cases.increment();
        try (RustFlights rust = s.rust(); Arena arena = Arena.ofConfined(); Models o = Models.of(t.ctx(), arena, others)) {
            Scene scene = new Scene(t.ctx(), EventParity.earth, t.planets()).with(o.fleet()).with(law.rust);
            AbsoluteDate last = s.start();
            for (int k = any == null ? 1 + r.nextInt(3) : 1; k > 0; k--) {
                // from where it is, from an event or a change, or from elsewhere
                AbsoluteDate from = switch (r.nextInt(4)) { case 0 -> met.get(r.nextInt(met.size())); case 1 -> s.start().shiftedBy(30000 * (r.nextDouble() - 0.5)); default -> null; };
                AbsoluteDate begin = from == null ? last : from;
                AbsoluteDate to = r.nextInt(4) == 0 ? met.get(r.nextInt(met.size())) : begin.shiftedBy((r.nextInt(3) == 0 ? -1 : 1) * new double[] {12345.678, 30000, 86400}[r.nextInt(8) == 0 ? 2 : r.nextInt(2)]);
                List<Tied> ties = new ArrayList<>();
                List<String> usual = List.of("node", "apside", "altitude", "date", "dates", "latitude"), all = EventParity.common();
                boolean calm = r.nextInt(4) > 0;
                for (int i = 1 + r.nextInt(4); i > 0; i--) {
                    String kind = r.nextBoolean() ? usual.get(r.nextInt(usual.size())) : EventParity.pick(new World(r, seen, others, null, null, null, null, null), all);
                    if (kind.equals("later or earlier") && !EventParity.shifts(seen.motion())) continue;
                    ties.add(tied(r, s, seen, others, begin, to, kind, calm));
                    // two at one date: the same detector with another effect
                    if (r.nextInt(5) == 0) { Tied a = ties.getLast(), b = tied(r, s, seen, others, begin, to, kind, calm); ties.add(new Tied(a.kind, a.asked, b.effect, b.how, b.add, b.mass, b.isp, b.cost, b.law, b.size)); }
                    // an impulse exactly at the start
                    if (r.nextInt(12) == 0) { Tied a = tied(r, s, seen, others, begin, to, "date", calm); World w = a.asked.world();
                        Both b = new Both(h -> new org.orekit.propagation.events.SingleDateDetector(new org.orekit.propagation.events.functions.SingleDateEventFunction(begin), w.s(), h), Measure.date(begin));
                        ties.add(new Tied("start", new Asked("start", w, b, Response.STOP), a.effect, a.how, a.add, a.mass, a.isp, a.cost, a.law, a.size)); }
                    if (r.nextInt(8) == 0) beta(r, s, tied(r, s, seen, others, begin, to, "beta angle", calm), begin.shiftedBy(r.nextDouble() * to.durationFrom(begin)), ties);
                }
                story.append("\n  from ").append(from == null ? "there, " : "").append(begin.durationFrom(s.start())).append(" to ").append(to.durationFrom(s.start())).append(" s: ");
                for (Tied x : ties) story.append(x.kind).append(' ').append(x.asked.response()).append(" -> ").append(List.of("nothing", "restart", "new state", "impulse").get(x.how)).append("; ");
                Map<Integer, RustFramedAttitudes.Law> impulses = new TreeMap<>();
                if (any != null) for (int i = 0; i < ties.size(); i++) if (ties.get(i).how == 3 && r.nextBoolean()) {
                    var own = framed.laws.usable();
                    Tied x = ties.get(i);
                    impulses.put(i, own.rust());
                    ties.set(i, new Tied(x.kind, x.asked, Effect.impulse(x.add[1], x.isp, x.cost, null), 3, x.add, x.mass, x.isp, x.cost, new Laws(own.orekit(), null), ImpulseProvider.of(x.add[1])));
                    story.append("impulse ").append(i).append(" as ").append(own.kind()).append("; ");
                }
                if (fresh) s.java().setAttitudeProvider(patient);
                // the attitudes are those of the satellite below
                if (fresh && s.java() instanceof AdapterPropagator) plain.java().setAttitudeProvider(patient);
                Way want = java(s.java(), ties, from, to, n);
                // Orekit cannot give a navigation satellite that points to the ground another state (finding F75)
                boolean ground = model == Model.NAVIGATION && law.java instanceof GroundPointing && want.error != null && want.error.contains("larger than the maximum");
                if (ground || ATTITUDE.equals(want.error) || EventParity.refused(law.java, want.error)) { n.refused.increment(); return; }
                if (want.endless) { n.endless.increment(); return; }
                n.propagations.increment();
                Flown got;
                AngularCoordinates turned = null;
                if (any != null) {
                    var faced = rust.run(scene, ties.stream().map(Tied::rust).toList(), from, to, new RustFlights.Facing(framed.tree, s.java().getFrame() == EventParity.teme ? framed.tree.teme() : RustFrameTree.GCRF, any.rust(), impulses));
                    got = faced.flown();
                    turned = faced.attitude();
                } else try { got = rust.run(scene, List.of(ties.stream().map(Tied::rust).toList()), from == null ? null : List.of(from), List.of(to), false, 1); }
                catch (IllegalArgumentException e) { bad(n, story + "refused by Rust"); return; }
                boolean failed = !got.events().isEmpty() && got.events().getLast().change() == Change.FAILED;
                // a satellite that is nowhere, or whose elements give no place: Orekit has attitudes there that are not numbers
                if (any != null && want.end != null && lost(want.end)) { n.refused.increment(); return; }
                if (want.end == null || failed) {
                    n.failed.increment();
                    if ((want.end == null) != failed) bad(n, story + "\n  java: " + (want.end == null ? want.error : "fine") + ", rust: " + (failed ? "failed at " + got.events().getLast().date().durationFrom(s.start()) : "fine"));
                    return;
                }
                n.events.add(want.events.size());
                for (Event e : want.events) { met.add(e.date()); if (e.change() == Change.STOPPED) n.stops.increment(); }
                for (Event e : want.events) if (ties.get(e.detector()).how == 3) n.impulses.increment();
                if (EventParity.ONE >= 0 && !want.events.equals(got.events())) for (List<Event> x : List.of(want.events, got.events()))
                    System.out.println("  events after the start: " + x.stream().map(e -> e.detector() + " " + e.date().durationFrom(s.start())).toList());
                if (!want.events.equals(got.events())) { bad(n, story + EventParity.describe(want.events, got.events())); return; }
                End end = got.ends().getFirst();
                double[] a = Arrays.copyOf(place(want.end), 7), b = Arrays.copyOf(KeplerParity.state(end.state()), 7);
                a[6] = want.end.getMass(); b[6] = end.mass();
                boolean same = end.date().equals(want.end.getDate());
                for (int i = 0; i < 7; i++) same &= MathParity.same(a[i], b[i]);
                if (turned != null) {
                    double[] x = AttitudeParity.values(want.end.getAttitude().getOrientation()), y = AttitudeParity.values(turned);
                    for (int i = 0; i < x.length; i++) if (!MathParity.same(x[i], y[i])) { bad(n, story + "\n  attitude at the end\n  java=" + Arrays.toString(x) + "\n  rust=" + Arrays.toString(y)); return; }
                }
                n.states.increment();
                if (!same) { bad(n, story + "\n  at the end\n  java=" + want.end.getDate().durationFrom(s.start()) + " " + Arrays.toString(a) + "\n  rust=" + end.date().durationFrom(s.start()) + " " + Arrays.toString(b)); return; }
                last = want.end.getDate();
                // an adapter asks the satellite below it, whose law need not hold at these dates
                if (any != null) plain.java().setAttitudeProvider(new FrameAlignedProvider(plain.java().getFrame()));
                List<AbsoluteDate> dates = new ArrayList<>();
                for (int j = 0; j < DATES; j++) dates.add(j % 2 == 0 ? met.get(r.nextInt(met.size())) : s.start().shiftedBy(80000 * (r.nextDouble() - 0.5)));
                MemorySegment out = arena.allocate(56L * DATES, 8);
                rust.states(t.ctx(), RustTles.epochs(arena, dates), DATES, out, 1);
                for (int j = 0; j < DATES; j++) {
                    double[] x = StateChangeParity.seen(s.java(), dates.get(j)), y = out.asSlice(56L * j, 56).toArray(JAVA_DOUBLE);
                    n.states.increment();
                    for (int i = 0; i < 7; i++) if (!MathParity.same(x[i], y[i]) && !(Double.isNaN(x[0]) && Double.isNaN(y[0]))) {
                        bad(n, story + "\n  after that at " + dates.get(j).durationFrom(s.start()) + "\n  java=" + Arrays.toString(x) + "\n  rust=" + Arrays.toString(y));
                        return;
                    }
                }
            }
        }
    }

    static void begin(TimeScale utc) throws Exception {
        EventParity.frames();
        StateChangeParity.strict = true;
        StateChangeParity.gcrf = EventParity.gcrf; StateChangeParity.teme = EventParity.teme; StateChangeParity.itrf = GnssParity.itrf = EventParity.itrf;
        EventParity.epoch = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, utc);
    }

    public static void main(String[] args) throws Exception {
        long bad = run(args);
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " PROPAGATIONS DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }

    /** How many propagations differ. */
    static long run(String... args) throws Exception {
        Path data = Setup.orekitData();
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        String only = args.length > 1 ? args[1] : "";
        long series = args.length > 2 ? Long.parseLong(args[2]) : 0, bad = 0;
        TimeScale utc = TimeScalesFactory.getUTC();
        begin(utc);
        try (RustContext ctx = new RustContext(data); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data),
            EnumSet.allOf(RustEphemeris.Body.class), EventParity.epoch.shiftedBy(-10 * 86400), EventParity.epoch.shiftedBy(10 * 86400))) {
            EventParity.Tools t = new EventParity.Tools(ctx, planets, List.of());
            for (Model model : Model.values()) {
                if (model == Model.NAVIGATION_EME2000 || !model.name().startsWith(only)) continue;
                Count n = new Count();
                long began = System.nanoTime();
                int own = model == Model.NAVIGATION ? Math.max(1, cases / 4) : cases;
                var messages = IntStream.range(0, own).mapToObj(i -> model == Model.NAVIGATION ? near(i, series) : null).toList();
                IntStream.range(EventParity.ONE < 0 ? 0 : EventParity.ONE, EventParity.ONE < 0 ? own : EventParity.ONE + 1).parallel().forEach(i -> {
                    long since = System.nanoTime();
                    try { one(t, model, Seeds.random(1_000_003L * (model.ordinal() + 10) + i + 1_000_000_007L * series), messages.get(i), utc, n, "case " + i); }
                    catch (Exception | Error e) { synchronized (n) { if (n.first == null) e.printStackTrace(); } bad(n, "case " + i + ": " + e); }
                    if (System.nanoTime() - since > 2e10) System.out.printf("INFO case %d of %s took %.1f s%n", i, model, (System.nanoTime() - since) / 1e9);
                });
                bad += n.bad.sum();
                System.out.print(n.line(model.name(), began));
            }
            if (args.length == 0) for (Model model : Model.values()) if (model != Model.NAVIGATION_EME2000) timing(t, model, utc);
        }
        return bad;
    }

    /** A satellite that crosses the equator several times a day; on an equatorial orbit Orekit's search for nodes does not end (F77). */
    static Pair crossing(RustContext ctx, Model model, int i, TimeScale utc) {
        for (long seed = i; ; seed += 10) {
            Pair s = StateChangeParity.pair(ctx, model, Seeds.random(seed), model == Model.NAVIGATION ? near((int) seed, 0) : null, utc, EventParity.epoch, true);
            Orbit o = s.java().propagateOrbit(s.start());
            if (o.getE() < 0.9 && o.getKeplerianPeriod() < 50000 && Math.sin(o.getI()) > 0.1) return s;
            s.rust().close();
        }
    }

    /** A day of ten satellites with an impulse at each ascending node, while apsides are watched, on one thread. */
    static void timing(EventParity.Tools t, Model model, TimeScale utc) {
        double[] best = {1e9, 1e9};
        long[] events = {0, 0};
        Law law = Law.of(new LofOffset(EventParity.gcrf, LOFType.TNW));
        Scene scene = new Scene(t.ctx(), EventParity.earth, t.planets()).with(law);
        Vector3D kick = new Vector3D(0.1, 0, 0);
        for (int turn = 0; turn < 6; turn++) {
            double[] now = {0, 0};
            events = new long[2];
            for (int i = 0; i < 10; i++) {
                Pair s = crossing(t.ctx(), model, i, utc);
                org.orekit.frames.Frame f = s.java().getFrame();
                AbsoluteDate end = s.start().shiftedBy(86400);
                s.java().setAttitudeProvider(new LofOffset(f, LOFType.TNW));
                List<Event> log = new ArrayList<>();
                EventHandler note = (state, d, up) -> { log.add(new Event(0, 0, state.getDate(), Change.INCREASING)); return d instanceof ApsideDetector || !up ? Action.CONTINUE : Action.STOP; };
                s.java().addEventDetector(new ImpulseManeuver(new NodeDetector(new EventDetectionSettings(600, 1e-6, 100), note, f), kick, 300));
                s.java().addEventDetector(new ApsideDetector(new EventDetectionSettings(600, 1e-6, 100), note));
                List<Watch> watches = List.of(new Watch(new Detector(Measure.node(RustEvents.Frame.OWN)).with(Response.STOP_ON_INCREASING), Effect.impulse(kick, 300, Control3DVectorCostType.TWO_NORM, null)), new Watch(new Detector(Measure.apside()), Effect.NONE));
                try (RustFlights rust = s.rust()) {
                    long t0 = System.nanoTime();
                    int seen = rust.run(scene, List.of(watches), null, List.of(end), false, 1).events().size();
                    long t1 = System.nanoTime();
                    s.java().propagate(end);
                    long t2 = System.nanoTime();
                    now[0] += (t1 - t0) / 1e6; now[1] += (t2 - t1) / 1e6;
                    events[0] += seen; events[1] += log.size();
                } catch (OrekitException e) { } // elements that are not numbers after an impulse (F266): not timed
            }
            if (turn > 1) for (int k = 0; k < 2; k++) best[k] = Math.min(best[k], now[k]);
        }
        System.out.printf("INFO %s: ten satellites for a day with %,d events (Orekit %,d) %.2f ms, Orekit %.2f ms (%.1fx)%n", model, events[0], events[1], best[0], best[1], best[1] / best[0]);
    }

    /** A message with the reference date where the planets are known. */
    static org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements<?> near(int i, long series) {
        SplittableRandom r = Seeds.random(i + 7919 * series);
        GNSSDate toe = new GNSSDate(2253, 432000 + 14400 * r.nextInt(12), org.orekit.gnss.SatelliteSystem.GPS);
        double e = r.nextInt(3) == 0 ? 0.6 * r.nextDouble() : 0.02 * r.nextDouble();
        KeplerianOrbit o = new KeplerianOrbit(2.6e7 + 2e6 * r.nextDouble(), e, r.nextDouble() * 3, 6 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), PositionAngleType.MEAN, FramesFactory.getGCRF(), toe.getDate(), 3.986005e14);
        double[] v = {0.1, 1e-9, 1e-14, 1e-10, 1e-8, 1e-5, 1e-5, 300, 300, 1e-7, 1e-7};
        for (int k = 0; k < v.length; k++) v[k] *= r.nextBoolean() ? 0 : 2 * r.nextDouble() - 1;
        return new org.orekit.propagation.analytical.gnss.data.GPSLegacyNavigationMessage(org.orekit.data.DataContext.getDefault().getTimeScales(), "LNAV", 1, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10],
            0, 0, 0, 0, toe, toe, 1, 1, 2, 0, 4, 0, 0);
    }
}
