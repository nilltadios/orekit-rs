package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.errors.*;
import org.orekit.forces.maneuvers.SmallManeuverAnalyticalModel;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements;
import org.orekit.rust.RustFlights.*;
import org.orekit.rust.StateChangeParity.*;
import org.orekit.time.*;
import org.orekit.utils.Constants;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares analytical propagations with small effects (AdapterPropagator with SmallManeuverAnalyticalModel and J2DifferentialEffect) and several ones after each other
 * (AggregateBoundedPropagator over generated ephemerides) with Orekit, bit for bit: positions, velocities and masses before, at and after the dates of the effects, parts and
 * new states, and then events with impulses along them, as in ImpulseParity.
 * Arguments: cases for each kind, the start of the names of the kinds, and a number for other random cases; -Dcase=7 runs only that case.
 */
public final class EffectsParity {
    static final int DATES = 10;

    enum Kind { EFFECTS, JOINED }

    static final class Count { long cases, items, refused, changes, states, undefined, bad; String first; }

    static synchronized void bad(Count n, String text) { if (n.bad++ == 0) n.first = text; if (EventParity.VERBOSE) System.out.println("  " + text); }

    /** One effect on both sides; none if Orekit refuses it. */
    record Both(AdapterPropagator.DifferentialEffect java, SmallEffect rust, AbsoluteDate date, String text) { }

    static SmallImpulse impulse(SplittableRandom r, SpacecraftState s, boolean calm) {
        OrbitParamsType type = r.nextBoolean() ? null : List.of(OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL, OrbitParamsType.CARTESIAN).get(r.nextInt(4));
        return new SmallImpulse(s, type, r.nextInt(20) == 0 ? Vector3D.ZERO : StateChangeParity.kick(r, Math.pow(10, -6 + (calm ? 5 : 9) * r.nextDouble())), 50 + 400 * r.nextDouble());
    }

    static SmallManeuverAnalyticalModel java(SmallImpulse e) {
        Frame f = e.state().getFrame();
        return e.elements() == null ? new SmallManeuverAnalyticalModel(e.state(), f, e.deltaV(), e.isp()) : new SmallManeuverAnalyticalModel(e.state(), e.elements(), f, e.deltaV(), e.isp());
    }

    /** An effect at a state on the way, or at one of an orbit like it. */
    static Both effect(SplittableRandom r, Pair s, AbsoluteDate d, boolean calm, Count n) {
        SpacecraftState at = calm ? null : StateChangeParity.state(r, s, d, s.java().getFrame());
        // a model that does not reach the date
        if (at == null) try { at = s.java().basicPropagate(d); } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; at = s.java().basicPropagate(d = s.start()); }
        SmallImpulse impulse = impulse(r, at, calm);
        int how = r.nextInt(4);
        boolean before = r.nextInt(3) == 0;
        // a strong flattening turns the orbit by whole radians, which shows the last digit of its rates
        double mu = r.nextBoolean() ? StateChangeParity.MU : Constants.WGS84_EARTH_MU,
            j2 = r.nextInt(how == 2 ? 2 : 4) == 0 ? -Math.pow(10, (how == 2 ? -1 : -4) + (how == 2 ? 1 : 4) * r.nextDouble()) : -StateChangeParity.C[0];
        Orbit with = how == 2 ? orbit(r, at) : null;
        SmallEffect rust = how < 2 ? impulse : new Drift(at, how == 2 ? null : impulse, with, before, StateChangeParity.RADIUS, mu, j2);
        AdapterPropagator.DifferentialEffect java = null;
        try {
            java = how < 2 ? java(impulse) : how == 2 ? new J2DifferentialEffect(at.getOrbit(), with, before, StateChangeParity.RADIUS, mu, j2)
                : new J2DifferentialEffect(at, java(impulse), before, StateChangeParity.RADIUS, mu, j2);
        } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; if (EventParity.ONE >= 0) e.printStackTrace(); }
        String text = "\n  " + (how < 2 ? "impulse" : how == 2 ? "drift to an orbit" : "drift after an impulse") + (java == null ? " refused " : " ") + impulse.elements() + " " + impulse.deltaV() + " at " + d.durationFrom(s.start()) + " s, "
            + at.getOrbit().getType() + " " + StateChangeParity.told(at) + (how >= 2 && before ? ", also before" : "");
        return new Both(java, rust, d, text);
    }

    static Orbit orbit(SplittableRandom r, SpacecraftState s) {
        try {
            Orbit o = s.getOrbit();
            var pv = o.getPVCoordinates();
            return StateChangeParity.dressed(r, new CartesianOrbit(new org.orekit.utils.TimeStampedPVCoordinates(o.getDate(), pv.getPosition(), pv.getVelocity().add(StateChangeParity.kick(r, Math.pow(10, -6 + 8 * r.nextDouble())))), o.getFrame(), o.getMu()));
        } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; return s.getOrbit(); }
    }

    /** The satellite with effects. */
    static Pair adapted(SplittableRandom r, Pair s, List<AbsoluteDate> dates, StringBuilder story, boolean calm, Count n) {
        AdapterPropagator java = new AdapterPropagator(s.java());
        List<SmallEffect> rust = new ArrayList<>();
        for (int k = r.nextInt(5); k > 0; k--) {
            Both e = effect(r, s, StateChangeParity.date(r, s.start(), dates), calm, n);
            story.append(e.text);
            synchronized (n) { n.items++; }
            if (e.java == null) {
                synchronized (n) { n.refused++; }
                try (RustFlights f = s.rust().withEffects(List.of(List.of(e.rust)))) { bad(n, story + "\n  taken by Rust"); } catch (IllegalArgumentException x) { }
                continue;
            }
            java.addEffect(e.java);
            rust.add(e.rust);
            dates.add(e.date);
        }
        RustFlights with;
        try { with = s.rust().withEffects(List.of(rust)); }
        catch (IllegalArgumentException e) {
            if (EventParity.ONE >= 0) for (SmallEffect x : rust) if (x instanceof Drift d) System.out.println("  " + d.state().getOrbit() + "\n  with " + d.with());
            bad(n, story + "\n  rust: " + e.getMessage());
            return null;
        }
        s.rust().close();
        return new Pair(s.model(), java, with, s.start());
    }

    /** What a propagator generates over some span, with the same span for Rust. */
    static BoundedPropagator part(SplittableRandom r, Pair s, List<AbsoluteDate> starts, AbsoluteDate near) {
        AbsoluteDate from = !starts.isEmpty() && r.nextInt(6) == 0 ? starts.get(r.nextInt(starts.size())) : near.shiftedBy(40000 * (r.nextDouble() - 0.5)), to = from.shiftedBy(r.nextInt(10) == 0 ? 0 : 20000 * r.nextDouble());
        boolean back = r.nextInt(3) == 0;
        s.java().propagate(back ? to : from, back ? from : to);
        return s.java().getEphemerisGenerator().getGeneratedEphemeris();
    }

    interface Maker { Pair make(Model model, AbsoluteDate near) throws Exception; }

    /** Several satellites in the frame of the first one after the other. */
    static Pair joined(SplittableRandom r, Pair first, Maker maker, List<AbsoluteDate> dates, StringBuilder story, Count n) throws Exception {
        List<Pair> own = new ArrayList<>(List.of(first));
        List<BoundedPropagator> java = new ArrayList<>();
        List<Stretch> rust = new ArrayList<>();
        for (int k = 1 + r.nextInt(5); k > 0; k--) {
            Pair s = own.size() == 1 && java.isEmpty() ? first : first.model().ordinal() < 3 ? maker.make(Model.values()[r.nextInt(3)], first.start()) : maker.make(first.model(), first.start());
            if (s != first) own.add(s);
            BoundedPropagator p;
            // a model that does not reach the dates
            try { p = part(r, s, dates.subList(1, dates.size()), first.start()); } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; continue; }
            java.add(p);
            rust.add(new Stretch(s.rust(), 0, p.getMinDate(), p.getMaxDate()));
            dates.add(p.getMinDate());
            story.append("\n  part ").append(s.model()).append(" from ").append(p.getMinDate().durationFrom(first.start())).append(" to ").append(p.getMaxDate().durationFrom(first.start())).append(" s");
            synchronized (n) { n.items++; }
        }
        try {
            if (java.isEmpty()) return null;
            AggregateBoundedPropagator all;
            try { all = new AggregateBoundedPropagator(java); } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; return null; }
            List<Dates> spans = new ArrayList<>();
            Pair out = new Pair(first.model(), all, RustFlights.joined(List.of(rust), spans), all.getInitialState().getDate());
            if (!spans.getFirst().equals(new Dates(all.getMinDate(), all.getMaxDate()))) bad(n, story + "\n  java: " + all.getMinDate() + " to " + all.getMaxDate() + ", rust: " + spans);
            return out;
        } finally { for (Pair s : own) s.rust().close(); }
    }

    static void one(RustContext ctx, Kind kind, SplittableRandom r, Pair base, Maker maker, Count n, String name) throws Exception {
        StringBuilder story = new StringBuilder(name + " " + base.model());
        Frame frame = base.java().getFrame();
        AbsoluteDate start = base.start();
        List<AbsoluteDate> dates = new ArrayList<>(List.of(start));
        Pair s = kind == Kind.EFFECTS ? adapted(r, base, dates, story, false, n) : joined(r, base, maker, dates, story, n);
        // an adapter around several parts
        if (s != null && kind == Kind.JOINED && r.nextInt(4) == 0) s = adapted(r, s, dates, story, false, n);
        if (s == null) return;
        try (RustFlights rust = s.rust(); Arena arena = Arena.ofConfined()) {
            int changes = r.nextInt(4);
            for (int k = 0; k <= changes; k++) {
                List<AbsoluteDate> asked = Stream.generate(() -> StateChangeParity.date(r, start, dates)).limit(DATES).toList();
                MemorySegment out = arena.allocate(56L * DATES, 8);
                rust.states(ctx, RustTles.epochs(arena, asked), DATES, out, 1);
                for (int j = 0; j < DATES; j++) {
                    double[] want = StateChangeParity.seen(s.java(), asked.get(j)), got = out.asSlice(56L * j, 56).toArray(JAVA_DOUBLE);
                    boolean same = true, nan = Double.isNaN(want[0]);
                    for (int i = 0; i < 7; i++) same &= MathParity.same(want[i], got[i]) || nan && Double.isNaN(got[0]);
                    synchronized (n) { n.states++; if (nan) n.undefined++; }
                    if (!same) bad(n, story + "\n  after " + asked.get(j).durationFrom(start) + " s:\n  java=" + Arrays.toString(want) + "\n  rust=" + Arrays.toString(got));
                }
                if (k == changes) break;
                AbsoluteDate d = StateChangeParity.date(r, start, dates);
                How how = How.values()[r.nextInt(3)];
                SpacecraftState state = StateChangeParity.state(r, s, d, frame);
                boolean accepted = true;
                try { if (how == How.INITIAL) s.java().resetInitialState(state); else StateChangeParity.call(StateChangeParity.RESET, s.java(), state, how == How.FORWARD); }
                catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; accepted = false; }
                var status = rust.reset(ctx, new int[] {0}, new How[] {how}, List.of(state))[0];
                story.append("\n  ").append(how).append(accepted ? " " : " refused ").append(d.durationFrom(start)).append(" s ").append(state.getOrbit().getType()).append(' ').append(StateChangeParity.told(state));
                if (accepted != (status == RustAnalytical.Status.OK) || kind == Kind.JOINED && status != RustAnalytical.Status.FIXED) bad(n, story + "\n  rust: " + status);
                synchronized (n) { n.changes++; }
                if (accepted) dates.add(d);
            }
            synchronized (n) { n.cases++; }
        }
    }

    /** A day of states every minute, on one thread. */
    static void timing(RustContext ctx, Kind kind, Model model, TimeScale utc) throws Exception {
        int m = 1440;
        double[] best = {1e9, 1e9};
        for (int turn = 0; turn < 40; turn++) try (Arena arena = Arena.ofConfined()) {
            SplittableRandom r = new SplittableRandom(turn % 10);
            GNSSOrbitalElements<?> message = model.ordinal() < 4 ? null : GnssParity.random(0, false);
            Pair s = StateChangeParity.pair(ctx, model, r, message, utc, EventParity.epoch, true);
            AbsoluteDate middle = s.start().shiftedBy(43200);
            RustFlights rust;
            AbstractAnalyticalPropagator java;
            if (kind == Kind.EFFECTS) {
                SmallImpulse e = new SmallImpulse(s.java().basicPropagate(middle), null, new Vector3D(0.1, 0.2, 0.3), 300);
                Drift f = new Drift(e.state(), e, null, false, StateChangeParity.RADIUS, StateChangeParity.MU, -StateChangeParity.C[0]);
                AdapterPropagator p = new AdapterPropagator(s.java());
                p.addEffect(java(e));
                p.addEffect(new J2DifferentialEffect(e.state(), java(e), false, f.radius(), f.mu(), f.j2()));
                java = p;
                rust = s.rust().withEffects(List.of(List.of(e, f)));
            } else {
                Pair b = StateChangeParity.pair(ctx, model, r, message, utc, s.start(), true);
                s.java().propagate(s.start(), middle);
                b.java().propagate(middle, middle.shiftedBy(43200));
                java = new AggregateBoundedPropagator(List.of(s.java().getEphemerisGenerator().getGeneratedEphemeris(), b.java().getEphemerisGenerator().getGeneratedEphemeris()));
                rust = RustFlights.joined(List.of(List.of(new Stretch(s.rust(), 0, s.start(), middle), new Stretch(b.rust(), 0, middle, middle.shiftedBy(43200)))), null);
                b.rust().close();
            }
            MemorySegment dates = RustTles.epochs(arena, IntStream.range(0, m).mapToObj(j -> s.start().shiftedBy(60.0 * j)).toList()), out = arena.allocate(56L * m, 8);
            long t0 = System.nanoTime();
            rust.states(ctx, dates, m, out, 1);
            long t1 = System.nanoTime();
            double sum = 0;
            for (int j = 0; j < m; j++) sum += java.propagate(s.start().shiftedBy(60.0 * j)).getPosition().getX();
            long t2 = System.nanoTime();
            if (sum == 0) throw new IllegalStateException("no states");
            if (turn > 9) { best[0] = Math.min(best[0], (t1 - t0) / 1e3 / m); best[1] = Math.min(best[1], (t2 - t1) / 1e3 / m); }
            rust.close();
            s.rust().close();
        } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; } // an orbit that the model does not take
        System.out.printf("INFO %s %s: a state %.3f us, Orekit %.3f us (%.1fx)%n", kind, model, best[0], best[1], best[1] / best[0]);
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData();
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        String only = args.length > 1 ? args[1] : "";
        long series = args.length > 2 ? Long.parseLong(args[2]) : 0, bad = 0;
        EventParity.frames();
        StateChangeParity.gcrf = EventParity.gcrf; StateChangeParity.teme = EventParity.teme; StateChangeParity.itrf = GnssParity.itrf = EventParity.itrf;
        TimeScale utc = TimeScalesFactory.getUTC();
        EventParity.epoch = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, utc);
        try (RustContext ctx = new RustContext(data); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data),
            Set.of(RustEphemeris.Body.SUN, RustEphemeris.Body.MOON, RustEphemeris.Body.VENUS), EventParity.epoch.shiftedBy(-10 * 86400), EventParity.epoch.shiftedBy(10 * 86400))) {
            for (Kind kind : Kind.values()) {
                if (!kind.name().startsWith(only)) continue;
                Count n = new Count();
                // near each other in time, so that they can follow one another
                List<GNSSOrbitalElements<?>> messages = IntStream.range(0, 2 * cases).<GNSSOrbitalElements<?>>mapToObj(i -> i % 4 == 0 ? GnssMatricesParity.edge(new SplittableRandom(i)) : ImpulseParity.near(i, series)).toList();
                run(cases, i -> {
                    SplittableRandom r = new SplittableRandom(1_000_003L * (kind.ordinal() + 20) + i + 1_000_000_007L * series);
                    Model model = Model.values()[r.nextInt(6)];
                    Maker maker = (m, near) -> StateChangeParity.pair(ctx, m, r, m.ordinal() < 4 ? null : messages.get(r.nextInt(messages.size())), utc, near, true);
                    one(ctx, kind, r, maker.make(model, EventParity.epoch.shiftedBy(1e5 * r.nextDouble())), maker, n, "case " + i);
                }, (i, e) -> bad(n, "case " + i + ": " + e));
                bad += n.bad;
                System.out.printf("%-4s %s: %,d satellites with %,d %s (%,d refused), %,d new states, %,d states (%,d undefined), %,d differ%n%s", n.bad == 0 ? "PASS" : "FAIL", kind, n.cases, n.items, kind == Kind.EFFECTS ? "effects" : "parts and effects", n.refused,
                    n.changes, n.states, n.undefined, n.bad, n.bad == 0 ? "" : "  first: " + n.first + "\n");
            }
            EventParity.Tools t = new EventParity.Tools(ctx, planets, List.of());
            StateChangeParity.strict = true;
            for (Kind kind : Kind.values()) {
                if (!("EVENTS " + kind).startsWith(only)) continue;
                ImpulseParity.Count n = new ImpulseParity.Count();
                Count made = new Count();
                int own = Math.max(1, cases / 4);
                run(own, i -> {
                    SplittableRandom r = new SplittableRandom(1_000_003L * (kind.ordinal() + 30) + i + 1_000_000_007L * series);
                    Model model = Model.values()[r.nextInt(5)];
                    Maker maker = (m, near) -> StateChangeParity.pair(ctx, m, r, m == Model.NAVIGATION ? ImpulseParity.near(r.nextInt(1000), 0) : null, utc, near, true);
                    ImpulseParity.one(t, model, r, model == Model.NAVIGATION ? ImpulseParity.near(i, series) : null, utc, n, "case " + i, (s, story) -> {
                        List<AbsoluteDate> dates = new ArrayList<>(List.of(s.start()));
                        // an adapter starts at the initial state again, wherever the satellite has gone
                        if (r.nextInt(3) == 0) {
                            AbsoluteDate to = s.start().shiftedBy(20000 * (r.nextDouble() - 0.5));
                            try { s.java().propagate(to); } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; }
                            s.rust().run(new RustEvents.Scene(ctx, EventParity.earth, planets), List.of(List.of()), null, List.of(to), false, 1);
                        }
                        if (kind == Kind.JOINED) return joined(r, s, maker, dates, story, made);
                        Pair with = adapted(r, s, dates, story, true, made);
                        // a new initial state goes to the satellite without effects, so the next propagation starts where it would have without that
                        if (with != null && r.nextInt(3) == 0) {
                            SpacecraftState state = StateChangeParity.state(r, with, with.start().shiftedBy(10000 * (r.nextDouble() - 0.5)), with.java().getFrame());
                            boolean accepted = true;
                            try { with.java().resetInitialState(state); } catch (RuntimeException e) {
                                if (!StateChangeParity.known(e)) throw e;
                                accepted = false;
                                // without an attitude, or without elements for the new state, which only StateChangeParity.strict refuses
                                if (ImpulseParity.attitude(ImpulseParity.cause(e)) || e.getMessage().contains("no elements")) { n.refused.increment(); with.rust().close(); return null; }
                            }
                            var status = with.rust().reset(ctx, new int[] {0}, new How[] {How.INITIAL}, List.of(state))[0];
                            story.append("\n  INITIAL ").append(accepted ? "" : "refused ").append(state.getDate().durationFrom(with.start())).append(" s ").append(StateChangeParity.told(state));
                            if (accepted != (status == RustAnalytical.Status.OK)) bad(made, story + "\n  rust: " + status);
                        }
                        return with;
                    });
                }, (i, e) -> ImpulseParity.bad(n, "case " + i + ": " + e));
                long wrong = n.bad.sum() + made.bad;
                bad += wrong;
                System.out.print(n.line("EVENTS " + kind, 0));
                if (made.bad > 0) System.out.println("FAIL " + made.first);
            }
            StateChangeParity.strict = false;
            if (args.length == 0) for (Kind kind : Kind.values()) for (Model model : Model.values()) timing(ctx, kind, model, utc);
        }
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " STATES DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }

    interface Work { void run(int i) throws Exception; }

    static void run(int cases, Work work, java.util.function.BiConsumer<Integer, Throwable> failed) {
        boolean first[] = {true};
        IntStream.range(EventParity.ONE < 0 ? 0 : EventParity.ONE, EventParity.ONE < 0 ? cases : EventParity.ONE + 1).parallel().forEach(i -> {
            try { work.run(i); } catch (Exception | Error e) { synchronized (first) { if (first[0]) e.printStackTrace(); first[0] = false; } failed.accept(i, e); }
        });
    }
}
