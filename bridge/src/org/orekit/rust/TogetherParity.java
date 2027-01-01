package org.orekit.rust;

import java.lang.foreign.Arena;
import java.util.*;
import java.util.concurrent.Semaphore;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.ode.events.Action;
import org.orekit.errors.*;
import org.orekit.gnss.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.StopOnEvent;
import org.orekit.propagation.integration.AbstractIntegratedPropagator;
import org.orekit.propagation.sampling.*;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.time.AbsoluteDate;

/**
 * Compares several propagators side by side (PropagatorsParallelizer, MultisatStepNormalizer) with Orekit, bit for bit: one to four of any kinds, forward and backward, with common steps or states at equal
 * distances, with numbers and matrices beside the motion, and with events that end one of them and so all. Arguments: the number of cases, and a number for other random cases. -Dcase=7 runs only that case.
 */
public final class TogetherParity {
    /** What the handler sees of all satellites. */
    record Onlooker(Log log, double[] parts) implements MultiSatStepHandler {
        @Override public void init(List<SpacecraftState> states, AbsoluteDate t) { log.mark(2000); states.forEach(log::state); log.date(t); }
        @Override public void handleStep(List<OrekitStepInterpolator> all) {
            log.mark(3000);
            for (var i : all) {
                for (boolean x : new boolean[] {i.isForward(), i.isPreviousStateInterpolated(), i.isCurrentStateInterpolated()}) log.mark(x ? 1 : 0);
                SpacecraftState from = i.getPreviousState(), to = i.getCurrentState();
                log.state(from); log.state(to);
                if (from.getDate().equals(to.getDate())) continue;
                for (double x : parts) log.state(i.getInterpolatedState(from.getDate().shiftedBy(x * to.getDate().durationFrom(from.getDate()))));
            }
        }
        /** The same for states at equal distances. */
        static MultiSatFixedStepHandler fixed(Onlooker o) {
            return new MultiSatFixedStepHandler() {
                @Override public void init(List<SpacecraftState> states, AbsoluteDate t, double h) { o.log.numbers(h); o.init(states, t); }
                @Override public void handleStep(List<SpacecraftState> states) { o.log.mark(3000); states.forEach(o.log::state); }
                @Override public void finish(List<SpacecraftState> states) { o.finish(states); }
            };
        }
        @Override public void finish(List<SpacecraftState> states) { log.mark(4000); states.forEach(log::state); }
    }

    /**
     * Holds each propagator of Orekit in its step until all have looked at that. PropagatorsParallelizer itself does not wait, and then the thread of a propagator goes on with the next step while its states are
     * made for the handler, with the same mapper, attitude provider and model, so that rates of attitudes or whole states are wrong now and then (F485). The end is given away only when the
     * propagator is done, since it computes further states after it has told its handlers of the end.
     */
    private static final class Gate implements MultiSatStepHandler {
        private final MultiSatStepHandler handler;
        private final double sign;
        private final AbsoluteDate[] ends;
        /** How many steps each had, and how many when it was first to go on. */
        private final int[] steps, before;
        private final Semaphore[] open;

        Gate(MultiSatStepHandler handler, int n, double sign) {
            this.handler = handler;
            this.sign = sign;
            ends = new AbsoluteDate[n];
            steps = new int[n];
            before = new int[n];
            open = IntStream.range(0, n).mapToObj(k -> new Semaphore(0)).toArray(Semaphore[]::new);
        }

        /** The exception by which the parallelizer knows threads that it has stopped itself. */
        private static OrekitException stopping(InterruptedException e) {
            try {
                var c = Class.forName("org.orekit.propagation.PropagatorsParallelizer$PropagatorStoppingException").getDeclaredConstructor(InterruptedException.class);
                c.setAccessible(true);
                return (OrekitException) c.newInstance(e);
            } catch (ReflectiveOperationException none) { throw new IllegalStateException(none); }
        }

        /** The propagator, for which the parallelizer's handler that gives its steps away waits after each, and hears of the end last. */
        Propagator hold(Propagator p, int k) {
            Runnable[] end = {() -> { }};
            StepHandlerMultiplexer held = new StepHandlerMultiplexer() {
                @Override public void add(OrekitStepHandler away) {
                    p.getMultiplexer().add(new OrekitStepHandler() {
                        @Override public void init(SpacecraftState s, AbsoluteDate t) { away.init(s, t); }
                        @Override public void handleStep(OrekitStepInterpolator i) {
                            synchronized (ends) { ends[k] = i.getCurrentState().getDate(); steps[k]++; }
                            away.handleStep(i);
                            try { open[k].acquire(); } catch (InterruptedException e) { throw stopping(e); }
                        }
                        @Override public void finish(SpacecraftState s) { end[0] = () -> away.finish(s); }
                    });
                }
            };
            return (Propagator) java.lang.reflect.Proxy.newProxyInstance(Gate.class.getClassLoader(), new Class<?>[] {Propagator.class}, (proxy, method, args) -> {
                if (method.getName().equals("getMultiplexer")) return held;
                try {
                    Object result = method.invoke(p, args);
                    if (method.getName().equals("propagate")) end[0].run();
                    return result;
                } catch (java.lang.reflect.InvocationTargetException e) { throw e.getCause(); }
            });
        }

        @Override public void init(List<SpacecraftState> states, AbsoluteDate t) { handler.init(states, t); }
        @Override public void handleStep(List<OrekitStepInterpolator> all) {
            int first = 0;
            boolean last;
            synchronized (ends) {
                for (int k = 1; k < ends.length; k++) if (sign * ends[first].durationFrom(ends[k]) > 0) first = k;
                // it went on and came back without another step
                last = steps[first] == before[first];
                before[first] = steps[first];
            }
            handler.handleStep(all);
            for (int k = 0; k < ends.length; k++) if (last != (k == first)) open[k].release();
        }
        @Override public void finish(List<SpacecraftState> states) { handler.finish(states); }
    }

    private static final List<Kind> KINDS = List.of(Kind.KEPLER, Kind.BROUWER_LYDDANE, Kind.ECKSTEIN_HECHLER, Kind.TLE, Kind.NAVIGATION, Kind.SBAS, Kind.INTELSAT, Kind.NUMERICAL, Kind.NUMERICAL, Kind.MEAN, Kind.MEAN, Kind.FREE, Kind.INTEGRATED_GLONASS);
    private static final Map<String, Long> MET = new TreeMap<>();
    private static synchronized void met(String what) { MET.merge(what, 1L, Long::sum); }

    /** One satellite, which starts near a date. */
    private static Script member(World w, SplittableRandom r, AbsoluteDate near, GNSSOrbitalElements<?> message, Arena arena, List<AutoCloseable> open, int i) {
        Kind kind = KINDS.get(r.nextInt(KINDS.size()));
        Script s = new Script(w, r.split(), kind);
        boolean laden = kind.integrates() && r.nextInt(3) == 0;
        s.derives = laden && r.nextBoolean() && kind != Kind.INTEGRATED_GLONASS;
        s.data = laden;
        AbsoluteDate at = near.shiftedBy(r.nextDouble(-3000, 3000));
        if (kind.integrates()) {
            PropagatorParity.make(s, kind, message, arena, open, i);
            s.reset(PropagatorParity.start(s, kind, at, true));
            if (s.derives) PropagatorMatricesParity.ask(s);
            else if (laden) PropagatorEquationsParity.integrate(s, at, s.span);
            if (laden && !s.derives) s.reset(PropagatorParity.start(s, kind, at, true));
        } else {
            int f = kind == Kind.TLE ? 2 : r.nextInt(kind == Kind.NAVIGATION ? 2 : 3);
            s.frame = w.frames().get(f);
            s.f = f;
            var p = PropagatorParity.piece(w, s.r, kind, f, at, message, arena, open, i);
            s.span = p.span();
            s.add(p.what(), p.code(), () -> s.attempt(-1, () -> s.p = p.java().get()));
        }
        return s;
    }

    /** Whether something in Orekit takes for ever or stops for another reason that the port does not have. */
    private static boolean endless(Throwable e) { return Stream.iterate(e, Objects::nonNull, Throwable::getCause).anyMatch(x -> x instanceof ManeuverParity.Endless || x instanceof EventParity.Stalled || x instanceof LocalizedException l && l.getSpecifier() == org.hipparchus.exception.LocalizedCoreFormats.MAX_COUNT_EXCEEDED); }

    /** Whether a law had no attitude at a stage of an integration, where the port asks for none if nothing needs it. */
    private static boolean unneeded(Throwable e, List<Script> all) {
        return all.stream().anyMatch(s -> s.kind.integrates() && !s.laden()) && Stream.iterate(e, Objects::nonNull, Throwable::getCause).anyMatch(x -> {
            String why = String.valueOf(x.getMessage());
            return (why.contains("is larger than the maximum") || why.startsWith("unable to generate new data")) && Arrays.stream(x.getStackTrace()).anyMatch(c -> c.getMethodName().equals("computeDerivatives"))
                && Arrays.stream(x.getStackTrace()).anyMatch(c -> c.getClassName().startsWith("org.orekit.attitudes."));
        });
    }

    private static List<SpacecraftState> together(List<Propagator> all, Onlooker o, double every, AbsoluteDate start, AbsoluteDate target) {
        if (all.size() == 1) return (every == 0 ? new PropagatorsParallelizer(all, o) : new PropagatorsParallelizer(all, every, Onlooker.fixed(o))).propagate(start, target);
        Gate gate = new Gate(every == 0 ? o : new MultisatStepNormalizer(every, Onlooker.fixed(o)), all.size(), Math.copySign(1, target.durationFrom(start)));
        return new PropagatorsParallelizer(IntStream.range(0, all.size()).mapToObj(k -> gate.hold(all.get(k), k)).toList(), gate).propagate(start, target);
    }

    /** The first difference of a case, or null. */
    private static String differs(World w, SplittableRandom r, List<GNSSOrbitalElements<?>> messages, int i) throws Exception {
        List<AutoCloseable> open = new ArrayList<>();
        try (Arena arena = Arena.ofShared()) {
            AbsoluteDate near = ForceParity.DATE.shiftedBy(r.nextDouble(0, 1e6)), start = r.nextInt(4) == 0 ? near : near.shiftedBy(r.nextDouble(-3000, 3000));
            int n = r.nextInt(8) == 0 ? 1 : r.nextInt(2, 5);
            List<Script> all = new ArrayList<>();
            for (int k = 0; k < n; k++) all.add(member(w, r, near, messages.get(4 * i + k), arena, open, i));
            AbsoluteDate target = start.shiftedBy((r.nextBoolean() ? 1 : -1) * r.nextDouble(100, all.stream().anyMatch(s -> s.kind.integrates() && s.kind != Kind.MEAN) ? 6e3 : all.stream().anyMatch(s -> s.kind == Kind.MEAN) ? 1e5 : 2e4));
            double length = target.durationFrom(start), every = r.nextInt(3) == 0 ? Math.abs(length) / r.nextDouble(1, 20) * (r.nextBoolean() ? 1 : -1) : 0;
            double[] parts = r.doubles(r.nextInt(3)).toArray();
            // detectors of the port do not look at states in EME2000
            List<AbsoluteDate> stops = IntStream.range(0, n).mapToObj(k -> r.nextInt(6) == 0 && all.get(k).f != 1 ? start.shiftedBy(length * r.nextDouble()) : start).toList();
            List<Propagator> propagators = new ArrayList<>();
            try { for (Script s : all) s.java.forEach(Runnable::run); } catch (ManeuverParity.Endless e) { met("left out: too long"); return null; }
            for (Script s : all) if (s.p == null || s.p.getInitialState() == null) { met("left out: cannot be made"); return null; }
            for (int k = 0; k < n; k++) {
                Propagator p = all.get(k).p;
                AbsoluteDate stop = stops.get(k);
                if (stop != start) p.addEventDetector(new FunctionalDetector().withFunction(x -> x.getDate().durationFrom(stop)).withMaxCheck(600).withThreshold(1e-6).withHandler(new StopOnEvent()));
                propagators.add(p);
            }
            Log log = new Log();
            Onlooker o = new Onlooker(log, parts);
            String what = all.stream().map(s -> s.kind + (s.derives ? " with matrices" : s.data ? " with numbers" : "")).toList() + " from " + start + " over " + length + " s, every " + every + ", stops " + stops.stream().map(x -> x == start ? "-" : "" + x.durationFrom(start)).toList();
            if (EventParity.VERBOSE) System.out.println("case " + i + ": " + what);
            boolean done = false, unneeded = false;
            try {
                List<SpacecraftState> ends = together(propagators, o, every, start, target);
                log.mark(1);
                ends.forEach(log::state);
                done = true;
            } catch (ManeuverParity.Endless | EventParity.Stalled e) { // as it comes from a propagator that is alone
                met("left out: too long");
                return null;
            } catch (OrekitException | OrekitIllegalArgumentException | OrekitIllegalStateException | OrekitInternalError | MathRuntimeException | NullPointerException | ArrayIndexOutOfBoundsException e) {
                if (EventParity.ONE >= 0) e.printStackTrace(System.out);
                if (endless(e)) { met("left out: too long"); return null; }
                // what is no OrekitException comes as the text of another one, with the class of the first in Java
                log.failed(e instanceof OrekitException && e.getCause() != null && e.getMessage().equals(e.getCause().toString()) ? e.getCause() : e);
                unneeded = unneeded(e, all);
            }
            met((n == 1 ? "alone" : n + " satellites") + (done ? "" : ", refused"));
            if (done && n > 1 && stops.stream().anyMatch(x -> x != start)) met("ended by an event");
            long[] want = log.all.array(), got = RustPropagator.together(w.ctx(), w.tree(), w.planets(), PropagatorParity.GROUND, ForceParity.earth, all.stream().map(s -> LongStream.concat(Arrays.stream(s.header), s.code.stream().flatMapToLong(Arrays::stream)).toArray()).toList(),
                start, target, stops, every, parts);
            Map<Integer, String> why = RustErrors.noted(w.ctx());
            if (got == null) return what + ": Rust does not understand it";
            // what Orekit gave before that is the same
            if (unneeded && got.length >= want.length && got[want.length - 1] != -1) { met("Orekit alone lacks an attitude that nothing needs"); want = Arrays.copyOf(want, want.length - 1); got = Arrays.copyOf(got, want.length); }
            for (int k = 0; k < Math.max(want.length, got.length); k++) {
                if (k < want.length && k < got.length && (want[k] == got[k] || Double.isNaN(Double.longBitsToDouble(want[k])) && Double.isNaN(Double.longBitsToDouble(got[k])))) continue;
                if (EventParity.ONE >= 0) for (int j = Math.max(0, k - Integer.getInteger("before", 80)); j < k + 30; j++) System.out.println("  " + j + ": " + PropagatorParity.text(want, j) + " " + PropagatorParity.text(got, j));
                return what + ", number " + k + ": java=" + PropagatorParity.text(want, k) + " rust=" + PropagatorParity.text(got, k) + " (" + want.length + " and " + got.length + " numbers)";
            }
            synchronized (MET) { values += want.length; }
            for (var e : log.errors.entrySet()) {
                String other = unneeded && e.getKey() == want.length ? null : RustErrors.difference(e.getValue(), why.get(e.getKey()));
                if (other != null) return what + ": " + other;
            }
            return null;
        } finally { for (AutoCloseable x : open) x.close(); }
    }
    private static long values;

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 600, only = EventParity.ONE;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        PropagatorParity.instead = w -> {
            List<GNSSOrbitalElements<?>> messages = IntStream.range(0, 4 * n).<GNSSOrbitalElements<?>>mapToObj(i -> GnssParity.random(i % 5, i % 3 == 0)).toList();
            List<String> bad = Collections.synchronizedList(new ArrayList<>());
            IntStream.range(only < 0 ? 0 : only, only < 0 ? n : only + 1).parallel().forEach(i -> {
                try { String d = differs(w, new SplittableRandom(77L + i + 1_000_000_007L * series), messages, i); if (d != null) bad.add("case " + i + ": " + d); }
                catch (Exception | Error e) { e.printStackTrace(); bad.add("case " + i + ": " + e); }
            });
            ForceParity.failures += bad.size();
            System.out.printf("%-4s several satellites together: %,d cases, %,d values, %,d cases differ; %s%n", bad.isEmpty() ? "PASS" : "FAIL", n, values, bad.size(), MET);
            bad.stream().limit(3).forEach(d -> System.out.println("  " + d));
            System.out.println("     " + RustErrors.compared());
        };
        PropagatorParity.compare(new String[] {"1", "" + series}, PropagatorParity.Focus.CALLS);
    }
}
