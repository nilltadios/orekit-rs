package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.orekit.errors.*;
import org.orekit.propagation.*;
import org.orekit.propagation.integration.AbstractIntegratedPropagator;
import org.orekit.propagation.sampling.*;
import org.orekit.time.*;

/**
 * Compares what handlers see during a propagation with Orekit, bit for bit: handlers of all steps and of fixed steps and recorders, several at once, some that come, go or give up on the way, over several
 * propagations. Every call with all numbers of its states is compared, in the order of the calls. Arguments and -Dcase as for {@link PropagatorParity}.
 */
public final class StepHandlerParity {
    /** Writes down all that it sees, and gives up at one of its steps. */
    static final class Witness implements OrekitStepHandler, OrekitFixedStepHandler {
        final PropagatorParity.Log log;
        final int name;
        final double[] parts;
        int fails;

        Witness(PropagatorParity.Log log, int name, double[] parts, int fails) { this.log = log; this.name = name; this.parts = parts; this.fails = fails; }

        private void sees() { if (--fails == 0) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "enough"); }
        @Override public void init(SpacecraftState s, AbsoluteDate t) { log.begins(s); log.mark(2000 + name); log.state(s); log.date(t); }
        @Override public void init(SpacecraftState s, AbsoluteDate t, double h) { log.begins(s); log.numbers(h); init(s, t); }
        @Override public void handleStep(SpacecraftState s) {
            // the normalizer has nothing to give if there was no step
            if (s == null) return;
            log.mark(3000 + name); log.state(s); sees();
        }
        @Override public void handleStep(OrekitStepInterpolator i) {
            log.mark(3000 + name);
            for (boolean x : new boolean[] {i.isForward(), i.isPreviousStateInterpolated(), i.isCurrentStateInterpolated()}) log.mark(x ? 1 : 0);
            SpacecraftState from = i.getPreviousState(), to = i.getCurrentState();
            log.state(from); log.state(to);
            for (double x : parts) log.state(i.getInterpolatedState(from.getDate().shiftedBy(x * to.getDate().durationFrom(from.getDate()))));
            sees();
        }
        @Override public void finish(SpacecraftState s) { log.mark(4000 + name); log.state(s); }
    }

    /** What changes among the handlers. */
    record Change(int what, double[] parts, double h, int fails, int which, boolean goesOn) {
        long[] code() {
            return switch (what) {
                case 0 -> RustEvents.code(0, DoubleStream.of(parts).boxed().toList(), fails); case 1 -> RustEvents.code(1, h, fails); case 2 -> RustEvents.code(2, goesOn);
                case 3 -> RustEvents.code(3, which); default -> RustEvents.code(4);
            };
        }
        @Override public String toString() { return switch (what) { case 0 -> "every" + (fails > 0 ? "!" + fails : ""); case 1 -> "each " + h + (fails > 0 ? "!" + fails : ""); case 2 -> "record" + (goesOn ? "+" : ""); case 3 -> "remove " + which; default -> "clear"; }; }
    }

    /** Handlers that stay from one propagation to the next, and change after some of their calls. */
    static final class Company implements OrekitStepHandler {
        final PropagatorParity.Log log;
        final StepHandlerMultiplexer all = new StepHandlerMultiplexer();
        final List<Object> added = new ArrayList<>();
        final List<PropagationStepRecorder> tapes = new ArrayList<>();
        SortedMap<Integer, List<Change>> plan = new TreeMap<>();
        int calls;

        Company(PropagatorParity.Log log) { this.log = log; }

        void change(Change c) {
            int name = added.size();
            switch (c.what) {
                case 0 -> { var w = new Witness(log, name, c.parts, c.fails); added.add(w); all.add((OrekitStepHandler) w); }
                case 1 -> { var w = new Witness(log, name, c.parts, c.fails); added.add(new OrekitFixedStepHandler[] {w}); all.add(c.h, w); }
                case 2 -> { var t = new PropagationStepRecorder(!c.goesOn); added.add(t); tapes.add(t); all.add(t); }
                case 3 -> {
                    if (c.which >= name) return;
                    if (added.get(c.which) instanceof OrekitFixedStepHandler[] f) all.remove(f[0]); else all.remove((OrekitStepHandler) added.get(c.which));
                }
                default -> all.clear();
            }
        }
        private void called() { int now = calls++; plan.getOrDefault(now, List.of()).forEach(this::change); }
        @Override public void init(SpacecraftState s, AbsoluteDate t) { all.init(s, t); called(); }
        @Override public void handleStep(OrekitStepInterpolator i) { all.handleStep(i); called(); }
        @Override public void finish(SpacecraftState s) { all.finish(s); log.mark(all.getHandlers().size()); }
    }

    /** One propagation with handlers, for both sides. */
    static void with(PropagatorParity.Script s, Company company, AbsoluteDate start, AbsoluteDate from, AbsoluteDate target, double least, int[] added) {
        SplittableRandom r = s.r;
        double span = Math.abs(target.durationFrom(from));
        List<Change> first = new ArrayList<>();
        SortedMap<Integer, List<Change>> plan = new TreeMap<>();
        for (int n = r.nextInt(added[0] == 0 ? 1 : 0, 4); n > 0; n--) first.add(change(r, span, least, added));
        for (int n = r.nextInt(3); n > 0; n--) plan.computeIfAbsent(r.nextInt(4), k -> new ArrayList<>()).add(change(r, span, least, added));
        long[][] later = plan.entrySet().stream().flatMap(e -> e.getValue().stream().map(c -> RustEvents.code(e.getKey(), c.code()))).toArray(long[][]::new);
        long[] orders = RustEvents.code(start != null, start == null ? new long[0] : RustEvents.code(start), target, first.size(), Arrays.stream(first.stream().map(Change::code).toArray(long[][]::new)).flatMapToLong(Arrays::stream).toArray(),
            later.length, Arrays.stream(later).flatMapToLong(Arrays::stream).toArray());
        s.add((start == null ? "on" : "from " + start) + " to " + target + " with " + first + " and then " + plan, RustEvents.code(8, orders), () -> go(s, company, first, plan, start, target));
    }

    static void go(PropagatorParity.Script s, Company company, List<Change> first, SortedMap<Integer, List<Change>> plan, AbsoluteDate start, AbsoluteDate target) {
        s.log.mark(1008);
        // a normalizer that is still at work after a failure can fail once more when it is removed
        for (Change c : first) try { company.change(c); } catch (OrekitException e) { s.log.mark(-1); }
        company.plan = plan;
        company.calls = 0;
        boolean[] over = new boolean[1];
        // one that only notices a way that never ends, as without handlers
        OrekitStepHandler watch = PropagatorParity.Script.watch(false);
        // a handler of one propagation: it must not hear when it is removed after a failure
        s.p.getMultiplexer().add(new OrekitStepHandler() {
            @Override public void init(SpacecraftState x, AbsoluteDate t) { PropagatorParity.Script.numbers(x.getPosition()); watch.init(x, t); company.init(x, t); }
            @Override public void handleStep(OrekitStepInterpolator i) { if (!(s.p instanceof AbstractIntegratedPropagator)) watch.handleStep(i); company.handleStep(i); }
            @Override public void finish(SpacecraftState x) { if (!over[0]) company.finish(x); }
        });
        s.attempt(8, () -> s.went(s.forget(() -> start == null ? s.p.propagate(target) : s.p.propagate(start, target))));
        over[0] = true;
        s.p.getMultiplexer().clear();
        // after a failure Orekit's propagator still has the state where that was, and would begin handlers there that are added next
        s.p.getMultiplexer().finish(null);
        for (PropagationStepRecorder t : company.tapes) { s.log.mark(t.copyStates().size()); t.copyStates().forEach(s.log::state); }
    }

    private static Change change(SplittableRandom r, double span, double least, int[] added) {
        int what = r.nextInt(10), fails = r.nextInt(12) == 0 ? r.nextInt(1, 6) : 0;
        what = what < 3 ? 0 : what < 6 ? 1 : what < 7 ? 2 : what < 9 && added[0] > 0 ? 3 : what == 9 ? 4 : 1;
        if (what < 3) added[0]++;
        // parts of the propagation that fit, nearly fit, or are longer than it
        double h = switch (r.nextInt(5)) { case 0 -> span; case 1, 2 -> span / r.nextInt(1, 12); case 3 -> span * r.nextDouble(0.05, 1.5); default -> Math.rint(span / 7); };
        // handlers stay for longer propagations
        if (!(h >= least && h < 1e300)) h = least * r.nextInt(1, 9);
        double[] parts = r.ints(r.nextInt(4), 0, 6).mapToDouble(k -> k == 0 ? 0 : k == 1 ? 1 : r.nextDouble()).toArray();
        return new Change(what, parts, r.nextInt(8) == 0 ? -h : h, fails, what == 3 ? r.nextInt(added[0]) : 0, r.nextBoolean());
    }

    public static void main(String[] args) throws Exception { PropagatorParity.compare(args, PropagatorParity.Focus.STEPS); }
}
