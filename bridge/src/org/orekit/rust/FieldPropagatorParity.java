package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.ode.events.Action;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.FieldEventHandler;
import org.orekit.propagation.sampling.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FieldSpacecraftCases.Given;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares propagators with derivatives with Orekit bit for bit: two-body motion and states that are known, with attitude laws, provided data, handlers of steps, detectors of events with all
 * answers to them, new initial states, and what is asked of a propagator afterwards as its ephemeris. Each case is a list of things to do; all that anyone sees on the way is compared, up to where
 * Orekit throws an exception.
 */
public final class FieldPropagatorParity {
    private static final MethodHandle FOLLOW = Native.bind("orekit_rs_field_propagator", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS));
    private static final String[] NAMES = FieldSpacecraftCases.NAMES;
    private static final LOFType[] AXES = {LOFType.TNW, LOFType.QSW, LOFType.LVLH, LOFType.LVLH_CCSDS, LOFType.VVLH, LOFType.VNC, LOFType.EQW, LOFType.NTW, LOFType.ENU, LOFType.NED, LOFType.TNW_INERTIAL,
        LOFType.QSW_INERTIAL, LOFType.LVLH_INERTIAL, LOFType.LVLH_CCSDS_INERTIAL, LOFType.VVLH_INERTIAL, LOFType.VNC_INERTIAL};

    private final EnvironmentCheck c = new EnvironmentCheck(110);
    private final SplittableRandom r = c.random;
    private final FieldSpacecraftCases cases = new FieldSpacecraftCases(c);

    /** An attitude law: along a frame, or along the path with angles. */
    private record Law(int axes, double[] angles, Pair frame) {
        AttitudeProvider orekit() { return axes < 0 ? new FrameAlignedProvider(frame.orekit()) : new LofOffset(frame.orekit(), AXES[axes], RotationOrder.XYZ, angles[0], angles[1], angles[2]); }
        double[] offset() { return axes < 0 ? new double[4] : FieldSpacecraftCases.quaternion(((LofOffset) orekit()).getOffset()); }
    }

    /** What is provided, under which name, a number or the name it waits for, and a number with derivatives. */
    private record Data(int what, int name, int number, double[] c) { }

    /** The function with its number, the accuracy, the event that has an answer, the answer, and the state or name for that. */
    private record Watch(int what, double[] c, double[] threshold, double interval, int most, int number, int answer, int which) { }

    /** Something to do. */
    private record Task(int what, int handlers, int watched, Pair frame, int which, AbsoluteDate date, double[] shift, AbsoluteDate start, double[] startShift, double[] seconds) { }

    private record Case(int model, int points, Pair frame, double threshold, AbsoluteDate from, List<Given> states, double[] mu, double[] mass, List<Law> laws, List<Data> data, List<Watch> watches, List<Task> tasks) { }

    /** Orekit would go on for ever. */
    private static final class Endless extends RuntimeException { }

    /** So often no detector is asked in one propagation, unless Orekit looks for the same events for ever. */
    private static final int MOST = 100_000;

    /** What happens to one case in Orekit. */
    private final class Run<T extends CalculusFieldElement<T>> {
        final FieldKind<T> kind;
        final List<Pair> frames;
        final Case a;
        final Results<T> log;
        /** A step up to the end that no event has followed yet. */
        boolean ended;
        /** How often detectors were asked in this propagation. */
        int asked;
        /** While handlers of a failed propagation are taken away: Orekit then tells them of the end, some without any state. */
        boolean hushed;

        Run(FieldKind<T> kind, List<Pair> frames, Case a) { this.kind = kind; this.frames = frames; this.a = a; this.log = new Results<>(kind); }

        void date(FieldAbsoluteDate<T> at) { log.put(at.durationFrom(a.from)); }

        @SuppressWarnings("unchecked")
        void note(double code, FieldSpacecraftState<T> s) {
            if (hushed) return;
            log.put(code);
            date(s.getDate());
            FieldPVCoordinates<T> pv = s.getPVCoordinates();
            log.vector(pv.getPosition()); log.vector(pv.getVelocity());
            log.rotation(s.getAttitude().getRotation());
            log.vector(s.getAttitude().getSpin());
            log.put(s.getMass()); log.put(s.getMassRate());
            for (String name : NAMES) {
                Object thing = s.hasAdditionalData(name) ? s.getAdditionalData(name) : null;
                if (thing == null) log.put(-1.0);
                else if (thing instanceof Integer n) log.put(n);
                else if (thing instanceof Long) log.put(-3.0);
                else if (((T[]) thing).length == 0) log.put(-2.0);
                else log.put(((T[]) thing)[0]);
            }
        }

        /** Whether it works; the exceptions are those of Orekit and Hipparchus. */
        boolean works(Runnable run) {
            try { run.run(); return true; }
            catch (OrekitException | OrekitIllegalArgumentException | OrekitIllegalStateException | OrekitInternalError | MathRuntimeException | ArrayIndexOutOfBoundsException | NoSuchElementException | ClassCastException e) { return false; }
        }

        void whole(Supplier<FieldSpacecraftState<T>> make) {
            var state = new Object() { FieldSpacecraftState<T> s; };
            boolean good = works(() -> state.s = make.get());
            // Orekit's interpolation puts the names in the order of a HashMap
            cases.describe(log, frames, a.from, a.model < 2, () -> { if (!good) throw new NoSuchElementException(); return state.s; });
        }

        final class Seer implements FieldOrekitStepHandler<T>, FieldOrekitFixedStepHandler<T> {
            final double code;
            final boolean middle;
            int last;
            Seer(double code, boolean middle, int last) { this.code = code; this.middle = middle; this.last = last; }
            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t) { note(code, s); date(t); }
            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t, T step) { note(code, s); date(t); log.put(step); }
            @Override public void handleStep(FieldOrekitStepInterpolator<T> step) {
                if (--last == 0) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "no more");
                log.put(step.isForward() ? 1 : 2);
                note(code + 1, step.getPreviousState());
                note(code + 2, step.getCurrentState());
                if (middle) {
                    FieldAbsoluteDate<T> from = step.getPreviousState().getDate();
                    note(code + 3, step.getInterpolatedState(from.shiftedBy(step.getCurrentState().getDate().durationFrom(from).multiply(0.3))));
                }
            }
            @Override public void handleStep(FieldSpacecraftState<T> s) { note(code + 1, s); }
            @Override public void finish(FieldSpacecraftState<T> s) { note(code + 4, s); }
        }

        final class Detector extends FieldAbstractDetector<Detector, T> {
            final int what;
            final T c;
            Detector(int what, T c, FieldEventDetectionSettings<T> how, FieldEventHandler<T> handler) { super(how, handler); this.what = what; this.c = c; }
            @Override protected Detector create(FieldEventDetectionSettings<T> how, FieldEventHandler<T> handler) { return new Detector(what, c, how, handler); }
            @Override public T g(FieldSpacecraftState<T> s) {
                if (++asked > MOST) throw new Endless();
                T t = s.getDate().durationFrom(a.from);
                FieldPVCoordinates<T> pv = s.getPVCoordinates();
                return switch (what) {
                    case 0 -> t.subtract(c);
                    case 1 -> pv.getPosition().getZ();
                    case 2 -> FieldVector3D.dotProduct(pv.getPosition(), pv.getVelocity());
                    case 3 -> t.subtract(c).multiply(t.subtract(c));
                    case 4 -> t.multiply(6.283185307179586).divide(c).sin();
                    case 5 -> { if (t.getReal() > c.getReal()) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "too late"); yield pv.getPosition().getX(); }
                    default -> s.getMass().subtract(c);
                };
            }
        }

        final class Watcher implements FieldEventHandler<T> {
            final int number;
            final Watch w;
            final T amount;
            int seen;
            Watcher(int number, Watch w) { this.number = number; this.w = w; this.amount = kind.read(w.c, 0); }
            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t, FieldEventDetector<T> d) { note(100 + number, s); date(t); }
            @Override public Action eventOccurred(FieldSpacecraftState<T> s, FieldEventDetector<T> d, boolean increasing) {
                ended = false;
                note((increasing ? 110 : 120) + number, s);
                log.put(((Detector) d).isForward() ? 1 : 2);
                if (++seen != w.number) return Action.CONTINUE;
                return switch (w.answer) {
                    case 0 -> Action.CONTINUE;
                    case 1 -> Action.STOP;
                    case 2 -> Action.RESET_DERIVATIVES;
                    case 8 -> throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "enough");
                    default -> Action.RESET_STATE;
                };
            }
            @Override public FieldSpacecraftState<T> resetState(FieldEventDetector<T> d, FieldSpacecraftState<T> s) {
                switch (w.answer) {
                    case 3: return s.withMass(s.getMass().subtract(amount));
                    case 4:
                        TimeStampedFieldPVCoordinates<T> pv = s.getOrbit().getPVCoordinates();
                        FieldVector3D<T> v = pv.getVelocity().scalarMultiply(amount.multiply(1e-5).add(1));
                        int set = List.of(FieldOrbitCases.SETS).indexOf(s.getOrbit().getType());
                        return new FieldSpacecraftState<>(FieldOrbitCases.through(set, new TimeStampedFieldPVCoordinates<>(pv.getDate(), pv.getPosition(), v, pv.getAcceleration()), s.getOrbit().getMu(), s.getFrame()), s.getAttitude()).withMass(s.getMass());
                    case 5: return s.addAdditionalData(NAMES[w.which % 3], amount);
                    case 6: return s.shiftedBy(amount);
                    default: FieldSpacecraftState<T> other = states.get(w.which % states.size()); if (other == null) throw new NoSuchElementException(); return other;
                }
            }
            @Override public void finish(FieldSpacecraftState<T> s, FieldEventDetector<T> d) { note(130 + number, s); }
        }

        FieldAdditionalDataProvider<?, T> provider(Data d) {
            T c = kind.read(d.c, 0);
            if (d.what == 3) return new FieldAbstractStateModifier<>() { @Override public FieldSpacecraftState<T> change(FieldSpacecraftState<T> s) { return s.withMass(s.getMass().add(c)); } };
            return new FieldAdditionalDataProvider<Object, T>() {
                @Override public String getName() { return NAMES[d.name]; }
                @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t) { note(50 + d.what, s); date(t); }
                @Override public boolean yields(FieldSpacecraftState<T> s) { return d.what == 1 && !s.hasAdditionalData(NAMES[d.number]) || d.what == 5; }
                @SuppressWarnings("unchecked")
                private T[] array(T... numbers) { return numbers; }
                @SuppressWarnings("unchecked")
                @Override public Object getAdditionalData(FieldSpacecraftState<T> s) {
                    T t = s.getDate().durationFrom(a.from);
                    return switch (d.what) {
                        case 0 -> array(s.getMass().multiply(2).add(c), t);
                        case 1 -> s.getAdditionalData(NAMES[d.number]) instanceof CalculusFieldElement<?>[] n && n.length > 0 ? array(((T) n[0]).add(c)) : array(c);
                        case 2 -> d.number;
                        default -> { if (t.getReal() > c.getReal()) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "too late"); yield array(t); }
                    };
                }
            };
        }

        List<FieldSpacecraftState<T>> states;

        FieldAbstractPropagator<T> make() {
            FieldSpacecraftState<T> first = states.getFirst();
            if (first == null) throw new NoSuchElementException();
            if (a.model < 2) {
                FieldOrbit<T> orbit = first.getOrbit();
                return a.model == 0 ? new FieldKeplerianPropagator<>(orbit) : new FieldKeplerianPropagator<>(orbit, a.laws.getFirst().orekit(), kind.read(a.mu, 0), kind.read(a.mass, 0));
            }
            // the last state is for events
            List<FieldSpacecraftState<T>> known = states.subList(0, states.size() - 1);
            if (known.contains(null)) throw new NoSuchElementException();
            FieldSpacecraftStateInterpolator<T> how = new FieldSpacecraftStateInterpolator<>(a.points, a.threshold, a.frame.orekit(), a.frame.orekit());
            return a.model == 2 ? new FieldEphemeris<>(known, how) : new FieldEphemeris<>(known, how, a.laws.getFirst().orekit());
        }

        double[] row() {
            states = a.states.stream().map(g -> FieldSpacecraftCases.read(kind, new Numbers<>(kind, g.x()), g)).toList();
            var held = new Object() { FieldAbstractPropagator<T> p; };
            if (!works(() -> held.p = make())) { log.put(-1); return kind.row(log.all); }
            boolean part = false;
            for (Task t : a.tasks) {
                FieldAbstractPropagator<T> p = held.p;
                FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, t.date, kind.read(t.shift, 0)), start = FieldCoordinateCases.at(kind, t.start, kind.read(t.startShift, 0));
                if (t.what == 10 && part) { log.put(1010); continue; }
                log.put(1000 + t.what);
                boolean good = true;
                switch (t.what) {
                    case 0, 1 -> {
                        FieldPropagationStepRecorder<T> recorder = new FieldPropagationStepRecorder<>();
                        p.clearEventsDetectors();
                        // what a former failure has left there must not speak now
                        FieldStepHandlerMultiplexer<T> steps = p.getMultiplexer();
                        hushed = true;
                        steps.clear();
                        steps.finish(null);
                        hushed = false;
                        ended = false;
                        asked = 0;
                        steps.add(new FieldOrekitStepHandler<>() {
                            @Override public void handleStep(FieldOrekitStepInterpolator<T> step) { if (ended) throw new Endless(); ended = true; }
                            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> end) { ended = false; }
                        });
                        if ((t.handlers & 1) != 0) steps.add(new Seer(10, false, 0));
                        if ((t.handlers & 2) != 0) steps.add(kind.read(t.seconds, 0), new Seer(20, false, 0));
                        if ((t.handlers & 4) != 0) steps.add(new Seer(30, true, 0));
                        if ((t.handlers & 8) != 0) steps.add(new Seer(40, false, 3));
                        if ((t.handlers & 16) != 0) steps.add(recorder);
                        int k = 0;
                        for (int d = 0; d < a.watches.size(); d++) if ((t.watched >> d & 1) != 0) {
                            Watch w = a.watches.get(d);
                            p.addEventDetector(new Detector(w.what, kind.read(w.c, 0), new FieldEventDetectionSettings<>(w.interval, kind.read(w.threshold, 0), w.most), new Watcher(k++, w)));
                        }
                        var end = new Object() { FieldSpacecraftState<T> s; boolean endless; };
                        boolean arrived = works(() -> { try { end.s = t.what == 0 ? p.propagate(date) : p.propagate(start, date); } catch (Endless e) { end.endless = true; } });
                        if ((t.handlers & 16) != 0) recorder.copyStates().forEach(s -> note(60, s));
                        whole(() -> { if (!arrived || end.endless) throw new NoSuchElementException(); return end.s; });
                        if (end.endless) { log.put(-7); return kind.row(log.all); }
                    }
                    case 2 -> whole(p::getInitialState);
                    case 3 -> whole(() -> p.updateAdditionalData(((FieldAbstractAnalyticalPropagator<T>) p).basicPropagate(date)));
                    case 4 -> { quiet(p); var got = new Object() { FieldVector3D<T> x; boolean endless; }; good = works(() -> { try { got.x = position(p, date, t.frame.orekit()); } catch (Endless e) { got.endless = true; } }) && !got.endless; if (good) log.vector(got.x); }
                    case 5 -> { quiet(p); var got = new Object() { TimeStampedFieldPVCoordinates<T> x; boolean endless; }; good = works(() -> { try { got.x = p.getPVCoordinates(date, t.frame.orekit()); } catch (Endless e) { got.endless = true; } }) && !got.endless; if (good) { date(got.x.getDate()); log.place(got.x); } }
                    case 6 -> good = works(() -> p.addAdditionalDataProvider(provider(a.data.get(t.which))));
                    case 7 -> p.removeAdditionalDataProvider(t.which == 3 ? "" : NAMES[t.which]);
                    case 8 -> p.setAttitudeProvider(a.laws.get(t.which).orekit());
                    case 9 -> { FieldSpacecraftState<T> s = states.get(t.which); good = s != null && works(() -> p.resetInitialState(s)); }
                    default -> {
                        var got = new Object() { FieldBoundedPropagator<T> x; };
                        good = works(() -> got.x = p.getEphemerisGenerator().getGeneratedEphemeris());
                        if (good) { date(got.x.getMinDate()); date(got.x.getMaxDate()); held.p = (FieldAbstractPropagator<T>) got.x; part = true; }
                    }
                }
                if (!good) log.put(-1);
                log.put(held.p.getFrame() == t.frame.orekit() ? 1 : 0);
                date(startOf(held.p));
                log.put(held.p.getAdditionalDataProviders().size());
            }
            return kind.row(log.all);
        }

        /** Without an orbit Orekit gives the coordinates in the wrong frame (F233). */
        private FieldVector3D<T> position(FieldAbstractPropagator<T> p, FieldAbsoluteDate<T> date, Frame frame) {
            FieldVector3D<T> x = p.getPosition(date, frame);
            if (p.getInitialState().isOrbitDefined()) return x;
            FieldAbsolutePVCoordinates<T> place = ((FieldAbstractAnalyticalPropagator<T>) p).basicPropagate(date).getAbsPVA();
            return new FieldSpacecraftCases.Place<>(place).getPosition(frame);
        }

        /** Nobody hears of what is asked for only a place, but it must end. */
        private void quiet(FieldAbstractPropagator<T> p) {
            p.clearEventsDetectors();
            hushed = true;
            p.getMultiplexer().clear();
            p.getMultiplexer().finish(null);
            hushed = false;
            ended = false;
            p.getMultiplexer().add(step -> { if (ended) throw new Endless(); ended = true; });
        }
    }

    /** Where the next propagation starts, which only heirs of the class may ask for. */
    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> FieldAbsoluteDate<T> startOf(FieldAbstractPropagator<T> p) {
        try {
            var field = FieldAbstractPropagator.class.getDeclaredField("startDate");
            field.setAccessible(true);
            return (FieldAbsoluteDate<T>) field.get(p);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** What Rust gives, up to the number of values that Orekit has, and then how many there are. */
    private double[] rust(FieldKind<?> kind, RustFrameTree tree, Case a, int room) {
        try (Arena arena = Arena.ofConfined()) {
            int size = kind.size, s = a.states.size();
            List<double[]> x = new ArrayList<>();
            a.states.forEach(g -> x.add(g.x()));
            x.add(a.mu); x.add(a.mass);
            a.data.forEach(d -> x.add(d.c));
            a.watches.forEach(w -> { x.add(w.c); x.add(w.threshold); });
            a.tasks.forEach(t -> { x.add(t.shift); x.add(t.startShift); x.add(t.seconds); });
            MemorySegment stateDates = arena.allocate(JAVA_LONG, 4L * s), choices = arena.allocate(JAVA_INT, (long) s * FieldSpacecraftCases.CHOICES), taskDates = arena.allocate(JAVA_LONG, 4L * a.tasks.size() + 1);
            for (int i = 0; i < s; i++) {
                FieldCoordinateCases.write(stateDates, 4L * i, a.states.get(i).date());
                FieldCoordinateCases.write(stateDates, 4L * i + 2, a.states.get(i).turned());
                FieldSpacecraftCases.write(choices, i, a.states.get(i));
            }
            for (int i = 0; i < a.tasks.size(); i++) {
                FieldCoordinateCases.write(taskDates, 4L * i, a.tasks.get(i).date);
                FieldCoordinateCases.write(taskDates, 4L * i + 2, a.tasks.get(i).start);
            }
            MemorySegment from = arena.allocate(JAVA_LONG, 2), at = arena.allocate(136, 8);
            FieldCoordinateCases.write(from, 0, a.from);
            int[] numbers = {a.model, a.points, a.frame.rust(), s, a.laws.size(), a.data.size(), a.watches.size(), a.tasks.size()};
            MemorySegment.copy(numbers, 0, at, JAVA_INT, 0, 8);
            at.set(JAVA_DOUBLE, 32, a.threshold);
            MemorySegment.copy(from, 0, at, 40, 16);
            MemorySegment[] arrays = {
                arena.allocateFrom(JAVA_DOUBLE, x.stream().flatMapToDouble(Arrays::stream).toArray()), stateDates, choices,
                ints(arena, a.laws.stream().flatMapToInt(l -> IntStream.of(l.axes < 0 ? 0 : 1, Math.max(l.axes, 0), l.frame.rust()))), arena.allocateFrom(JAVA_DOUBLE, a.laws.stream().flatMapToDouble(l -> Arrays.stream(l.offset())).toArray()),
                ints(arena, a.data.stream().flatMapToInt(d -> IntStream.of(d.what, d.name, d.number))), ints(arena, a.watches.stream().flatMapToInt(w -> IntStream.of(w.what, w.most, w.number, w.answer, w.which))),
                arena.allocateFrom(JAVA_DOUBLE, a.watches.stream().mapToDouble(w -> w.interval).toArray()),
                ints(arena, a.tasks.stream().flatMapToInt(t -> IntStream.of(t.what, t.handlers, t.watched, t.frame.rust(), t.which))), taskDates};
            for (int i = 0; i < arrays.length; i++) at.set(ADDRESS, 56 + 8L * i, arrays[i]);
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) room * size + 1);
            long count = (long) FOLLOW.invokeExact(tree.handle, kind.code, at, (long) room, out);
            out.setAtIndex(JAVA_DOUBLE, (long) room * size, count);
            return out.toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private static MemorySegment ints(Arena arena, IntStream x) { return arena.allocateFrom(JAVA_INT, x.toArray()); }

    private Pair any(List<Pair> frames) { return frames.get(r.nextInt(frames.size())); }

    private double[] number(FieldKind<?> kind, double value) { double[] x = new double[kind.size]; cases.put(x, kind.size, 0, value); return x; }

    private Law law(List<Pair> frames, List<Pair> inertial) {
        return r.nextBoolean() ? new Law(-1, null, any(frames)) : new Law(r.nextInt(AXES.length), r.nextInt(3) == 0 ? new double[3] : new double[] {c.uniform(-3, 3), c.uniform(-3, 3), c.uniform(-3, 3)}, any(inertial));
    }

    private Given state(FieldKind<?> kind, int way, int set, Orbit orbit, Pair in, int[] lengths, double[] shift) {
        AbsoluteDate at = orbit.getDate();
        TimeStampedAngularCoordinates turn = new TimeStampedAngularCoordinates(at, cases.rotation(), FrameTreeParity.vector(r, 1e-3), Vector3D.ZERO);
        Given g = cases.given(kind, way, set, r.nextInt(3), orbit, turn, c.uniform(100, 3000), r.nextInt(3) == 0 ? c.uniform(-1, 0) : 0, in, in, lengths, shift, at);
        // the attitude has the date of the path
        System.arraycopy(shift, 0, g.x(), (FieldSpacecraftCases.TURN + 10) * kind.size, kind.size);
        return g;
    }

    /** What the date of a state is shifted by: mostly nothing, since Orekit's two-body motion never arrives if that has derivatives. */
    private double[] own(FieldKind<?> kind) { return r.nextInt(12) == 0 ? cases.shift(kind) : new double[kind.size]; }

    private Case one(FieldKind<?> kind, List<Pair> frames, List<Pair> inertial, AbsoluteDate from) {
        int model = r.nextInt(8);
        model = model < 2 ? 0 : model < 6 ? 1 : model - 4;
        boolean known = model > 1;
        Orbit orbit = FrameTreeParity.orbit(r, FramesFactory.getGCRF(), from);
        boolean open = orbit.getE() >= 1;
        // elements of other kinds cannot go on
        if (open) orbit = new CartesianOrbit(orbit);
        double period = open ? 6000 : Math.min(orbit.getKeplerianPeriod(), 90000);
        Pair in = r.nextInt(30) == 0 ? any(frames) : any(inertial);
        int[] lengths = cases.lengths(true);
        int way = known && r.nextInt(6) == 0 ? 3 : r.nextInt(3), set = r.nextInt(open ? 2 : 4);
        List<Given> states = new ArrayList<>();
        double end = c.uniform(0.2, 2) * period;
        if (known) {
            int m = r.nextInt(1, 7);
            double[] shift = own(kind);
            for (int i = 0; i < m; i++) states.add(state(kind, way, set, later(orbit, end * i / Math.max(1, m - 1)), in, lengths, r.nextInt(10) == 0 ? own(kind) : shift));
            if (r.nextInt(8) == 0) Collections.swap(states, r.nextInt(m), r.nextInt(m));
            if (r.nextInt(20) == 0) states.set(r.nextInt(m), state(kind, 3 - way, set, orbit, in, r.nextBoolean() ? lengths : cases.lengths(true), new double[kind.size]));
        } else states.add(state(kind, r.nextInt(40) == 0 ? 3 : way, set, orbit, in, lengths, own(kind)));
        // for new beginnings and for events
        Orbit other = later(orbit, c.uniform(0, 1) * end);
        states.add(state(kind, r.nextInt(20) == 0 ? 3 : r.nextInt(3), r.nextInt(open ? 2 : 4), other, r.nextInt(8) == 0 ? any(inertial) : in, r.nextInt(3) == 0 ? cases.lengths(true) : lengths, own(kind)));
        int points = known ? r.nextInt(1, Math.max(2, states.size() - 1) + (r.nextInt(12) == 0 ? 1 : 0)) : 2;

        List<Law> laws = IntStream.range(0, 3).mapToObj(i -> law(frames, inertial)).toList();
        List<Data> data = new ArrayList<>();
        for (int i = 0; i < 4; i++) {
            int what = r.nextInt(12);
            what = what < 4 ? 0 : what < 7 ? 1 : what < 8 ? 2 : what < 10 ? 3 : what < 11 ? 4 : 5;
            data.add(new Data(what, r.nextInt(3), r.nextInt(3), number(kind, what == 4 ? c.uniform(0, 3) * end : c.uniform(-30, 30))));
        }
        List<Watch> watches = new ArrayList<>();
        for (int i = 0; i < 3; i++) {
            int what = r.nextInt(16);
            what = what < 4 ? 0 : what < 6 ? 1 : what < 9 ? 2 : what < 11 ? 3 : what < 13 ? 4 : what < 14 ? 5 : 6;
            double at = r.nextInt(5) == 0 ? r.nextInt(3) * end / 2 : c.uniform(-0.1, 1.2) * end;
            double v = switch (what) { case 4 -> end / c.uniform(0.3, 4); case 6 -> c.uniform(100, 3000); default -> at; };
            double[] value = number(kind, v == 0 ? 1 : v);
            int answer = r.nextInt(12);
            // now and then two at the same date
            if (i > 0 && what == 0 && watches.getFirst().what == 0 && r.nextBoolean()) value = watches.getFirst().c;
            watches.add(new Watch(what, value, number(kind, Math.pow(10, c.uniform(-9, 0))), end / c.uniform(1.5, 12), r.nextInt(10) == 0 ? 3 : 100, r.nextInt(1, 3), answer > 8 ? 0 : answer, r.nextInt(6)));
        }
        List<Task> tasks = new ArrayList<>();
        int n = r.nextInt(3, 8);
        for (int i = 0; i < n; i++) {
            int[] often = {0, 0, 0, 0, 1, 1, 2, 3, 4, 5, 6, 6, 6, 7, 8, 9, 10};
            int what = often[r.nextInt(often.length)];
            double at = r.nextInt(8) == 0 ? r.nextInt(3) * end / 2 : c.uniform(known ? -0.02 : -0.5, known ? 1.02 : 1.5) * end, start = c.uniform(known ? 0 : -0.5, 1) * end;
            double[] shift = cases.shift(kind);
            if (r.nextInt(3) != 0) shift = new double[kind.size];
            tasks.add(new Task(what, r.nextInt(4) == 0 ? 0 : r.nextInt(32) & (r.nextInt(5) == 0 ? 31 : 23), r.nextInt(3) == 0 ? 0 : r.nextInt(8), r.nextInt(3) == 0 ? in : any(frames),
                switch (what) { case 6, 7 -> r.nextInt(4); case 8 -> r.nextInt(3); case 9 -> r.nextInt(2) == 0 ? 0 : states.size() - 1; default -> r.nextInt(2); },
                from.shiftedBy(at), shift, from.shiftedBy(start), r.nextInt(4) == 0 ? own(kind) : new double[kind.size], number(kind, end / c.uniform(1.5, 9) * (r.nextInt(5) == 0 ? -1 : 1))));
        }
        return new Case(model, points, r.nextInt(6) == 0 ? any(inertial) : in, r.nextBoolean() ? 1e-3 : 0.02 * end, from, states, number(kind, orbit.getMu() * (r.nextInt(3) == 0 ? c.uniform(0.99, 1.01) : 1)), number(kind, c.uniform(50, 2000)), laws, data, watches, tasks);
    }

    private void all(FieldKind<?> kind, RustFrameTree tree, List<Pair> frames, List<Pair> inertial, List<AbsoluteDate> dates, int n) {
        List<Case> all = new ArrayList<>();
        for (int i = 0; i < n; i++) all.add(one(kind, frames, inertial, dates.get(r.nextInt(dates.size()))));
        double[][] want = IntStream.range(0, n).parallel().mapToObj(i -> new Run<>(kind, frames, all.get(i)).row()).toArray(double[][]::new);
        long refused = Arrays.stream(want).filter(w -> w.length == kind.size).count(), endless = Arrays.stream(want).filter(w -> w[w.length - kind.size] == -7).count();
        // one row for each case, all in a line
        double[][] got = IntStream.range(0, n).mapToObj(i -> rust(kind, tree, all.get(i), want[i].length / kind.size)).toArray(double[][]::new);
        for (int i = 0; i < n; i++) { int k = want[i].length; want[i] = Arrays.copyOf(want[i], k + 1); want[i][k] = k / kind.size; }
        String detail = "";
        for (int i = 0; i < n && detail.isEmpty(); i++) if (!Arrays.equals(want[i], got[i])) detail = where(kind, all.get(i), i, want[i], got[i]);
        double[] line = Arrays.stream(want).flatMapToDouble(Arrays::stream).toArray(), ours = Arrays.stream(got).flatMapToDouble(Arrays::stream).toArray();
        c.compare(kind.name + ", " + n + " cases (" + refused + " refused, " + endless + " without end)" + detail, 1, c.rows(1, i -> ours), i -> line);
    }

    /** Further on the way, without other forces where they would make it one that the elements cannot hold. */
    static Orbit later(Orbit orbit, double dt) {
        try { Orbit there = orbit.shiftedBy(dt); if (there.getE() >= 1 == orbit.getE() >= 1) return there; } catch (OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) { }
        PVCoordinates pv = orbit.getPVCoordinates();
        return new CartesianOrbit(new PVCoordinates(pv.getPosition(), pv.getVelocity()), orbit.getFrame(), orbit.getDate(), orbit.getMu()).shiftedBy(dt);
    }

    /** The values around one. */
    static String near(double[] x, int j, int size) {
        return IntStream.range(j / size - 8, j / size + 5).filter(k -> k >= 0 && k * size < x.length).mapToObj(k -> String.valueOf(x[k * size])).toList().toString();
    }

    private static String where(FieldKind<?> kind, Case a, int i, double[] want, double[] got) {
        int j = Arrays.mismatch(want, got), task = 0;
        for (int k = 0; k <= Math.min(j, want.length - 1); k += kind.size) if (want[k] >= 1000 && want[k] <= 1010) task++;
        return " [case " + i + ", model " + a.model + ", value " + j / kind.size + "." + j % kind.size + " of " + want.length / kind.size + " and " + (long) got[got.length - 1] + ", task " + task + " of " + a.tasks.stream().map(t -> t.what + "/" + t.handlers + "/" + t.watched).toList()
            + ", near " + near(want, j, kind.size) + " and " + near(got, j, kind.size) + ", detectors " + a.watches.stream().map(w -> w.what + ">" + w.answer).toList() + ", data " + a.data.stream().map(d -> d.what + "." + d.name).toList() + "]";
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 150;
        FieldPropagatorParity p = new FieldPropagatorParity();
        Path data = Setup.orekitData();
        List<AbsoluteDate> dates = EarthFramesParity.dates(300, 5, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        try (World world = new World(data, start, start.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            List<Known> known = world.earth();
            List<Pair> frames = new ArrayList<>(List.of(known.getFirst().in(tree), known.getLast().in(tree)));
            for (int i = 1; i < known.size(); i += 5) { Pair f = known.get(i).in(tree); if (frames.stream().noneMatch(g -> g.rust() == f.rust() || g.orekit() == f.orekit())) frames.add(f); }
            for (int i = 0; i < 5; i++) frames.add(FrameTreeParity.hang(p.r, tree, p.any(frames), dates.get(p.r.nextInt(dates.size())), "frame " + i));
            List<Pair> inertial = frames.stream().filter(f -> f.orekit().isPseudoInertial()).toList();
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.all(kind, tree, frames, inertial, dates, n);
        }
        p.c.finish();
    }
}
