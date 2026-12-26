package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.*;
import java.util.*;
import java.util.concurrent.atomic.AtomicReference;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.frames.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.time.TimeOffset;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * What gives one satellite its attitude in one propagation with forces: the counterpart of AttitudesSequence, AttitudesSwitcher, tables and
 * TorqueFree as the attitude provider of a NumericalPropagator. It goes to the propagation with {@link RustForces.More#of(RustGuidance, List)}. Close it when no
 * propagation uses it any more.
 */
public final class RustGuidance implements AutoCloseable {
    /** An attitude law, made by the methods below; the numbers are explained in src/ffi/guidance.rs. */
    public record Provider(long[] code) implements RustEvents.Part {
        /** One that needs no body, or the Sun. */
        public static Provider of(RustAttitudes.Law law) { return of(law, RustEphemeris.Body.SUN); }

        /** One with the body that CelestialBodyPointed points at. */
        public static Provider of(RustAttitudes.Law law, RustEphemeris.Body body) {
            Vector3D[] v = Arrays.copyOf(law.vectors(), 3);
            for (int i = 0; i < 3; i++) if (v[i] == null) v[i] = Vector3D.ZERO;
            return new Provider(RustEvents.code(0, law.kind(), law.choice()[0], law.choice()[1], law.start(), numbers(law.motion()), v[0], v[1], v[2], law.rate(), body));
        }

        /** TabulatedProvider with attitudes relative to GCRF or, if {@code axes} are not null, TabulatedLofOffset. There is no attitude outside of the table: a propagation fails there. */
        public static Provider table(List<TimeStampedAngularCoordinates> rows, int samples, AngularDerivativesFilter filter, LOFType axes) {
            long[] all = RustEvents.code(1, rows.size(), rows.stream().flatMapToLong(r -> Arrays.stream(RustEvents.code(r.getDate(), numbers(r)))).toArray(), samples, filter.getMaxOrder() + 1, axes != null);
            int[] type = axes == null ? null : RustAttitudes.axes(axes);
            return new Provider(axes == null ? all : RustEvents.code(all, type[0], type[1]));
        }

        /** AggregateBoundedAttitudeProvider: each law holds from its date on, the first one also before. */
        public static Provider joined(SortedMap<AbsoluteDate, Provider> laws) {
            return new Provider(RustEvents.code(2, laws.size(), laws.entrySet().stream().flatMapToLong(e -> Arrays.stream(RustEvents.code(e.getKey(), e.getValue()))).toArray()));
        }

        /** One in any frame of the tree that the guidance has ({@link RustGuidance#in}). */
        public static Provider of(RustFramedAttitudes.Law law) { return new Provider(RustEvents.code(5, law)); }

        /** SpinStabilized with any other law. */
        public static Provider spinning(Provider base, AbsoluteDate start, Vector3D axis, double rate) { return new Provider(RustEvents.code(4, base, start, axis, rate)); }

        /** TorqueFree from an attitude relative to GCRF. */
        public static Provider torqueFree(AbsoluteDate start, AngularCoordinates attitude, Inertia inertia) {
            InertiaAxis a = inertia.getInertiaAxis1(), b = inertia.getInertiaAxis2(), c = inertia.getInertiaAxis3();
            return new Provider(RustEvents.code(3, start, numbers(attitude), a.getI(), a.getA(), b.getI(), b.getA(), c.getI(), c.getA()));
        }
    }

    /** How long a transition takes (s), for the state at the event: the counterpart of an AttitudeTransitionModel whose transitions differ. Only possible forward, as in Orekit. */
    public interface Lasting { double duration(AbsoluteDate date, PVCoordinates state, double mass, AngularCoordinates attitude); }

    /** The counterpart of {@code AbstractFixedDurationTransitionModel.interpolate}, relative to GCRF. The orbit may be shifted. */
    public interface Blend { AngularCoordinates between(TimeStampedAngularCoordinates start, TimeStampedAngularCoordinates end, TimeStampedPVCoordinates satellite, AbsoluteDate date); }

    /**
     * A transition from one law to the next; its functions may be called by several threads.
     * @param lasting asked instead of the duration if it is not null
     * @param blend asked instead of interpolating with the filter, as TanyginTransitionModel does, if it is not null
     * @param path from where the coming law is seen ({@code withPVCoordinatesProvider}), or null for the satellite's own orbit
     */
    public record Turning(double duration, Lasting lasting, AngularDerivativesFilter filter, Blend blend, PVCoordinatesProvider path) {
        /** TanyginTransitionModel. */
        public static Turning of(double duration, AngularDerivativesFilter filter) { return new Turning(duration, null, filter, null, null); }
        public Turning with(PVCoordinatesProvider path) { return new Turning(duration, lasting, filter, blend, path); }
        public Turning with(Blend blend) { return new Turning(duration, lasting, filter, blend, path); }
        public Turning with(Lasting lasting) { return new Turning(duration, lasting, filter, blend, path); }
    }

    /**
     * A switching condition between two laws, which are given by their place in the list. What the detector responds happens too. It cannot look at other satellites.
     * @param turning null for one of AttitudesSwitcher; all changes must be of the same kind to give Orekit's results
     */
    public record Change(RustEvents.Detector detector, boolean onIncrease, boolean onDecrease, int past, int future, Turning turning) { }

    private static final FunctionDescriptor ASKED = FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS);
    private static final Frame GCRF = FramesFactory.getGCRF();
    private final Arena arena = Arena.ofShared();
    private final MemorySegment out;
    private final int dates;
    private final AtomicReference<Throwable> failure = new AtomicReference<>();
    private final Frame own;
    final long[] code;

    /**
     * @param first the law at the start of the propagation, also of one backward ({@code resetActiveProvider})
     * @param dates the number of dates for which the propagation gives states
     */
    public RustGuidance(List<Provider> laws, int first, List<Change> changes, int dates) { this(null, laws, first, changes, Map.of(), Map.of(), dates); }

    /**
     * With laws in any frame, and laws for single engines and impulses.
     * @param in the tree, or null
     * @param engines the attitudes by which engines push ({@code Maneuver.getAttitudeOverride}), by their place among the less common forces
     * @param impulses the same for impulses ({@code ImpulseManeuver}), by their place among the impulses
     */
    public RustGuidance(In in, List<Provider> laws, int first, List<Change> changes, Map<Integer, Provider> engines, Map<Integer, Provider> impulses, int dates) {
        this.dates = dates;
        own = in == null ? GCRF : in.frame;
        out = arena.allocate(80L * (dates + 1), 8);
        code = RustEvents.code(out.address(), dates, in == null ? new long[1] : RustEvents.code(in.tree.handle.address(), in.motion), laws, first, changes.size(),
            changes.stream().flatMapToLong(c -> Arrays.stream(code(c))).toArray(), own(engines), own(impulses));
    }

    private static long[] own(Map<Integer, Provider> laws) {
        return RustEvents.code(laws.size(), laws.entrySet().stream().flatMapToLong(e -> Arrays.stream(RustEvents.code(e.getKey(), e.getValue()))).toArray());
    }

    /** A tree of frames for one propagation at a time, which may grow, and the frame in which the motion is given, with its number. It must stay open as long as this. */
    public record In(RustFrameTree tree, int motion, Frame frame) { }

    /** One law for the whole propagation. */
    public RustGuidance(Provider law, int dates) { this(List.of(law), 0, List.of(), dates); }

    /** The attitudes at the dates of the propagation and, as the last one, at its end; relative to the frame of the motion. Not to be used after a propagation that failed. */
    public AngularCoordinates[] attitudes() { return RustAttitudes.read(out, dates + 1); }

    /** What one of the functions above threw, which ends the propagation, or null. */
    public Throwable failure() { return failure.get(); }

    @Override public void close() { arena.close(); }

    private long[] code(Change c) {
        long[] all = RustEvents.code(List.of(c.detector));
        all = RustEvents.code(Arrays.copyOfRange(all, 1, all.length), c.onIncrease, c.onDecrease, c.past, c.future, c.turning != null);
        Turning t = c.turning;
        if (t == null) return all;
        long lasting = t.lasting == null ? 0 : asked(20, 1, 1, (at, in) -> new double[] {t.lasting.duration(at[0], state(in, 0), in[9], attitude(in, 10))});
        long blend = t.blend == null ? 0 : asked(29, 3, 10, (at, in) -> numbers(t.blend.between(new TimeStampedAngularCoordinates(at[0], attitude(in, 0)),
            new TimeStampedAngularCoordinates(at[1], attitude(in, 10)), new TimeStampedPVCoordinates(at[2], state(in, 20)), at[2])));
        long path = t.path == null ? 0 : asked(0, 1, 9, (at, in) -> {
            PVCoordinates s = t.path.getPVCoordinates(at[0], own);
            Vector3D p = s.getPosition(), v = s.getVelocity(), a = s.getAcceleration();
            return new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ(), a.getX(), a.getY(), a.getZ()};
        });
        return RustEvents.code(all, lasting, t.lasting == null ? new long[] {Double.doubleToRawLongBits(t.duration)} : new long[0],
            blend, t.blend == null ? new long[] {t.filter.getMaxOrder() + 1} : new long[0], path);
    }

    private interface Question { double[] answer(AbsoluteDate[] dates, double[] in); }

    /** The address of a function for Rust, which gets some dates and numbers and gives numbers. */
    private long asked(int numbers, int dates, int results, Question question) {
        var call = new Object() {
            int ask(MemorySegment at, MemorySegment in, MemorySegment out) {
                try {
                    long[] t = at.reinterpret(16L * dates).toArray(JAVA_LONG);
                    AbsoluteDate[] when = new AbsoluteDate[dates];
                    for (int i = 0; i < dates; i++) when[i] = new AbsoluteDate(new TimeOffset(t[2 * i], t[2 * i + 1]));
                    double[] answer = question.answer(when, numbers == 0 ? null : in.reinterpret(8L * numbers).toArray(JAVA_DOUBLE));
                    MemorySegment.copy(answer, 0, out.reinterpret(8L * results), JAVA_DOUBLE, 0, results);
                    return 0;
                } catch (Throwable t) { failure.compareAndSet(null, t); return 1; }
            }
        };
        try {
            var type = MethodType.methodType(int.class, MemorySegment.class, MemorySegment.class, MemorySegment.class);
            return Linker.nativeLinker().upcallStub(MethodHandles.lookup().findVirtual(call.getClass(), "ask", type).bindTo(call), ASKED, arena).address();
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    private static double[] numbers(AngularCoordinates a) {
        Rotation q = a.getRotation();
        Vector3D o = a.getRotationRate(), d = a.getRotationAcceleration();
        return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), o.getX(), o.getY(), o.getZ(), d.getX(), d.getY(), d.getZ()};
    }
    private static AngularCoordinates attitude(double[] v, int i) {
        return new AngularCoordinates(new Rotation(v[i], v[i + 1], v[i + 2], v[i + 3], false), new Vector3D(v[i + 4], v[i + 5], v[i + 6]), new Vector3D(v[i + 7], v[i + 8], v[i + 9]));
    }
    private static PVCoordinates state(double[] v, int i) {
        return new PVCoordinates(new Vector3D(v[i], v[i + 1], v[i + 2]), new Vector3D(v[i + 3], v[i + 4], v[i + 5]), new Vector3D(v[i + 6], v[i + 7], v[i + 8]));
    }
}
