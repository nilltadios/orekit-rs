package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.frames.LOFType;
import org.orekit.orbits.Orbit;
import org.orekit.rust.RustBodyFrames.Center;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Attitude laws in any frame of a {@link RustFrameTree}. Frames are the numbers that this tree gives. */
public final class RustFramedAttitudes {
    private static final MethodHandle ATTITUDES = Native.bind("orekit_rs_framed_attitudes",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private RustFramedAttitudes() { }

    /** Something at which a satellite can look. */
    public record Mark(long[] code) implements RustEvents.Part {
        /** A body, or a barycenter, of the ephemeris. */
        public static Mark of(Center center) { return new Mark(RustEvents.code(0, center)); }
        /** Something that moves with constant acceleration in a frame, as {@code AbsolutePVCoordinates}. */
        public static Mark of(int frame, TimeStampedPVCoordinates s) { return new Mark(RustEvents.code(1, frame, s.getDate(), s.getPosition(), s.getVelocity(), s.getAcceleration())); }
    }

    /** A law that points at the ground; frames are first the inertial one of the law, then the one of the body. */
    public record Ground(long[] code) implements RustEvents.Part {
        /** TargetPointing. */
        public static Ground point(int inertial, int body, Vector3D target) { return new Ground(RustEvents.code(0, inertial, body, target)); }
        /** BodyCenterPointing. */
        public static Ground centre(int inertial, int body, double radius, double flattening) { return new Ground(RustEvents.code(1, inertial, body, radius, flattening)); }
        /** NadirPointing. */
        public static Ground nadir(int inertial, int body, double radius, double flattening) { return new Ground(RustEvents.code(2, inertial, body, radius, flattening)); }
        /** LofOffsetPointing. */
        public static Ground sight(int inertial, int body, double radius, double flattening, Law law, Vector3D axis) { return new Ground(RustEvents.code(3, inertial, body, radius, flattening, law, axis)); }
        /** YawCompensation. */
        public static Ground compensated(int inertial, Ground base) { return new Ground(RustEvents.code(4, inertial, base)); }
        /** YawSteering. */
        public static Ground steered(int inertial, Ground base, Mark sun, Vector3D phasing) { return new Ground(RustEvents.code(5, inertial, base, sun, phasing)); }
    }

    /** What an axis of the satellite follows. */
    public record Look(long[] code) implements RustEvents.Part {
        private static final List<PredefinedTarget> TARGETS = List.of(PredefinedTarget.SUN, PredefinedTarget.EARTH, PredefinedTarget.NADIR, PredefinedTarget.NORTH, PredefinedTarget.EAST,
            PredefinedTarget.VELOCITY, PredefinedTarget.MOMENTUM);
        public static Look at(PredefinedTarget target) { return new Look(RustEvents.code(TARGETS.indexOf(target))); }
        /** GroundPointTarget. */
        public static Look at(Vector3D point) { return new Look(RustEvents.code(-1, point)); }
    }

    /** An attitude law; the numbers are explained in src/ffi/framed.rs. */
    public record Law(long[] code) implements RustEvents.Part {
        /** FrameAlignedProvider. */
        public static Law along(int frame) { return new Law(RustEvents.code(0, frame)); }
        public static Law along(Rotation rotation, int frame) { return new Law(RustEvents.code(1, frame, numbers(rotation))); }
        /** FixedRate. */
        public static Law turning(int frame, AbsoluteDate date, AngularCoordinates motion) { return new Law(RustEvents.code(2, frame, date, RustInterpolation.array(motion))); }
        /** LofOffset, with {@code LofOffset.getOffset()}. */
        public static Law local(int inertial, LOFType type, Rotation offset) { return new Law(RustEvents.code(3, inertial, axes(type), numbers(offset))); }
        /** SpinStabilized. */
        public static Law spinning(Law base, AbsoluteDate start, Vector3D axis, double rate) { return new Law(RustEvents.code(4, base, start, axis, rate)); }
        public static Law of(Ground ground) { return new Law(RustEvents.code(5, ground)); }
        /** CelestialBodyPointed. */
        public static Law celestial(int frame, Mark body, Vector3D phasingCel, Vector3D pointingSat, Vector3D phasingSat) { return new Law(RustEvents.code(6, frame, body, phasingCel, pointingSat, phasingSat)); }
        /** AlignedAndConstrained. */
        public static Law aligned(Vector3D primarySat, Look primary, Vector3D secondarySat, Look secondary, int inertial, Mark sun, int body, double radius, double flattening) {
            return new Law(RustEvents.code(7, inertial, body, radius, flattening, primarySat, secondarySat, primary, secondary, sun));
        }
        /** TabulatedProvider with a FixedFrameBuilder. */
        public static Law table(int frame, List<TimeStampedAngularCoordinates> rows, int samples, AngularDerivativesFilter filter) { return new Law(RustEvents.code(rows(rows, samples, filter), 0, frame)); }
        /** TabulatedLofOffset. */
        public static Law table(int inertial, LOFType type, List<TimeStampedAngularCoordinates> rows, int samples, AngularDerivativesFilter filter) {
            return new Law(RustEvents.code(rows(rows, samples, filter), 1, inertial, axes(type)));
        }
        /** TabulatedProvider with an AttitudeBuilder that adds each rotation to the attitude by another law. */
        public static Law table(Law base, List<TimeStampedAngularCoordinates> rows, int samples, AngularDerivativesFilter filter) { return new Law(RustEvents.code(rows(rows, samples, filter), 2, base)); }
        /** The same, but each question turns it by another 1e-8 about the last axis before that, and it fails at the question with this number, if not 0, and if that is -1, at this date. */
        public static Law counting(Law base, List<TimeStampedAngularCoordinates> rows, int samples, AngularDerivativesFilter filter, int last, AbsoluteDate at) { return new Law(RustEvents.code(rows(rows, samples, filter), 3, last, at, base)); }
        /** AggregateBoundedAttitudeProvider: each law holds from its date on, the first one also before. */
        public static Law joined(List<AbsoluteDate> dates, List<Law> laws) {
            long[] all = RustEvents.code(9, laws.size());
            for (int i = 0; i < laws.size(); i++) all = RustEvents.code(all, dates.get(i), laws.get(i));
            return new Law(all);
        }
        /** AttitudesSequence or AttitudesSwitcher after some events; this can only be a law of its own, not part of another. */
        public static Law following(List<Law> laws, int first, boolean forward, List<Happening> happenings) { return new Law(RustEvents.code(13, laws, first, forward, happenings)); }
        /** GNSSAttitudeProvider, with the frame in which it sees the Sun. */
        public static Law navigation(int inertial, Mark sun, RustGnssAttitudes.Law model) { return new Law(RustEvents.code(14, inertial, sun, model.kind().ordinal(), model.rate(), model.bias())); }
        /** TorqueFree. */
        public static Law torqueFree(int frame, AbsoluteDate date, AngularCoordinates attitude, Inertia inertia) {
            InertiaAxis a = inertia.getInertiaAxis1(), b = inertia.getInertiaAxis2(), c = inertia.getInertiaAxis3();
            return new Law(RustEvents.code(10, frame, date, RustInterpolation.array(attitude), a.getI(), a.getA(), b.getI(), b.getA(), c.getI(), c.getA()));
        }
        /** {@code AttitudeProviderModifier.getFrozenAttitudeProvider}. */
        public static Law frozen(Law base) { return new Law(RustEvents.code(11, base)); }
        /** Any other AttitudeProviderModifier. */
        public static Law modified(Law base) { return new Law(RustEvents.code(12, base)); }

        private static long[] axes(LOFType type) { return Arrays.stream(RustAttitudes.axes(type)).asLongStream().toArray(); }
        private static double[] numbers(Rotation q) { return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()}; }
        private static long[] rows(List<TimeStampedAngularCoordinates> rows, int samples, AngularDerivativesFilter filter) {
            return RustEvents.code(8, rows.size(), rows.stream().flatMapToLong(r -> Arrays.stream(RustEvents.code(r.getDate(), RustInterpolation.array(r)))).toArray(), samples, filter.getMaxOrder() + 1);
        }
    }

    /**
     * An event at which one law gives way to another, both given by their place in the list.
     * @param frame that of the state at the event
     * @param threshold the accuracy of the event (s)
     * @param turning the transition, or null
     */
    public record Happening(AbsoluteDate date, int frame, int past, int future, double threshold, Turning turning) implements RustEvents.Part {
        @Override public long[] code() { return RustEvents.code(date, frame, past, future, threshold, turning != null, turning == null ? new long[0] : turning.code()); }
    }

    /**
     * A transition: TanyginTransitionModel, or without a filter one that goes on with the first attitude.
     * @param path where the law on the other side is seen from, or null for the satellite
     */
    public record Turning(double duration, AngularDerivativesFilter filter, Mark path) implements RustEvents.Part {
        @Override public long[] code() { return RustEvents.code(duration, filter == null ? 0 : filter.getMaxOrder() + 1, path != null, path == null ? new long[0] : path.code); }
    }

    /** How the satellite moves in the frame {@code source}: on an orbit, with constant acceleration from a state, or, without both, with the origin of this frame. */
    public record Satellite(int source, Orbit orbit, TimeStampedPVCoordinates state) { }

    /** What is asked; the last three only of laws that point at the ground, and the angle only of yaw compensation. */
    public enum Wanted { ATTITUDE, ROTATION, TARGET, TARGET_POSITION, YAW }

    public record Question(Wanted wanted, AbsoluteDate date, int frame) { }

    /** Quaternion, rate and acceleration, or a position, velocity and acceleration, or only the first of these, the rest being zero; {@code values} is null where there is no answer. */
    public record Answer(double[] values, AbsoluteDate date) { }

    /**
     * Answers to questions, one after the other.
     * @param ephemeris for laws with bodies, or null; it must stay open as long as the tree
     * @throws IllegalArgumentException if the law cannot be made
     */
    public static List<Answer> ask(RustFrameTree tree, RustEphemeris ephemeris, Law law, Satellite satellite, List<Question> questions) {
        return RustFrameTree.call(arena -> {
            int n = questions.size();
            MemorySegment asked = arena.allocate(JAVA_INT, 2L * n), out = arena.allocate(JAVA_DOUBLE, 11L * n), dated = arena.allocate(JAVA_LONG, 2L * n);
            for (int i = 0; i < n; i++) {
                asked.setAtIndex(JAVA_INT, 2L * i, questions.get(i).wanted.ordinal());
                asked.setAtIndex(JAVA_INT, 2L * i + 1, questions.get(i).frame);
            }
            Orbit orbit = satellite.orbit;
            TimeStampedPVCoordinates s = satellite.state;
            AbsoluteDate start = orbit != null ? orbit.getDate() : s != null ? s.getDate() : AbsoluteDate.J2000_EPOCH;
            MemorySegment none = MemorySegment.NULL, bodies = ephemeris == null ? none : ephemeris.handle,
                row = orbit == null ? none : RustInterpolation.write(arena, List.of(RustInterpolation.Row.of(orbit))), coast = s == null ? none : arena.allocateFrom(JAVA_DOUBLE, RustInterpolation.array(s));
            int rc = (int) ATTITUDES.invokeExact(tree.handle, bodies, arena.allocateFrom(JAVA_LONG, law.code), (long) law.code.length, satellite.source,
                RustTles.epochs(arena, List.of(start)), row, coast, (long) n, asked, RustTles.epochs(arena, questions.stream().map(Question::date).toList()), out, dated);
            if (rc == 2) throw new IllegalStateException("only laws that point at the ground have a target");
            if (rc == 3) throw new IllegalArgumentException("no such transition");
            tree.checked(-rc);
            List<Answer> answers = new ArrayList<>();
            double[][] rows = RustFrameTree.rows(out, n, 11);
            for (int i = 0; i < n; i++) {
                var date = new AbsoluteDate(new org.orekit.time.TimeOffset(dated.getAtIndex(JAVA_LONG, 2L * i), dated.getAtIndex(JAVA_LONG, 2L * i + 1)));
                answers.add(new Answer(rows[i][0] == 0 ? null : Arrays.copyOfRange(rows[i], 1, 11), date));
            }
            return answers;
        });
    }
}
