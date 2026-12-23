package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;
import static org.orekit.rust.RustTroposphere.*;

/** Motion of a chaser close to a target. States are 8 doubles long: a date (two longs), a position and a velocity. */
public final class RustRelativeMotion {
    private static final MethodHandle CHASER = Native.bind("orekit_rs_chaser", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_chaser_states", FunctionDescriptor.ofVoid(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle IMPULSE = Native.bind("orekit_rs_chaser_impulse", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle RENDEZVOUS = Native.bind("orekit_rs_rendezvous", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle MANEUVERS = Native.bind("orekit_rs_relative_maneuvers", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle CIRCLE = Native.bind("orekit_rs_circular_motion", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS));
    private static final MethodHandle LINE = Native.bind("orekit_rs_linear_motion", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS));
    private static final MethodHandle DROP = Native.bind("orekit_rs_tear_drop", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle TURN = Native.bind("orekit_rs_relative_axes", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle AROUND = Native.bind("orekit_rs_circumnavigation", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final List<LOFType> AXES = List.of(LOFType.TNW, LOFType.QSW, LOFType.LVLH, LOFType.LVLH_CCSDS, LOFType.VVLH, LOFType.VNC, LOFType.EQW, LOFType.NTW, LOFType.ENU, LOFType.NED);
    /** Bytes of a target, a state and a chaser. */
    public static final long TARGET = 80, STATE = 64, SIZE = 72;

    private RustRelativeMotion() { }

    public enum Theory {
        CLOHESSY_WILTSHIRE(LOFType.QSW), YAMANAKA_ANKERSEN(LOFType.LVLH_CCSDS);
        /** Axes around the target in which the chaser is described. */
        public final LOFType axes;
        Theory(LOFType axes) { this.axes = axes; }
    }

    /** What the chaser needs to go from one place to the next. */
    public record Way(Vector3D leaving, Vector3D arriving) { }

    /** An impulse in the axes of the theory and in the inertial frame of the target. */
    public record Impulse(Vector3D relative, Vector3D inertial) { }

    private static int axes(LOFType t) {
        return AXES.indexOf(LOFType.valueOf(t.name().replace("_INERTIAL", ""))) + (t.isQuasiInertial() ? 16 : 0);
    }

    private static void put(MemorySegment s, long at, AbsoluteDate date) {
        s.set(JAVA_LONG, at, date.getSeconds());
        s.set(JAVA_LONG, at + 8, date.getAttoSeconds());
    }
    private static void put(MemorySegment s, long at, Vector3D v) { MemorySegment.copy(v.toArray(), 0, s, JAVA_DOUBLE, at, 3); }
    private static Vector3D vector(MemorySegment s, long at) { return new Vector3D(s.get(JAVA_DOUBLE, at), s.get(JAVA_DOUBLE, at + 8), s.get(JAVA_DOUBLE, at + 16)); }

    /** Orbits of a target, with the angle as Orekit keeps it. */
    public static MemorySegment targets(SegmentAllocator arena, List<? extends Orbit> orbits) {
        MemorySegment s = arena.allocate(TARGET * orbits.size(), 8);
        double[] e = new double[6];
        for (int i = 0; i < orbits.size(); i++) {
            Orbit o = orbits.get(i);
            long at = TARGET * i;
            PositionAngleType kind = o instanceof PositionAngleBased<?> p ? p.getCachedPositionAngleType() : PositionAngleType.TRUE;
            o.getType().mapOrbitToArray(o, kind, e, null);
            put(s, at, o.getDate());
            s.set(JAVA_DOUBLE, at + 16, o.getMu());
            MemorySegment.copy(e, 0, s, JAVA_DOUBLE, at + 24, 6);
            s.set(JAVA_INT, at + 72, RustElements.id(o.getType()));
            s.set(JAVA_INT, at + 76, RustElements.id(kind));
        }
        return s;
    }

    public static MemorySegment starts(SegmentAllocator arena, List<TimeStampedPVCoordinates> states) {
        MemorySegment s = arena.allocate(STATE * states.size(), 8);
        for (int i = 0; i < states.size(); i++) {
            put(s, STATE * i, states.get(i).getDate());
            put(s, STATE * i + 16, states.get(i).getPosition());
            put(s, STATE * i + 40, states.get(i).getVelocity());
        }
        return s;
    }

    private static List<TimeStampedPVCoordinates> read(MemorySegment s) {
        List<TimeStampedPVCoordinates> states = new ArrayList<>();
        for (long at = 0; at < s.byteSize(); at += STATE)
            states.add(new TimeStampedPVCoordinates(new AbsoluteDate(new TimeOffset(s.get(JAVA_LONG, at), s.get(JAVA_LONG, at + 8))), vector(s, at + 16), vector(s, at + 40)));
        return states;
    }

    /** A chaser, described in the axes of its theory. */
    public static final class Chaser {
        private final Theory theory;
        private final MemorySegment chaser = Arena.ofAuto().allocate(SIZE, 8);

        /** From a state in the axes of the theory, or in the inertial frame of the target. For Yamanaka-Ankersen, the target must be at the date of the chaser. */
        public Chaser(Theory theory, Orbit target, TimeStampedPVCoordinates start, boolean inertial) {
            this.theory = theory;
            try (Arena a = Arena.ofConfined()) { status((int) CHASER.invokeExact(theory.ordinal(), targets(a, List.of(target)), starts(a, List.of(start)), inertial ? 1 : 0, chaser)); }
            catch (Throwable t) { throw wrap(t); }
        }

        /** Where it was at first, or after the last impulse. */
        public TimeStampedPVCoordinates start() { return read(chaser.asSlice(0, STATE)).getFirst(); }

        /** 12 doubles for each orbit of the target: position and velocity in the axes of the theory, then in the inertial frame. */
        public void states(long n, MemorySegment targets, MemorySegment out, int threads) {
            check(n, targets, 10); check(n, out, 12);
            try { STATES.invokeExact(theory.ordinal(), chaser, n, targets, out, threads); } catch (Throwable t) { throw wrap(t); }
        }

        /** Adds to its velocity, in the axes of the theory, at the date of the target. */
        public void impulse(Orbit target, Vector3D change) {
            try (Arena a = Arena.ofConfined()) { status((int) IMPULSE.invokeExact(theory.ordinal(), chaser, targets(a, List.of(target)), a.allocateFrom(JAVA_DOUBLE, change.toArray()))); }
            catch (Throwable t) { throw wrap(t); }
        }
    }

    /** Velocities in the axes of the theory with which a chaser leaves each first place and arrives at the second. NaN if there is no way. */
    public static List<Way> rendezvous(Theory theory, Orbit target, LOFType axes, List<TimeStampedPVCoordinates> ends, int threads) {
        try (Arena a = Arena.ofShared()) {
            int n = ends.size() / 2;
            MemorySegment out = a.allocate(48L * n, 8);
            status((int) RENDEZVOUS.invokeExact(theory.ordinal(), targets(a, List.of(target)), axes(axes), (long) n, starts(a, ends), out, threads));
            List<Way> ways = new ArrayList<>();
            for (int i = 0; i < n; i++) ways.add(new Way(vector(out, 48L * i), vector(out, 48L * i + 24)));
            return ways;
        } catch (Throwable t) { throw wrap(t); }
    }

    /** Impulses at all waypoints but the last. */
    public static List<Impulse> maneuvers(Theory theory, Orbit target, List<TimeStampedPVCoordinates> waypoints, LOFType axes, Vector3D velocity, LOFType velocityAxes) {
        try (Arena a = Arena.ofConfined()) {
            int n = waypoints.size() - 1;
            MemorySegment out = a.allocate(48L * n, 8);
            status((int) MANEUVERS.invokeExact(theory.ordinal(), targets(a, List.of(target)), a.allocateFrom(JAVA_INT, axes(axes), axes(velocityAxes)), a.allocateFrom(JAVA_DOUBLE, velocity.toArray()),
                (long) n + 1, starts(a, waypoints), out));
            List<Impulse> impulses = new ArrayList<>();
            for (int i = 0; i < n; i++) impulses.add(new Impulse(vector(out, 48L * i), vector(out, 48L * i + 24)));
            return impulses;
        } catch (Throwable t) { throw wrap(t); }
    }

    private static MemorySegment epoch(Arena a, AbsoluteDate date) { MemorySegment s = a.allocate(16, 8); put(s, 0, date); return s; }

    /** Waypoints on a circle, in the axes QSW. */
    public static List<TimeStampedPVCoordinates> circle(AbsoluteDate date, Vector3D center, double radius, double inclination, double node, double period, int points, int revolutions, double start, boolean retrograde) {
        try (Arena a = Arena.ofConfined()) {
            long n = (long) Math.max(points, 0) * Math.max(revolutions, 0) + 1;
            MemorySegment out = a.allocate(STATE * n, 8);
            status((int) CIRCLE.invokeExact(epoch(a, date), a.allocateFrom(JAVA_DOUBLE, center.getX(), center.getY(), center.getZ(), radius, inclination, node, period, start), Math.max(points, 0), Math.max(revolutions, 0),
                retrograde ? 1 : 0, n, out));
            return read(out);
        } catch (Throwable t) { throw wrap(t); }
    }

    /** Waypoints on a line. */
    public static List<TimeStampedPVCoordinates> line(TimeStampedPVCoordinates first, int count, TimeStampedPVCoordinates last) {
        try (Arena a = Arena.ofConfined()) {
            long n = Math.max(count, 2);
            MemorySegment out = a.allocate(STATE * n, 8);
            status((int) LINE.invokeExact(starts(a, List.of(first, last)), (long) Math.max(count, 0), n, out));
            return read(out);
        } catch (Throwable t) { throw wrap(t); }
    }

    /** Waypoints of drops, in the axes QSW. */
    public static List<TimeStampedPVCoordinates> drops(double meanMotion, double turn, double maneuver, int count, AbsoluteDate date, double tolerance, int iterations) {
        try (Arena a = Arena.ofConfined()) {
            MemorySegment out = a.allocate(STATE * (Math.max(count, 0) + 1), 8);
            status((int) DROP.invokeExact(epoch(a, date), a.allocateFrom(JAVA_DOUBLE, meanMotion, turn, maneuver, tolerance), Math.max(count, 0), iterations, a.allocate(8, 8), out));
            return read(out);
        } catch (Throwable t) { throw wrap(t); }
    }

    /** The same states in other axes around the target. */
    public static List<TimeStampedPVCoordinates> turn(Orbit target, LOFType from, LOFType to, List<TimeStampedPVCoordinates> states) {
        try (Arena a = Arena.ofConfined()) {
            MemorySegment s = starts(a, states);
            status((int) TURN.invokeExact(targets(a, List.of(target)), a.allocateFrom(JAVA_INT, axes(from), axes(to)), (long) states.size(), s));
            return read(s);
        } catch (Throwable t) { throw wrap(t); }
    }

    private static double[] around(int kind, Orbit target, AbsoluteDate date, double... numbers) {
        try (Arena a = Arena.ofConfined()) {
            MemorySegment out = a.allocate(48, 8);
            status((int) AROUND.invokeExact(kind, targets(a, List.of(target)), epoch(a, date), a.allocateFrom(JAVA_DOUBLE, Arrays.copyOf(numbers, 5)), out));
            return out.toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw wrap(t); }
    }

    /** Orbit of a chaser that flies around the target once per orbit, on an ellipse twice as long as high. */
    public static CartesianOrbit football(Orbit target, AbsoluteDate date, double distance, double inclination) {
        double[] s = around(0, target, date, distance, inclination);
        return new CartesianOrbit(new PVCoordinates(new Vector3D(s[0], s[1], s[2]), new Vector3D(s[3], s[4], s[5])), target.getFrame(), date, target.getMu());
    }

    /** Orbit of a chaser that flies around the target with the same direction of perigee. */
    public static KeplerianOrbit coelliptic(KeplerianOrbit target, double semiMinorAxis, double across, double along, double drift, double phase) {
        double[] e = around(1, target, target.getDate(), semiMinorAxis, across, along, drift, phase);
        return new KeplerianOrbit(e[0], e[1], e[2], e[3], e[4], e[5], PositionAngleType.TRUE, target.getFrame(), target.getDate(), target.getMu());
    }
}
