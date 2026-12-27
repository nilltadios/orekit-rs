package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.forces.maneuvers.Control3DVectorCostType;
import org.orekit.frames.*;
import org.orekit.rust.RustImpulses.Aim;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Propagation with manoeuvres, in GCRF: the counterpart of ConstantThrustManeuver and ImpulseManeuver. */
public final class RustManeuvers {
    private static final MethodHandle ATTITUDE = Native.bind("orekit_rs_attitude", FunctionDescriptor.of(JAVA_INT,
        ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    static final int SIZE = 160 + 8 * RustImpulses.NUMBERS;
    /** Where the address of a name is. */
    private static final int NAME = 144 + 8 * RustImpulses.NUMBERS;
    private static final List<LOFType> AXES = List.of(LOFType.TNW, LOFType.QSW, LOFType.LVLH_CCSDS, LOFType.VNC, LOFType.EQW, LOFType.NTW, LOFType.ENU, LOFType.NED);

    private RustManeuvers() { }

    /** An attitude law; its number is explained in src/ffi/maneuvers.rs. */
    public record Law(int id, Rotation rotation) {
        /** The attitude of the satellite, which its {@link RustGuidance} gives. */
        public static final Law SATELLITE = new Law(-1, Rotation.IDENTITY);
        /** Added to the numbers of axes that do not turn. */
        private static final int INERTIAL = 64;

        /**
         * The counterpart of an Orekit law: FrameAlignedProvider with a frame that does not turn, LofOffset with a LOFType,
         * NadirPointing or BodyCenterPointing. The last two take the size of the Earth from the settings of the propagation.
         */
        public static Law of(AttitudeProvider law) { return of(law, FramesFactory.getGCRF()); }

        /** The same for laws that are given in another frame, for motion without a central body. */
        public static Law of(AttitudeProvider law, Frame frame) {
            switch (law) {
                case FrameAlignedProvider f -> {
                    Rotation q = f.getAttitudeRotation(null, AbsoluteDate.J2000_EPOCH, frame), later = f.getAttitudeRotation(null, AbsoluteDate.J2000_EPOCH.shiftedBy(1e7), frame);
                    if (Rotation.distance(q, later) != 0) throw new IllegalArgumentException("this frame turns");
                    return new Law(0, q);
                }
                case LofOffset l when l.getInertialFrame() == frame && l.getLof() instanceof LOFType type -> {
                    LOFType same = switch (type) {
                        case LVLH, LVLH_INERTIAL -> LOFType.QSW;
                        case VVLH, VVLH_INERTIAL -> LOFType.LVLH_CCSDS;
                        default -> LOFType.valueOf(type.name().replace("_INERTIAL", ""));
                    };
                    return new Law(3 + AXES.indexOf(same) + (type.isQuasiInertial() ? INERTIAL : 0), l.getOffset());
                }
                case NadirPointing n -> { return new Law(1, Rotation.IDENTITY); }
                case BodyCenterPointing b -> { return new Law(2, Rotation.IDENTITY); }
                default -> throw new IllegalArgumentException("not ported: " + law.getClass());
            }
        }
    }

    /** Which crossings set off an impulse: all, ascending nodes or periapsides, or descending nodes or apoapsides. */
    public enum Crossing { ALL, INCREASING, DECREASING }

    /** One manoeuvre, made by the methods below. Burns act after all other forces, in the order given. The aim is that of an impulse, which has no vector or thrust. */
    public record Maneuver(int kind, AbsoluteDate date, double duration, Vector3D vector, double thrust, double isp, Law law, Control3DVectorCostType cost,
        double maxCheck, double threshold, Crossing crossing, boolean own, Aim aim, String name) {
        private static final Aim NONE = Aim.of(Vector3D.ZERO);
        /** Constant thrust (N) in a direction of the satellite frame. */
        public static Maneuver burn(AbsoluteDate date, double duration, double thrust, double isp, Vector3D direction, Law law, Control3DVectorCostType cost) {
            if (!(thrust >= 0 && isp > 0)) throw new IllegalArgumentException("thrust or specific impulse out of range");
            return new Maneuver(0, date, duration, direction, thrust, isp, law, cost, 0, 0, Crossing.ALL, false, NONE, null);
        }

        /** Change of velocity (m/s) in the satellite frame at a date. */
        public static Maneuver impulse(AbsoluteDate date, Vector3D deltaV, double isp, Law law, Control3DVectorCostType cost) { return impulse(date, Aim.of(deltaV), isp, law, cost); }
        /** The same with a size that may depend on the state. */
        public static Maneuver impulse(AbsoluteDate date, Aim aim, double isp, Law law, Control3DVectorCostType cost) {
            return new Maneuver(1, date, 0, Vector3D.ZERO, 0, isp, law, cost, 0, 0, Crossing.ALL, false, aim, null);
        }

        /** The same at the nodes in GCRF, with the settings of the event search (s). */
        public static Maneuver atNodes(Crossing crossing, double maxCheck, double threshold, Vector3D deltaV, double isp, Law law, Control3DVectorCostType cost) { return atNodes(crossing, maxCheck, threshold, Aim.of(deltaV), isp, law, cost); }
        /** The same with a size that may depend on the state. */
        public static Maneuver atNodes(Crossing crossing, double maxCheck, double threshold, Aim aim, double isp, Law law, Control3DVectorCostType cost) {
            return new Maneuver(2, AbsoluteDate.J2000_EPOCH, 0, Vector3D.ZERO, 0, isp, law, cost, maxCheck, threshold, crossing, false, aim, null);
        }

        /** The same whenever the detector with this number, of those that watch the propagation, would stop it; the propagation then goes on. */
        public static Maneuver atEvents(int detector, Vector3D deltaV, double isp, Law law, Control3DVectorCostType cost) { return atEvents(detector, Aim.of(deltaV), isp, law, cost); }
        /** The same with a size that may depend on the state. */
        public static Maneuver atEvents(int detector, Aim aim, double isp, Law law, Control3DVectorCostType cost) {
            return new Maneuver(4, AbsoluteDate.J2000_EPOCH, detector, Vector3D.ZERO, 0, isp, law, cost, 0, 0, Crossing.ALL, false, aim, null);
        }

        /** The same burn or impulse in the attitude of the satellite itself, which has to be this law, and not in one that replaces it: Orekit rounds the two in different ways. */
        public Maneuver inOwnAttitude() { return new Maneuver(kind, date, duration, vector, thrust, isp, law, cost, maxCheck, threshold, crossing, true, aim, name); }

        /** The same burn with the name of a {@code ConstantThrustManeuver}, by which all burns and engines of the same name have the same parameters. */
        public Maneuver named(String name) { return new Maneuver(kind, date, duration, vector, thrust, isp, law, cost, maxCheck, threshold, crossing, own, aim, name); }

        /** The same at the apsides. */
        public static Maneuver atApsides(Crossing crossing, double maxCheck, double threshold, Vector3D deltaV, double isp, Law law, Control3DVectorCostType cost) { return atApsides(crossing, maxCheck, threshold, Aim.of(deltaV), isp, law, cost); }
        /** The same with a size that may depend on the state. */
        public static Maneuver atApsides(Crossing crossing, double maxCheck, double threshold, Aim aim, double isp, Law law, Control3DVectorCostType cost) {
            return new Maneuver(3, AbsoluteDate.J2000_EPOCH, 0, Vector3D.ZERO, 0, isp, law, cost, maxCheck, threshold, crossing, false, aim, null);
        }
    }

    /**
     * Propagates satellites with their manoeuvres; the masses are part of the results. The state sampled at the date of an
     * impulse is the one after it.
     * @param maneuvers those of each job
     */
    public static RustPropagation.Result run(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<Maneuver>> maneuvers, List<AbsoluteDate> dates) {
        return run(c, set, jobs, maneuvers, dates, null, null);
    }

    /** The same with derivatives, as in {@link RustPropagation}. */
    static RustPropagation.Result run(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<Maneuver>> maneuvers, List<AbsoluteDate> dates,
        int[] parameters, double[][] tangents) {
        if (maneuvers.size() != jobs.size()) throw new IllegalArgumentException("one list of manoeuvres per job");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = write(arena, maneuvers);
            return RustPropagation.run(c, set, jobs, dates, all.byteSize() / SIZE, all, parameters, tangents);
        }
    }

    /** The manoeuvres of each satellite, one after the other. */
    static MemorySegment write(Arena arena, List<List<Maneuver>> maneuvers) {
        MemorySegment all = arena.allocate((long) SIZE * maneuvers.stream().mapToInt(List::size).sum(), 8);
        int k = 0;
        for (int i = 0; i < maneuvers.size(); i++) for (Maneuver m : maneuvers.get(i)) write(all.asSlice((long) SIZE * k++, SIZE), i, m, arena);
        return all;
    }

    private static void write(MemorySegment o, int satellite, Maneuver m, Arena arena) {
        Rotation q = m.law.rotation;
        o.set(JAVA_LONG, 0, satellite);
        o.set(JAVA_LONG, 8, m.date.getSeconds());
        o.set(JAVA_LONG, 16, m.date.getAttoSeconds());
        double[] numbers = {m.duration, m.vector.getX(), m.vector.getY(), m.vector.getZ(), m.thrust, m.isp, q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), m.maxCheck, m.threshold};
        MemorySegment.copy(numbers, 0, o, JAVA_DOUBLE, 24, numbers.length);
        int[] flags = {100, m.kind, m.crossing.ordinal(), m.law.id, m.cost.ordinal(), m.own ? 1 : 0};
        MemorySegment.copy(flags, 0, o, JAVA_INT, 120, flags.length);
        MemorySegment.copy(m.aim.numbers(), 0, o, JAVA_DOUBLE, 144, RustImpulses.NUMBERS);
        if (m.name == null) return;
        byte[] name = m.name.getBytes(java.nio.charset.StandardCharsets.UTF_8);
        // an empty name is one too
        o.set(ADDRESS, NAME, arena.allocate(name.length + 1).copyFrom(MemorySegment.ofArray(name)));
        o.set(JAVA_LONG, NAME + 8, name.length);
    }

    /** Rotations from GCRF to the satellite for states in GCRF; radius and flattening are those of the Earth. */
    public static Rotation[] attitudes(RustContext c, Law law, double radius, double flattening, List<AbsoluteDate> dates, List<PVCoordinates> states) {
        return attitudes(c, null, false, law, radius, flattening, dates, states);
    }

    /**
     * The same from the frame of a place for states given there.
     * @param withRate as Orekit rounds them when it computes the rate too
     */
    public static Rotation[] attitudes(RustContext c, RustPlace place, boolean withRate, Law law, double radius, double flattening, List<AbsoluteDate> dates, List<PVCoordinates> states) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocate(48L * n, 8), out = arena.allocate(32L * n, 8);
            for (int i = 0; i < n; i++) MemorySegment.copy(PropagationParity.values(states.get(i)), 0, s, JAVA_DOUBLE, 48L * i, 6);
            Rotation q = law.rotation;
            MemorySegment there = place == null ? MemorySegment.NULL : place.handle;
            int status = (int) ATTITUDE.invokeExact(c.handle, there, withRate ? 1 : 0, law.id, arena.allocateFrom(JAVA_DOUBLE, q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()), radius, flattening,
                (long) n, RustTles.epochs(arena, dates), s, out);
            if (status != 0) throw new IllegalArgumentException(status == 2 ? "this law does not fit its frame" : "unknown attitude");
            Rotation[] r = new Rotation[n];
            for (int i = 0; i < n; i++) {
                double[] v = out.asSlice(32L * i, 32).toArray(JAVA_DOUBLE);
                r[i] = new Rotation(v[0], v[1], v[2], v[3], false);
            }
            return r;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
