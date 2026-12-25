package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.frames.LOFType;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Attitudes with their rates and accelerations, relative to GCRF. */
public final class RustAttitudes {
    private static final MethodHandle MOTIONS = Native.bind("orekit_rs_attitude_motions",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle TORQUE_FREE = Native.bind("orekit_rs_attitude_torque_free",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle TABLES = Native.bind("orekit_rs_attitude_tables",
        FunctionDescriptor.of(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle SIGHTS = Native.bind("orekit_rs_attitude_sights",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle SEQUENCE = Native.bind("orekit_rs_attitude_sequence",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final List<LOFType> AXES = List.of(LOFType.TNW, LOFType.QSW, LOFType.LVLH, LOFType.LVLH_CCSDS, LOFType.VVLH, LOFType.VNC, LOFType.EQW, LOFType.NTW,
        LOFType.ENU, LOFType.NED);
    private static final List<PredefinedTarget> TARGETS = List.of(PredefinedTarget.SUN, PredefinedTarget.EARTH, PredefinedTarget.NADIR, PredefinedTarget.NORTH,
        PredefinedTarget.EAST, PredefinedTarget.VELOCITY, PredefinedTarget.MOMENTUM);
    private static final int SIZE = 208;

    private RustAttitudes() { }

    /** Local axes as the Rust side has them: their number, and 1 for inertial ones. */
    static int[] axes(LOFType type) {
        return new int[] {AXES.indexOf(AXES.contains(type) ? type : LOFType.valueOf(type.name().replace("_INERTIAL", ""))), type.isQuasiInertial() ? 1 : 0};
    }

    /** A point the satellite looks at: fixed on the ground (Earth-fixed coordinates), or on the ellipsoid towards the centre or straight down. */
    public record Target(int kind, Vector3D point) {
        public static final Target CENTRE = new Target(1, Vector3D.ZERO), NADIR = new Target(2, Vector3D.ZERO);
        public static Target point(Vector3D p) { return new Target(0, p); }
    }

    /** An attitude law; the numbers are explained in src/ffi/attitudes.rs. */
    public record Law(int kind, int[] choice, AbsoluteDate start, AngularCoordinates motion, Vector3D[] vectors, double rate) {
        private static Law of(int kind, int[] choice, Vector3D... vectors) {
            return new Law(kind, choice, AbsoluteDate.J2000_EPOCH, AngularCoordinates.IDENTITY, vectors, 0);
        }

        /** FrameAlignedProvider with a frame that does not turn. */
        public static Law fixed(Rotation rotation) { return new Law(8, new int[2], AbsoluteDate.J2000_EPOCH, new AngularCoordinates(rotation), new Vector3D[0], 0); }

        /** The counterpart of FixedRate. */
        public static Law fixedRate(AbsoluteDate date, AngularCoordinates motion) { return new Law(0, new int[2], date, motion, new Vector3D[0], 0); }

        /** LofOffset, with {@code LofOffset.getOffset()}. */
        public static Law local(LOFType type, Rotation offset) {
            return new Law(1, axes(type), AbsoluteDate.J2000_EPOCH, new AngularCoordinates(offset), new Vector3D[0], 0);
        }

        /** TargetPointing, BodyCenterPointing or NadirPointing. */
        public static Law towards(Target t) { return of(2, new int[] {t.kind, 0}, t.point); }

        /** YawCompensation of one of these. */
        public static Law compensated(Target t) { return of(3, new int[] {t.kind, 0}, t.point); }

        /** YawSteering of one of these, towards the body given with the states. */
        public static Law steered(Target t, Vector3D phasing) { return of(4, new int[] {t.kind, 0}, t.point, phasing); }

        /** CelestialBodyPointed. */
        public static Law celestial(Vector3D sky, Vector3D pointing, Vector3D phasing) { return of(5, new int[2], sky, pointing, phasing); }

        /** SpinStabilized with a LofOffset. */
        public static Law spinning(Law local, AbsoluteDate start, Vector3D axis, double rate) {
            if (local.kind != 1) throw new IllegalArgumentException("only for local axes");
            return new Law(6, local.choice, start, local.motion, new Vector3D[] {axis}, rate);
        }

        /** AlignedAndConstrained. */
        public static Law aligned(Vector3D first, PredefinedTarget a, Vector3D second, PredefinedTarget b) {
            return of(7, new int[] {TARGETS.indexOf(a), TARGETS.indexOf(b)}, first, second);
        }
    }

    /**
     * The attitudes at some dates; not a number where Orekit gives none.
     * @param bodies the Sun or the body to point at, in GCRF, or null for laws without one
     */
    public static AngularCoordinates[] attitudes(RustContext c, Law law, double radius, double flattening, List<AbsoluteDate> dates, List<? extends PVCoordinates> states,
        List<? extends PVCoordinates> bodies) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment l = write(arena, List.of(law), radius, flattening), at = RustTles.epochs(arena, dates), in = arena.allocate(144L * n, 8), out = arena.allocate(80L * n, 8);
            for (int i = 0; i < n; i++) {
                PVCoordinates s = states.get(i), b = bodies == null ? PVCoordinates.ZERO : bodies.get(i);
                put(in, 144L * i, s.getPosition(), s.getVelocity(), s.getAcceleration(), b.getPosition(), b.getVelocity(), b.getAcceleration());
            }
            if ((int) MOTIONS.invokeExact(c.handle, l, (long) n, at, in, out) != 0) throw new IllegalArgumentException("unknown attitude law");
            return read(out, n);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** TorqueFree from an attitude relative to GCRF; null where Orekit fails. */
    public static AngularCoordinates[] torqueFree(AbsoluteDate start, AngularCoordinates attitude, Inertia inertia, List<AbsoluteDate> dates) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment first = arena.allocate(80, 8), axes = arena.allocate(96, 8), out = arena.allocate(80L * n, 8);
            put(first, 0, attitude);
            InertiaAxis[] all = {inertia.getInertiaAxis1(), inertia.getInertiaAxis2(), inertia.getInertiaAxis3()};
            for (int i = 0; i < 3; i++) { put(axes, 32L * i, all[i].getI()); put(axes, 32L * i + 8, all[i].getA()); }
            int failed = (int) TORQUE_FREE.invokeExact(RustTles.epochs(arena, List.of(start)), first, axes, (long) n, RustTles.epochs(arena, dates), out);
            return failed != 0 ? null : read(out, n);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Attitudes used from a date on, which is the first of the table for TabulatedProvider. */
    public record Table(AbsoluteDate start, List<TimeStampedAngularCoordinates> rows) { }

    /**
     * TabulatedProvider or, if {@code local} is a law of local axes, whose offset is not used, TabulatedLofOffset; several tables are used like
     * those of an AggregateBoundedAttitudeProvider. Not a number outside of a table.
     * @param states in GCRF, needed only for local axes
     */
    public static AngularCoordinates[] between(List<Table> tables, int samples, AngularDerivativesFilter filter, Law local, List<AbsoluteDate> dates, List<? extends PVCoordinates> states) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            List<Table> sorted = tables.stream().sorted(Comparator.comparing(Table::start)).toList();
            List<TimeStampedAngularCoordinates> rows = sorted.stream().flatMap(t -> t.rows.stream()).toList();
            MemorySegment motions = arena.allocate(80L * rows.size(), 8), in = arena.allocate(72L * n, 8), out = arena.allocate(80L * n, 8);
            for (int i = 0; i < rows.size(); i++) put(motions, 80L * i, rows.get(i));
            for (int i = 0; states != null && i < n; i++) put(in, 72L * i, states.get(i));
            MemorySegment axes = local == null ? MemorySegment.NULL : write(arena, List.of(local), 1, 0);
            int bad = (int) TABLES.invokeExact((long) sorted.size(), RustTles.epochs(arena, sorted.stream().map(Table::start).toList()),
                arena.allocateFrom(JAVA_LONG, sorted.stream().mapToLong(t -> t.rows.size()).toArray()), RustTles.epochs(arena, rows.stream().map(TimeStampedAngularCoordinates::getDate).toList()),
                motions, (long) samples, filter.getMaxOrder() + 1L, axes, (long) n, RustTles.epochs(arena, dates), in, out);
            if (bad != 0) throw new IllegalArgumentException("not a table to interpolate in");
            return read(out, n);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** What an axis of a satellite looks at, not a number if that is past the Earth, and the attitudes. */
    public record Sights(PVCoordinates[] targets, AngularCoordinates[] attitudes) { }

    /**
     * YawCompensation of a LofOffsetPointing or, if there is a phasing axis, YawSteering of it. Its attitude without these is that of the law of local axes.
     * @param states for each date the states 0.1 s earlier, then, and 0.1 s later, in GCRF
     * @param bodies the Sun, or null without phasing axis
     */
    public static Sights sights(RustContext c, Law local, Vector3D pointing, Vector3D phasing, double radius, double flattening, List<AbsoluteDate> dates,
        List<? extends List<? extends PVCoordinates>> states, List<? extends PVCoordinates> bodies) {
        int n = dates.size();
        if (local.kind != 1) throw new IllegalArgumentException("only for local axes");
        try (Arena arena = Arena.ofConfined()) {
            Law law = new Law(1, local.choice, local.start, local.motion, phasing == null ? new Vector3D[] {pointing} : new Vector3D[] {pointing, phasing}, 0);
            MemorySegment in = arena.allocate(288L * n, 8), points = arena.allocate(72L * n, 8), out = arena.allocate(80L * n, 8);
            for (int i = 0; i < n; i++) {
                for (int k = 0; k < 3; k++) put(in, 288L * i + 72L * k, states.get(i).get(k));
                if (bodies != null) put(in, 288L * i + 216, bodies.get(i));
            }
            int bad = (int) SIGHTS.invokeExact(c.handle, write(arena, List.of(law), radius, flattening), phasing == null ? 0 : 1, (long) n, RustTles.epochs(arena, dates), in, points, out);
            if (bad != 0) throw new IllegalArgumentException("unknown attitude law");
            PVCoordinates[] targets = new PVCoordinates[n];
            for (int i = 0; i < n; i++) {
                double[] v = points.asSlice(72L * i, 72).toArray(JAVA_DOUBLE);
                targets[i] = new PVCoordinates(new Vector3D(v[0], v[1], v[2]), new Vector3D(v[3], v[4], v[5]), new Vector3D(v[6], v[7], v[8]));
            }
            return new Sights(targets, read(out, n));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A switching condition; the laws are given by their place in the list. The detector must not depend on the attitude. */
    public record Switch(RustEvents.Detector detector, boolean onIncrease, boolean onDecrease, int past, int future, double duration, AngularDerivativesFilter filter) {
        /** One of AttitudesSwitcher, without a transition. All switches of a sequence must be of the same kind to give Orekit's results. */
        public static Switch atOnce(RustEvents.Detector detector, boolean onIncrease, boolean onDecrease, int past, int future) {
            return new Switch(detector, onIncrease, onDecrease, past, future, 0, AngularDerivativesFilter.USE_R);
        }
    }

    /**
     * AttitudesSequence, or AttitudesSwitcher if all switches are at once, for one satellite on a Keplerian orbit in GCRF, after its propagation from one date to another, possibly backward. Laws that need a body are not
     * a number. Null if the propagation fails.
     * @param first the law at the start, which is the first active one
     */
    public static AngularCoordinates[] sequence(RustEvents.Scene scene, RustEvents.Fleet satellite, AbsoluteDate from, AbsoluteDate to, List<Law> laws, int first, List<Switch> switches,
        List<AbsoluteDate> dates) {
        int n = dates.size();
        if (satellite.kind() != 2 || satellite.n() != 1) throw new IllegalArgumentException("only for one Keplerian orbit");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment changes = arena.allocate(32L * switches.size(), 8), out = arena.allocate(80L * n, 8);
            for (int i = 0; i < switches.size(); i++) {
                Switch s = switches.get(i);
                int[] v = {s.past, s.future, s.onIncrease ? 1 : 0, s.onDecrease ? 1 : 0, s.filter.getMaxOrder() + 1};
                MemorySegment.copy(v, 0, changes, JAVA_INT, 32L * i, 5);
                put(changes, 32L * i + 24, s.duration);
            }
            int bad = (int) SEQUENCE.invokeExact(scene.context().handle, RustEvents.watcher(arena, scene, switches.stream().map(Switch::detector).toList()), satellite.write(arena),
                RustTles.epochs(arena, List.of(from, to)), first, write(arena, laws, scene.earth().getEquatorialRadius(), scene.earth().getFlattening()), (long) laws.size(), changes, (long) n,
                RustTles.epochs(arena, dates), out);
            if (bad == 1) throw new IllegalArgumentException("these laws or detectors cannot be used here");
            return bad != 0 ? null : read(out, n);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static MemorySegment write(Arena arena, List<Law> laws, double radius, double flattening) {
        MemorySegment all = arena.allocate((long) SIZE * laws.size(), 8);
        for (int k = 0; k < laws.size(); k++) {
            Law law = laws.get(k);
            MemorySegment l = all.asSlice((long) SIZE * k, SIZE);
            l.set(JAVA_INT, 0, law.kind);
            for (int i = 0; i < 2; i++) l.set(JAVA_INT, 4 + 4 * i, law.choice[i]);
            MemorySegment.copy(RustTles.epochs(arena, List.of(law.start)), 0, l, 16, 16);
            put(l, 32, law.motion);
            put(l, 112, law.vectors);
            put(l, 184, law.rate, radius, flattening);
        }
        return all;
    }

    static AngularCoordinates[] read(MemorySegment out, int n) {
        AngularCoordinates[] result = new AngularCoordinates[n];
        for (int i = 0; i < n; i++) {
            double[] v = out.asSlice(80L * i, 80).toArray(JAVA_DOUBLE);
            result[i] = new AngularCoordinates(new Rotation(v[0], v[1], v[2], v[3], false), new Vector3D(v[4], v[5], v[6]), new Vector3D(v[7], v[8], v[9]));
        }
        return result;
    }

    private static void put(MemorySegment o, long at, AngularCoordinates a) {
        Rotation q = a.getRotation();
        put(o, at, q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3());
        put(o, at + 32, a.getRotationRate(), a.getRotationAcceleration());
    }

    private static void put(MemorySegment o, long at, PVCoordinates s) { put(o, at, s.getPosition(), s.getVelocity(), s.getAcceleration()); }

    private static void put(MemorySegment o, long at, double... values) { for (int i = 0; i < values.length; i++) o.set(JAVA_DOUBLE, at + 8L * i, values[i]); }

    private static void put(MemorySegment o, long at, Vector3D... vectors) {
        for (int i = 0; i < vectors.length; i++) put(o, at + 24L * i, vectors[i].getX(), vectors[i].getY(), vectors[i].getZ());
    }
}
