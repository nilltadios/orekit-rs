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

        /** The counterpart of FixedRate, or of FrameAlignedProvider without rate. */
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
            MemorySegment l = arena.allocate(SIZE, 8), at = RustTles.epochs(arena, dates), in = arena.allocate(144L * n, 8), out = arena.allocate(80L * n, 8);
            l.set(JAVA_INT, 0, law.kind);
            for (int i = 0; i < 2; i++) l.set(JAVA_INT, 4 + 4 * i, law.choice[i]);
            MemorySegment.copy(RustTles.epochs(arena, List.of(law.start)), 0, l, 16, 16);
            Rotation q = law.motion.getRotation();
            put(l, 32, q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3());
            put(l, 64, law.motion.getRotationRate(), law.motion.getRotationAcceleration());
            put(l, 112, law.vectors);
            put(l, 184, law.rate, radius, flattening);
            for (int i = 0; i < n; i++) {
                PVCoordinates s = states.get(i), b = bodies == null ? PVCoordinates.ZERO : bodies.get(i);
                put(in, 144L * i, s.getPosition(), s.getVelocity(), s.getAcceleration(), b.getPosition(), b.getVelocity(), b.getAcceleration());
            }
            if ((int) MOTIONS.invokeExact(c.handle, l, (long) n, at, in, out) != 0) throw new IllegalArgumentException("unknown attitude law");
            AngularCoordinates[] result = new AngularCoordinates[n];
            for (int i = 0; i < n; i++) {
                double[] v = out.asSlice(80L * i, 80).toArray(JAVA_DOUBLE);
                result[i] = new AngularCoordinates(new Rotation(v[0], v[1], v[2], v[3], false), new Vector3D(v[4], v[5], v[6]), new Vector3D(v[7], v[8], v[9]));
            }
            return result;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static void put(MemorySegment o, long at, double... values) { for (int i = 0; i < values.length; i++) o.set(JAVA_DOUBLE, at + 8L * i, values[i]); }

    private static void put(MemorySegment o, long at, Vector3D... vectors) {
        for (int i = 0; i < vectors.length; i++) put(o, at + 24L * i, vectors[i].getX(), vectors[i].getY(), vectors[i].getZ());
    }
}
