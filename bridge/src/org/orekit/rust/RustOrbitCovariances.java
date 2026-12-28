package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.*;
import org.orekit.orbits.*;
import org.orekit.rust.RustBodyFrames.Reference;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Covariances of orbits in the frames of a tree, as {@code StateCovariance} has them. */
public final class RustOrbitCovariances {
    private static final MethodHandle CHANGE = Native.bind("orekit_rs_orbit_covariances", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_DOUBLE,
        ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATED = Native.bind("orekit_rs_propagated_covariances", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS,
        JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle BETWEEN = Native.bind("orekit_rs_between_covariances", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_INT,
        ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FOLLOW = Native.bind("orekit_rs_follow_covariances", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private RustOrbitCovariances() { }

    /** A local orbital frame that is no {@code LOFType}. */
    public sealed interface Other { }

    /** The frame of the plane of an encounter with something: {@code DefaultEncounterLOF}, or {@code ValsecchiEncounterFrame}. */
    public record Encounter(boolean valsecchi, PVCoordinates other) implements Other { }

    /** {@code LocalMagneticFieldFrame} with two frames of the tree. */
    public record Magnetic(RustMagneticField field, Reference side, int inertial, int ground) implements Other { }

    /** What a covariance is about: {@code kind}, in this frame of the tree if it is no local orbital frame, or, if that is not null, position and velocity in another local frame. */
    public record About(Representation kind, int frame, Other other) {
        static final long SIZE = 96;

        MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(SIZE, 8);
            MemorySegment.copy(kind.write(arena), 0, s, 0, 24);
            s.set(JAVA_INT, 24, frame);
            switch (other) {
                case null -> { }
                case Encounter e -> {
                    s.set(JAVA_INT, 28, e.valsecchi ? 2 : 1);
                    for (int i = 0; i < 6; i++) s.set(JAVA_DOUBLE, 32 + 8 * i, (i < 3 ? e.other.getPosition() : e.other.getVelocity()).toArray()[i % 3]);
                }
                case Magnetic m -> {
                    s.set(JAVA_INT, 28, 3 + m.side.ordinal());
                    s.set(ADDRESS, 80, m.field.handle);
                    s.set(JAVA_INT, 88, m.inertial);
                    s.set(JAVA_INT, 92, m.ground);
                }
            }
            return s;
        }
    }

    /** A covariance, not numbers where Orekit throws, and the variables that it is about, none in a local orbital frame. */
    public record Changed(RealMatrix covariance, OrbitParamsType type, PositionAngleType angle, int frame) {
        static Changed read(MemorySegment matrices, MemorySegment kinds, int i) {
            RealMatrix m = new Array2DRowRealMatrix(6, 6);
            for (int k = 0; k < 36; k++) m.setEntry(k / 6, k % 6, matrices.getAtIndex(JAVA_DOUBLE, 36L * i + k));
            int set = kinds.getAtIndex(JAVA_INT, 3L * i), angle = kinds.getAtIndex(JAVA_INT, 3L * i + 1), frame = kinds.getAtIndex(JAVA_INT, 3L * i + 2);
            return new Changed(m, set < 0 ? null : RustCovariance.SETS[set], set <= 0 ? null : RustCovariance.ANGLES[angle], frame);
        }
    }

    /** As {@code changeCovarianceFrame}, for many covariances with their orbits in the frame {@code home}. Two local orbital frames that are no {@code LOFType} count as one only if {@code from == to}. */
    public static Changed[] inFrame(RustFrameTree tree, List<AbsoluteDate> dates, List<Row> orbits, int home, About from, About to, RealMatrix[] covariances) {
        return change(tree, dates, orbits, home, 0, 0, from, to, covariances);
    }

    /** As {@code changeCovarianceType}; of {@code to} only the variables count. */
    public static Changed[] ofType(RustFrameTree tree, List<AbsoluteDate> dates, List<Row> orbits, int home, About from, About to, RealMatrix[] covariances) {
        return change(tree, dates, orbits, home, 1, 0, from, to, covariances);
    }

    /** As {@code shiftedBy}. */
    public static Changed[] shifted(RustFrameTree tree, List<AbsoluteDate> dates, List<Row> orbits, int home, About about, double dt, RealMatrix[] covariances) {
        return change(tree, dates, orbits, home, 2, dt, about, about, covariances);
    }

    private static Changed[] change(RustFrameTree tree, List<AbsoluteDate> dates, List<Row> orbits, int home, int what, double dt, About from, About to, RealMatrix[] covariances) {
        int n = dates.size();
        return RustFrameTree.call(arena -> {
            MemorySegment all = RustCovariance.write(arena, covariances), kinds = arena.allocate(JAVA_INT, 3L * n), given = from.write(arena), wanted = from == to ? given : to.write(arena);
            int code = (int) CHANGE.invokeExact(tree.handle, (long) n, RustTles.epochs(arena, dates), RustInterpolation.write(arena, orbits), home, what, dt, given, wanted, all, kinds);
            if (code != 0) throw new IllegalArgumentException("unknown frame");
            Changed[] out = new Changed[n];
            for (int i = 0; i < n; i++) out[i] = Changed.read(all, kinds, i);
            return out;
        });
    }

    /**
     * As {@code StateCovarianceMatrixProvider.getStateCovariance}, for a propagation in the frame {@code frame} that starts at {@code date} with {@code start} and a covariance there.
     * @param type variables of the state transition matrices, and their kind of angle
     * @param transitions these matrices, from the start to each of the dates
     */
    public static Changed[] propagated(RustFrameTree tree, int frame, AbsoluteDate date, Row start, OrbitParamsType type, PositionAngleType angle, About about, RealMatrix covariance, List<AbsoluteDate> dates,
            List<Row> orbits, RealMatrix[] transitions) {
        int n = dates.size();
        return RustFrameTree.call(arena -> {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 36L * n), kinds = arena.allocate(JAVA_INT, 3L * n);
            int code = (int) PROPAGATED.invokeExact(tree.handle, frame, RustTles.epochs(arena, List.of(date)), RustInterpolation.write(arena, List.of(start)), List.of(RustCovariance.SETS).indexOf(type),
                List.of(RustCovariance.ANGLES).indexOf(angle), about.write(arena), RustCovariance.write(arena, new RealMatrix[] {covariance}), (long) n, RustTles.epochs(arena, dates),
                RustInterpolation.write(arena, orbits), RustCovariance.write(arena, transitions), out, kinds);
            if (code != 0) throw new IllegalArgumentException("unknown frame");
            Changed[] all = new Changed[n];
            for (int i = 0; i < n; i++) all[i] = Changed.read(out, kinds, i);
            return all;
        });
    }

    /** Orbit and covariance at a date; the orbit has no type and the covariance is not a number where Orekit throws. */
    public record Uncertain(Row orbit, Changed covariance) { }

    /**
     * Interpolates between orbits in the frame {@code frame} and covariances about {@code from}, as {@link RustInterpolation#covariances} does.
     * @param orbitsIn output frame of the interpolator of the orbits
     * @param to about what the results are
     */
    public static Uncertain[] between(RustFrameTree tree, List<AbsoluteDate> dates, List<Row> orbits, int frame, RealMatrix[] covariances, About from, int orbitsIn, About to, int step,
            RustInterpolation.Use nodes, RustInterpolation.Use path, List<AbsoluteDate> at) {
        int n = dates.size(), m = at.size();
        return RustFrameTree.call(arena -> {
            MemorySegment rows = arena.allocate(RustInterpolation.ROW * m, 8), out = arena.allocate(JAVA_DOUBLE, 36L * m), kinds = arena.allocate(JAVA_INT, 3L * m);
            int code = (int) BETWEEN.invokeExact(tree.handle, (long) n, RustTles.epochs(arena, dates), RustInterpolation.write(arena, orbits), frame, RustCovariance.write(arena, covariances), from.write(arena), orbitsIn,
                to.write(arena), step, RustInterpolation.write(arena, nodes), RustInterpolation.write(arena, path), (long) m, RustTles.epochs(arena, at), rows, out, kinds);
            if (code != 0) throw new IllegalArgumentException("orbits that Orekit refuses, or an unknown frame or method");
            Row[] found = RustInterpolation.read(rows, m);
            Uncertain[] all = new Uncertain[m];
            for (int i = 0; i < m; i++) all[i] = new Uncertain(found[i], Changed.read(out, kinds, i));
            return all;
        });
    }

    /** As {@link RustInterpolation#map} for orbits that are each given in a frame, {@code frames}. Covariances that are not in a local orbital frame are in that of their orbit, but for the first. */
    public static Changed[] follow(RustFrameTree tree, List<AbsoluteDate> dates, List<Row> orbits, int[] frames, RealMatrix covariance, About about) {
        int n = dates.size();
        return RustFrameTree.call(arena -> {
            MemorySegment all = arena.allocate(JAVA_DOUBLE, 36L * n), kinds = arena.allocate(JAVA_INT, 3L * n);
            MemorySegment.copy(RustCovariance.write(arena, new RealMatrix[] {covariance}), 0, all, 0, 288);
            long known = (long) FOLLOW.invokeExact(tree.handle, (long) n, RustTles.epochs(arena, dates), RustInterpolation.write(arena, orbits), arena.allocateFrom(JAVA_INT, frames), about.write(arena), all, kinds);
            if (known < 0) throw new IllegalArgumentException("orbits that Orekit refuses, or an unknown frame");
            Changed[] out = new Changed[n];
            for (int i = 0; i < n; i++) out[i] = Changed.read(all, kinds, i);
            return out;
        });
    }
}
