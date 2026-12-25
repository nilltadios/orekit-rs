package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.hipparchus.linear.*;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;
import static org.orekit.rust.RustFrameTree.call;

/**
 * The frames that CCSDS messages name, as frames of a tree, and what the messages give in them. What Orekit refuses throws an
 * {@code IllegalArgumentException} with the reason. Tree, context and ephemeris must stay open as long as this.
 */
public final class RustNames implements AutoCloseable {
    /** Kinds of frames that a name may mean, to be added. */
    public static final int CELESTIAL = 1, ORBITAL = 2, SPACECRAFT = 4;
    /** Parts of a message that name a frame, see {@link #frame(RustCcsds, Part, int, int)}. */
    public enum Part { STATES, COVARIANCE, ATTITUDE, MANEUVER, SIZE }
    /** What an ephemeris can give; the orbit is in the inertial frame above that of the segment. */
    public enum Wanted { STATE, POSITION, VELOCITY, ORBIT }
    private static final int ROOM = 400;

    private static final MethodHandle NEW = Native.bind("orekit_rs_names_new", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_names_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle FRAME = Native.bind("orekit_rs_names_frame", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, JAVA_INT));
    private static final MethodHandle TEXT = Native.bind("orekit_rs_names_text", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_LONG));
    private static final MethodHandle TRANSFORM = Native.bind("orekit_rs_names_transform", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle MESSAGE = Native.bind("orekit_rs_names_message", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, JAVA_LONG));
    private static final MethodHandle COVARIANCE = Native.bind("orekit_rs_names_covariance",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle COVARIANCES = Native.bind("orekit_rs_tree_covariances",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle ORBIT = Native.bind("orekit_rs_names_orbit", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS));
    private static final MethodHandle ATTITUDES = Native.bind("orekit_rs_names_attitudes",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_names_states",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));

    /** An orbit and the number of its frame. */
    public record Placed(RustInterpolation.Row orbit, int frame) { }

    /** Covariances and whether they are Cartesian; NaN where Orekit throws. */
    public record Converted(RealMatrix[] covariances, boolean cartesian) { }

    private final RustFrameTree tree;
    private final MemorySegment handle;

    /** Context and ephemeris can be null; frames that need them are then refused. */
    public RustNames(RustFrameTree tree, RustContext context, RustEphemeris ephemeris) {
        this.tree = tree;
        MemorySegment data = context == null ? MemorySegment.NULL : context.handle, bodies = ephemeris == null ? MemorySegment.NULL : ephemeris.handle;
        handle = call(arena -> (MemorySegment) NEW.invokeExact(data, bodies));
    }

    /** The frame of a name; null for none. */
    public int frame(String name, int allowed) { return frame(false, null, name, allowed); }

    /** The frame of a name around a center. */
    public int frame(String center, String name, int allowed) { return frame(true, center, name, allowed); }

    private int frame(boolean around, String center, String name, int allowed) {
        return tree.checked(call(arena -> {
            MemorySegment c = text(arena, center), n = text(arena, name);
            return (int) FRAME.invokeExact(handle, tree.handle, around ? 1 : 0, c, c.byteSize() - 1, n, n.byteSize() - 1, allowed);
        }));
    }

    private static MemorySegment text(Arena arena, String s) { return arena.allocateFrom(s == null ? "" : s); }

    /** The name of a frame for messages, or null. */
    public String name(int frame) { return text(frame, 0); }

    /** The name of its center for messages. */
    public String center(int frame) { return text(frame, 1); }

    private String text(int frame, int what) {
        return call(arena -> {
            MemorySegment out = arena.allocate(ROOM);
            long n = (long) TEXT.invokeExact(handle, tree.handle, frame, what, out, out.byteSize());
            return n < 0 ? null : new String(out.asSlice(0, Math.min(n, ROOM)).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
        });
    }

    /** The change between two frames of a message, over an inertial one in which {@code state} is given. */
    public double[] transform(String from, String to, int pivot, AbsoluteDate date, PVCoordinates state) {
        return call(arena -> {
            MemorySegment f = text(arena, from), t = text(arena, to), out = arena.allocate(JAVA_DOUBLE, RustFrameTree.SIZE);
            tree.checked((int) TRANSFORM.invokeExact(handle, tree.handle, f, f.byteSize() - 1, t, t.byteSize() - 1, pivot, RustTles.epochs(arena, List.of(date)), states(arena, List.of(state)), out));
            return out.toArray(JAVA_DOUBLE);
        });
    }

    static MemorySegment states(Arena arena, List<? extends PVCoordinates> states) {
        MemorySegment s = arena.allocate(JAVA_DOUBLE, 9L * states.size());
        for (int i = 0; i < states.size(); i++) MemorySegment.copy(RustInterpolation.array(states.get(i)), 0, s, JAVA_DOUBLE, 72L * i, 9);
        return s;
    }

    /** The frame of a part of a message; {@code j} counts the covariances of a segment of an OEM. */
    public int frame(RustCcsds message, Part part, int i, int j) {
        return tree.checked(call(arena -> (int) MESSAGE.invokeExact(handle, tree.handle, message.handle(), part.ordinal(), (long) i, (long) j)));
    }

    /**
     * A covariance of an OPM, OMM or OEM in another frame.
     * @param orbit the orbit at the date, in the frame {@code home}
     * @param to about what it shall be; its frame, if that is no local orbital one, is {@code frame}
     */
    public double[] covariance(RustCcsds message, int i, int j, AbsoluteDate date, RustInterpolation.Row orbit, int home, Representation to, int frame) {
        return call(arena -> {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 36);
            tree.checked((int) COVARIANCE.invokeExact(handle, tree.handle, message.handle(), (long) i, (long) j, RustTles.epochs(arena, List.of(date)), RustInterpolation.write(arena, List.of(orbit)), home, frame,
                to.write(arena), out));
            return out.toArray(JAVA_DOUBLE);
        });
    }

    /** As {@code StateCovariance.changeCovarianceFrame}, for many; the frames of {@code from} and {@code to} count only where these are no local orbital ones. */
    public static Converted covariances(RustFrameTree tree, List<AbsoluteDate> dates, List<RustInterpolation.Row> orbits, int home, Representation from, int fromFrame, Representation to, int toFrame,
        RealMatrix[] covariances) {
        return call(arena -> {
            MemorySegment all = RustCovariance.write(arena, covariances), cartesian = arena.allocate(JAVA_INT);
            tree.checked((int) COVARIANCES.invokeExact(tree.handle, (long) dates.size(), RustTles.epochs(arena, dates), RustInterpolation.write(arena, orbits), home, fromFrame, from.write(arena), toFrame,
                to.write(arena), all, cartesian));
            RealMatrix[] out = new RealMatrix[covariances.length];
            for (int i = 0; i < out.length; i++) {
                out[i] = new Array2DRowRealMatrix(6, 6);
                for (int k = 0; k < 36; k++) out[i].setEntry(k / 6, k % 6, all.getAtIndex(JAVA_DOUBLE, 36L * i + k));
            }
            return new Converted(out, cartesian.get(JAVA_INT, 0) != 0);
        });
    }

    /** The orbit of a segment of an OPM or OMM, as {@code generateKeplerianOrbit} or {@code generateCartesianOrbit} make it. */
    public Placed orbit(RustCcsds message, int i, boolean cartesian) {
        return call(arena -> {
            MemorySegment row = arena.allocate(RustInterpolation.ROW, 8);
            int frame = tree.checked((int) ORBIT.invokeExact(handle, tree.handle, message.handle(), (long) i, cartesian ? 1 : 0, row));
            return new Placed(RustInterpolation.read(row, 1)[0], frame);
        });
    }

    /**
     * Attitudes in a frame of the tree, of a satellite or with {@code part >= 0} from one block of a message; NaN outside of the data.
     * @param states motion of the satellite in this frame at the dates
     */
    public double[][] attitudes(RustCcsds message, int part, String satellite, int to, List<AbsoluteDate> dates, List<? extends PVCoordinates> states) {
        return call(arena -> {
            MemorySegment id = text(arena, satellite), out = arena.allocate(JAVA_DOUBLE, 10L * dates.size());
            tree.checked((int) ATTITUDES.invokeExact(handle, tree.handle, message.handle(), part, id, id.byteSize() - 1, to, (long) dates.size(), RustTles.epochs(arena, dates), states(arena, states), out));
            return rows(out, dates.size(), 10);
        });
    }

    /** States of a satellite of an OEM, or with {@code alone} of one segment, in a frame of the tree; NaN outside of the data and for what is not wanted. */
    public double[][] states(RustCcsds message, boolean alone, int i, double mu, int to, Wanted what, List<AbsoluteDate> dates) { return states(message, alone, i, mu, Double.NaN, Double.NaN, to, what, dates); }

    /** The same also for an OCM and its trajectories, whose geodetic coordinates need the size of the body. */
    public double[][] states(RustCcsds message, boolean alone, int i, double mu, double radius, double flattening, int to, Wanted what, List<AbsoluteDate> dates) {
        return call(arena -> {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 9L * dates.size());
            tree.checked((int) STATES.invokeExact(handle, tree.handle, message.handle(), alone ? 1 : 0, (long) i, mu, radius, flattening, to, what.ordinal(), (long) dates.size(), RustTles.epochs(arena, dates), out));
            return rows(out, dates.size(), 9);
        });
    }

    static double[][] rows(MemorySegment s, int n, int width) {
        double[][] rows = new double[n][];
        for (int i = 0; i < n; i++) rows[i] = s.asSlice(8L * width * i, 8L * width).toArray(JAVA_DOUBLE);
        return rows;
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
}
