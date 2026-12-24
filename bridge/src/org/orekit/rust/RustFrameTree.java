package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.orekit.frames.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.IERSConventions;

import static java.lang.foreign.ValueLayout.*;

/**
 * A tree of frames in Rust, the counterpart of {@code Frame}. Frames are numbers, {@value #GCRF} is the root. The contexts and ephemerides
 * must stay open as long as the tree. One thread at a time may add frames; then many may ask for transforms.
 */
public final class RustFrameTree implements AutoCloseable {
    public static final int GCRF = 0;
    /** Numbers of a change of frame: quaternion, angular velocity and acceleration, translation, its velocity and acceleration. */
    public static final int SIZE = 19;
    private static final int ROOM = 400;

    /** What there is to know about a frame; the parent of the root is -1. */
    public record About(String name, int parent, boolean inertial, int depth) { }

    private static final MethodHandle NEW = Native.bind("orekit_rs_tree_new", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_tree_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle EARTH = Native.bind("orekit_rs_tree_earth", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle UNCORRECTED = Native.bind("orekit_rs_tree_uncorrected", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT));
    private static final MethodHandle BODY = Native.bind("orekit_rs_tree_body", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle HANG = Native.bind("orekit_rs_tree_hang", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle ABOUT = Native.bind("orekit_rs_tree_about", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle ANCESTOR = Native.bind("orekit_rs_tree_ancestor", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG));
    private static final MethodHandle COMMON = Native.bind("orekit_rs_tree_common", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS));
    private static final MethodHandle ERROR = Native.bind("orekit_rs_tree_error", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle TRANSFORMS = Native.bind("orekit_rs_tree_transforms", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));

    final MemorySegment handle;

    /** A tree with the root only; the leap seconds of the context serve the frames without Earth orientation data. */
    public RustFrameTree(RustContext context) {
        try { handle = (MemorySegment) NEW.invokeExact(context.handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    interface Call<T> { T run(Arena arena) throws Throwable; }

    static <T> T call(Call<T> call) {
        try (Arena arena = Arena.ofConfined()) { return call.run(arena); }
        catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static int known(int frame) { if (frame < 0) throw new IllegalArgumentException("unknown frame"); return frame; }

    /** The number of a frame, or an exception with the text of the error. */
    int checked(int frame) {
        if (frame >= 0) return frame;
        throw new IllegalArgumentException(RustFrameTree.<String>call(arena -> {
            MemorySegment text = arena.allocate(ROOM);
            long n = (long) ERROR.invokeExact(handle, text, text.byteSize());
            return new String(text.asSlice(0, Math.min(n, ROOM)).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
        }));
    }

    /** A frame of the Earth with the conventions and data of a context, by the ordinal of {@link RustEarthFrames.Name} or the year of an ITRF realization. */
    public int earth(RustContext context, int frame) { return call(arena -> known((int) EARTH.invokeExact(handle, context.handle, frame))); }

    /** The same without corrections. */
    public int uncorrected(IERSConventions c, int frame) { return call(arena -> known((int) UNCORRECTED.invokeExact(handle, Integer.parseInt(c.name().substring(5)), frame))); }

    public int teme() { return call(arena -> known((int) UNCORRECTED.invokeExact(handle, 0, 0))); }

    /** A frame of a body; those at Lagrange points stand still. */
    public int body(RustEphemeris ephemeris, BodyFrame frame) { return call(arena -> known((int) BODY.invokeExact(handle, ephemeris.handle, frame.write(arena)))); }

    /** Hangs a frame below another one. */
    public int fixed(int parent, Transform change, String name, boolean inertial) { return hang(parent, null, name, inertial, change); }

    /**
     * Hangs a frame below another one that moves with constant accelerations from the given date.
     * @param changes the change at this date, or three for transforms, kinematic transforms and static ones
     */
    public int moving(int parent, AbsoluteDate from, String name, boolean inertial, Transform... changes) { return hang(parent, from, name, inertial, changes); }

    private int hang(int parent, AbsoluteDate from, String name, boolean inertial, Transform... changes) {
        return call(arena -> {
            MemorySegment text = arena.allocateFrom(name), date = from == null ? MemorySegment.NULL : RustTles.epochs(arena, List.of(from));
            return (int) HANG.invokeExact(handle, parent, text, text.byteSize() - 1, inertial ? 1 : 0, date, changes.length, flat(arena, changes));
        });
    }

    static MemorySegment flat(Arena arena, Transform... changes) {
        MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) SIZE * changes.length);
        for (int i = 0; i < changes.length; i++) MemorySegment.copy(flat(changes[i]), 0, out, JAVA_DOUBLE, 8L * SIZE * i, SIZE);
        return out;
    }

    static double[] flat(Transform t) {
        return BodyFramesParity.join(t.getRotation(), t.getRotationRate(), t.getRotationAcceleration(), t.getTranslation(), t.getVelocity(), t.getAcceleration());
    }

    public About about(int frame) {
        return call(arena -> {
            MemorySegment about = arena.allocate(JAVA_INT, 3), name = arena.allocate(ROOM);
            int parent = (int) ABOUT.invokeExact(handle, frame, about, name, name.byteSize());
            return new About(new String(name.asSlice(0, about.getAtIndex(JAVA_INT, 2)).toArray(JAVA_BYTE), StandardCharsets.UTF_8), parent, about.getAtIndex(JAVA_INT, 0) != 0, about.getAtIndex(JAVA_INT, 1));
        });
    }

    /** @throws IllegalArgumentException if the frame is not that deep */
    public int ancestor(int frame, int levels) { return checked(call(arena -> (int) ANCESTOR.invokeExact(handle, frame, (long) levels))); }

    /** The nearest frame above both. */
    public int common(int a, int b) { return call(arena -> (int) COMMON.invokeExact(handle, a, b, arena.allocate(JAVA_INT))); }

    public boolean isChildOf(int frame, int other) {
        return call(arena -> { MemorySegment below = arena.allocate(JAVA_INT); int common = (int) COMMON.invokeExact(handle, frame, other, below); return below.get(JAVA_INT, 0) != 0; });
    }

    /** Changes of frame at some dates, {@value #SIZE} numbers each. */
    public double[][] transforms(Detail detail, int from, int to, List<AbsoluteDate> dates) {
        return call(arena -> {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) SIZE * dates.size());
            TRANSFORMS.invokeExact(handle, detail.ordinal(), from, to, (long) dates.size(), RustTles.epochs(arena, dates), out);
            double[][] rows = new double[dates.size()][];
            for (int i = 0; i < rows.length; i++) rows[i] = out.asSlice(8L * SIZE * i, 8L * SIZE).toArray(JAVA_DOUBLE);
            return rows;
        });
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
}
