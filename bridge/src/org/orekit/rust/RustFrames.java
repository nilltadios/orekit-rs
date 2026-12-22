package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;

/** Exact changes of frame, the same as {@code FramesFactory.getNonInterpolatingTransform}; ITRF uses IERS 2010. */
public final class RustFrames {
    /** Which change of frame; the order matches the Rust side. */
    public enum Change { GCRF_TO_ITRF, ITRF_TO_GCRF, TEME_TO_GCRF, TEME_TO_ITRF }

    private static final MethodHandle ROTATE = Native.bind("orekit_rs_transforms",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle STATES = Native.bind("orekit_rs_transform_states",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_INT));

    /** Writes q0..q3 and the angular velocity for each date (see {@link RustTles#epochs}). */
    public static void transforms(RustContext c, Change change, long n, MemorySegment epochs, MemorySegment out, int threads) {
        if (epochs.byteSize() < 16 * n || out.byteSize() < 56 * n) throw new IllegalArgumentException("buffer too small");
        try { int rc = (int) ROTATE.invokeExact(c.handle, change.ordinal(), n, epochs, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Converts states in place: {@code rows} rows (satellites) of {@code n} states, column i being for date i. */
    public static void transform(RustContext c, Change change, long n, MemorySegment epochs, long rows, MemorySegment states, int threads) {
        if (epochs.byteSize() < 16 * n || states.byteSize() < 48 * n * rows) throw new IllegalArgumentException("buffer too small");
        try { int rc = (int) STATES.invokeExact(c.handle, change.ordinal(), n, epochs, rows, states, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
