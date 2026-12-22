package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;

/** Exact GCRF/ITRF transforms, the same as {@code FramesFactory.getNonInterpolatingTransform} with IERS 2010. */
public final class RustFrames {
    private static final MethodHandle ROTATE = Native.bind("orekit_rs_gcrf_to_itrf",
        FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle STATES = Native.bind("orekit_rs_transform_states",
        FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));

    /** Writes q0..q3 and the angular velocity for each date (see {@link RustTles#epochs}). */
    public static void gcrfToItrf(RustContext c, long n, MemorySegment epochs, MemorySegment out, int threads) {
        if (epochs.byteSize() < 16 * n || out.byteSize() < 56 * n) throw new IllegalArgumentException("buffer too small");
        try { ROTATE.invokeExact(c.handle, n, epochs, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Converts states in place, one per date. */
    public static void transform(RustContext c, long n, MemorySegment epochs, MemorySegment states, boolean itrfToGcrf) {
        if (epochs.byteSize() < 16 * n || states.byteSize() < 48 * n) throw new IllegalArgumentException("buffer too small");
        try { STATES.invokeExact(c.handle, n, epochs, states, itrfToGcrf ? 1 : 0); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
