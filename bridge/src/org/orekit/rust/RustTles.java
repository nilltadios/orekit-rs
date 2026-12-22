package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** A batch of two-line elements propagated by Rust, with the same results as Orekit's TLEPropagator. */
public final class RustTles implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_tles_new", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_tles_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle RUN = Native.bind("orekit_rs_tles_propagate",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private final MemorySegment handle;
    private final int size;

    public RustTles(RustContext context, List<TLE> tles) {
        size = tles.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment text = arena.allocate(138L * size), bad = arena.allocate(JAVA_LONG);
            for (int i = 0; i < size; i++) {
                byte[] b = (tles.get(i).getLine1() + tles.get(i).getLine2()).getBytes(StandardCharsets.US_ASCII);
                if (b.length != 138) throw new IllegalArgumentException("TLE " + i + " does not have two 69-character lines");
                MemorySegment.copy(b, 0, text, JAVA_BYTE, 138L * i, 138);
            }
            handle = (MemorySegment) NEW.invokeExact(context.handle, (long) size, text, bad);
            if (handle.address() == 0) throw new IllegalArgumentException("cannot parse TLE " + bad.get(JAVA_LONG, 0));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    public static MemorySegment epochs(SegmentAllocator arena, List<AbsoluteDate> dates) {
        MemorySegment s = arena.allocate(JAVA_LONG, 2L * dates.size());
        for (int i = 0; i < dates.size(); i++) {
            s.setAtIndex(JAVA_LONG, 2L * i, dates.get(i).getSeconds());
            s.setAtIndex(JAVA_LONG, 2L * i + 1, dates.get(i).getAttoSeconds());
        }
        return s;
    }

    /** Fills out with x, y, z, vx, vy, vz per (TLE, date); returns how many points failed (they are NaN). */
    public long propagate(MemorySegment epochs, long dates, MemorySegment out, int threads) {
        if (out.byteSize() < 48L * size * dates || epochs.byteSize() < 16 * dates) throw new IllegalArgumentException("buffer too small");
        try { return (long) RUN.invokeExact(handle, dates, epochs, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
