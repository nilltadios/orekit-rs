package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;

/** Subframes of GPS satellites on L1 C/A read in Rust, with the values of {@code org.orekit.gnss.rflink.gps.SubFrame}. */
public final class RustGpsSubFrames {
    private static final MethodHandle READ = Native.bind("orekit_rs_gps_subframe", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    /** The longest one has 45 numbers after the first 8. */
    private static final int ROOM = 53;

    private RustGpsSubFrames() { }

    /** A subframe that cannot be read; its message is the text of the error. */
    public static final class SubFrameException extends Exception {
        private static final long serialVersionUID = 1L;
        /** The name of the error, as {@link RustErrors.Error#name}. */
        public final String reason;
        SubFrameException(RustErrors.Error error) { super(error.text()); reason = error.name(); }
    }

    /** Reads 300 bits. The values are in the order given in {@code src/gnss/subframe.rs}: the first 8 are the same for all, number 5 is that of the subframe. */
    public static double[] read(byte[] bits) throws SubFrameException {
        long n;
        double[] values;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, ROOM);
            n = (long) READ.invokeExact(arena.allocateFrom(JAVA_BYTE, bits), (long) bits.length, out);
            values = n < 0 ? null : out.asSlice(0, 8 * n).toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (n < 0) throw new SubFrameException(RustErrors.last(null, ""));
        return values;
    }
}
