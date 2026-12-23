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

    public enum Reason { END, PARITY, INVALID }

    public static final class SubFrameException extends Exception {
        private static final long serialVersionUID = 1L;
        public final Reason reason;
        /** The word with a wrong parity from 1, or the preamble or number that is none. */
        public final int value;
        SubFrameException(Reason reason, int value) { super(reason + " " + value); this.reason = reason; this.value = value; }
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
        if (n <= -2000) throw new SubFrameException(Reason.INVALID, (int) (-2000 - n));
        if (n <= -1000) throw new SubFrameException(Reason.PARITY, (int) (-1000 - n));
        if (n < 0) throw new SubFrameException(Reason.END, 0);
        return values;
    }
}
