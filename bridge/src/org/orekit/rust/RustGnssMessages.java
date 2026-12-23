package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import org.orekit.time.DateComponents;

import static java.lang.foreign.ValueLayout.*;

/** Messages of receivers and correction services read in Rust, with the contents that {@code RtcmMessagesParser} and {@code IgsSsrMessagesParser} find. */
public final class RustGnssMessages {
    private static final MethodHandle READ = Native.bind("orekit_rs_gnss_message",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    /** Enough for any message. */
    private static final int ROOM = 1 << 15;

    private RustGnssMessages() { }

    /** Why a message cannot be read, in the order of the Rust side. */
    public enum Reason { END, UNKNOWN, TOO_MANY_SIGNALS, NO_ROLLOVER_REFERENCE }

    public static final class MessageException extends Exception {
        private static final long serialVersionUID = 1L;
        public final Reason reason;
        MessageException(Reason reason) { super(reason.toString()); this.reason = reason; }
    }

    /**
     * A message.
     * @param values its number and contents in the order given in {@code src/ffi/gnss_messages.rs}, not a number where it says that there are no data
     * @param orbit for {@link RustGnss#states} or {@link RustGnss#glonass}; null if it is not an ephemeris
     */
    public record Message(double[] values, MemorySegment orbit) {
        public int number() { return (int) values[0]; }
    }

    /**
     * Reads a message without its frame (preamble, length, checksum).
     * @param igs whether it is one of the IGS (4076) and not of RTCM itself
     * @param rollover as in {@link RustGnss}
     */
    public static Message read(RustContext context, SegmentAllocator memory, boolean igs, byte[] message, DateComponents rollover) throws MessageException {
        double[] values;
        long n;
        MemorySegment broadcast = memory.allocate(RustGnss.BROADCAST, 8), state = memory.allocate(RustGnss.STATE, 8);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, ROOM);
            n = (long) READ.invokeExact(context.handle, igs ? 1 : 0, arena.allocateFrom(JAVA_BYTE, message), (long) message.length,
                rollover == null ? Integer.MIN_VALUE : rollover.getJ2000Day(), broadcast, state, out, (long) ROOM);
            values = n < 0 ? null : out.asSlice(0, 8 * n).toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (n < 0) throw new MessageException(Reason.values()[(int) (-1 - n)]);
        int number = (int) values[0];
        return new Message(values, igs ? null : number == 1020 ? state : number == 1019 || number >= 1042 && number <= 1046 ? broadcast : null);
    }
}
