package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Files with GNSS observations and what goes with them, read in Rust with the results of {@code RinexObservationParser} and
 * {@code HatanakaCompressFilter}.
 */
public final class RustGnssFiles implements AutoCloseable {
    /** Kinds of files, in the order of the Rust side. Observations can be plain or Hatanaka compressed. */
    public enum Kind { OBSERVATIONS }

    /**
     * Tables of observation files. {@code EPOCHS} has 32 bytes for each epoch: date (seconds and attoseconds since 2000-01-01T12:00:00 TAI, longs),
     * receiver clock offset (double), first row (int) and flag (byte). {@code EVENTS} has line, flag and number of lines (ints). {@code SATELLITES}
     * has the letter of the system (byte) and the number (short, at byte 2) for each row, that is for one satellite at one epoch. {@code STARTS}
     * says where the values of a row start (ints, one more than rows). {@code VALUES} are doubles; {@code FLAGS} bytes with 16 times the loss of
     * lock indicator plus the signal strength.
     */
    public enum Observations { EPOCHS, EVENTS, SATELLITES, STARTS, VALUES, FLAGS }

    private static final MethodHandle READ = Native.bind("orekit_rs_gnss_file_read",
        FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle FREE = Native.bind("orekit_rs_gnss_file_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle DESCRIBE = Native.bind("orekit_rs_gnss_file_describe", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle TABLE = Native.bind("orekit_rs_gnss_file_table", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle HATANAKA = Native.bind("orekit_rs_hatanaka", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));

    private final Arena arena = Arena.ofShared();
    final MemorySegment handle;

    public RustGnssFiles(RustContext context, Kind kind, byte[] file) throws IOException {
        String reason = null;
        try (Arena local = Arena.ofConfined()) {
            MemorySegment text = local.allocate(400);
            handle = (MemorySegment) READ.invokeExact(context.handle, kind.ordinal(), local.allocateFrom(JAVA_BYTE, file), (long) file.length, text, text.byteSize());
            if (handle.address() == 0) reason = text.getString(0, StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (reason != null) { arena.close(); throw new IOException(reason); }
    }

    /** Frees the file; tables taken from it cannot be used any more. */
    @Override public void close() {
        if (!arena.scope().isAlive()) return;
        arena.close();
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A table in place, without a copy. */
    public MemorySegment table(Enum<?> table) {
        try (Arena local = Arena.ofConfined()) {
            MemorySegment size = local.allocate(JAVA_LONG);
            MemorySegment start = (MemorySegment) TABLE.invokeExact(handle, table.ordinal(), size);
            return start.reinterpret(size.get(JAVA_LONG, 0), arena, null).asReadOnly();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Everything that is not in tables, such as the header: the name of each item and its fields. Numbers can be read with
     * {@link Double#parseDouble}; dates take two fields, seconds and attoseconds since 2000-01-01T12:00:00 TAI.
     */
    public List<List<String>> records() {
        try (Arena local = Arena.ofConfined()) {
            long n = (long) DESCRIBE.invokeExact(handle, MemorySegment.NULL, 0L);
            MemorySegment text = local.allocate(n);
            n = (long) DESCRIBE.invokeExact(handle, text, n);
            return new String(text.toArray(JAVA_BYTE), StandardCharsets.UTF_8).lines().map(line -> Arrays.stream(line.split("\t", -1)).map(RustGnssFiles::unescape).toList()).toList();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static String unescape(String s) {
        if (s.indexOf('\\') < 0) return s;
        StringBuilder out = new StringBuilder();
        for (int i = 0; i < s.length(); i++) out.append(s.charAt(i) != '\\' ? s.charAt(i) : switch (s.charAt(++i)) { case 't' -> '\t'; case 'n' -> '\n'; default -> s.charAt(i); });
        return out.toString();
    }

    /** The plain text of a Hatanaka compressed observation file. */
    public static byte[] uncompress(byte[] file) throws IOException {
        for (long room = Math.max(400, 8L * file.length); ; ) {
            try (Arena local = Arena.ofConfined()) {
                MemorySegment out = local.allocate(room);
                long n;
                try { n = (long) HATANAKA.invokeExact(local.allocateFrom(JAVA_BYTE, file), (long) file.length, out, room); } catch (Throwable t) { throw new IllegalStateException(t); }
                if (n < 0) throw new IOException(out.getString(0, StandardCharsets.UTF_8));
                if (n <= room) return out.asSlice(0, n).toArray(JAVA_BYTE);
                room = n;
            }
        }
    }
}
