package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;

import static java.lang.foreign.ValueLayout.*;

/** Array files of SPICE (DAF), read as by {@code DAFParser} and written as by {@code DAFWriter}. */
public final class RustDaf {
    private static final MethodHandle READ = Native.bind("orekit_rs_daf", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle WRITE = Native.bind("orekit_rs_daf_write", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, JAVA_LONG));

    private RustDaf() { }

    /** All values of a file as text: lines for the file, its comments and each array, with values between bars and numbers by their bits. */
    public static String text(byte[] file) throws IOException { return text(file, null); }

    /** The same as {@code how} says, which gets the problems. */
    public static String text(byte[] file, RustReading how) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            return new String(RustCcsds.take((MemorySegment) READ.invokeExact(arena.allocateFrom(JAVA_BYTE, file), (long) file.length, RustReading.handle(how))), StandardCharsets.UTF_8);
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The same file written again, with the order of bytes that is asked for. */
    public static byte[] rewritten(byte[] file, boolean bigEndian) throws IOException {
        for (long room = 2L * file.length; ; ) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment out = arena.allocate(room);
                long n;
                try { n = (long) WRITE.invokeExact(arena.allocateFrom(JAVA_BYTE, file), (long) file.length, bigEndian ? 1 : 0, out, room); } catch (Throwable t) { throw new IllegalStateException(t); }
                if (n < 0) throw new IOException("the file cannot be read or written");
                if (n <= room) return out.asSlice(0, n).toArray(JAVA_BYTE);
                room = n;
            }
        }
    }
}
