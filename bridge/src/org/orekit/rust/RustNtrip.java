package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.List;

import static java.lang.foreign.ValueLayout.*;

/** Source tables and streams of casters, as with {@code NtripClient}. */
public final class RustNtrip {
    private static final MethodHandle RUN = Native.bind("orekit_rs_ntrip", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));

    private RustNtrip() { }

    /** Does what the lines say, whose words are separated by tabs, and gives what comes of it as text; both are described in {@code src/ffi/ntrip.rs}. */
    public static String run(RustContext c, List<String> lines) {
        try (Arena arena = Arena.ofConfined()) {
            byte[] text = String.join("\n", lines).getBytes(StandardCharsets.UTF_8);
            return new String(RustCcsds.take((MemorySegment) RUN.invokeExact(c.handle, arena.allocateFrom(JAVA_BYTE, text), (long) text.length)), StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
