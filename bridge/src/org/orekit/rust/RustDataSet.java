package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;

import static java.lang.foreign.ValueLayout.*;

/** Sets of data and the names of their files, see {@code src/ffi/context.rs}. */
public final class RustDataSet {
    private static final MethodHandle NAMES = Native.bind("orekit_rs_context_names", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG));

    private RustDataSet() { }

    /** For each name the numbers of the kinds of files that it is for, with a comma after each. */
    public static List<String> kinds(List<String> names) {
        byte[] bytes = String.join("\0", names).getBytes(StandardCharsets.UTF_8);
        try (Arena arena = Arena.ofConfined()) {
            return List.of(new String(RustCcsds.take((MemorySegment) NAMES.invokeExact(arena.allocateFrom(JAVA_BYTE, bytes), (long) bytes.length)), StandardCharsets.UTF_8).split("\n", -1)).subList(0, names.size());
        } catch (IOException | RuntimeException e) { throw new IllegalStateException(e); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
