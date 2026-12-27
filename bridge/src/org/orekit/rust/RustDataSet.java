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
    private static final MethodHandle SESSION = Native.bind("orekit_rs_context_session", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG));

    private static final MethodHandle TRUNCATED = Native.bind("orekit_rs_truncated", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, JAVA_INT));

    private RustDataSet() { }

    /** For each name the numbers of the kinds of files that it is for, with a comma after each. */
    public static List<String> kinds(List<String> names) { return List.of(call(NAMES, String.join("\0", names)).split("\n", -1)).subList(0, names.size()); }

    /** Makes sets of data and asks them for something, as the lines say. */
    public static String session(List<String> lines) { return call(SESSION, String.join("\n", lines)); }

    /** The first lines of a text and the name that its file gets, with a zero after it. */
    static String truncated(String name, String text, int lines) {
        byte[] bytes = (name + "\0" + text).getBytes(StandardCharsets.UTF_8);
        try (Arena arena = Arena.ofConfined()) {
            return new String(RustCcsds.take((MemorySegment) TRUNCATED.invokeExact(arena.allocateFrom(JAVA_BYTE, bytes), (long) bytes.length, lines)), StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static String call(MethodHandle function, String text) {
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        try (Arena arena = Arena.ofConfined()) {
            return new String(RustCcsds.take((MemorySegment) function.invokeExact(arena.allocateFrom(JAVA_BYTE, bytes), (long) bytes.length)), StandardCharsets.UTF_8);
        } catch (IOException | RuntimeException e) { throw new IllegalStateException(e); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
