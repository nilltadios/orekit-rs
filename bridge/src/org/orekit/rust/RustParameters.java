package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;

import static java.lang.foreign.ValueLayout.*;

/** Parameters, lists and sequences of them in Rust, which do what a script says. */
final class RustParameters {
    private static final MethodHandle RUN = Native.bind("orekit_rs_parameters", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));

    private RustParameters() { }

    /** What to do, as numbers and names. */
    static final class Script {
        private final List<long[]> code = new ArrayList<>();
        private final Map<String, Integer> names = new LinkedHashMap<>();

        /** Adds numbers, dates as in {@link RustEvents#code}, and names. */
        Script add(Object... parts) {
            for (Object p : parts) code.add(p instanceof String s ? new long[] {names.computeIfAbsent(s, k -> names.size())} : RustEvents.code(p));
            return this;
        }
        long[] code() { return code.stream().flatMapToLong(Arrays::stream).toArray(); }
    }

    /** The results as the Rust side writes them. */
    static long[] run(Script script) {
        long[] code = script.code();
        byte[] names = String.join("\0", script.names.keySet()).getBytes(StandardCharsets.UTF_8);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment c = arena.allocateFrom(JAVA_LONG, code), s = arena.allocateFrom(JAVA_BYTE, names);
            for (long room = 1 << 14; ; ) {
                MemorySegment out = arena.allocate(JAVA_LONG, room);
                long n = (long) RUN.invokeExact(c, (long) code.length, s, (long) names.length, out, room);
                // a script that makes no sense
                if (n < 0) return new long[] {n};
                if (n <= room) return out.asSlice(0, 8 * n).toArray(JAVA_LONG);
                room = n;
            }
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
