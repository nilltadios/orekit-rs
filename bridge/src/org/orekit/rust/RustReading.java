package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;

import static java.lang.foreign.ValueLayout.*;

/** How to read a file in Rust: strictly, which refuses files where Orekit loses or makes up data, or like Orekit; and what was wrong with the file. */
public final class RustReading implements AutoCloseable {
    /** Something that was lost, skipped or made up. The line counts from 1, and is 0 if it is not about a line. */
    public record Problem(int line, String what) { }

    private static final MethodHandle NEW = Native.bind("orekit_rs_reading_new", FunctionDescriptor.of(ADDRESS, JAVA_BOOLEAN));
    private static final MethodHandle PROBLEMS = Native.bind("orekit_rs_reading_problems", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle FREE = Native.bind("orekit_rs_reading_free", FunctionDescriptor.ofVoid(ADDRESS));

    private final MemorySegment handle;

    private RustReading(boolean likeOrekit) { try { handle = (MemorySegment) NEW.invokeExact(likeOrekit); } catch (Throwable t) { throw new IllegalStateException(t); } }

    public static RustReading strict() { return new RustReading(false); }
    public static RustReading likeOrekit() { return new RustReading(true); }

    static MemorySegment handle(RustReading how) { return how == null ? MemorySegment.NULL : how.handle; }

    /** The problems of the files read with this, in the order in which they were found. */
    public List<Problem> problems() {
        for (long room = 4000; ; ) {
            try (Arena local = Arena.ofConfined()) {
                MemorySegment out = local.allocate(room);
                long n = (long) PROBLEMS.invokeExact(handle, out, room);
                if (n > room) { room = n; continue; }
                return new String(out.asSlice(0, n).toArray(JAVA_BYTE), StandardCharsets.UTF_8).lines().map(l -> l.split("\t", 2)).map(p -> new Problem(Integer.parseInt(p[0]), p[1])).toList();
            } catch (Throwable t) { throw new IllegalStateException(t); }
        }
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
}
