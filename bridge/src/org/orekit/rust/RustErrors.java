package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** The errors of Rust: which message of Orekit they are, and their text. */
public final class RustErrors {
    /** The name of a message, such as {@code NOT_A_DIRECTORY}, and its text. {@code REFUSED}, {@code UNCHECKED} and {@code TOLD} are not in Orekit. */
    public record Error(String name, String text) { }

    /** In the order of the Rust side. */
    static final List<String> LANGUAGES = List.of("ca", "da", "de", "el", "en", "es", "fr", "gl", "it", "no", "ro");

    private static final MethodHandle LAST = Native.bind("orekit_rs_last_error", FunctionDescriptor.of(JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle TEXT = Native.bind("orekit_rs_error_text", FunctionDescriptor.of(JAVA_LONG, JAVA_BOOLEAN, JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final long ROOM = 20000;

    private RustErrors() { }

    private static MemorySegment handle(RustContext c) { return c == null ? MemorySegment.NULL : c.handle; }

    private static Error error(MemorySegment out, long n) {
        if (n < 0) return null;
        if (n > ROOM) throw new IllegalStateException("a text of " + n + " bytes");
        String[] parts = new String(out.asSlice(0, n).toArray(JAVA_BYTE), StandardCharsets.UTF_8).split("\t", 2);
        return new Error(parts[0], parts[1]);
    }

    /** The error of the last call on this thread that failed and keeps its error, which is forgotten then; {@code null} if there is none. Dates are in UTC with a context, and in TAI without one. */
    public static Error last(RustContext c, String file) { return last(c, file, "en"); }

    public static Error last(RustContext c, String file, String language) {
        try (Arena arena = Arena.ofConfined()) {
            byte[] name = file.getBytes(StandardCharsets.UTF_8);
            MemorySegment out = arena.allocate(ROOM);
            return error(out, (long) LAST.invokeExact(LANGUAGES.indexOf(language), handle(c), arena.allocateFrom(JAVA_BYTE, name), (long) name.length, out, ROOM));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A message of Orekit, or of Hipparchus in the order of {@link GenerateMessages#HIPPARCHUS}, with whole numbers, numbers, dates and texts. */
    static String text(boolean orekit, int index, String language, RustContext c, Object... parts) {
        StringBuilder codes = new StringBuilder();
        for (Object p : parts) {
            codes.append(switch (p) {
                case Integer n -> "w" + n;
                case Long n -> "w" + n;
                case Double x -> "n" + Double.doubleToRawLongBits(x);
                case AbsoluteDate d -> "d" + d.getSeconds() + " " + d.getAttoSeconds();
                default -> "t" + p;
            }).append('\1');
        }
        try (Arena arena = Arena.ofConfined()) {
            byte[] code = codes.toString().getBytes(StandardCharsets.UTF_8);
            MemorySegment out = arena.allocate(ROOM);
            return error(out, (long) TEXT.invokeExact(orekit, (long) index, LANGUAGES.indexOf(language), handle(c), arena.allocateFrom(JAVA_BYTE, code), (long) code.length, out, ROOM)).text();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
