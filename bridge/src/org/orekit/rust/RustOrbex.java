package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;

import static java.lang.foreign.ValueLayout.*;

/** Orbits, clocks and attitudes of ORBEX files, read as by {@code OrbexParser}. */
public final class RustOrbex {
    private static final MethodHandle READ = Native.bind("orekit_rs_orbex", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));

    private RustOrbex() { }

    /**
     * All values of a file as text: a line for each record with values between bars, numbers by their bits, dates as seconds and attoseconds.
     * @throws IOException if the file cannot be read; other than Orekit, this does not skip records that it does not understand
     */
    public static String text(RustContext c, byte[] file) throws IOException { return text(c, file, null); }

    /** The same as {@code how} says, which gets the problems. */
    public static String text(RustContext c, byte[] file, RustReading how) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            return new String(RustCcsds.take((MemorySegment) READ.invokeExact(c.handle, arena.allocateFrom(JAVA_BYTE, file), (long) file.length, RustReading.handle(how))), StandardCharsets.UTF_8);
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
