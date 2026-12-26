package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.List;
import java.util.stream.Collectors;

import static java.lang.foreign.ValueLayout.*;

/** Files with data in folders, archives and compressed files, found as by {@code DataProvidersManager}. */
public final class RustData {
    private static final MethodHandle FIND = Native.bind("orekit_rs_data", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS));

    private RustData() { }

    /** The files whose names end with a text: a line for each with name, place, number of bytes and a hash of them (FNV-1a, 64 bits), with bars between; only the first one if {@code all} is false. */
    public static String find(List<Path> places, String ending, boolean all) throws IOException { return find(places, ending, all, null); }

    /** The same as {@code how} says, which gets the problems; an error after a file is a line of its own then. */
    public static String find(List<Path> places, String ending, boolean all, RustReading how) throws IOException {
        byte[] text = places.stream().map(p -> p + "\0").collect(Collectors.joining("", "", ending)).getBytes(StandardCharsets.UTF_8);
        try (Arena arena = Arena.ofConfined()) {
            return new String(RustCcsds.take((MemorySegment) FIND.invokeExact(arena.allocateFrom(JAVA_BYTE, text), (long) text.length, all ? 1 : 0, RustReading.handle(how))), StandardCharsets.UTF_8);
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
