package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.*;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** Sun, Moon and planet positions read by Rust from a JPL binary ephemeris. */
public final class RustEphemeris implements AutoCloseable {
    /** The order matches the Rust side. */
    public enum Body { MERCURY, VENUS, EARTH_MOON, MARS, JUPITER, SATURN, URANUS, NEPTUNE, PLUTO, MOON, SUN }

    private static final MethodHandle NEW = Native.bind("orekit_rs_ephemeris_new", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_ephemeris_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_ephemeris_states",
        FunctionDescriptor.of(JAVA_DOUBLE, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    final MemorySegment handle;

    /** Reads some bodies between two dates; the Moon and the Earth-Moon barycenter are always included. */
    public RustEphemeris(Path file, Set<Body> bodies, AbsoluteDate from, AbsoluteDate to) throws IOException {
        EnumSet<Body> all = EnumSet.of(Body.MOON, Body.EARTH_MOON);
        all.addAll(bodies);
        try (Arena arena = Arena.ofConfined(); FileChannel channel = FileChannel.open(file)) {
            MemorySegment bytes = channel.map(FileChannel.MapMode.READ_ONLY, 0, channel.size(), arena);
            handle = (MemorySegment) NEW.invokeExact(bytes, bytes.byteSize(), bits(all), RustTles.epochs(arena, List.of(from, to)));
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IOException(file + " is not a JPL ephemeris covering these dates");
    }

    static int bits(Set<Body> bodies) { return bodies.stream().mapToInt(b -> 1 << b.ordinal()).sum(); }

    /** Writes position and velocity in GCRF for each date, NaN outside the span; returns the gravitational coefficient. */
    public double states(Body body, long n, MemorySegment epochs, MemorySegment out) {
        if (epochs.byteSize() < 16 * n || out.byteSize() < 48 * n) throw new IllegalArgumentException("buffer too small");
        try { return (double) STATES.invokeExact(handle, body.ordinal(), n, epochs, out); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
