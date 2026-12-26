package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;

import static java.lang.foreign.ValueLayout.*;

/** Solar and geomagnetic activity from a CSSI space weather file; also air density and geodetic coordinates in Rust. */
public final class RustWeather implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_weather_new", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_weather_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle DENSITY = Native.bind("orekit_rs_density", FunctionDescriptor.of(JAVA_INT,
        ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle GEODETIC = Native.bind("orekit_rs_geodetic",
        FunctionDescriptor.ofVoid(JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    final MemorySegment handle;

    public RustWeather(RustContext context, Path file) throws IOException { this(context, Files.readAllBytes(file), file.toString(), null); }

    /** A file read strictly, or as {@code how} says. */
    RustWeather(RustContext context, byte[] text, String file, RustReading how) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            handle = (MemorySegment) NEW.invokeExact(context.handle, arena.allocateFrom(JAVA_BYTE, text), (long) text.length, RustReading.handle(how));
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IOException("cannot parse " + file);
    }

    /** NRLMSISE-00 density (kg/m3) at Earth-fixed positions, NaN outside the dates of the file. */
    public void density(RustContext context, double radius, double flattening, long n, MemorySegment epochs, MemorySegment positions, MemorySegment out) {
        density(context, handle, MemorySegment.NULL, 0, radius, flattening, n, epochs, positions, out);
    }

    /** Harris-Priester density at Earth-fixed positions, NaN below 100 km. */
    public static void harrisPriester(RustContext context, RustEphemeris sun, double bulge, double radius, double flattening, long n, MemorySegment epochs, MemorySegment positions, MemorySegment out) {
        density(context, MemorySegment.NULL, sun.handle, bulge, radius, flattening, n, epochs, positions, out);
    }

    private static void density(RustContext context, MemorySegment weather, MemorySegment sun, double bulge, double radius, double flattening, long n, MemorySegment epochs, MemorySegment positions, MemorySegment out) {
        if (epochs.byteSize() < 16 * n || positions.byteSize() < 24 * n || out.byteSize() < 8 * n) throw new IllegalArgumentException("buffer too small");
        try { if ((int) DENSITY.invokeExact(context.handle, weather, sun, bulge, radius, flattening, n, epochs, positions, out) != 0) throw new IllegalStateException(); }
        catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Earth-fixed positions to latitude, longitude and altitude, or back. */
    public static void geodetic(double radius, double flattening, boolean back, long n, MemorySegment in, MemorySegment out) {
        if (in.byteSize() < 24 * n || out.byteSize() < 24 * n) throw new IllegalArgumentException("buffer too small");
        try { GEODETIC.invokeExact(radius, flattening, back ? 1 : 0, n, in, out); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
