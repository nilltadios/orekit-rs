package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Delays in the troposphere, mapping functions and the weather for them, for many points at a time. Every segment holds
 * doubles, except dates (see RustTles.epochs): a point is latitude, longitude, altitude; a weather is altitude, pressure,
 * temperature, water vapour pressure, mean temperature Tm, decrease factor lambda.
 */
public final class RustTroposphere {
    public enum Humidity { CIPM_2007, WANG_1988, NBS_NRC }
    public enum Model { CANONICAL_SAASTAMOINEN, MODIFIED_SAASTAMOINEN, MARINI_MURRAY, MENDES_PAVLIS, MODIFIED_HOPFIELD }
    public enum Mapping { NIELL, GLOBAL, CHAO, REVISED_CHAO, VIENNA_ONE, VIENNA_THREE }
    public enum Version { GPT2, GPT2W, GPT3 }

    private static final MethodHandle VAPOR = Native.bind("orekit_rs_vapor_pressure", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle ALTITUDE = Native.bind("orekit_rs_weather_at_altitude", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle ZENITH = Native.bind("orekit_rs_zenith_delay", FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle DELAY = Native.bind("orekit_rs_troposphere",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle MAPPING = Native.bind("orekit_rs_mapping",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle SLANT = Native.bind("orekit_rs_slant_delay", FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle GPT1 = Native.bind("orekit_rs_pressure_temperature", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle GPT_NEW = Native.bind("orekit_rs_gpt_new", FunctionDescriptor.of(ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle GPT_FREE = Native.bind("orekit_rs_gpt_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle GPT = Native.bind("orekit_rs_gpt", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle VIENNA_NEW = Native.bind("orekit_rs_vienna_new", FunctionDescriptor.of(ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle VIENNA_FREE = Native.bind("orekit_rs_vienna_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle VIENNA = Native.bind("orekit_rs_vienna", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    private static final MethodHandle REFRACTION = Native.bind("orekit_rs_refraction", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));

    private RustTroposphere() { }

    /** Checks that a segment holds `doubles` doubles for each of `n` points. */
    static void check(long n, MemorySegment s, long doubles) {
        if (s.byteSize() < 8 * doubles * n) throw new IllegalArgumentException("buffer too small");
    }

    static RuntimeException wrap(Throwable t) { return t instanceof RuntimeException r ? r : new IllegalStateException(t); }

    static void status(int s) { if (s != 0) throw new IllegalArgumentException("wrong arguments"); }

    /** Gives a file to a function that takes a kind, a text and its length, and a place for the number of a bad line. */
    static MemorySegment load(MethodHandle parse, int kind, byte[] text, String file, RustReading how) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment bad = arena.allocate(JAVA_LONG);
            MemorySegment handle = (MemorySegment) parse.invokeExact(kind, arena.allocateFrom(JAVA_BYTE, text), (long) text.length, bad, RustReading.handle(how));
            long line = bad.get(JAVA_LONG, 0);
            if (handle.address() == 0) throw new IOException(line == 0 ? file + " is incomplete" : "cannot parse line " + line + " of " + file);
            return handle;
        } catch (IOException e) { throw e; } catch (Throwable t) { throw wrap(t); }
    }

    /** Water vapour pressure from pressure, temperature and relative humidity (3 doubles per point). */
    public static void vaporPressure(Humidity model, long n, MemorySegment in, MemorySegment out) {
        check(n, in, 3); check(n, out, 1);
        try { status((int) VAPOR.invokeExact(model.ordinal(), n, in, out)); } catch (Throwable t) { throw wrap(t); }
    }

    public static void atAltitude(Humidity model, long n, MemorySegment weather, MemorySegment altitudes, MemorySegment out) {
        check(n, weather, 6); check(n, altitudes, 1); check(n, out, 6);
        try { status((int) ALTITUDE.invokeExact(model.ordinal(), n, weather, altitudes, out)); } catch (Throwable t) { throw wrap(t); }
    }

    /** Hydrostatic and wet zenith delays as in AskneNordiusModel. */
    public static void zenithDelay(long n, MemorySegment weather, MemorySegment out) {
        check(n, weather, 6); check(n, out, 2);
        try { ZENITH.invokeExact(n, weather, out); } catch (Throwable t) { throw wrap(t); }
    }

    /** Zenith hydrostatic and wet, slant hydrostatic and wet delays (4 doubles per point). */
    public static void delay(Model model, double micrometres, long n, MemorySegment elevations, MemorySegment points, MemorySegment weather, MemorySegment out, int threads) {
        check(n, elevations, 1); check(n, points, 3); check(n, weather, 6); check(n, out, 4);
        try { status((int) DELAY.invokeExact(model.ordinal(), micrometres, n, elevations, points, weather, out, threads)); } catch (Throwable t) { throw wrap(t); }
    }

    /** Hydrostatic and wet mapping factors. `a` holds ah and aw for each point, for the Vienna functions; otherwise it may be NULL. */
    public static void mapping(RustContext context, Mapping mapping, long n, MemorySegment epochs, MemorySegment elevations, MemorySegment points, MemorySegment a, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, elevations, 1); check(n, points, 3); check(n, out, 2);
        if (a.address() != 0) check(n, a, 2);
        try { status((int) MAPPING.invokeExact(context.handle, mapping.ordinal(), n, epochs, elevations, points, a, out, threads)); } catch (Throwable t) { throw wrap(t); }
    }

    /** Delays as from `delay`, for azimuths and elevations, zenith delays, mapping factors and gradients (gnh, geh, gnw, gew, or NULL). */
    public static void slantDelay(long n, MemorySegment sights, MemorySegment zenith, MemorySegment factors, MemorySegment gradients, MemorySegment out) {
        check(n, sights, 2); check(n, zenith, 2); check(n, factors, 2); check(n, out, 4);
        if (gradients.address() != 0) check(n, gradients, 4);
        try { SLANT.invokeExact(n, sights, zenith, factors, gradients, out); } catch (Throwable t) { throw wrap(t); }
    }

    /** Pressure and temperature by GPT, with the undulation of the geoid at each point. */
    public static void pressureTemperature(RustContext context, long n, MemorySegment epochs, MemorySegment points, MemorySegment undulations, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, points, 3); check(n, undulations, 1); check(n, out, 2);
        try { GPT1.invokeExact(context.handle, n, epochs, points, undulations, out, threads); } catch (Throwable t) { throw wrap(t); }
    }

    /** Refraction of light at true elevations, as in EarthStandardAtmosphereRefraction. */
    public static void refraction(double pressure, double temperature, long n, MemorySegment elevations, MemorySegment out) { refraction(0, pressure, temperature, n, elevations, out); }

    /** Refraction of radio waves at true elevations, as in ITURP834AtmosphericRefraction. */
    public static void radioRefraction(double altitude, long n, MemorySegment elevations, MemorySegment out) { refraction(1, altitude, 0, n, elevations, out); }

    private static void refraction(int model, double a, double b, long n, MemorySegment elevations, MemorySegment out) {
        check(n, elevations, 1); check(n, out, 1);
        try { status((int) REFRACTION.invokeExact(model, a, b, n, elevations, out)); } catch (Throwable t) { throw wrap(t); }
    }

    /** A grid of GPT2, GPT2w or GPT3. */
    public static final class Climate implements AutoCloseable {
        final MemorySegment handle;

        public Climate(Version version, Path file) throws IOException { this(version, Files.readAllBytes(file), file.toString(), null); }

        /** A file read strictly, or as {@code how} says. */
        Climate(Version version, byte[] text, String name, RustReading how) throws IOException { handle = load(GPT_NEW, version.ordinal(), text, name, how); }

        /** Weather, ah, aw, gnh, geh, gnw, gew: 12 doubles per point, NaN for what the version lacks and for places south of the grid. */
        public void at(RustContext context, long n, MemorySegment epochs, MemorySegment points, MemorySegment out, int threads) {
            check(n, epochs, 2); check(n, points, 3); check(n, out, 12);
            try { GPT.invokeExact(context.handle, handle, n, epochs, points, out, threads); } catch (Throwable t) { throw wrap(t); }
        }

        @Override public void close() { try { GPT_FREE.invokeExact(handle); } catch (Throwable t) { throw wrap(t); } }
    }

    /** A VMF1 or VMF3 grid for one date. */
    public static final class ViennaGrid implements AutoCloseable {
        private final MemorySegment handle;

        public ViennaGrid(Mapping mapping, Path file) throws IOException { this(mapping, Files.readAllBytes(file), file.toString(), null); }

        /** A file read strictly, or as {@code how} says. */
        ViennaGrid(Mapping mapping, byte[] text, String name, RustReading how) throws IOException { handle = load(VIENNA_NEW, mapping.ordinal(), text, name, how); }

        /** ah, aw and the hydrostatic and wet zenith delays: 4 doubles per point. */
        public void at(long n, MemorySegment points, MemorySegment out) {
            check(n, points, 3); check(n, out, 4);
            try { VIENNA.invokeExact(handle, n, points, out); } catch (Throwable t) { throw wrap(t); }
        }

        @Override public void close() { try { VIENNA_FREE.invokeExact(handle); } catch (Throwable t) { throw wrap(t); } }
    }
}
