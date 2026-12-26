package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Air density (kg/m3) by JB2006, JB2008, DTM2000 or an exponential, at many dates and Earth-fixed positions. The indices of
 * solar and magnetic activity are given for each date: 9 doubles for JB2006 (F10, S10, M10 and Y10, each with its mean, and
 * ap; Y10 does not matter) and JB2008 (the same with the change of temperature by magnetic storms in place of ap), 4 for
 * DTM2000 (flux, mean flux, Kp over 3 and 24 hours). RustWeather has NRLMSISE-00 and Harris-Priester.
 */
public final class RustAirDensity {
    public enum Model { JB2006, JB2008, DTM2000 }

    private static final MethodHandle DENSITY = Native.bind("orekit_rs_air_density", FunctionDescriptor.of(JAVA_INT,
        ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle EXPONENTIAL = Native.bind("orekit_rs_exponential_density",
        FunctionDescriptor.ofVoid(JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle WEATHER = Native.bind("orekit_rs_weather_indices", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle NEW = Native.bind("orekit_rs_solar_indices_new", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_solar_indices_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle INDICES = Native.bind("orekit_rs_solar_indices", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    private RustAirDensity() { }

    /** NaN below 90 km, or 120 km for DTM2000. `sun` must hold the Sun and cover the dates. */
    public static void density(RustContext context, RustEphemeris sun, Model model, double radius, double flattening, long n,
                               MemorySegment epochs, MemorySegment positions, MemorySegment indices, MemorySegment out, int threads) {
        RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, positions, 3); RustTroposphere.check(n, indices, model == Model.DTM2000 ? 4 : 9); RustTroposphere.check(n, out, 1);
        try { RustTroposphere.status((int) DENSITY.invokeExact(context.handle, sun.handle, model.ordinal(), radius, flattening, n, epochs, positions, indices, out, threads)); }
        catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** As SimpleExponentialAtmosphere. */
    public static void exponential(double radius, double flattening, double density, double altitude, double scale, long n, MemorySegment positions, MemorySegment out) {
        RustTroposphere.check(n, positions, 3); RustTroposphere.check(n, out, 1);
        try { EXPONENTIAL.invokeExact(radius, flattening, density, altitude, scale, n, positions, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** Indices for DTM2000 as CssiSpaceWeatherData gives them, NaN outside the file. */
    public static void indices(RustContext context, RustWeather weather, long n, MemorySegment epochs, MemorySegment out) {
        RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, out, 4);
        try { WEATHER.invokeExact(context.handle, weather.handle, n, epochs, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** Indices for JB2008 from SOLFSMY.TXT and DTCFILE.TXT, as JB2008SpaceEnvironmentData gives them. */
    public static final class SolarIndices implements AutoCloseable {
        final MemorySegment handle;

        public SolarIndices(RustContext context, Path solfsmy, Path dtcfile) throws IOException {
            this(context, Files.readAllBytes(solfsmy), Files.readAllBytes(dtcfile), solfsmy + " or " + dtcfile, null);
        }

        /** Files read strictly, or as {@code how} says. */
        SolarIndices(RustContext context, byte[] fluxes, byte[] storms, String names, RustReading how) throws IOException {
            try (Arena arena = Arena.ofConfined()) {
                handle = (MemorySegment) NEW.invokeExact(context.handle, arena.allocateFrom(JAVA_BYTE, fluxes), (long) fluxes.length, arena.allocateFrom(JAVA_BYTE, storms), (long) storms.length, RustReading.handle(how));
            } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            if (handle.address() == 0) throw new IOException("cannot parse " + names);
        }

        /** NaN outside the files. */
        public void at(long n, MemorySegment epochs, MemorySegment out) {
            RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, out, 9);
            try { INDICES.invokeExact(handle, n, epochs, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        }

        @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }
    }
}
