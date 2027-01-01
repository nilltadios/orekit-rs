package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;

import static java.lang.foreign.ValueLayout.*;
import static org.orekit.rust.RustTroposphere.*;

/**
 * Delays in the ionosphere for many signals at a time. A path is 9 doubles: latitude, longitude and altitude of a point,
 * usually the receiver, and the two ends of the signal seen from there (east, north, up). A date is as in RustTles.epochs.
 */
public final class RustIonosphere {
    public enum Interpolation { NEAREST_MAP, SIMPLE_LINEAR, ROTATED_LINEAR }
    public enum Version { GALILEO, ITU }

    private static final MethodHandle KLOBUCHAR_PARSE = Native.bind("orekit_rs_klobuchar_parse", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle KLOBUCHAR = Native.bind("orekit_rs_klobuchar", FunctionDescriptor.ofVoid(ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle KLOBUCHAR_PATH = Native.bind("orekit_rs_klobuchar_path", FunctionDescriptor.ofVoid(ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle IONEX_NEW = Native.bind("orekit_rs_ionex_new", FunctionDescriptor.of(ADDRESS));
    private static final MethodHandle IONEX_FREE = Native.bind("orekit_rs_ionex_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle IONEX_ADD = Native.bind("orekit_rs_ionex_add", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle IONEX = Native.bind("orekit_rs_ionex",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle NEQUICK = Native.bind("orekit_rs_nequick_content", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle NEQUICK_DENSITY = Native.bind("orekit_rs_nequick_density", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle NEQUICK_PATH = Native.bind("orekit_rs_nequick_path",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));

    private RustIonosphere() { }

    private static void line(long line, Object file) throws IOException {
        if (line != 0) throw new IOException(line < 0 ? file + " is incomplete" : "cannot parse line " + line + " of " + file);
    }

    /** The four alpha, then the four beta coefficients in a navigation file. */
    public static double[] klobuchar(Path file) throws IOException { return klobuchar(Files.readAllBytes(file), file.toString(), null); }

    /** The same for a file read strictly, or as {@code how} says. */
    public static double[] klobuchar(byte[] text, String file, RustReading how) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 8);
            if ((int) KLOBUCHAR_PARSE.invokeExact(arena.allocateFrom(JAVA_BYTE, text), (long) text.length, out, RustReading.handle(how)) != 0) throw RustErrors.refusal(null, file);
            return out.toArray(JAVA_DOUBLE);
        } catch (IOException e) { throw e; } catch (Throwable t) { throw wrap(t); }
    }

    /** Klobuchar's delays (m) for points and sights (azimuth, elevation). */
    public static void klobuchar(double[] alphaBeta, double frequency, long n, MemorySegment epochs, MemorySegment points, MemorySegment sights, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, points, 3); check(n, sights, 2); check(n, out, 1); check(1, MemorySegment.ofArray(alphaBeta), 8);
        try (Arena arena = Arena.ofConfined()) { KLOBUCHAR.invokeExact(arena.allocateFrom(JAVA_DOUBLE, alphaBeta), frequency, n, epochs, points, sights, out, threads); }
        catch (Throwable t) { throw wrap(t); }
    }

    /** Klobuchar's delays (m) for paths. */
    public static void klobucharPath(double[] alphaBeta, double frequency, long n, MemorySegment epochs, MemorySegment paths, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, paths, 9); check(n, out, 1); check(1, MemorySegment.ofArray(alphaBeta), 8);
        try (Arena arena = Arena.ofConfined()) { KLOBUCHAR_PATH.invokeExact(arena.allocateFrom(JAVA_DOUBLE, alphaBeta), frequency, n, epochs, paths, out, threads); }
        catch (Throwable t) { throw wrap(t); }
    }

    /** Electron content (TECU) by NeQuick between pairs of points (6 doubles). Parameters: alpha0 to alpha2, or the solar flux. */
    public static void nequick(RustContext context, Version version, double[] parameters, long n, MemorySegment epochs, MemorySegment pairs, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, pairs, 6); check(n, out, 1);
        try (Arena arena = Arena.ofConfined()) { status((int) NEQUICK.invokeExact(context.handle, version.ordinal(), three(arena, parameters), n, epochs, pairs, out, threads)); }
        catch (Throwable t) { throw wrap(t); }
    }

    /** Electron density (per m3) by NeQuick at points, for given ionization levels. */
    public static void nequickDensity(RustContext context, Version version, long n, MemorySegment epochs, MemorySegment levels, MemorySegment points, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, levels, 1); check(n, points, 3); check(n, out, 1);
        try { status((int) NEQUICK_DENSITY.invokeExact(context.handle, version.ordinal(), n, epochs, levels, points, out, threads)); } catch (Throwable t) { throw wrap(t); }
    }

    /** Delays (m) by NeQuick for paths. */
    public static void nequickPath(RustContext context, Version version, double[] parameters, double radius, double flattening, double frequency, long n, MemorySegment epochs, MemorySegment paths, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, paths, 9); check(n, out, 1);
        try (Arena arena = Arena.ofConfined()) {
            status((int) NEQUICK_PATH.invokeExact(context.handle, version.ordinal(), three(arena, parameters), radius, flattening, frequency, n, epochs, paths, out, threads));
        } catch (Throwable t) { throw wrap(t); }
    }

    private static MemorySegment three(Arena arena, double[] parameters) {
        MemorySegment s = arena.allocate(JAVA_DOUBLE, 3);
        MemorySegment.copy(parameters, 0, s, JAVA_DOUBLE, 0, parameters.length);
        return s;
    }

    /** Global ionosphere maps from IONEX files; where the dates of files overlap, the last one counts. */
    public static final class Maps implements AutoCloseable {
        final MemorySegment handle;

        public Maps(RustContext context, Path... files) throws IOException { this(context, null, texts(files)); }

        private static byte[][] texts(Path... files) throws IOException {
            byte[][] texts = new byte[files.length][];
            for (int i = 0; i < files.length; i++) texts[i] = Files.readAllBytes(files[i]);
            return texts;
        }

        /** Files read strictly, or as {@code how} says. */
        public Maps(RustContext context, RustReading how, byte[]... files) throws IOException {
            try { handle = (MemorySegment) IONEX_NEW.invokeExact(); } catch (Throwable t) { throw wrap(t); }
            try (Arena arena = Arena.ofConfined()) {
                for (int i = 0; i < files.length; i++) if ((long) IONEX_ADD.invokeExact(context.handle, handle, arena.allocateFrom(JAVA_BYTE, files[i]), (long) files[i].length, RustReading.handle(how)) != 0) throw new IOException("file " + (i + 1) + " is refused");
            } catch (IOException e) { close(); throw e; } catch (Throwable t) { throw wrap(t); }
        }

        /** Delays (m), NaN outside the dates of the maps. */
        public void delay(double radius, double flattening, Interpolation how, double frequency, long n, MemorySegment epochs, MemorySegment paths, MemorySegment out, int threads) {
            check(n, epochs, 2); check(n, paths, 9); check(n, out, 1);
            try { status((int) IONEX.invokeExact(handle, radius, flattening, how.ordinal(), frequency, n, epochs, paths, out, threads)); } catch (Throwable t) { throw wrap(t); }
        }

        @Override public void close() { try { IONEX_FREE.invokeExact(handle); } catch (Throwable t) { throw wrap(t); } }
    }
}
