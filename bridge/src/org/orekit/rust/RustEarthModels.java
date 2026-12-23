package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;

import static java.lang.foreign.ValueLayout.*;
import static org.orekit.rust.RustTroposphere.*;

/** Troposphere by ITU-R P.834 or from a table, ionosphere from SSR messages, and predicted solar activity. Points, weather and dates as in RustTroposphere, paths as in RustIonosphere. */
public final class RustEarthModels {
    private static final MethodHandle ITU_NEW = Native.bind("orekit_rs_itu_new", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle ITU_FREE = Native.bind("orekit_rs_itu_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle ITU = Native.bind("orekit_rs_itu", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle TABLE_NEW = Native.bind("orekit_rs_delay_table_new", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle TABLE_FREE = Native.bind("orekit_rs_delay_table_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle TABLE = Native.bind("orekit_rs_delay_table", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle VTEC = Native.bind("orekit_rs_vtec_path", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle FORECAST_NEW = Native.bind("orekit_rs_forecast_new", FunctionDescriptor.of(ADDRESS, JAVA_INT));
    private static final MethodHandle FORECAST_FREE = Native.bind("orekit_rs_forecast_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle FORECAST_ADD = Native.bind("orekit_rs_forecast_add", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle FORECAST = Native.bind("orekit_rs_forecast", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));

    private RustEarthModels() { }

    /** Delays (m) for paths, from the SSR message 201 of the IGS. */
    public static void vtec(byte[] message, double frequency, long n, MemorySegment paths, MemorySegment out, int threads) {
        check(n, paths, 9); check(n, out, 1);
        try (Arena arena = Arena.ofConfined()) { status((int) VTEC.invokeExact(arena.allocateFrom(JAVA_BYTE, message), (long) message.length, frequency, n, paths, out, threads)); }
        catch (Throwable t) { throw wrap(t); }
    }

    /** The grids of ITU-R P.834. */
    public static final class Itu implements AutoCloseable {
        /** Names of the files. */
        public static final String[] FILES = {"pres_gd_a1.dat", "pres_gd_a2.dat", "pres_gd_a3.dat", "vapr_gd_a1.dat", "vapr_gd_a2.dat", "vapr_gd_a3.dat", "tmpm_gd_a1.dat", "tmpm_gd_a2.dat", "tmpm_gd_a3.dat",
            "lamd_gd_a1.dat", "lamd_gd_a2.dat", "lamd_gd_a3.dat", "alfm_gd_a1.dat", "alfm_gd_a2.dat", "alfm_gd_a3.dat", "hreflev.dat", "p834_mf_coeff_v1.txt"};
        private final MemorySegment handle;

        /** With the contents of FILES. */
        public Itu(byte[][] files) throws IOException {
            try (Arena arena = Arena.ofConfined()) {
                long sum = 0;
                for (byte[] f : files) sum += f.length;
                MemorySegment text = arena.allocate(sum), lengths = arena.allocate(JAVA_LONG, 17), bad = arena.allocate(JAVA_LONG, 2);
                long at = 0;
                for (int i = 0; i < 17; i++) {
                    MemorySegment.copy(files[i], 0, text, JAVA_BYTE, at, files[i].length);
                    lengths.setAtIndex(JAVA_LONG, i, files[i].length);
                    at += files[i].length;
                }
                handle = (MemorySegment) ITU_NEW.invokeExact(text, lengths, bad);
                if (handle.address() == 0) throw new IOException("cannot parse line " + bad.getAtIndex(JAVA_LONG, 1) + " of " + FILES[(int) bad.getAtIndex(JAVA_LONG, 0)]);
            } catch (IOException e) { throw e; } catch (Throwable t) { throw wrap(t); }
        }

        /** Weather, mapping factors (hydrostatic, wet) and delays (zenith hydrostatic and wet, slant hydrostatic and wet): 12 doubles for each point. */
        public void at(RustContext context, long n, MemorySegment epochs, MemorySegment points, MemorySegment elevations, MemorySegment out, int threads) {
            check(n, epochs, 2); check(n, points, 3); check(n, elevations, 1); check(n, out, 12);
            try { ITU.invokeExact(context.handle, handle, n, epochs, points, elevations, out, threads); } catch (Throwable t) { throw wrap(t); }
        }

        @Override public void close() { try { ITU_FREE.invokeExact(handle); } catch (Throwable t) { throw wrap(t); } }
    }

    /** A table of delays by altitude and elevation, as in FixedTroposphericDelay. */
    public static final class Table implements AutoCloseable {
        private final MemorySegment handle;

        public Table(byte[] text) throws IOException {
            try (Arena arena = Arena.ofConfined()) { handle = (MemorySegment) TABLE_NEW.invokeExact(arena.allocateFrom(JAVA_BYTE, text), (long) text.length); } catch (Throwable t) { throw wrap(t); }
            if (handle.address() == 0) throw new IOException("not a table of delays");
        }

        /** Four doubles as from RustTroposphere.delay, NaN outside the table. */
        public void delay(long n, MemorySegment points, MemorySegment elevations, MemorySegment out) {
            check(n, points, 3); check(n, elevations, 1); check(n, out, 4);
            try { TABLE.invokeExact(handle, n, points, elevations, out); } catch (Throwable t) { throw wrap(t); }
        }

        @Override public void close() { try { TABLE_FREE.invokeExact(handle); } catch (Throwable t) { throw wrap(t); } }
    }

    /** Solar activity from files of the Marshall Space Flight Center; where they overlap, the latest one counts. */
    public static final class Forecast implements AutoCloseable {
        public enum Strength { STRONG, AVERAGE, WEAK }
        private final MemorySegment handle;

        public Forecast(RustContext context, Strength strength, byte[]... files) throws IOException {
            try { handle = (MemorySegment) FORECAST_NEW.invokeExact(strength.ordinal()); } catch (Throwable t) { throw wrap(t); }
            try (Arena arena = Arena.ofConfined()) {
                for (byte[] f : files) {
                    long line = (long) FORECAST_ADD.invokeExact(context.handle, handle, arena.allocateFrom(JAVA_BYTE, f), (long) f.length);
                    if (line != 0) throw new IOException(line < 0 ? "no predictions" : "cannot parse line " + line);
                }
            } catch (IOException e) { close(); throw e; } catch (Throwable t) { throw wrap(t); }
        }

        /** For each date: flux, ap, Kp, mean flux over 81 days, flux of the day before, year and month of the file; NaN outside the predictions. */
        public void at(RustContext context, long n, MemorySegment epochs, MemorySegment out, int threads) {
            check(n, epochs, 2); check(n, out, 7);
            try { FORECAST.invokeExact(context.handle, handle, n, epochs, out, threads); } catch (Throwable t) { throw wrap(t); }
        }

        @Override public void close() { try { FORECAST_FREE.invokeExact(handle); } catch (Throwable t) { throw wrap(t); } }
    }
}
