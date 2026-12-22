package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** Solid and ocean tides held by Rust (IERS 2010 conventions), always computed for the exact date. */
public final class RustTides implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_tides_new", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle FREE = Native.bind("orekit_rs_tides_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle COEFFICIENTS = Native.bind("orekit_rs_tides_coefficients", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    /** What an ocean tide file holds: coefficients of the gravity field, or water heights to combine with load deformation. */
    public enum Format { COEFFICIENTS, HEIGHTS_IERS_LOAD, HEIGHTS_GEGOUT_LOAD }

    /** @param zeroTide the main gravity field contains the permanent tide (Orekit's {@code TideSystem.ZERO_TIDE}) */
    public record Solid(boolean zeroTide, boolean poleTide) { }

    /**
     * @param file contents of a FES file, such as fes2004_Cnm-Snm.dat
     * @param amplitudes contents of the table of astronomical amplitudes (hf-fes2004.dat); only for water heights, else empty
     */
    public record Ocean(byte[] file, Format format, byte[] amplitudes, int degree, int order, boolean poleTide) {
        public Ocean(byte[] file, int degree, int order, boolean poleTide) { this(file, Format.COEFFICIENTS, new byte[0], degree, order, poleTide); }
    }

    final MemorySegment handle;
    final boolean solid;
    /** Number of coefficients for a date, C and S counted separately. */
    private final int size;

    /**
     * @param ae reference radius of the main gravity field
     * @param mu its central attraction
     * @param solid solid tides, or null
     * @param ocean ocean tides, or null
     */
    public RustTides(double ae, double mu, Solid solid, Ocean ocean) {
        this.solid = solid != null;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment o = arena.allocate(56, 8);
            o.set(JAVA_DOUBLE, 0, ae);
            o.set(JAVA_DOUBLE, 8, mu);
            int[] v = {ocean == null ? 0 : ocean.degree, ocean == null ? 0 : ocean.order, solid == null ? 0 : 1, solid != null && solid.zeroTide ? 1 : 0,
                solid != null && solid.poleTide ? 1 : 0, ocean != null && ocean.poleTide ? 1 : 0, ocean == null ? 0 : ocean.format.ordinal()};
            MemorySegment.copy(v, 0, o, JAVA_INT, 16, v.length);
            byte[] file = ocean == null ? new byte[0] : ocean.file, amplitudes = ocean == null ? file : ocean.amplitudes;
            handle = (MemorySegment) NEW.invokeExact(o, arena.allocateFrom(JAVA_BYTE, file), (long) file.length, arena.allocateFrom(JAVA_BYTE, amplitudes), (long) amplitudes.length);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IllegalArgumentException("cannot use this ocean tide file up to degree " + ocean.degree + " and order " + ocean.order);
        int n = solid == null ? 0 : 24;
        if (ocean != null) for (int m = 0; m <= ocean.order; m++) n += 2 * Math.max(0, ocean.degree + 1 - Math.max(2, m));
        size = n;
    }

    /**
     * Changes of the gravity field at each date: C and S alternate, first for solid tides up to degree and order 4 and
     * then for ocean tides. Orders go from the highest to 0 and, within them, degrees from max(2, order) up.
     */
    public double[][] coefficients(RustContext c, RustEphemeris ephemeris, List<AbsoluteDate> dates) {
        if (solid && ephemeris == null) throw new IllegalArgumentException("solid tides need an ephemeris");
        double[][] all = new double[dates.size()][];
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8L * size * dates.size(), 8), planets = ephemeris == null ? MemorySegment.NULL : ephemeris.handle;
            COEFFICIENTS.invokeExact(c.handle, handle, planets, (long) dates.size(), RustTles.epochs(arena, dates), out);
            for (int i = 0; i < all.length; i++) all[i] = out.asSlice(8L * size * i, 8L * size).toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        return all;
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
