package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Solid and ocean tides held by Rust, of the Earth or another body, always computed for the exact date. */
public final class RustTides implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_tides_new", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle FREE = Native.bind("orekit_rs_tides_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle COEFFICIENTS = Native.bind("orekit_rs_tides_coefficients", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    /** What an ocean tide file holds: coefficients of the gravity field, or water heights to combine with load deformation. */
    public enum Format { COEFFICIENTS, HEIGHTS_IERS_LOAD, HEIGHTS_GEGOUT_LOAD }

    private static final List<Center> SUN_AND_MOON = List.of(Center.SUN, Center.MOON);

    /**
     * @param zeroTide the main gravity field contains the permanent tide (Orekit's {@code TideSystem.ZERO_TIDE})
     * @param love own Love numbers, with which the conventions, the pole tide and the permanent tide do not count, or null
     * @param raisedBy bodies that raise the tides, in Orekit's order
     */
    public record Solid(boolean zeroTide, boolean poleTide, IERSConventions conventions, LoveNumbers love, List<Center> raisedBy) {
        public Solid(boolean zeroTide, boolean poleTide) { this(zeroTide, poleTide, IERSConventions.IERS_2010, null, SUN_AND_MOON); }
        public Solid(LoveNumbers love, List<Center> raisedBy) { this(false, false, IERSConventions.IERS_2010, love, raisedBy); }
    }

    /**
     * @param file contents of a FES file, such as fes2004_Cnm-Snm.dat
     * @param amplitudes contents of the table of astronomical amplitudes (hf-fes2004.dat); only for water heights, else empty
     */
    public record Ocean(byte[] file, Format format, byte[] amplitudes, int degree, int order, boolean poleTide, IERSConventions conventions) {
        public Ocean(byte[] file, Format format, byte[] amplitudes, int degree, int order, boolean poleTide) { this(file, format, amplitudes, degree, order, poleTide, IERSConventions.IERS_2010); }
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
            MemorySegment o = arena.allocate(80, 8);
            o.set(JAVA_DOUBLE, 0, ae);
            o.set(JAVA_DOUBLE, 8, mu);
            int[] v = {ocean == null ? 0 : ocean.degree, ocean == null ? 0 : ocean.order, solid == null ? 0 : 1, solid != null && solid.zeroTide ? 1 : 0,
                solid != null && solid.poleTide ? 1 : 0, ocean != null && ocean.poleTide ? 1 : 0, ocean == null ? 0 : ocean.format.ordinal(),
                year(solid == null ? null : solid.conventions), year(ocean == null ? null : ocean.conventions), solid == null || solid.love == null ? 0 : solid.love.getSize(), solid == null ? 0 : solid.raisedBy.size()};
            MemorySegment.copy(v, 0, o, JAVA_INT, 16, v.length);
            o.set(ADDRESS, 64, love(arena, solid == null ? null : solid.love));
            o.set(ADDRESS, 72, arena.allocateFrom(JAVA_INT, solid == null ? new int[0] : solid.raisedBy.stream().mapToInt(Center::ordinal).toArray()));
            byte[] file = ocean == null ? new byte[0] : ocean.file, amplitudes = ocean == null ? file : ocean.amplitudes;
            handle = (MemorySegment) NEW.invokeExact(o, arena.allocateFrom(JAVA_BYTE, file), (long) file.length, arena.allocateFrom(JAVA_BYTE, amplitudes), (long) amplitudes.length);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IllegalArgumentException(ocean == null ? "cannot use these Love numbers" : "cannot use this ocean tide file up to degree " + ocean.degree + " and order " + ocean.order + ", or these Love numbers");
        int n = solid == null ? 0 : 24;
        if (ocean != null) for (int m = 0; m <= ocean.order; m++) n += 2 * Math.max(0, ocean.degree + 1 - Math.max(2, m));
        size = n;
    }

    private static int year(IERSConventions c) { return c == null ? 2010 : Integer.parseInt(c.name().substring(5)); }

    /** Real and imaginary part and effect on degree 4, for each degree from 0 and order up to it. */
    private static MemorySegment love(Arena arena, LoveNumbers love) {
        if (love == null) return MemorySegment.NULL;
        var all = java.util.stream.DoubleStream.builder();
        for (int n = 0; n < love.getSize(); n++) for (int m = 0; m <= n; m++) all.add(love.getReal(n, m)).add(love.getImaginary(n, m)).add(love.getPlus(n, m));
        return arena.allocateFrom(JAVA_DOUBLE, all.build().toArray());
    }

    /** The same for tides on the Earth. */
    public double[][] coefficients(RustContext c, RustEphemeris ephemeris, List<AbsoluteDate> dates) { return coefficients(c, ephemeris, null, dates); }

    /**
     * Changes of the gravity field at each date: C and S alternate, first for solid tides up to degree and order 4 and
     * then for ocean tides. Orders go from the highest to 0 and, within them, degrees from max(2, order) up.
     * @param on the frame of the body on which the tides act, or null for the Earth
     */
    public double[][] coefficients(RustContext c, RustEphemeris ephemeris, BodyFrame on, List<AbsoluteDate> dates) {
        if ((solid || on != null) && ephemeris == null) throw new IllegalArgumentException("solid tides need an ephemeris");
        double[][] all = new double[dates.size()][];
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8L * size * dates.size(), 8), planets = ephemeris == null ? MemorySegment.NULL : ephemeris.handle, place = on == null ? MemorySegment.NULL : (MemorySegment) on.write(arena);
            COEFFICIENTS.invokeExact(c.handle, handle, planets, place, (long) dates.size(), RustTles.epochs(arena, dates), out);
            for (int i = 0; i < all.length; i++) all[i] = out.asSlice(8L * size * i, 8L * size).toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        return all;
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
