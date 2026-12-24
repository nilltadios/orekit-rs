package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import org.orekit.orbits.Orbit;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** State transition matrices of the models that give the state by formula, as KeplerianHarvester, BrouwerLyddaneHarvester,
 * EcksteinHechlerHarvester and TLEHarvester compute them: derivatives of position and velocity by position and velocity at the start and by
 * the drag coefficient M2 (Brouwer-Lyddane) or B* (two-line elements). */
public final class RustMatrices {
    private static final MethodHandle ANALYTICAL = Native.bind("orekit_rs_analytical_matrices", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, JAVA_INT,
        JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));

    private static final MethodHandle TLES = Native.bind("orekit_rs_tles_matrices", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle TLE_ELEMENTS = Native.bind("orekit_rs_tles_element_matrices", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle GNSS = Native.bind("orekit_rs_gnss_matrices",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle GNSS_ELEMENTS = Native.bind("orekit_rs_gnss_element_matrices", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS, JAVA_INT));
    /** The parameters of {@code NonKeplerianDriversFactory}, in its order. */
    public static final int GNSS_PARAMETERS = 15;

    /** The order of the numbers in Rust. */
    public enum Theory { KEPLER, BROUWER_LYDDANE, ECKSTEIN_HECHLER }

    /** Gravity field with un-normalized coefficients c20 to c60; two-body motion ignores it. */
    public record Field(double radius, double mu, double... c) { }

    private RustMatrices() { }

    /** Fills out, for each orbit, with a matrix at each of its m dates, by rows of 6 values, or 7 with the derivatives by M2 last; NaN
     * where Orekit throws. The dates are those of RustTles.epochs, all dates of the first orbit first.
     * @param m2 drag coefficient (rad/s²) of every orbit, or null for none
     * @param drag whether to compute derivatives by M2 (Brouwer-Lyddane only)
     * @return for each orbit, whether it has a model, or why not */
    public static RustAnalytical.Status[] compute(Theory theory, Field field, List<? extends Orbit> orbits, double[] m2, boolean drag,
            MemorySegment dates, long m, MemorySegment out, int threads) {
        int n = orbits.size();
        if (dates.byteSize() < 16 * n * m || out.byteSize() < 48L * (drag ? 7 : 6) * n * m) throw new IllegalArgumentException("buffer too small");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(80L * n, 8), status = arena.allocate(JAVA_INT, n), f = write(arena, field);
            for (int i = 0; i < n; i++) {
                Orbit o = orbits.get(i);
                put(in, i, o.getPVCoordinates(), o.getMu(), m2 == null ? 0 : m2[i], o.getDate());
            }
            int code = (int) ANALYTICAL.invokeExact(theory.ordinal(), f, drag ? 1 : 0, (long) n, in, m, dates, out, status, threads);
            if (code != 0) throw new IllegalArgumentException("no derivatives by M2 for " + theory);
            return status(status);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The same for SGP4 and SDP4 as from TLEHarvester, in TEME, for each element set at its own m dates; with drag also the derivatives by B*. */
    public static RustAnalytical.Status[] compute(RustTles tles, boolean drag, MemorySegment dates, long m, MemorySegment out, int threads) {
        if (dates.byteSize() < 16 * tles.size * m || out.byteSize() < 48L * (drag ? 7 : 6) * tles.size * m) throw new IllegalArgumentException("buffer too small");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment status = arena.allocate(JAVA_INT, tles.size);
            TLES.invokeExact(tles.handle, drag ? 1 : 0, m, dates, out, status, threads);
            return status(status);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Fills out with the derivatives of position and velocity in TEME by the elements (mean motion, e, i, argument of perigee, node, mean anomaly) that give
     * the state at each date, like TLEHarvester.getStateJacobianVsBuilderParameters; NaN where Orekit throws. */
    public static void byElements(RustContext context, RustTles tles, MemorySegment dates, long m, MemorySegment out, int threads) {
        if (dates.byteSize() < 16 * tles.size * m || out.byteSize() < 288L * tles.size * m) throw new IllegalArgumentException("buffer too small");
        try { TLE_ELEMENTS.invokeExact(context.handle, tles.handle, m, dates, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The same for navigation satellites as from GnssHarvester, for each message of {@link RustGnss#messages} at its own m dates, in EME2000 or GCRF; with
     * parameters also the derivatives by the {@link #GNSS_PARAMETERS} parameters. */
    public static RustAnalytical.Status[] compute(RustContext context, MemorySegment messages, boolean eme2000, boolean parameters, MemorySegment dates, long m, MemorySegment out, int threads) {
        long n = messages.byteSize() / RustGnss.BROADCAST;
        if (dates.byteSize() < 16 * n * m || out.byteSize() < 48L * (parameters ? 6 + GNSS_PARAMETERS : 6) * n * m) throw new IllegalArgumentException("buffer too small");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment status = arena.allocate(JAVA_INT, n);
            if ((int) GNSS.invokeExact(context.handle, n, messages, eme2000 ? 1 : 0, parameters ? 1 : 0, m, dates, out, status, threads) != 0) throw new IllegalArgumentException("unknown message");
            return status(status);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Fills out with the derivatives of position and velocity at the reference date of each message by its elements (a, e, i, argument of perigee, node, mean
     * anomaly), like GnssHarvester.getStateJacobianVsBuilderParameters, which gives the same at every date. */
    public static void byElements(RustContext context, MemorySegment messages, boolean eme2000, MemorySegment out, int threads) {
        long n = messages.byteSize() / RustGnss.BROADCAST;
        if (out.byteSize() < 288 * n) throw new IllegalArgumentException("buffer too small");
        try { if ((int) GNSS_ELEMENTS.invokeExact(context.handle, n, messages, eme2000 ? 1 : 0, out, threads) != 0) throw new IllegalArgumentException("unknown message"); }
        catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    static MemorySegment write(Arena arena, Field field) {
        MemorySegment f = arena.allocate(JAVA_DOUBLE, 7);
        f.setAtIndex(JAVA_DOUBLE, 0, field.radius);
        f.setAtIndex(JAVA_DOUBLE, 1, field.mu);
        for (int i = 0; i < field.c.length; i++) f.setAtIndex(JAVA_DOUBLE, 2 + i, field.c[i]);
        return f;
    }

    static RustAnalytical.Status[] status(MemorySegment numbers) {
        return numbers.elements(JAVA_INT).map(s -> RustAnalytical.Status.values()[s.get(JAVA_INT, 0)]).toArray(RustAnalytical.Status[]::new);
    }

    /** One orbit for Rust, in 80 bytes. */
    private static void put(MemorySegment in, int i, PVCoordinates pv, double mu, double m2, AbsoluteDate date) {
        double[] state = KeplerParity.state(pv);
        MemorySegment.copy(state, 0, in, JAVA_DOUBLE, 80L * i, 6);
        in.set(JAVA_DOUBLE, 80L * i + 48, mu);
        in.set(JAVA_DOUBLE, 80L * i + 56, m2);
        in.set(JAVA_LONG, 80L * i + 64, date.getSeconds());
        in.set(JAVA_LONG, 80L * i + 72, date.getAttoSeconds());
    }
}
