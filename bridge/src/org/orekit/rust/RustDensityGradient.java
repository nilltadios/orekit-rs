package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;

/**
 * Air density (kg/m3) with four derivatives, as Orekit's models give it for dates and positions made of Gradient. A number with derivatives
 * is five doubles, the value first; a position is three of them. A date has the four derivatives (s) alone.
 */
public final class RustDensityGradient {
    private static final MethodHandle DENSITY = Native.bind("orekit_rs_density_gradient", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS,
        JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));

    /** Dates and positions, in GCRF or Earth-fixed, and the ellipsoid. */
    public record Places(double radius, double flattening, boolean inertial, long n, MemorySegment epochs, MemorySegment slopes, MemorySegment positions) {
        public Places { RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, slopes, 4); RustTroposphere.check(n, positions, 15); }
    }

    private RustDensityGradient() { }

    /** By a model whose indices of activity are given for each date, as for RustAirDensity. */
    public static void density(RustContext context, RustEphemeris sun, RustAirDensity.Model model, Places at, MemorySegment indices, MemorySegment out, int threads) {
        RustTroposphere.check(at.n, indices, model == RustAirDensity.Model.DTM2000 ? 4 : 9);
        call(context, sun.handle, MemorySegment.NULL, model.ordinal(), new double[3], at, indices, out, threads);
    }

    public static void harrisPriester(RustContext context, RustEphemeris sun, double exponent, Places at, MemorySegment out, int threads) {
        call(context, sun.handle, MemorySegment.NULL, 3, new double[] {exponent, 0, 0}, at, MemorySegment.NULL, out, threads);
    }

    /** As SimpleExponentialAtmosphere. */
    public static void exponential(RustContext context, double density, double altitude, double scale, Places at, MemorySegment out, int threads) {
        call(context, MemorySegment.NULL, MemorySegment.NULL, 4, new double[] {density, altitude, scale}, at, MemorySegment.NULL, out, threads);
    }

    /** NRLMSISE-00. */
    public static void nrlmsise00(RustContext context, RustWeather weather, Places at, MemorySegment out, int threads) {
        call(context, MemorySegment.NULL, weather.handle, 5, new double[3], at, MemorySegment.NULL, out, threads);
    }

    private static void call(RustContext context, MemorySegment sun, MemorySegment weather, int model, double[] settings, Places p, MemorySegment indices, MemorySegment out, int threads) {
        RustTroposphere.check(p.n, out, 5);
        try (Arena arena = Arena.ofConfined()) {
            RustTroposphere.status((int) DENSITY.invokeExact(context.handle, sun, weather, model, arena.allocateFrom(JAVA_DOUBLE, settings), p.radius, p.flattening,
                p.inertial ? 1 : 0, p.n, p.epochs, p.slopes, p.positions, indices, out, threads));
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }
}
