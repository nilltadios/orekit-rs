package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import org.orekit.orbits.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Keplerian, circular and equinoctial elements in Rust, with the results of KeplerianOrbit, CircularOrbit and
 * EquinoctialOrbit. Six elements are in the order of OrbitParamsType.mapOrbitToArray; values that Orekit refuses are NaN.
 */
public final class RustElements {
    private static final MethodHandle ANGLE = Native.bind("orekit_rs_elements_angle",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle CONVERT = Native.bind("orekit_rs_elements_convert",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle SHIFT = Native.bind("orekit_rs_elements_shift",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));

    private static final MethodHandle JACOBIAN = Native.bind("orekit_rs_elements_jacobian",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));

    private RustElements() { }

    static int id(OrbitParamsType t) { return switch (t) { case CARTESIAN -> 0; case KEPLERIAN -> 1; case CIRCULAR -> 2; case EQUINOCTIAL -> 3; }; }
    static int id(PositionAngleType t) { return switch (t) { case MEAN -> 0; case ECCENTRIC -> 1; case TRUE -> 2; }; }

    private static void check(MemorySegment in, long a, MemorySegment out, long b) {
        if (in.byteSize() < 8 * a || out.byteSize() < 8 * b) throw new IllegalArgumentException("buffer too small");
    }
    private static void check(int status) { if (status != 0) throw new IllegalArgumentException("unknown elements"); }

    /** Converts n angles: ex, ey and the angle in (eccentricity, 0 and the anomaly for Keplerian elements), the angle out. */
    public static void angle(OrbitParamsType set, PositionAngleType from, PositionAngleType to, long n, MemorySegment in, MemorySegment out) {
        check(in, 3 * n, out, n);
        try { check((int) ANGLE.invokeExact(id(set), id(from), id(to), n, in, out)); } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Elements to x, y, z, vx, vy, vz. */
    public static void states(OrbitParamsType set, double mu, PositionAngleType type, long n, MemorySegment in, MemorySegment out) { convert(0, set, mu, type, n, in, out); }

    /** The inverse, as when an orbit is built from position and velocity. */
    public static void elements(OrbitParamsType set, double mu, PositionAngleType type, long n, MemorySegment in, MemorySegment out) { convert(1, set, mu, type, n, in, out); }

    /** The inverse, as when an orbit is built from a CartesianOrbit; the last digits differ. */
    public static void elementsOfOrbit(OrbitParamsType set, double mu, PositionAngleType type, long n, MemorySegment in, MemorySegment out) { convert(2, set, mu, type, n, in, out); }

    private static void convert(int way, OrbitParamsType set, double mu, PositionAngleType type, long n, MemorySegment in, MemorySegment out) {
        check(in, 6 * n, out, 6 * n);
        try { check((int) CONVERT.invokeExact(id(set), way, id(type), mu, n, in, out)); } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Partial derivatives of the elements, row by row, with respect to x, y, z, vx, vy, vz; from elements, or from states as if of a CartesianOrbit. */
    public static void jacobian(OrbitParamsType set, boolean states, double mu, PositionAngleType type, long n, MemorySegment in, MemorySegment out) {
        check(in, 6 * n, out, 36 * n);
        try { check((int) JACOBIAN.invokeExact(id(set), states ? 2 : 0, id(type), mu, n, in, out)); } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Two-body motion: six elements and a duration (s) in; six elements, then x, y, z, vx, vy, vz out. */
    public static void shift(OrbitParamsType set, double mu, PositionAngleType type, long n, MemorySegment in, MemorySegment out) {
        check(in, 7 * n, out, 12 * n);
        try { check((int) SHIFT.invokeExact(id(set), id(type), mu, n, in, out)); } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
