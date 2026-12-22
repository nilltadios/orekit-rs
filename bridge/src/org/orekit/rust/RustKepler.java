package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import org.orekit.orbits.PositionAngleType;

import static java.lang.foreign.ValueLayout.*;

/** Keplerian elements and two-body motion in Rust, with the results of KeplerianOrbit and KeplerianPropagator. */
public final class RustKepler {
    private static final MethodHandle ANOMALY = Native.bind("orekit_rs_anomaly", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle CONVERT = Native.bind("orekit_rs_kepler_convert", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_kepler_propagate",
        FunctionDescriptor.ofVoid(JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));

    private RustKepler() { }

    private static int id(PositionAngleType t) { return switch (t) { case MEAN -> 0; case ECCENTRIC -> 1; case TRUE -> 2; }; }

    /** Converts n anomalies, each with its own eccentricity. */
    public static void anomaly(PositionAngleType from, PositionAngleType to, long n, MemorySegment e, MemorySegment anomaly, MemorySegment out) {
        try { if ((int) ANOMALY.invokeExact(id(from), id(to), n, e, anomaly, out) != 0) throw new IllegalStateException(); }
        catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** States (x, y, z, vx, vy, vz) to elements (a, e, i, argument of perigee, node, anomaly). */
    public static void elements(double mu, PositionAngleType type, long n, MemorySegment states, MemorySegment out) { convert(0, mu, type, n, states, out); }

    /** Elements to states. */
    public static void states(double mu, PositionAngleType type, long n, MemorySegment elements, MemorySegment out) { convert(1, mu, type, n, elements, out); }

    private static void convert(int back, double mu, PositionAngleType type, long n, MemorySegment in, MemorySegment out) {
        if (in.byteSize() < 48 * n || out.byteSize() < 48 * n) throw new IllegalArgumentException("buffer too small");
        try { if ((int) CONVERT.invokeExact(back, id(type), mu, n, in, out) != 0) throw new IllegalStateException(); }
        catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** States of n orbits (elements with mean anomaly at their own start) at m dates; dates come from RustTles.epochs. */
    public static void propagate(double mu, long n, MemorySegment elements, MemorySegment starts, long m, MemorySegment dates, MemorySegment out, int threads) {
        if (elements.byteSize() < 48 * n || starts.byteSize() < 16 * n || dates.byteSize() < 16 * m || out.byteSize() < 48 * n * m) throw new IllegalArgumentException("buffer too small");
        try { PROPAGATE.invokeExact(mu, n, elements, starts, m, dates, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
