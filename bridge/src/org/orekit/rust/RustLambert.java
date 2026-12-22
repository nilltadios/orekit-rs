package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;

/** Lambert's problem in Rust, with the results of LambertSolver and its default tolerances. */
public final class RustLambert {
    private static final MethodHandle SOLVE = Native.bind("orekit_rs_lambert",
        FunctionDescriptor.of(JAVA_LONG, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));

    private RustLambert() { }

    /**
     * Solves n problems, each given as start position, end position (m) and time of flight (s).
     * @param revolutions highest number of full revolutions wanted
     * @param out start and end velocity for 2 * revolutions + 1 slots per problem: the direct transfer, then the low and
     * the high path for each number of revolutions; NaN where there is no solution
     * @return number of solutions
     */
    public static long solve(double mu, boolean posigrade, int revolutions, long n, MemorySegment problems, MemorySegment out, int threads) {
        if (revolutions < 0 || problems.byteSize() < 56 * n || out.byteSize() < 48 * n * (2L * revolutions + 1)) throw new IllegalArgumentException("buffer too small");
        try { return (long) SOLVE.invokeExact(mu, posigrade ? 1 : 0, revolutions, n, problems, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
