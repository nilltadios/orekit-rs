package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.Arrays;

import static java.lang.foreign.ValueLayout.*;

/** Random numbers of Hipparchus's {@code Well19937a}, and errors as from a {@code CorrelatedRandomVectorGenerator}. */
public final class RustRandom {
    private static final MethodHandle NUMBERS = Native.bind("orekit_rs_random", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, JAVA_INT, JAVA_LONG, ADDRESS));
    private static final MethodHandle CORRELATED = Native.bind("orekit_rs_correlated", FunctionDescriptor.of(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));

    /** What {@code nextInt}, {@code nextDouble} and {@code nextGaussian} give. */
    public enum Kind { WORD, NUMBER, NORMAL }

    private RustRandom() { }

    /** The first {@code n} numbers; words are given without their sign. */
    public static double[] numbers(int[] seed, Kind kind, int n) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8L * n, 8);
            NUMBERS.invokeExact(arena.allocateFrom(JAVA_INT, seed), (long) seed.length, kind.ordinal(), (long) n, out);
            return out.toArray(JAVA_DOUBLE);
        } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** @param rank how many normal numbers each vector takes */
    public record Errors(int rank, double[] vectors) { }

    /** As many vectors, one after the other, as there may be for {@code normal}, or null if this is no covariance. */
    public static Errors errors(double[] mean, double[][] covariance, double small, double[] normal) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8L * normal.length, 8), c = arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(covariance).flatMapToDouble(Arrays::stream).toArray());
            int rank = (int) CORRELATED.invokeExact((long) mean.length, arena.allocateFrom(JAVA_DOUBLE, mean), c, small, (long) (normal.length / mean.length), arena.allocateFrom(JAVA_DOUBLE, normal), out);
            return rank < 0 ? null : new Errors(rank, out.toArray(JAVA_DOUBLE));
        } catch (Throwable e) { throw new IllegalStateException(e); }
    }
}
