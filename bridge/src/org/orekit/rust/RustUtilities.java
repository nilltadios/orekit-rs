package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Frames that turn ({@code AngularCoordinates}), ways over the Earth ({@code WaypointPVBuilder}), trends ({@code SecularAndHarmonic}) and the normalization of gravity fields. */
public final class RustUtilities {
    private static final MethodHandle MOTION = Native.bind("orekit_rs_motion", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle WAYPOINTS = Native.bind("orekit_rs_waypoints",
        FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FIT = Native.bind("orekit_rs_trend_fit", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_DOUBLE, JAVA_LONG));
    private static final MethodHandle VALUES = Native.bind("orekit_rs_trend_values", FunctionDescriptor.of(JAVA_DOUBLE, ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle POLYNOMIAL = Native.bind("orekit_rs_trend_polynomial", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle NORMALIZATION = Native.bind("orekit_rs_normalization", FunctionDescriptor.of(JAVA_INT, JAVA_LONG, JAVA_LONG, JAVA_INT, ADDRESS));
    private static final MethodHandle NUMBERS = Native.bind("orekit_rs_numbers", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle ROOT = Native.bind("orekit_rs_root", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS));

    private RustUtilities() { }

    /** A function of four numbers with three parts each and a plain one, whose numbers {@code ffi/utilities.rs} has; for tests. */
    static double[] numbers(boolean partial, int what, double[] x, double e) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 3);
            if ((int) NUMBERS.invokeExact(partial ? 1 : 0, what, arena.allocateFrom(JAVA_DOUBLE, x), e, out) != 0) throw new IllegalArgumentException("no function " + what);
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException t) { throw t; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Zeros of made-up functions, as {@code ffi/utilities.rs} says; null if there is none; for tests. */
    static double[] root(int way, int kind, double[] shape, double[] limits, double[] accuracy, int maxCalls) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 4);
            return (int) ROOT.invokeExact(way, kind, arena.allocateFrom(JAVA_DOUBLE, shape), arena.allocateFrom(JAVA_DOUBLE, limits), arena.allocateFrom(JAVA_DOUBLE, accuracy), maxCalls, out) == 0
                ? out.toArray(JAVA_DOUBLE) : null;
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** What can be done with motions, in the order of the Rust side, which says what each needs. */
    public enum Operation { SHIFT, AFTER, WITHOUT, REVERT, BETWEEN_VECTORS, BETWEEN_PAIRS, APPLY, TO_RODRIGUES, FROM_RODRIGUES, RATE }

    /** Quaternion, rate and acceleration. */
    public static double[] write(AngularCoordinates a) {
        Rotation q = a.getRotation();
        Vector3D r = a.getRotationRate(), s = a.getRotationAcceleration();
        return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), r.getX(), r.getY(), r.getZ(), s.getX(), s.getY(), s.getZ()};
    }

    /** The result of an operation; null if there is none. */
    public static double[] motion(Operation what, double[] a, double[] b, double t) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 10);
            if ((int) MOTION.invokeExact(what.ordinal(), arena.allocateFrom(JAVA_DOUBLE, a), arena.allocateFrom(JAVA_DOUBLE, b), t, out) != 0) return null;
            int size = switch (what) { case APPLY, TO_RODRIGUES -> 9; case RATE -> 3; default -> 10; };
            return Arrays.copyOf(out.toArray(JAVA_DOUBLE), size);
        } catch (Throwable t2) { throw new IllegalStateException(t2); }
    }

    /** How to go from one point to the next, in the order of the Rust side. */
    public enum Way { CARTESIAN, LOXODROME, GREAT_CIRCLE }

    /** Earth-fixed positions and velocities (6 numbers for each date) on a way through points, not numbers where there are none. */
    public static double[] waypoints(OneAxisEllipsoid earth, Way way, boolean waitsBefore, boolean waitsAfter, List<AbsoluteDate> dates, List<GeodeticPoint> points, List<AbsoluteDate> at) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 6L * at.size());
            double[] places = points.stream().flatMapToDouble(p -> java.util.stream.DoubleStream.of(p.getLatitude(), p.getLongitude(), p.getAltitude())).toArray();
            if ((int) WAYPOINTS.invokeExact(earth.getEquatorialRadius(), earth.getFlattening(), way.ordinal(), (waitsBefore ? 1 : 0) + (waitsAfter ? 2 : 0), (long) dates.size(), RustTles.epochs(arena, dates),
                arena.allocateFrom(JAVA_DOUBLE, places), (long) at.size(), RustTles.epochs(arena, at), out) != 0) throw new IllegalArgumentException("no way through these points");
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A polynomial and oscillations of angular {@code rates}, as {@code SecularAndHarmonic} has them: coefficients of the powers, then of cosine and sine for each rate. */
    public record Trend(int degree, double[] rates, AbsoluteDate reference, double[] coefficients) {
        public Trend { if (coefficients.length != degree + 1 + 2 * rates.length) throw new IllegalArgumentException("wrong number of coefficients"); }

        private MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(48, 8);
            s.set(JAVA_LONG, 0, degree);
            s.set(JAVA_LONG, 8, rates.length);
            s.set(ADDRESS, 16, arena.allocateFrom(JAVA_DOUBLE, rates));
            s.set(ADDRESS, 24, arena.allocateFrom(JAVA_DOUBLE, coefficients));
            MemorySegment.copy(RustTles.epochs(arena, List.of(reference)), 0, s, 32, 16);
            return s;
        }

        /** The same with coefficients fitted to values, starting from the present ones; empty if that fails. */
        public Optional<Trend> fit(List<AbsoluteDate> dates, double[] values, double[] weights, double rms, long iterations) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment s = write(arena), observed = arena.allocate(32L * dates.size(), 8), epochs = RustTles.epochs(arena, dates);
                for (int i = 0; i < dates.size(); i++) {
                    MemorySegment.copy(epochs, 16L * i, observed, 32L * i, 16);
                    observed.set(JAVA_DOUBLE, 32L * i + 16, values[i]);
                    observed.set(JAVA_DOUBLE, 32L * i + 24, weights[i]);
                }
                if ((int) FIT.invokeExact(s, (long) dates.size(), observed, rms, iterations) != 0) return Optional.empty();
                return Optional.of(new Trend(degree, rates, reference, s.get(ADDRESS, 24).reinterpret(8L * coefficients.length).toArray(JAVA_DOUBLE)));
            } catch (Throwable t) { throw new IllegalStateException(t); }
        }

        /** Value and its first two derivatives for each date, of the powers up to {@code degree} and the first oscillations; after them the sum of all amplitudes. */
        public double[] values(int degree, int harmonics, List<AbsoluteDate> dates) {
            if (degree > this.degree || harmonics > rates.length) throw new IllegalArgumentException("there are not so many");
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment out = arena.allocate(JAVA_DOUBLE, 3L * dates.size() + 1);
                out.setAtIndex(JAVA_DOUBLE, 3L * dates.size(), (double) VALUES.invokeExact(write(arena), (long) degree, (long) harmonics, (long) dates.size(), RustTles.epochs(arena, dates), out));
                return out.toArray(JAVA_DOUBLE);
            } catch (Throwable t) { throw new IllegalStateException(t); }
        }

        /** As {@code approximateAsPolynomialOnly}. */
        public Optional<double[]> polynomial(int combined, AbsoluteDate since, int degree, int harmonics, AbsoluteDate start, AbsoluteDate end, double step) {
            if (degree > this.degree || harmonics > rates.length) throw new IllegalArgumentException("there are not so many");
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment out = arena.allocate(JAVA_DOUBLE, combined + 1L);
                return (int) POLYNOMIAL.invokeExact(write(arena), (long) combined, (long) degree, (long) harmonics, RustTles.epochs(arena, List.of(since, start, end)), step, out) == 0
                    ? Optional.of(out.toArray(JAVA_DOUBLE)) : Optional.empty();
            } catch (Throwable t) { throw new IllegalStateException(t); }
        }
    }

    /** Coefficients (C, S) by degree and then order, normalized or, if they are normalized, plain ones; null if the factors are too small. */
    public static double[] normalized(boolean normalize, int degree, int order, double[] cs) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocateFrom(JAVA_DOUBLE, cs);
            return (int) NORMALIZATION.invokeExact((long) degree, (long) order, normalize ? 1 : 0, s) == 0 ? s.toArray(JAVA_DOUBLE) : null;
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
