package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.control.heuristics.lambert.*;

import static java.lang.foreign.ValueLayout.*;

/** Lambert's problem in Rust, with the results of LambertSolver. */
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

    private static final MethodHandle SOLUTIONS = Native.bind("orekit_rs_lambert_solutions", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS)),
        JACOBIAN = Native.bind("orekit_rs_lambert_jacobian", FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, ADDRESS, JAVA_DOUBLE, ADDRESS));
    private static final long SIZE = 64;

    /** @param velocities at the start and at the end (m/s) */
    public record Solution(int revolutions, LambertPathType path, LambertOrbitType orbit, Vector3D[] velocities) { }

    /** All solutions of one problem in the order of Orekit; none, and the reason why. @param most the highest number of revolutions if more were wanted, else -1 */
    public record Solutions(List<Solution> found, int most) { }

    /**
     * LambertSolver.solve with any settings.
     * @param positions at the start and at the end (m)
     * @param revolutions the wanted number, or -1 for all
     */
    public static Solutions solve(double mu, HouseholderParameters search, boolean posigrade, Vector3D[] positions, double time, int revolutions) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(96, 8);
            Vector3D p = positions[0], q = positions[1];
            MemorySegment.copy(new double[] {mu, p.getX(), p.getY(), p.getZ(), q.getX(), q.getY(), q.getZ(), time, search.getAbsoluteTolerance(), search.getRelativeTolerance()}, 0, in, JAVA_DOUBLE, 0, 10);
            in.set(JAVA_INT, 80, search.getMaxIterations());
            in.set(JAVA_INT, 84, posigrade ? 1 : 0);
            in.set(JAVA_LONG, 88, revolutions);
            for (long room = 64; ; room *= 16) {
                MemorySegment out = arena.allocate(SIZE * room, 8);
                long n = (long) SOLUTIONS.invokeExact(in, room, out);
                if (n > room) continue;
                List<Solution> all = new ArrayList<>();
                for (int i = 0; i < n; i++) {
                    MemorySegment o = out.asSlice(SIZE * i, SIZE);
                    double[] v = o.asSlice(0, 48).toArray(JAVA_DOUBLE);
                    all.add(new Solution(o.get(JAVA_INT, 48), new LambertPathType[] {LambertPathType.LOW_PATH, LambertPathType.HIGH_PATH, LambertPathType.MIN_ENERGY_PATH}[o.get(JAVA_INT, 52)],
                        LambertOrbitType.values()[o.get(JAVA_INT, 56)], new Vector3D[] {new Vector3D(v[0], v[1], v[2]), new Vector3D(v[3], v[4], v[5])}));
                }
                return new Solutions(n < 0 ? null : all, n < -1 ? (int) (-2 - n) : -1);
            }
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** LambertSolver.computeJacobian: how the velocities at both ends change with the date and position of the start and of the end, by rows; null if it cannot be computed. */
    public static double[] jacobian(double mu, Vector3D position, Vector3D velocity, double time) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8 * 48, 8);
            Vector3D p = position, v = velocity;
            int status = (int) JACOBIAN.invokeExact(mu, arena.allocateFrom(JAVA_DOUBLE, p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()), time, out);
            return status == 0 ? out.toArray(JAVA_DOUBLE) : null;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
