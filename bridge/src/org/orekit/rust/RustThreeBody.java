package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * The circular restricted three-body problem: the counterpart of {@code CR3BPSystem}, {@code CR3BPForceModel}, {@code STMEquations}, {@code RichardsonExpansion},
 * {@code HaloOrbit}, {@code LyapunovOrbit}, {@code CR3BPDifferentialCorrection} and {@code CR3BPMultipleShooter}.
 */
public final class RustThreeBody {
    /** The order matches the Rust side. */
    public enum Pair { EARTH_MOON, SUN_EARTH, SUN_JUPITER }
    public enum Guess { NORTHERN_HALO, SOUTHERN_HALO, LYAPUNOV }
    /** Position and velocity on an orbit in the units of the problem. */
    public record Orbit(PVCoordinates pv, double period) { }
    /** Smallest and largest step with tolerances for position, velocity and mass. */
    public record Steps(double min, double max, double[] absolute, double[] relative) {
        void write(MemorySegment s, long at) {
            s.set(JAVA_DOUBLE, at, min);
            s.set(JAVA_DOUBLE, at + 8, max);
            MemorySegment.copy(absolute, 0, s, JAVA_DOUBLE, at + 16, 7);
            MemorySegment.copy(relative, 0, s, JAVA_DOUBLE, at + 72, 7);
        }
    }
    /** Time at the end, the state there with its derivatives by rows, the slopes of both, and the states at the times wanted; those not reached are zero. */
    public record Motion(double time, double[] state, double[] slope, double[][] sampled) { }
    /** A component from 0 to 5 of a patch, to be kept or to get a value. */
    public record Constraint(int patch, int component, double value) { }
    /** Thrown where Orekit throws. */
    public static final class Unsolved extends RuntimeException {
        public final int status;
        Unsolved(int status) { super(List.of("the motion could not be followed", "no crossing of the plane", "singular equations", "not enough variables").get(status - 1)); this.status = status; }
    }

    private static final MethodHandle DISTANCE = Native.bind("orekit_rs_three_body_distance", FunctionDescriptor.of(JAVA_DOUBLE, JAVA_INT, JAVA_INT));
    private static final MethodHandle SYSTEM = Native.bind("orekit_rs_three_body_system", FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle POTENTIAL = Native.bind("orekit_rs_three_body_potential", FunctionDescriptor.ofVoid(JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle REAL = Native.bind("orekit_rs_three_body_real", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle GUESS = Native.bind("orekit_rs_three_body_guess", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle CORRECT = Native.bind("orekit_rs_three_body_correct", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle MANIFOLD = Native.bind("orekit_rs_three_body_manifold", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle EIGEN = Native.bind("orekit_rs_eigen", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_three_body_propagate",
        FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle SHOOT = Native.bind("orekit_rs_three_body_shoot",
        FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    /** Mass ratio, distance, unit of velocity, period, positions of L1 to L5, and the distances of L1, L2 and L3 from the bodies. */
    public final double[] values;

    /**
     * @param gm gravitational coefficient of the larger body
     * @param massRatio mass of the smaller body in units of both
     * @param distance distance of the bodies (m)
     */
    public RustThreeBody(double gm, double massRatio, double distance) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(176, 8);
            if ((int) SYSTEM.invokeExact(gm, massRatio, distance, out) != 0) throw new IllegalArgumentException("no Lagrange points");
            values = out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    public double massRatio() { return values[0]; }

    /** The counterpart of {@code CR3BPConstants}. */
    public static double distance(Pair pair, int year) {
        try { return (double) DISTANCE.invokeExact(pair.ordinal(), year); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static double[] numbers(PVCoordinates pv) {
        Vector3D p = pv.getPosition(), v = pv.getVelocity();
        return new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()};
    }
    private static PVCoordinates pv(double[] a) { return new PVCoordinates(new Vector3D(a[0], a[1], a[2]), new Vector3D(a[3], a[4], a[5])); }
    private static double[][] rows(MemorySegment out, int width) {
        double[][] rows = new double[(int) (out.byteSize() / 8 / width)][];
        for (int i = 0; i < rows.length; i++) rows[i] = out.asSlice(8L * width * i, 8L * width).toArray(JAVA_DOUBLE);
        return rows;
    }
    private static void check(int status) {
        if (status > 0) throw new Unsolved(status);
        if (status < 0) throw new IllegalArgumentException("unknown body, frame, point or component");
    }

    /** Potential at each position and its derivatives by x, y, z, xx, xy, yy, xz, yz, zz. */
    public double[][] potential(List<Vector3D> positions) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 10L * positions.size());
            POTENTIAL.invokeExact(massRatio(), (long) positions.size(), arena.allocateFrom(JAVA_DOUBLE, positions.stream().flatMapToDouble(p -> Arrays.stream(p.toArray())).toArray()), out);
            return rows(out, 10);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The counterpart of {@code getRealAPV}: position, velocity and acceleration in a frame at each date. */
    public double[][] real(RustEphemeris ephemeris, Center larger, Center smaller, BodyFrame frame, List<AbsoluteDate> dates, List<PVCoordinates> states) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 9L * dates.size());
            check((int) REAL.invokeExact(arena.allocateFrom(JAVA_DOUBLE, values), ephemeris.handle, larger.ordinal(), smaller.ordinal(), frame.write(arena), (long) dates.size(),
                RustTles.epochs(arena, dates), arena.allocateFrom(JAVA_DOUBLE, states.stream().flatMapToDouble(s -> Arrays.stream(numbers(s))).toArray()), out));
            return rows(out, 9);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** First guess by Richardson's series around L1 or L2 for a size in meters, at a time and phase. */
    public Orbit guess(LagrangianPoints point, Guess kind, double size, double time, double phase) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(56, 8);
            check((int) GUESS.invokeExact(arena.allocateFrom(JAVA_DOUBLE, values), point.ordinal(), kind.ordinal(), size, time, phase, out));
            double[] a = out.toArray(JAVA_DOUBLE);
            return new Orbit(pv(a), a[6]);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The counterpart of {@code CR3BPDifferentialCorrection}. */
    public Orbit correct(boolean planar, Orbit orbit) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocateFrom(JAVA_DOUBLE, Arrays.copyOf(numbers(orbit.pv), 7));
            s.set(JAVA_DOUBLE, 48, orbit.period);
            check((int) CORRECT.invokeExact(arena.allocateFrom(JAVA_DOUBLE, values), planar ? 1 : 0, s));
            double[] a = s.toArray(JAVA_DOUBLE);
            return new Orbit(pv(a), a[6]);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The counterpart of {@code getManifolds}, for a state with derivatives over one period. */
    public PVCoordinates manifold(double[] state, boolean stable) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(48, 8);
            check((int) MANIFOLD.invokeExact(arena.allocateFrom(JAVA_DOUBLE, values), arena.allocateFrom(JAVA_DOUBLE, state), stable ? 1 : 0, out));
            return pv(out.toArray(JAVA_DOUBLE));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The counterpart of {@code EigenDecompositionNonSymmetric}: eigenvalues of a 6x6 matrix given by rows, then the eigenvectors, as real and imaginary parts. */
    public static double[] eigen(double[] matrix) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 84);
            if ((int) EIGEN.invokeExact(arena.allocateFrom(JAVA_DOUBLE, matrix), out) != 0) throw new Unsolved(3);
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Position, velocity, mass and the derivatives of a state with respect to itself. */
    public static double[] withTransition(PVCoordinates pv, double mass) {
        double[] y = Arrays.copyOf(numbers(pv), 43);
        y[6] = mass;
        for (int i = 7; i < 43; i += 7) y[i] = 1;
        return y;
    }

    /** Follows a state for a time in the units of the problem, with derivatives if wanted, and until it crosses the plane y = 0 if {@code stop}. */
    public Motion propagate(Steps steps, boolean partials, boolean stop, double[] state, double time, double... times) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment limits = arena.allocate(128, 8), out = arena.allocate(JAVA_DOUBLE, 43L * times.length), end = arena.allocate(JAVA_DOUBLE, 87);
            steps.write(limits, 0);
            check((int) PROPAGATE.invokeExact(massRatio(), limits, partials ? 1 : 0, stop ? 1 : 0, arena.allocateFrom(JAVA_DOUBLE, state), time, (long) times.length,
                arena.allocateFrom(JAVA_DOUBLE, times), out, end));
            double[] a = end.toArray(JAVA_DOUBLE);
            return new Motion(a[0], Arrays.copyOfRange(a, 1, 44), Arrays.copyOfRange(a, 44, 87), rows(out, 43));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static MemorySegment write(Arena arena, List<Constraint> list) {
        MemorySegment s = arena.allocate(24L * list.size() + 8, 8);
        for (int i = 0; i < list.size(); i++) {
            s.set(JAVA_LONG, 24L * i, list.get(i).patch);
            s.set(JAVA_LONG, 24L * i + 8, list.get(i).component);
            s.set(JAVA_DOUBLE, 24L * i + 16, list.get(i).value);
        }
        return s;
    }

    /**
     * The counterpart of {@code CR3BPMultipleShooter}.
     * @param steps for each arc
     * @param fixed components that keep their values
     * @param wanted components that must get their values
     */
    public List<TimeStampedPVCoordinates> shoot(List<TimeStampedPVCoordinates> patches, List<Steps> steps, List<Constraint> fixed, List<Constraint> wanted, boolean closed, double tolerance, int iterations) {
        int n = patches.size();
        if (steps.size() != n - 1) throw new IllegalArgumentException("one set of steps for each arc is needed");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocate(64L * n, 8), limits = arena.allocate(128L * n, 8);
            MemorySegment epochs = RustTles.epochs(arena, patches.stream().map(TimeStampedPVCoordinates::getDate).toList());
            for (int i = 0; i < n; i++) {
                MemorySegment.copy(epochs, 16L * i, s, 64L * i, 16);
                MemorySegment.copy(numbers(patches.get(i)), 0, s, JAVA_DOUBLE, 64L * i + 16, 6);
                if (i < n - 1) steps.get(i).write(limits, 128L * i);
            }
            check((int) SHOOT.invokeExact(massRatio(), closed ? 1 : 0, tolerance, iterations, (long) fixed.size(), write(arena, fixed), (long) wanted.size(), write(arena, wanted), (long) n, s, limits));
            List<TimeStampedPVCoordinates> out = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                AbsoluteDate date = new AbsoluteDate(new TimeOffset(s.get(JAVA_LONG, 64L * i), s.get(JAVA_LONG, 64L * i + 8)));
                out.add(new TimeStampedPVCoordinates(date, pv(s.asSlice(64L * i + 16, 48).toArray(JAVA_DOUBLE))));
            }
            return out;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
