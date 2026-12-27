package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.propagation.events.EventDetectionSettings;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Optimal low thrust by Pontryagin's principle, and Lambert transfers corrected for any forces. States are 14 doubles long: position, velocity, mass, and
 * the adjoint variables of these. That of the mass is 0 if the thrust costs no mass.
 */
public final class RustControl {
    private static final MethodHandle TRANSFER = Native.bind("orekit_rs_control_transfer", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS,
        JAVA_LONG, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle EQUATIONS = Native.bind("orekit_rs_control_equations", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS,
        JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle RATES = Native.bind("orekit_rs_control_rates", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PATHS = Native.bind("orekit_rs_control_paths", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle SHOOT = Native.bind("orekit_rs_control_shoot", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle CORRECT = Native.bind("orekit_rs_lambert_correct", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS,
        ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final int SETTINGS = 112, JOB = 256, HOW = 120, SHOT = 232, ROW = 18;

    private RustControl() { }

    /** What to minimize; see the classes of Orekit with these names. */
    public enum Kind { FLIGHT_DURATION, UNBOUNDED_ENERGY_NEGLECTING_MASS, UNBOUNDED_ENERGY, BOUNDED_ENERGY, FUEL, QUADRATIC_PENALTY_FUEL, LOGARITHMIC_BARRIER_FUEL }

    /** @param thrust largest thrust (N) @param epsilon weight of the penalty, for the last two kinds */
    public record Cost(Kind kind, double thrust, double epsilon) { }

    /** @param earthFixed whether the axis is that of the Earth instead of z of GCRF */
    public record Oblateness(double j2, double radius, boolean earthFixed) { }

    /**
     * Forces, cost and integration by Dormand-Prince 8(5,3) in GCRF. Orekit gives the same results if its forces and adjoint terms are in the order: bodies as in
     * {@link RustEphemeris.Body}, J2, central attraction.
     * @param ephemeris may be null if no bodies attract
     * @param oblateness may be null
     * @param massFlowRateFactor mass lost for each second and newton (kg/N/s)
     */
    public record Settings(double mu, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, Oblateness oblateness, Cost cost, double massFlowRateFactor,
        EventDetectionSettings detection, double minStep, double maxStep, int threads) {
        public Settings { if (!bodies.isEmpty() && ephemeris == null) throw new IllegalArgumentException("bodies need an ephemeris"); }

        Settings with(Cost other) { return new Settings(mu, ephemeris, bodies, oblateness, other, massFlowRateFactor, detection, minStep, maxStep, threads); }

        private MemorySegment write(SegmentAllocator arena) {
            MemorySegment s = arena.allocate(SETTINGS, 8);
            s.set(ADDRESS, 0, ephemeris == null ? MemorySegment.NULL : ephemeris.handle);
            Oblateness o = oblateness == null ? new Oblateness(0, 0, false) : oblateness;
            double[] numbers = {mu, o.j2, o.radius, massFlowRateFactor, cost.thrust, cost.epsilon, detection.getMaxCheckInterval().currentInterval(null, true), detection.getThreshold(), minStep, maxStep};
            MemorySegment.copy(numbers, 0, s, JAVA_DOUBLE, 8, 10);
            int[] flags = {RustEphemeris.bits(bodies), oblateness == null ? 0 : o.earthFixed ? 2 : 1, cost.kind.ordinal(), detection.getMaxIterationCount(), threads};
            MemorySegment.copy(flags, 0, s, JAVA_INT, 88, 5);
            return s;
        }
    }

    /** A state to start from and when to end, with the tolerances for position, velocity and mass. */
    public record Job(AbsoluteDate start, double[] state, double[][] tolerances, AbsoluteDate end) { }

    /** @param rates rates of change of the state @param cost what the cost grows by in a second @param switches functions whose sign changes when the control does */
    public record Rates(double[] rates, double hamiltonian, double cost, double[] switches) { }

    /** States at the end and at the dates, NaN where that failed or lies beyond the end. */
    public record Path(double[] last, double[][] sampled) { }

    /**
     * How to look for the adjoint variables that lead to a wanted position and velocity.
     * @param tolerances for position, velocity and the adjoint variable of the mass
     * @param scales units of the adjoint variables
     * @param defects units of position and velocity
     */
    public record Search(double[] tolerances, int maxIterations, double[] scales, double[] defects, double stepFactor, double singular) {
        public static Search of(double position, double velocity, int maxIterations) {
            return new Search(new double[] {position, velocity, 1e-10}, maxIterations, new double[] {1, 1, 1, 1, 1, 1, 1}, new double[] {1, 1}, 1, 1e-11);
        }
    }

    /** @param failed the integration failed or the equations have no solution */
    public record Shot(boolean failed, boolean converged, int iterations, double[] start, double[] end) { }

    /**
     * Null velocities if the corrections do not lead to the wanted place, or an event stops the motion before.
     * @param failed where Orekit throws an exception; there are no iterations then
     */
    public record Corrected(boolean failed, Vector3D initial, Vector3D terminal, int iterations) {
        static final long SIZE = 64;
        static final Corrected FAILED = new Corrected(true, null, null, 0);
        static List<Corrected> read(MemorySegment rows) {
            return rows.elements(MemoryLayout.sequenceLayout(8, JAVA_DOUBLE)).map(s -> {
                double[] r = s.toArray(JAVA_DOUBLE);
                return r[7] == 2 ? FAILED : r[7] == 1 ? new Corrected(false, null, null, (int) r[6]) : new Corrected(false, new Vector3D(r[0], r[1], r[2]), new Vector3D(r[3], r[4], r[5]), (int) r[6]);
            }).toList();
        }
    }

    /** How to correct. @param tolerance largest miss in each coordinate (m) @param singular smallest element to divide by, Orekit's threshold of the matrix solver */
    public record Correcting(double tolerance, double singular, int maxIterations) {
        /** What Orekit does unless it is told otherwise. */
        public static final Correcting DEFAULT = new Correcting(1e-4, org.hipparchus.util.Precision.EPSILON, 10);
        MemorySegment write(SegmentAllocator arena) {
            MemorySegment s = arena.allocate(24, 8);
            s.set(JAVA_DOUBLE, 0, tolerance);
            s.set(JAVA_DOUBLE, 8, singular);
            s.set(JAVA_INT, 16, maxIterations);
            return s;
        }
    }

    public enum Force { KEPLER, SINGLE, THIRD, J2, INERTIAL }

    /** Frame of the body (ICRF-aligned), axes of J2 or inertial reference. Kepler uses the origin of the state. */
    public record Term(Force force, int frame, double gm, double radius, double j2) {
        public static Term kepler(double gm) { return new Term(Force.KEPLER, 0, gm, 0, 0); }
        public static Term single(int body, double gm) { return new Term(Force.SINGLE, body, gm, 0, 0); }
        public static Term third(int body, double gm) { return new Term(Force.THIRD, body, gm, 0, 0); }
        public static Term zonal(int axes, double gm, double radius, double j2) { return new Term(Force.J2, axes, gm, radius, j2); }
        public static Term inertial(int reference) { return new Term(Force.INERTIAL, reference, 0, 0, 0); }
    }

    public enum Method { MIDPOINT, CLASSICAL_RUNGE_KUTTA, LUTHER, DORMAND_PRINCE_54, DORMAND_PRINCE_853 }

    private static MemorySegment writeTerms(SegmentAllocator arena, List<Term> terms) {
        MemorySegment list = arena.allocate(32L * terms.size(), 8);
        for (int i = 0; i < terms.size(); i++) {
            Term term = terms.get(i);
            long at = 32L * i;
            list.set(JAVA_INT, at, term.force.ordinal());
            list.set(JAVA_INT, at + 4, term.frame);
            list.set(JAVA_DOUBLE, at + 8, term.gm);
            list.set(JAVA_DOUBLE, at + 16, term.radius);
            list.set(JAVA_DOUBLE, at + 24, term.j2);
        }
        return list;
    }

    /** A refused state gives a row of NaNs. The provider Hamiltonian has the adjoint variables in place of the state in the force terms (F155). */
    public record Equation(double[] rates, double hamiltonian, double providerHamiltonian) { }

    /** Use exactly the terms given, in order, with only the cost and mass flow of the settings. */
    public static List<Equation> equations(RustFrameTree tree, int frame, Settings set, List<Term> terms, List<AbsoluteDate> dates, List<double[]> states) {
        int n = states.size();
        if (dates.size() != n) throw new IllegalArgumentException("one date per state");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment list = writeTerms(arena, terms), in = arena.allocate(112L * n, 8), out = arena.allocate(128L * n, 8);
            for (int i = 0; i < n; i++) MemorySegment.copy(states.get(i), 0, in, JAVA_DOUBLE, 112L * i, 14);
            int status = (int) EQUATIONS.invokeExact(tree.handle, frame, set.write(arena), (long) terms.size(), list, (long) n, RustTles.epochs(arena, dates), in, out);
            if (status == 2) throw new IllegalArgumentException("invalid frame or non-inertial reference");
            check(status);
            List<Equation> all = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                long at = 128L * i;
                all.add(new Equation(out.asSlice(at, 112).toArray(JAVA_DOUBLE), out.get(JAVA_DOUBLE, at + 112), out.get(JAVA_DOUBLE, at + 120)));
            }
            return all;
        } catch (IllegalArgumentException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    public static List<Rates> rates(RustContext c, Settings set, List<AbsoluteDate> dates, List<double[]> states) {
        int n = states.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(112L * n, 8), out = arena.allocate(8L * ROW * n, 8);
            for (int i = 0; i < n; i++) MemorySegment.copy(states.get(i), 0, in, JAVA_DOUBLE, 112L * i, 14);
            check((int) RATES.invokeExact(c.handle, set.write(arena), (long) n, RustTles.epochs(arena, dates), in, out));
            List<Rates> all = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                double[] row = out.asSlice(8L * ROW * i, 8 * ROW).toArray(JAVA_DOUBLE);
                all.add(new Rates(Arrays.copyOf(row, 14), row[14], row[15], Arrays.stream(row, 16, 18).filter(x -> !Double.isNaN(x)).toArray()));
            }
            return all;
        } catch (IllegalArgumentException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static MemorySegment write(SegmentAllocator arena, List<Job> jobs) {
        MemorySegment s = arena.allocate((long) JOB * jobs.size(), 8);
        for (int i = 0; i < jobs.size(); i++) {
            Job j = jobs.get(i);
            long at = (long) JOB * i;
            MemorySegment.copy(RustTles.epochs(arena, List.of(j.start, j.end)), 0, s, at, 32);
            MemorySegment.copy(j.state, 0, s, JAVA_DOUBLE, at + 32, 14);
            MemorySegment.copy(j.tolerances[0], 0, s, JAVA_DOUBLE, at + 144, 7);
            MemorySegment.copy(j.tolerances[1], 0, s, JAVA_DOUBLE, at + 200, 7);
        }
        return s;
    }

    /** @param dates going from the start towards the end of the jobs; may be empty */
    public static List<Path> propagate(RustContext c, Settings set, List<Job> jobs, List<AbsoluteDate> dates) {
        int n = jobs.size(), m = dates.size() + 1;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(112L * n * m, 8);
            check((int) Math.min(0, (long) PATHS.invokeExact(c.handle, set.write(arena), (long) n, write(arena, jobs), (long) dates.size(), RustTles.epochs(arena, dates), out)));
            return paths(out, n, m);
        } catch (IllegalArgumentException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static List<Path> paths(MemorySegment out, int n, int m) {
        List<Path> all = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            double[][] rows = new double[m][];
            for (int k = 0; k < m; k++) rows[k] = out.asSlice(112L * (i * (long) m + k), 112).toArray(JAVA_DOUBLE);
            all.add(new Path(rows[0], Arrays.copyOfRange(rows, 1, m)));
        }
        return all;
    }

    private static MemorySegment search(SegmentAllocator arena, Search how) {
        MemorySegment h = arena.allocate(HOW, 8);
        MemorySegment.copy(how.tolerances, 0, h, JAVA_DOUBLE, 0, 3);
        MemorySegment.copy(how.scales, 0, h, JAVA_DOUBLE, 24, 7);
        MemorySegment.copy(how.defects, 0, h, JAVA_DOUBLE, 80, 2);
        h.set(JAVA_DOUBLE, 96, how.stepFactor);
        h.set(JAVA_DOUBLE, 104, how.singular);
        h.set(JAVA_INT, 112, how.maxIterations);
        return h;
    }

    private static MemorySegment targets(SegmentAllocator arena, int n, List<? extends PVCoordinates> targets) {
        MemorySegment wanted = arena.allocate(48L * n, 8);
        for (int i = 0; i < n; i++) {
            MemorySegment.copy(targets.get(i).getPosition().toArray(), 0, wanted, JAVA_DOUBLE, 48L * i, 3);
            MemorySegment.copy(targets.get(i).getVelocity().toArray(), 0, wanted, JAVA_DOUBLE, 48L * i + 24, 3);
        }
        return wanted;
    }

    private static List<Shot> shots(MemorySegment out, int n) {
        List<Shot> all = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            MemorySegment o = out.asSlice((long) SHOT * i, SHOT);
            int status = o.get(JAVA_INT, 228);
            all.add(new Shot(status == 2, status == 1, o.get(JAVA_INT, 224), o.asSlice(0, 112).toArray(JAVA_DOUBLE), o.asSlice(112, 112).toArray(JAVA_DOUBLE)));
        }
        return all;
    }

    /** The terms supply all forces. The three fixed-step methods take maxStep as the step. */
    public record Transfer(RustFrameTree tree, int frame, Settings set, List<Term> terms, Method method) {
        /** The state and samples are in the propagation frame. */
        public List<Path> propagate(List<Job> jobs, List<AbsoluteDate> dates) {
            int n = jobs.size(), m = dates.size() + 1;
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment out = arena.allocate(112L * n * m, 8);
                check((int) TRANSFER.invokeExact(tree.handle, frame, set.write(arena), (long) terms.size(), writeTerms(arena, terms), method.ordinal(),
                    (long) n, write(arena, jobs), frame, frame, MemorySegment.NULL, MemorySegment.NULL, MemorySegment.NULL, (long) dates.size(), RustTles.epochs(arena, dates), out));
                return paths(out, n, m);
            } catch (IllegalArgumentException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
        }

        /** Initial and target coordinates can be in other frames. Adjoints, tolerances and returned states are in the propagation frame. */
        public List<Shot> shoot(int start, int end, Search how, List<Job> jobs, List<? extends PVCoordinates> wanted) {
            int n = jobs.size();
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment out = arena.allocate((long) SHOT * n, 8);
                check((int) TRANSFER.invokeExact(tree.handle, frame, set.write(arena), (long) terms.size(), writeTerms(arena, terms), method.ordinal(),
                    (long) n, write(arena, jobs), start, end, search(arena, how), targets(arena, n, wanted), out, 0L, MemorySegment.NULL, MemorySegment.NULL));
                return shots(out, n);
            } catch (IllegalArgumentException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
        }
    }

    /** Starts from the adjoint variables in the states of the jobs. */
    public static List<Shot> shoot(RustContext c, Settings set, Search how, List<Job> jobs, List<? extends PVCoordinates> targets) {
        int n = jobs.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate((long) SHOT * n, 8);
            check((int) SHOOT.invokeExact(c.handle, set.write(arena), search(arena, how), (long) n, write(arena, jobs), targets(arena, n, targets), out));
            return shots(out, n);
        } catch (IllegalArgumentException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /**
     * Corrects the velocities at the start of the jobs so that they lead to the wanted positions at their ends, with {@code LambertDifferentialCorrector}.
     * @param set its variables are integrated; the states of the jobs are Cartesian anyway
     */
    public static List<Corrected> correct(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<Vector3D> targets, Correcting how) {
        return correct(c, set, jobs, List.of(), null, List.of(), targets, how);
    }

    /**
     * The same with manoeuvres on the way, while all detectors watch each satellite. One that they stop has no solution.
     * @param maneuvers those of each job, or an empty list
     * @param scene where the detectors look; null for none
     */
    public static List<Corrected> correct(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<RustManeuvers.Maneuver>> maneuvers, RustEvents.Scene scene,
            List<RustEvents.Detector> detectors, List<Vector3D> targets, Correcting how) {
        int n = jobs.size();
        if (targets.size() != n || !maneuvers.isEmpty() && maneuvers.size() != n) throw new IllegalArgumentException("lists of different length");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment wanted = arena.allocate(24L * n, 8), rows = arena.allocate(Corrected.SIZE * n, 8), plan = RustManeuvers.write(arena, maneuvers), manner = how.write(arena),
                watcher = scene == null ? MemorySegment.NULL : RustEvents.watcher(arena, scene, detectors);
            for (int i = 0; i < n; i++) MemorySegment.copy(targets.get(i).toArray(), 0, wanted, JAVA_DOUBLE, 24L * i, 3);
            int[] status = new int[1];
            RustPropagation.run(set, jobs, List.of(), (s, count, all, m, epochs, out, calls) -> {
                status[0] = (int) CORRECT.invokeExact(c.handle, s, count, all, wanted, manner, plan.byteSize() / RustManeuvers.SIZE, plan, watcher, rows);
                return 0;
            });
            if (status[0] != 0) throw new IllegalArgumentException(switch (status[0]) { case 2 -> "unknown manoeuvre"; case 3 -> "these detectors cannot be used here"; case 4 -> "unknown force, or no ephemeris for it";
                case 5 -> RustPropagation.NO_DERIVATIVES; default -> "unknown variables"; });
            return Corrected.read(rows);
        }
    }

    private static void check(int status) { if (status != 0) throw new IllegalArgumentException("the weight of the penalty must be between 0 and 1"); }
}
