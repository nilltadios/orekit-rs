package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.rust.RustThreeBody.Constraint;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Motion without a central body, in the frame of any body: the counterpart of a {@code NumericalPropagator} with {@code AbsolutePVCoordinates}, and {@code MultipleShooter}. */
public final class RustFreeMotion {
    /**
     * {@code CR3BPForceModel}, {@code SingleBodyAbsoluteAttraction}, {@code SingleBodyRelativeAttraction}, {@code ThirdBodyAttraction} (and {@code ThirdBodyAttractionEpoch}) and
     * {@code InertialForces}. The order matches the Rust side.
     */
    public enum Kind { RESTRICTED, ABSOLUTE, RELATIVE, THIRD, INERTIAL, INERTIAL_IN }
    /**
     * An acceleration.
     * @param value gravitational coefficient of the body, or the mass ratio for {@code RESTRICTED}
     * @param from the frame that {@code INERTIAL} refers to
     */
    public record Pull(Kind kind, Center body, double value, BodyFrame from, int inTree) {
        public Pull(Kind kind, Center body, double value, BodyFrame from) { this(kind, body, value, from, 0); }
        /** Inertial forces with respect to a frame in the tree of a {@link RustPlace}. */
        public static Pull inertial(int inTree) { return new Pull(Kind.INERTIAL_IN, Center.EARTH, 0, GCRF, inTree); }
        public static Pull restricted(double massRatio) { return new Pull(Kind.RESTRICTED, Center.EARTH, massRatio, GCRF); }
        public static Pull of(Kind kind, Center body, double gm) { return new Pull(kind, body, gm, GCRF); }
        public static Pull inertial(BodyFrame from) { return new Pull(Kind.INERTIAL, Center.EARTH, 0, from); }
    }
    /** A plane through the origin where the motion ends. */
    public record Plane(Vector3D normal, double maxCheck, double threshold, int maxCalls) { }
    /**
     * How to move.
     * @param central gravitational coefficient of the origin, or NaN for none
     * @param stop where to stop, or null
     * @param tides tides of a body, or null; unlike those of the settings they do not need GCRF
     * @param tidesOn the frame that is fixed to that body
     * @param laws the frame in which the attitudes are given
     * @param maneuvers impulses and burns, whose nodes and apsides are those in the frame of the motion
     */
    public record Motion(BodyFrame frame, double central, Plane stop, List<Pull> pulls, RustTides tides, BodyFrame tidesOn, BodyFrame laws, List<Maneuver> maneuvers) {
        static final long SIZE = 248;
        public Motion(BodyFrame frame, double central, Plane stop, List<Pull> pulls) { this(frame, central, stop, pulls, null, GCRF); }
        public Motion(BodyFrame frame, double central, Plane stop, List<Pull> pulls, RustTides tides, BodyFrame tidesOn) { this(frame, central, stop, pulls, tides, tidesOn, GCRF, List.of()); }
        /** The same with manoeuvres. */
        public Motion with(BodyFrame laws, List<Maneuver> maneuvers) { return new Motion(frame, central, stop, pulls, tides, tidesOn, laws, maneuvers); }
        void write(Arena arena, MemorySegment s) {
            MemorySegment.copy(frame.write(arena), 0, s, 0, 64);
            s.set(JAVA_DOUBLE, 64, central);
            s.set(ADDRESS, 72, stop == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, stop.normal.getX(), stop.normal.getY(), stop.normal.getZ(), stop.maxCheck, stop.threshold, stop.maxCalls));
            MemorySegment all = arena.allocate(80L * pulls.size() + 8, 8);
            for (int i = 0; i < pulls.size(); i++) {
                Pull p = pulls.get(i);
                all.set(JAVA_INT, 80L * i, p.kind.ordinal());
                all.set(JAVA_INT, 80L * i + 4, p.kind == Kind.INERTIAL_IN ? p.inTree : p.body.ordinal());
                all.set(JAVA_DOUBLE, 80L * i + 8, p.value);
                MemorySegment.copy(p.from.write(arena), 0, all, 80L * i + 16, 64);
            }
            s.set(JAVA_LONG, 80, pulls.size());
            s.set(ADDRESS, 88, all);
            s.set(ADDRESS, 96, tides == null ? MemorySegment.NULL : tides.handle);
            MemorySegment.copy(tidesOn.write(arena), 0, s, 104, 64);
            MemorySegment.copy(laws.write(arena), 0, s, 168, 64);
            s.set(JAVA_LONG, 232, maneuvers.size());
            s.set(ADDRESS, 240, RustManeuvers.write(arena, List.of(maneuvers)));
        }
    }
    /** What to add to the states: nothing, derivatives with respect to the start and to parameters, or those with respect to the start and its date as in {@code EpochDerivativesEquations}. */
    public enum Partials { NONE, PARAMETERS, EPOCH }
    /** Time and slope at the end, and position, velocity, mass and derivatives there and at the dates wanted; those not reached are zero. Then what detectors have found. */
    public record Result(double time, double[] slope, double[] last, double[][] sampled, List<RustEvents.Event> events) { }
    /** Thrown where Orekit throws. */
    public static final class Lost extends RuntimeException { Lost(String message) { super(message); } }

    private static final BodyFrame GCRF = new BodyFrame(Center.EARTH, Axes.ICRF);
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_free_propagate_limited",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle CORRECT = Native.bind("orekit_rs_free_correct", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle SHOOT = Native.bind("orekit_rs_free_shoot",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_INT));

    private RustFreeMotion() { }

    /**
     * Follows one spacecraft.
     * @param set the ephemeris, the steps and forces near the Earth, which need GCRF; the central attraction there is for relativity only
     * @param parameters 0 central attraction, 1 drag coefficient, 2 reflection coefficient, 3 and up the coefficients of the pulls
     */
    public static Result propagate(RustContext c, RustPropagation.Settings set, Motion motion, RustPropagation.Job job, List<AbsoluteDate> dates, Partials partials, int... parameters) {
        return propagate(c, set, motion, job, dates, null, List.of(), partials, parameters);
    }

    /**
     * The same while detectors look for events, as in {@link RustEvents#propagate}.
     * @param scene where they look, with the attitude of the spacecraft in the frame of the laws; null for no detectors
     */
    public static Result propagate(RustContext c, RustPropagation.Settings set, Motion motion, RustPropagation.Job job, List<AbsoluteDate> dates, RustEvents.Scene scene,
            List<RustEvents.Detector> detectors, Partials partials, int... parameters) {
        return propagateLimited(c, set, motion, job, dates, scene, detectors, 0, partials, parameters);
    }

    static Result propagateLimited(RustContext c, RustPropagation.Settings set, Motion motion, RustPropagation.Job job, List<AbsoluteDate> dates, RustEvents.Scene scene,
            List<RustEvents.Detector> detectors, long zeroLimit, Partials partials, int... parameters) {
        int width = 7 + switch (partials) { case NONE -> 0; case PARAMETERS -> 36 + 6 * parameters.length; case EPOCH -> 42; };
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (dates.size() + 1L) * width + 8), free = arena.allocate(Motion.SIZE, 8), wanted = arena.allocate(4L * parameters.length + 4, 4);
            motion.write(arena, free);
            MemorySegment.copy(parameters, 0, wanted, JAVA_INT, 0, parameters.length);
            int[] status = new int[1];
            MemorySegment watcher = scene == null ? MemorySegment.NULL : RustEvents.watcher(arena, scene, detectors), rows = arena.allocate(ADDRESS), count = arena.allocate(JAVA_LONG);
            List<RustEvents.Event> events = new ArrayList<>();
            RustPropagation.run(set, List.of(job), dates, (s, n, all, m, epochs, unused, calls) -> {
                status[0] = (int) PROPAGATE.invokeExact(c.handle, s, free, all, partials.ordinal(), (long) parameters.length, wanted, m, epochs, out, watcher, rows, count, zeroLimit);
                if (rows.get(ADDRESS, 0).address() != 0) events.addAll(RustEvents.take(rows.get(ADDRESS, 0), count));
                return 0;
            });
            if (status[0] == -5) throw new IllegalArgumentException(RustPropagation.NO_DERIVATIVES);
            if (status[0] == -6) throw new IllegalArgumentException("these detectors cannot be used here");
            if (status[0] < 0) throw new IllegalArgumentException("unknown body, frame or parameter, or forces that do not fit the frame");
            if (status[0] > 0) throw new Lost("the motion could not be followed");
            double[] a = out.toArray(JAVA_DOUBLE);
            int end = width * dates.size();
            double[][] sampled = new double[dates.size()][];
            for (int i = 0; i < sampled.length; i++) sampled[i] = Arrays.copyOfRange(a, width * i, width * (i + 1));
            return new Result(a[end], Arrays.copyOfRange(a, end + 1, end + 8), Arrays.copyOfRange(a, end + 8, a.length), sampled, events);
        }
    }

    /**
     * Corrects the velocity at the start of the job so that it leads to a position in the frame of the motion, as {@link RustControl#correct} does.
     * @param scene as for {@link #propagate}, or null for no detectors
     */
    public static RustControl.Corrected correct(RustContext c, RustPropagation.Settings set, Motion motion, RustPropagation.Job job, Vector3D target, RustControl.Correcting how, RustEvents.Scene scene,
            List<RustEvents.Detector> detectors) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment free = arena.allocate(Motion.SIZE, 8), row = arena.allocate(RustControl.Corrected.SIZE, 8), wanted = arena.allocateFrom(JAVA_DOUBLE, target.toArray()), manner = how.write(arena),
                watcher = scene == null ? MemorySegment.NULL : RustEvents.watcher(arena, scene, detectors);
            motion.write(arena, free);
            int[] status = new int[1];
            RustPropagation.run(set, List.of(job), List.of(), (s, n, all, m, epochs, unused, calls) -> { status[0] = (int) CORRECT.invokeExact(c.handle, s, free, all, wanted, manner, watcher, row); return 0; });
            if (status[0] == -5) throw new IllegalArgumentException(RustPropagation.NO_DERIVATIVES);
            if (status[0] != 0) throw new IllegalArgumentException(status[0] == -6 ? "these detectors cannot be used here" : "unknown body or frame, or forces that do not fit the frame");
            return RustControl.Corrected.read(row).getFirst();
        }
    }

    /** A point on a trajectory. The mass only counts until the first correction, after which Orekit takes 1000 kg. */
    public record Patch(AbsoluteDate date, PVCoordinates pv, double mass) { }

    /**
     * Moves points on a trajectory until the arcs between them join.
     * @param settings the forces and steps of each arc, with zero areas for drag and sunlight
     * @param motions of each arc, in the same frame, with their manoeuvres
     * @param tolerances of each arc
     * @param fixed components that keep their values, or the date if the component is -1
     * @param wanted components that must get their values
     * @param length unit of length (m) for the equations, as {@code time} (s) for times
     */
    public static List<Patch> shoot(RustContext c, List<RustPropagation.Settings> settings, List<Motion> motions, List<double[][]> tolerances, List<Patch> patches, List<Constraint> fixed, List<Constraint> wanted,
            double length, double time, double tolerance, int iterations) {
        int n = motions.size();
        if (patches.size() != n + 1 || settings.size() != n || tolerances.size() != n) throw new IllegalArgumentException("one more patch than arcs is needed");
        List<Arc> arcs = new ArrayList<>();
        for (int i = 0; i < n; i++) arcs.add(new Arc(settings.get(i), motions.get(i), tolerances.get(i), 0, 0, 0, 0));
        return shoot(c, arcs, patches, fixed, wanted, length, time, tolerance, iterations);
    }

    /** Forces and integration settings between two successive patches. */
    public record Arc(RustPropagation.Settings settings, Motion motion, double[][] tolerances, double area, double reflection, double dragArea, double dragCoefficient) {
        public Arc(RustPropagation.Settings settings, Motion motion, RustPropagation.Job job) {
            this(settings, motion, job.tolerances(), job.area(), job.reflection(), job.dragArea(), job.dragCoefficient());
        }
    }

    /** Multiple shooting with the same choice of forces as in propagation. The patches give the dates, positions, velocities and masses. */
    public static List<Patch> shoot(RustContext c, List<Arc> arcs, List<Patch> patches, List<Constraint> fixed, List<Constraint> wanted,
            double length, double time, double tolerance, int iterations) {
        int n = arcs.size();
        if (patches.size() != n + 1) throw new IllegalArgumentException("one more patch than arcs is needed");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment sets = arena.allocate((long) RustPropagation.SETTINGS * n, 8), free = arena.allocate(Motion.SIZE * n, 8), jobs = arena.allocate((long) RustPropagation.JOB * n, 8), s = arena.allocate(72L * (n + 1), 8);
            for (int i = 0; i < n; i++) {
                Arc a = arcs.get(i);
                Patch p = patches.get(i);
                MemorySegment.copy(RustPropagation.write(arena, a.settings), 0, sets, (long) RustPropagation.SETTINGS * i, RustPropagation.SETTINGS);
                a.motion.write(arena, free.asSlice(Motion.SIZE * i, Motion.SIZE));
                var job = new RustPropagation.Job(p.date, p.pv, p.mass, a.tolerances, patches.get(i + 1).date, a.area, a.reflection, a.dragArea, a.dragCoefficient);
                RustPropagation.write(arena, job, jobs.asSlice((long) RustPropagation.JOB * i, RustPropagation.JOB));
            }
            MemorySegment epochs = RustTles.epochs(arena, patches.stream().map(Patch::date).toList());
            for (int i = 0; i <= n; i++) {
                Patch p = patches.get(i);
                MemorySegment.copy(epochs, 16L * i, s, 72L * i, 16);
                MemorySegment.copy(p.pv.getPosition().toArray(), 0, s, JAVA_DOUBLE, 72L * i + 16, 3);
                MemorySegment.copy(p.pv.getVelocity().toArray(), 0, s, JAVA_DOUBLE, 72L * i + 40, 3);
                s.set(JAVA_DOUBLE, 72L * i + 64, p.mass);
            }
            int status = (int) SHOOT.invokeExact(c.handle, (long) n, sets, free, jobs, s, (long) fixed.size(), RustThreeBody.write(arena, fixed), (long) wanted.size(), RustThreeBody.write(arena, wanted),
                arena.allocateFrom(JAVA_DOUBLE, length, time), tolerance, iterations);
            if (status > 0) throw new Lost(status == 1 ? "the motion could not be followed" : status == 3 ? "singular equations" : "not enough variables");
            if (status == -5) throw new IllegalArgumentException(RustPropagation.NO_DERIVATIVES);
            if (status < 0) throw new IllegalArgumentException("unknown body, frame or component, or forces that do not fit the frame");
            List<Patch> out = new ArrayList<>();
            for (int i = 0; i <= n; i++) {
                double[] a = s.asSlice(72L * i + 16, 56).toArray(JAVA_DOUBLE);
                out.add(new Patch(new AbsoluteDate(new TimeOffset(s.get(JAVA_LONG, 72L * i), s.get(JAVA_LONG, 72L * i + 8))),
                    new PVCoordinates(new Vector3D(a[0], a[1], a[2]), new Vector3D(a[3], a[4], a[5])), a[6]));
            }
            return out;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
