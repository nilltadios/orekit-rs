package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.orbits.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Numerical propagation of many satellites (Dormand-Prince 8(5,3), in GCRF or, with a {@link RustPlace}, in other frames). */
public final class RustPropagation {
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATE_MANEUVERS = Native.bind("orekit_rs_propagate_maneuvers", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    static final int JOB = 32 + 25 * 8;
    static final int SETTINGS = 9 * 8 + 4 * 4 + 8 + 4 * 4 + 16 + 8;

    /**
     * What all satellites have in common.
     * @param gravity Earth gravity field, or null
     * @param ephemeris Sun, Moon and planets, or null
     * @param bodies which of them attract the satellites
     * @param mu central attraction
     * @param weather selects NRLMSISE-00 for drag; null for Harris-Priester, which needs an ephemeris with the Sun
     * @param bulge exponent of the Harris-Priester day-night bulge
     * @param radius Earth radius (m), for its shadow and for drag
     * @param flattening Earth flattening, likewise
     * @param tides solid and ocean tides, or null; solid tides need an ephemeris with the Sun
     * @param variables what to integrate, to which the tolerances of the jobs apply; Orekit's default is EQUINOCTIAL
     * @param angle the angle in it; Orekit's default is ECCENTRIC
     * @param elements the jobs and results hold these variables instead of Cartesian states; see {@link #pack}
     * @param fast interpolate precession-nutation; false gives Orekit's results bit for bit (with exact frames)
     * @param forces the less common ones on each job, or none at all
     * @param place the frame of the states, or null for GCRF around the Earth
     */
    public record Settings(RustGravity gravity, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, boolean relativity, RustWeather weather, double bulge, double mu,
        double radius, double flattening, double minStep, double maxStep, boolean fast, int threads, RustTides tides,
        OrbitParamsType variables, PositionAngleType angle, boolean elements, List<RustForces.More> forces, RustPlace place) {
        public Settings {
            if (tides != null && tides.solid && ephemeris == null) throw new IllegalArgumentException("solid tides need an ephemeris");
        }

        /** Cartesian integration. */
        public Settings(RustGravity gravity, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, boolean relativity, RustWeather weather, double bulge, double mu,
            double radius, double flattening, double minStep, double maxStep, boolean fast, int threads, RustTides tides) {
            this(gravity, ephemeris, bodies, relativity, weather, bulge, mu, radius, flattening, minStep, maxStep, fast, threads, tides, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, false, List.of(), null);
        }

        /** Cartesian integration without tides. */
        public Settings(RustGravity gravity, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, boolean relativity, RustWeather weather, double bulge, double mu,
            double radius, double flattening, double minStep, double maxStep, boolean fast, int threads) {
            this(gravity, ephemeris, bodies, relativity, weather, bulge, mu, radius, flattening, minStep, maxStep, fast, threads, null);
        }

        /** The same forces, integrating other variables. */
        public Settings integrating(OrbitParamsType variables, PositionAngleType angle, boolean elements) {
            return new Settings(gravity, ephemeris, bodies, relativity, weather, bulge, mu, radius, flattening, minStep, maxStep, fast, threads, tides, variables, angle, elements, forces, place);
        }

        /** With other planets: those of a tree of frames must be the same object. */
        public Settings with(RustEphemeris planets) { return new Settings(gravity, planets, bodies, relativity, weather, bulge, mu, radius, flattening, minStep, maxStep, fast, threads, tides, variables, angle, elements, forces, place); }

        /** The same with less common forces, those of each job. */
        public Settings with(List<RustForces.More> forces) {
            return new Settings(gravity, ephemeris, bodies, relativity, weather, bulge, mu, radius, flattening, minStep, maxStep, fast, threads, tides, variables, angle, elements, forces, place);
        }

        /** The same for states in another frame than GCRF, or null for that. */
        public Settings in(RustPlace place) {
            return new Settings(gravity, ephemeris, bodies, relativity, weather, bulge, mu, radius, flattening, minStep, maxStep, fast, threads, tides, variables, angle, elements, forces, place);
        }

        /** Gravity field only. */
        public static Settings of(RustGravity gravity, double mu, boolean fast, int threads) {
            return new Settings(gravity, null, Set.of(), false, null, 4, mu, Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 1000, fast, threads);
        }
    }

    /**
     * One satellite, with the tolerances Orekit would use.
     * @param area cross section for sunlight (m2), 0 to leave sunlight out
     * @param dragArea cross section for drag (m2), 0 to leave drag out
     */
    public record Job(AbsoluteDate start, PVCoordinates pv, double mass, double[][] tolerances, AbsoluteDate end, double area, double reflection,
        double dragArea, double dragCoefficient) {
        public Job(AbsoluteDate start, PVCoordinates pv, double mass, double[][] tolerances, AbsoluteDate end) { this(start, pv, mass, tolerances, end, 0, 0, 0, 0); }
    }

    /**
     * States as x, y, z, vx, vy, vz (or elements), mass, NaN where a propagation failed.
     * @param last state of each satellite at its end
     * @param sampled states by satellite and date, NaN outside a satellite's span
     */
    public record Result(double[][] last, double[][][] sampled, long evaluations) { }

    /** Six elements, in the order of OrbitParamsType.mapOrbitToArray, in the place of a job's position and velocity. */
    public static PVCoordinates pack(double[] e) { return new PVCoordinates(new Vector3D(e[0], e[1], e[2]), new Vector3D(e[3], e[4], e[5])); }

    /** @param dates where to give intermediate states, going from the start towards the end of the jobs; may be empty */
    public static Result run(RustContext c, Settings set, List<Job> jobs, List<AbsoluteDate> dates) {
        return run(set, jobs, dates, (s, n, all, m, epochs, out, calls) -> (long) PROPAGATE.invokeExact(c.handle, s, n, all, m, epochs, out, calls));
    }

    /** The same with manoeuvres, as {@link RustManeuvers} writes them. */
    static Result run(RustContext c, Settings set, List<Job> jobs, List<AbsoluteDate> dates, long count, MemorySegment maneuvers) {
        return count == 0 ? run(c, set, jobs, dates)
            : run(set, jobs, dates, (s, n, all, m, epochs, out, calls) -> (long) PROPAGATE_MANEUVERS.invokeExact(c.handle, s, n, all, m, epochs, out, calls, count, maneuvers));
    }

    /** The same with derivatives, unless {@code parameters} is null; {@code tangents} gets those of each satellite, see {@link RustPartials}. */
    static Result run(RustContext c, Settings set, List<Job> jobs, List<AbsoluteDate> dates, long count, MemorySegment maneuvers, int[] parameters, double[][] tangents) {
        if (parameters == null) return run(c, set, jobs, dates, count, maneuvers);
        long each = 8 * (dates.size() + 1L) * (36 + 6L * parameters.length);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment wanted = arena.allocateFrom(JAVA_INT, parameters), tangent = arena.allocate(each * jobs.size(), 8);
            Result result = run(set, jobs, dates, (s, n, all, m, epochs, out, calls) -> (long) RustPartials.PROPAGATE.invokeExact(c.handle, s, n, all, m, epochs, out, calls,
                count, maneuvers, (long) parameters.length, wanted, tangent));
            for (int i = 0; i < tangents.length; i++) tangents[i] = tangent.asSlice(each * i, each).toArray(JAVA_DOUBLE);
            return result;
        }
    }

    /** Rust gives no derivatives where Orekit has none, or loses them on the way. */
    static final String NO_DERIVATIVES = "Orekit has no derivatives of these forces: an engine is guided, or was started or stopped by a detector for which it has none";

    /** What runs the propagations. Its result is negative if it refuses the settings (-1), the manoeuvres (-2), the parameters (-3), the forces (-4) or their derivatives (-5). */
    interface Call { long run(MemorySegment settings, long n, MemorySegment jobs, long m, MemorySegment epochs, MemorySegment out, MemorySegment calls) throws Throwable; }

    /** A job as Rust reads it. */
    static void write(Arena arena, Job j, MemorySegment o) {
        MemorySegment.copy(RustTles.epochs(arena, List.of(j.start, j.end)), 0, o, 0, 32);
        double[] p = j.pv.getPosition().toArray(), v = j.pv.getVelocity().toArray();
        MemorySegment.copy(p, 0, o, JAVA_DOUBLE, 32, 3);
        MemorySegment.copy(v, 0, o, JAVA_DOUBLE, 56, 3);
        o.set(JAVA_DOUBLE, 80, j.mass);
        MemorySegment.copy(j.tolerances[0], 0, o, JAVA_DOUBLE, 88, 7);
        MemorySegment.copy(j.tolerances[1], 0, o, JAVA_DOUBLE, 144, 7);
        o.set(JAVA_DOUBLE, 200, j.area);
        o.set(JAVA_DOUBLE, 208, j.reflection);
        o.set(JAVA_DOUBLE, 216, j.dragArea);
        o.set(JAVA_DOUBLE, 224, j.dragCoefficient);
    }

    /** The settings as Rust reads them. */
    static MemorySegment write(Arena arena, Settings set) {
        MemorySegment t = arena.allocate(SETTINGS, 8);
        t.set(ADDRESS, 0, set.gravity == null ? MemorySegment.NULL : set.gravity.handle);
        t.set(ADDRESS, 8, set.ephemeris == null ? MemorySegment.NULL : set.ephemeris.handle);
        t.set(ADDRESS, 16, set.weather == null ? MemorySegment.NULL : set.weather.handle);
        double[] numbers = {set.mu, set.radius, set.flattening, set.minStep, set.maxStep, set.bulge};
        MemorySegment.copy(numbers, 0, t, JAVA_DOUBLE, 24, 6);
        int[] flags = {RustEphemeris.bits(set.bodies), set.relativity ? 1 : 0, set.fast ? 1 : 0, set.threads};
        MemorySegment.copy(flags, 0, t, JAVA_INT, 72, 4);
        t.set(ADDRESS, 88, set.tides == null ? MemorySegment.NULL : set.tides.handle);
        int[] integrated = {RustElements.id(set.variables), RustElements.id(set.angle), set.elements ? 1 : 0};
        MemorySegment.copy(integrated, 0, t, JAVA_INT, 96, 3);
        long[] code = set.forces.isEmpty() ? new long[0] : RustEvents.code(set.forces.toArray());
        t.set(ADDRESS, 112, arena.allocateFrom(JAVA_LONG, code));
        t.set(JAVA_LONG, 120, code.length);
        t.set(ADDRESS, 128, set.place == null ? MemorySegment.NULL : set.place.handle);
        return t;
    }

    static Result run(Settings set, List<Job> jobs, List<AbsoluteDate> dates, Call call) {
        int n = jobs.size(), m = dates.size();
        if (!set.forces.isEmpty() && set.forces.size() != n) throw new IllegalArgumentException("one list of forces per job");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocate((long) JOB * n, 8), calls = arena.allocate(JAVA_LONG), out = arena.allocate(56L * n * m, 8), t = write(arena, set);
            for (int i = 0; i < n; i++) write(arena, jobs.get(i), s.asSlice((long) JOB * i, JOB));
            MemorySegment epochs = RustTles.epochs(arena, dates);
            long failed = call.run(t, n, s, m, epochs, out, calls);
            if (failed < 0) throw new IllegalArgumentException(failed == -1 ? "unknown variables" : failed == -2 ? "unknown manoeuvre" : failed == -5 ? NO_DERIVATIVES : failed == -4 ? "unknown force, or no ephemeris for it" : "unknown or too many parameters");
            double[][] last = new double[n][];
            double[][][] sampled = new double[n][m][];
            for (int i = 0; i < n; i++) {
                last[i] = s.asSlice((long) JOB * i + 32, 56).toArray(JAVA_DOUBLE);
                for (int k = 0; k < m; k++) sampled[i][k] = out.asSlice(56L * (i * (long) m + k), 56).toArray(JAVA_DOUBLE);
            }
            return new Result(last, sampled, calls.get(JAVA_LONG, 0));
        } catch (IllegalArgumentException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }
}
