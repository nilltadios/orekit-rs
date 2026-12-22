package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Numerical propagation of many satellites (Dormand-Prince 8(5,3), Cartesian coordinates in GCRF). */
public final class RustPropagation {
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final int JOB = 32 + 25 * 8, SETTINGS = 9 * 8 + 4 * 4 + 8;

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
     * @param fast interpolate precession-nutation; false gives Orekit's results bit for bit (with exact frames)
     * @param tides solid and ocean tides, or null; solid tides need an ephemeris with the Sun
     */
    public record Settings(RustGravity gravity, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, boolean relativity, RustWeather weather, double bulge, double mu,
        double radius, double flattening, double minStep, double maxStep, boolean fast, int threads, RustTides tides) {
        public Settings {
            if (tides != null && tides.solid && ephemeris == null) throw new IllegalArgumentException("solid tides need an ephemeris");
        }
        /** Without tides. */
        public Settings(RustGravity gravity, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, boolean relativity, RustWeather weather, double bulge, double mu,
            double radius, double flattening, double minStep, double maxStep, boolean fast, int threads) {
            this(gravity, ephemeris, bodies, relativity, weather, bulge, mu, radius, flattening, minStep, maxStep, fast, threads, null);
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
     * States as x, y, z, vx, vy, vz, mass, NaN where a propagation failed.
     * @param last state of each satellite at its end
     * @param sampled states by satellite and date, NaN outside a satellite's span
     */
    public record Result(double[][] last, double[][][] sampled, long evaluations) { }

    /** @param dates where to give intermediate states, going from the start towards the end of the jobs; may be empty */
    public static Result run(RustContext c, Settings set, List<Job> jobs, List<AbsoluteDate> dates) {
        int n = jobs.size(), m = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocate((long) JOB * n, 8), calls = arena.allocate(JAVA_LONG), out = arena.allocate(56L * n * m, 8), t = arena.allocate(SETTINGS, 8);
            for (int i = 0; i < n; i++) {
                Job j = jobs.get(i);
                MemorySegment o = s.asSlice((long) JOB * i, JOB);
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
            t.set(ADDRESS, 0, set.gravity == null ? MemorySegment.NULL : set.gravity.handle);
            t.set(ADDRESS, 8, set.ephemeris == null ? MemorySegment.NULL : set.ephemeris.handle);
            t.set(ADDRESS, 16, set.weather == null ? MemorySegment.NULL : set.weather.handle);
            double[] numbers = {set.mu, set.radius, set.flattening, set.minStep, set.maxStep, set.bulge};
            MemorySegment.copy(numbers, 0, t, JAVA_DOUBLE, 24, 6);
            int[] flags = {RustEphemeris.bits(set.bodies), set.relativity ? 1 : 0, set.fast ? 1 : 0, set.threads};
            MemorySegment.copy(flags, 0, t, JAVA_INT, 72, 4);
            t.set(ADDRESS, 88, set.tides == null ? MemorySegment.NULL : set.tides.handle);
            MemorySegment epochs = RustTles.epochs(arena, dates);
            long failed = (long) PROPAGATE.invokeExact(c.handle, t, (long) n, s, (long) m, epochs, out, calls);
            double[][] last = new double[n][];
            double[][][] sampled = new double[n][m][];
            for (int i = 0; i < n; i++) {
                last[i] = s.asSlice((long) JOB * i + 32, 56).toArray(JAVA_DOUBLE);
                for (int k = 0; k < m; k++) sampled[i][k] = out.asSlice(56L * (i * (long) m + k), 56).toArray(JAVA_DOUBLE);
            }
            return new Result(last, sampled, calls.get(JAVA_LONG, 0));
        } catch (Throwable e) { throw new IllegalStateException(e); }
    }
}
