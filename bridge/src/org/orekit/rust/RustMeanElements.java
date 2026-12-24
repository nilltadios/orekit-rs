package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.orekit.forces.gravity.potential.UnnormalizedSphericalHarmonicsProvider;
import org.orekit.propagation.PropagationType;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** Semi-analytical propagation of mean elements in GCRF: the counterpart of {@code DSSTPropagator}. */
public final class RustMeanElements {
    private static final MethodHandle RATES = Native.bind("orekit_rs_mean_rates", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PARTIALS = Native.bind("orekit_rs_mean_partials", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate_mean", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle CONVERT = Native.bind("orekit_rs_convert_mean", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS));
    private static final int JOB = 32 + 25 * 8;

    private RustMeanElements() { }

    /**
     * Forces and limits of the steps (s). Fields, taken at one date, are null where they are not wanted; Orekit must add its models in this order, for the same bits,
     * and the bodies in that of {@link RustEphemeris.Body}.
     * @param given whether the elements at the start of a propagation are mean or osculating
     * @param wanted the same for its results
     * @param rate turning rate of the Earth (rad/s)
     * @param weather selects NRLMSISE-00 for drag; null for Harris-Priester
     * @param bulge exponent of the Harris-Priester day-night bulge
     * @param radius Earth radius (m), for its shadow and for drag
     * @param flattening Earth flattening, likewise
     */
    public record Settings(double mu, UnnormalizedSphericalHarmonicsProvider zonal, UnnormalizedSphericalHarmonicsProvider tesseral, UnnormalizedSphericalHarmonicsProvider j2Squared,
        AbsoluteDate fieldDate, double rate, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, RustWeather weather, double bulge, double radius, double flattening, double minStep, double maxStep, PropagationType given, PropagationType wanted) {
        /** The same with other kinds of elements. */
        public Settings elements(PropagationType given, PropagationType wanted) {
            return new Settings(mu, zonal, tesseral, j2Squared, fieldDate, rate, ephemeris, bodies, weather, bulge, radius, flattening, minStep, maxStep, given, wanted);
        }

        /** The same with another smallest step. */
        public Settings from(double minStep) {
            return new Settings(mu, zonal, tesseral, j2Squared, fieldDate, rate, ephemeris, bodies, weather, bulge, radius, flattening, minStep, maxStep, given, wanted);
        }

        MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(112, 8);
            s.set(JAVA_DOUBLE, 0, mu);
            UnnormalizedSphericalHarmonicsProvider[] fields = {zonal, tesseral, j2Squared};
            for (int i = 0; i < 3; i++) s.set(ADDRESS, 8 + 8 * i, fields[i] == null ? MemorySegment.NULL : RustMeanElements.write(arena, fields[i], fieldDate));
            s.set(ADDRESS, 32, ephemeris == null ? MemorySegment.NULL : ephemeris.handle);
            s.set(ADDRESS, 40, weather == null ? MemorySegment.NULL : weather.handle);
            MemorySegment.copy(new double[] {rate, radius, flattening, bulge, minStep, maxStep}, 0, s, JAVA_DOUBLE, 48, 6);
            s.set(JAVA_INT, 96, RustEphemeris.bits(bodies));
            s.set(JAVA_INT, 100, given == PropagationType.OSCULATING ? 1 : 0);
            s.set(JAVA_INT, 104, wanted == PropagationType.OSCULATING ? 1 : 0);
            return s;
        }
    }

    /** A gravity field as it is at a date. */
    static MemorySegment write(Arena arena, UnnormalizedSphericalHarmonicsProvider f, AbsoluteDate date) {
        int degree = f.getMaxDegree(), width = degree + 1;
        var harmonics = f.onDate(date);
        MemorySegment s = arena.allocate(40, 8), c = arena.allocate(JAVA_DOUBLE, (long) width * width), sn = arena.allocate(JAVA_DOUBLE, (long) width * width);
        for (int n = 0; n <= degree; n++) for (int m = 0; m <= Math.min(n, f.getMaxOrder()); m++) {
            c.setAtIndex(JAVA_DOUBLE, (long) n * width + m, harmonics.getUnnormalizedCnm(n, m));
            sn.setAtIndex(JAVA_DOUBLE, (long) n * width + m, harmonics.getUnnormalizedSnm(n, m));
        }
        s.set(JAVA_DOUBLE, 0, f.getMu());
        s.set(JAVA_DOUBLE, 8, f.getAe());
        s.set(JAVA_INT, 16, degree);
        s.set(JAVA_INT, 20, f.getMaxOrder());
        s.set(ADDRESS, 24, c);
        s.set(ADDRESS, 32, sn);
        return s;
    }

    /** Mean elements a, ex, ey, hx, hy, mean longitude argument, and mass, at a date. */
    public record Mean(AbsoluteDate date, double[] elements, double mass) { }

    /**
     * One satellite.
     * @param tolerances absolute and relative, by element and for the mass
     * @param area cross section for sunlight (m2), 0 to leave sunlight out
     * @param dragArea cross section for drag (m2), 0 to leave drag out
     */
    public record Job(Mean start, AbsoluteDate end, double[][] tolerances, double area, double reflection, double dragArea, double dragCoefficient) { }

    /** Elements and mass at the end and, by satellite and date, between; not numbers where a propagation failed. */
    public record Result(double[][] last, double[][][] sampled) { }

    /** Rates by all forces but the central attraction. The starts of the jobs decide how many terms count. */
    public static double[][] rates(RustContext c, Settings set, List<Job> jobs, List<Mean> at) {
        int n = at.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(48L * n, 8);
            RATES.invokeExact(c.handle, set.write(arena), (long) n, writeJobs(arena, jobs), write(arena, at), out);
            return IntStream.range(0, n).mapToObj(i -> out.asSlice(48L * i, 48).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Derivatives of the rates with the central attraction, and then of the short-period terms, for one state after the other, by rows. Forces on the surface are left out. */
    public static double[][][] partials(RustContext c, Settings set, List<Job> jobs, List<Mean> at) {
        int n = at.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(576L * n, 8);
            PARTIALS.invokeExact(c.handle, set.write(arena), (long) n, writeJobs(arena, jobs), write(arena, at), out);
            return IntStream.range(0, 2 * n).mapToObj(i -> IntStream.range(0, 6).mapToObj(j -> out.asSlice(288L * i + 48L * j, 48).toArray(JAVA_DOUBLE)).toArray(double[][]::new)).toArray(double[][][]::new);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Osculating elements for the mean ones at the start of the jobs, or the other way round; not numbers where that fails. */
    public static double[][] convert(RustContext c, Settings set, PropagationType to, List<Job> jobs) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = writeJobs(arena, jobs);
            CONVERT.invokeExact(c.handle, set.write(arena), to == PropagationType.OSCULATING ? 1 : 0, (long) jobs.size(), all);
            return IntStream.range(0, jobs.size()).mapToObj(i -> all.asSlice((long) JOB * i + 32, 48).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** @param dates where to give intermediate elements, going from the start towards the end of the jobs; may be empty */
    public static Result propagate(RustContext c, Settings set, List<Job> jobs, List<AbsoluteDate> dates) {
        int n = jobs.size(), m = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = writeJobs(arena, jobs), out = arena.allocate(56L * n * m, 8);
            long failed = (long) PROPAGATE.invokeExact(c.handle, set.write(arena), (long) n, all, (long) m, RustTles.epochs(arena, dates), out);
            double[][][] sampled = new double[n][m][];
            for (int i = 0; i < n; i++) for (int k = 0; k < m; k++) sampled[i][k] = out.asSlice(56L * (i * m + k), 56).toArray(JAVA_DOUBLE);
            return new Result(IntStream.range(0, n).mapToObj(i -> all.asSlice((long) JOB * i + 32, 56).toArray(JAVA_DOUBLE)).toArray(double[][]::new), sampled);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    static MemorySegment writeJobs(Arena arena, List<Job> jobs) {
        MemorySegment all = arena.allocate((long) JOB * jobs.size(), 8);
        for (int i = 0; i < jobs.size(); i++) {
            Job j = jobs.get(i);
            MemorySegment s = all.asSlice((long) JOB * i, JOB);
            MemorySegment.copy(RustTles.epochs(arena, List.of(j.start.date, j.end)), 0, s, 0, 32);
            MemorySegment.copy(j.start.elements, 0, s, JAVA_DOUBLE, 32, 6);
            s.set(JAVA_DOUBLE, 80, j.start.mass);
            for (int k = 0; k < 2; k++) MemorySegment.copy(j.tolerances[k], 0, s, JAVA_DOUBLE, 88 + 56 * k, 7);
            MemorySegment.copy(new double[] {j.area, j.reflection, j.dragArea, j.dragCoefficient}, 0, s, JAVA_DOUBLE, 200, 4);
        }
        return all;
    }

    private static MemorySegment write(Arena arena, List<Mean> all) {
        MemorySegment s = arena.allocate(72L * all.size(), 8);
        for (int i = 0; i < all.size(); i++) {
            MemorySegment.copy(RustTles.epochs(arena, List.of(all.get(i).date)), 0, s, 72L * i, 16);
            MemorySegment.copy(all.get(i).elements, 0, s, JAVA_DOUBLE, 72L * i + 16, 6);
            s.set(JAVA_DOUBLE, 72L * i + 64, all.get(i).mass);
        }
        return s;
    }
}
