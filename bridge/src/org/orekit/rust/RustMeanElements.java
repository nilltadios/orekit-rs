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
    private static final MethodHandle PARTIALS = Native.bind("orekit_rs_mean_partials", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate_mean", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATE_PARTIALS = Native.bind("orekit_rs_propagate_mean_partials", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle CONVERT = Native.bind("orekit_rs_convert_mean", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS));
    private static final MethodHandle NAMED = Native.bind("orekit_rs_mean_parameters", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    static final int JOB = 32 + 27 * 8;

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
        AbsoluteDate fieldDate, double rate, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, RustWeather weather, double bulge, double radius, double flattening, double minStep, double maxStep, PropagationType given, PropagationType wanted,
        RustForces.Air air, RustGravity.Varying varying, RustPlace place, int grid) {
        static final long SIZE = 136;
        public Settings(double mu, UnnormalizedSphericalHarmonicsProvider zonal, UnnormalizedSphericalHarmonicsProvider tesseral, UnnormalizedSphericalHarmonicsProvider j2Squared,
            AbsoluteDate fieldDate, double rate, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, RustWeather weather, double bulge, double radius, double flattening, double minStep, double maxStep, PropagationType given, PropagationType wanted) {
            this(mu, zonal, tesseral, j2Squared, fieldDate, rate, ephemeris, bodies, weather, bulge, radius, flattening, minStep, maxStep, given, wanted, null, null, null, 0);
        }

        private Settings with(double minStep, double maxStep, PropagationType given, PropagationType wanted, RustForces.Air air, RustGravity.Varying varying) {
            return new Settings(mu, zonal, tesseral, j2Squared, fieldDate, rate, ephemeris, bodies, weather, bulge, radius, flattening, minStep, maxStep, given, wanted, air, varying, place, grid);
        }

        /** The same in another frame than GCRF. The place must stay open as long as this is used. */
        public Settings in(RustPlace place) { return new Settings(mu, zonal, tesseral, j2Squared, fieldDate, rate, ephemeris, bodies, weather, bulge, radius, flattening, minStep, maxStep, given, wanted, air, varying, place, grid); }

        /** The same with short-period terms at so many dates of each step, or below zero at one for each such span in seconds, or as usual for 0. */
        public Settings grid(int grid) { return new Settings(mu, zonal, tesseral, j2Squared, fieldDate, rate, ephemeris, bodies, weather, bulge, radius, flattening, minStep, maxStep, given, wanted, air, varying, place, grid); }

        /** The same with other kinds of elements. */
        public Settings elements(PropagationType given, PropagationType wanted) { return with(minStep, maxStep, given, wanted, air, varying); }

        /** The same with another smallest step. */
        public Settings from(double minStep) { return with(minStep, maxStep, given, wanted, air, varying); }

        /** The same with any atmosphere for drag, whatever the space weather and the exponent say. */
        public Settings with(RustForces.Air air) { return with(minStep, maxStep, given, wanted, air, varying); }

        /** The same with gravity that changes with time: coefficients of this file up to the degrees and orders of the fields, of which nothing else counts. It must stay open as long as this is used. */
        public Settings with(RustGravity.Varying varying) { return with(minStep, maxStep, given, wanted, air, varying); }

        Settings equalSteps(double step) { return with(step, step, given, wanted, air, varying); }

        MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(SIZE, 8);
            s.set(JAVA_DOUBLE, 0, mu);
            UnnormalizedSphericalHarmonicsProvider[] fields = {zonal, tesseral, j2Squared};
            for (int i = 0; i < 3; i++) s.set(ADDRESS, 8 + 8 * i, fields[i] == null ? MemorySegment.NULL : RustMeanElements.write(arena, fields[i], fieldDate, varying));
            s.set(ADDRESS, 32, ephemeris == null ? MemorySegment.NULL : ephemeris.handle);
            s.set(ADDRESS, 40, weather == null ? MemorySegment.NULL : weather.handle);
            MemorySegment.copy(new double[] {rate, radius, flattening, bulge, minStep, maxStep}, 0, s, JAVA_DOUBLE, 48, 6);
            s.set(JAVA_INT, 96, RustEphemeris.bits(bodies));
            s.set(JAVA_INT, 100, given == PropagationType.OSCULATING ? 1 : 0);
            s.set(JAVA_INT, 104, wanted == PropagationType.OSCULATING ? 1 : 0);
            s.set(JAVA_INT, 108, grid);
            s.set(ADDRESS, 112, air == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_LONG, air.code()));
            s.set(JAVA_LONG, 120, air == null ? 0 : air.code().length);
            s.set(ADDRESS, 128, place == null ? MemorySegment.NULL : place.handle);
            return s;
        }
    }

    /** A gravity field as it is at a date. */
    static MemorySegment write(Arena arena, UnnormalizedSphericalHarmonicsProvider f, AbsoluteDate date) { return write(arena, f, date, null); }

    private static MemorySegment write(Arena arena, UnnormalizedSphericalHarmonicsProvider f, AbsoluteDate date, RustGravity.Varying file) {
        int degree = f.getMaxDegree(), width = degree + 1;
        var harmonics = f.onDate(date);
        MemorySegment s = arena.allocate(48, 8), c = arena.allocate(JAVA_DOUBLE, (long) width * width), sn = arena.allocate(JAVA_DOUBLE, (long) width * width);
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
        s.set(ADDRESS, 40, file == null ? MemorySegment.NULL : file.handle);
        return s;
    }

    /** Mean elements a, ex, ey, hx, hy, mean longitude argument, and mass, at a date. */
    public record Mean(AbsoluteDate date, double[] elements, double mass) { }

    /**
     * One satellite.
     * @param tolerances absolute and relative, by element and for the mass
     * @param area cross section for sunlight (m2), 0 to leave sunlight out
     * @param dragArea cross section for drag (m2), 0 to leave drag out
     * @param values what the parameters are where that is not as usual, or null
     */
    public record Job(Mean start, AbsoluteDate end, double[][] tolerances, double area, double reflection, double dragArea, double dragCoefficient, Values values) {
        public Job(Mean start, AbsoluteDate end, double[][] tolerances, double area, double reflection, double dragArea, double dragCoefficient) { this(start, end, tolerances, area, reflection, dragArea, dragCoefficient, null); }
        public Job with(Values values) { return new Job(start, end, tolerances, area, reflection, dragArea, dragCoefficient, values); }
    }

    /**
     * Values of parameters, each not a number if it is the usual one: that of the gravity field, of the settings or of the ephemeris, or 1.
     * @param central the central attraction by force, see the constants
     * @param bodies attraction of bodies, and the central attraction in the effect of each
     * @param joined whether all parameters of one name have the same value, as when Orekit is asked for matrices; not for orbit determination, where they always have
     * @param changes selections and values after that
     */
    public record Values(double[] central, Map<RustEphemeris.Body, double[]> bodies, double drag, double light, boolean joined, List<RustForces.Named> changes) implements RustEvents.Part {
        public static final int ZONAL = 0, TESSERAL = 1, SUNLIGHT = 2, DRAG = 3, NEWTONIAN = 4;
        /** The usual ones. */
        public static Values usual() { return new Values(new double[] {Double.NaN, Double.NaN, Double.NaN, Double.NaN, Double.NaN}, Map.of(), Double.NaN, Double.NaN, false, List.of()); }
        public Values join(List<RustForces.Named> changes) { return new Values(central, bodies, drag, light, true, changes); }
        @Override public long[] code() { return RustEvents.code(central, bodies.entrySet().stream().map(b -> RustEvents.code(b.getKey(), b.getValue())).toList(), drag, light, joined, changes); }
    }

    /** The parameters of all forces of a satellite. */
    public static RustForces.Everything describe(RustContext c, Settings set, Job job) {
        try (Arena arena = Arena.ofConfined()) {
            for (long room = 1 << 12; ; ) {
                MemorySegment out = arena.allocate(JAVA_LONG, room);
                long n = (long) NAMED.invokeExact(c.handle, set.write(arena), writeJobs(arena, List.of(job)), out, room);
                if (n <= room) return RustForces.everything(out.asSlice(0, 8 * n).toArray(JAVA_LONG));
                room = n;
            }
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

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

    /** Number of a parameter by the name of its driver in Orekit, or null if there is none. */
    static Integer parameter(String name) {
        for (var b : RustEphemeris.Body.values()) if (name.equalsIgnoreCase(b + " attraction coefficient")) return -10 - b.ordinal();
        return switch (name) {
            case "central attraction coefficient" -> 0;
            case "drag coefficient" -> 1;
            case "reflection coefficient" -> 2;
            case "global drag factor" -> -2;
            case "global radiation factor" -> -3;
            default -> null;
        };
    }

    static MemorySegment parameters(Arena arena, List<String> names) { return arena.allocateFrom(JAVA_INT, names.stream().mapToInt(n -> parameter(n)).toArray()); }

    /** 36 values by rows and 6 for each parameter as a matrix with a row for each element, first with the columns of the elements. */
    static double[][] matrix(MemorySegment all, long index, int parameters) {
        long at = index * (36 + 6 * parameters);
        return IntStream.range(0, 6).mapToObj(i -> IntStream.range(0, 6 + parameters).mapToDouble(k -> all.getAtIndex(JAVA_DOUBLE, at + (k < 6 ? 6 * i + k : 6 * k + i))).toArray()).toArray(double[][]::new);
    }

    /**
     * Derivatives of the rates with the central attraction, and then of the short-period terms, for one state after the other: a row for each element, with columns for the mean elements
     * and then the parameters, which are given by the names of their drivers in Orekit.
     */
    public static double[][][] partials(RustContext c, Settings set, List<Job> jobs, List<Mean> at, List<String> parameters) {
        int n = at.size(), count = parameters.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 2L * n * (36 + 6 * count));
            long code = (long) PARTIALS.invokeExact(c.handle, set.write(arena), (long) n, writeJobs(arena, jobs), write(arena, at), (long) count, parameters(arena, parameters), out);
            if (code != 0) throw new IllegalArgumentException("parameters " + parameters);
            return IntStream.range(0, 2 * n).mapToObj(i -> matrix(out, i, count)).toArray(double[][][]::new);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /**
     * Mean or osculating elements, and derivatives of the mean ones with respect to those at the start and to the parameters, at the end and, by satellite and date, between.
     * @param terms the same for the derivatives of the short-period terms with respect to the mean elements at the same date and to the parameters, or null for mean elements
     */
    public record Changes(Result result, double[][][] last, double[][][][] sampled, Changes terms) { }

    /** The derivatives of osculating elements as {@code DSSTHarvester} gives them: the sum of those of the mean elements and of the terms. */
    public static double[][] added(double[][] mean, double[][] terms) {
        return IntStream.range(0, 6).mapToObj(i -> IntStream.range(0, mean[i].length).mapToDouble(k -> mean[i][k] + terms[i][k]).toArray()).toArray(double[][]::new);
    }

    /** As {@link #propagate}, with derivatives. */
    public static Changes propagate(RustContext c, Settings set, List<Job> jobs, List<AbsoluteDate> dates, List<String> parameters) {
        int n = jobs.size(), m = dates.size(), count = parameters.size(), kinds = set.wanted == PropagationType.OSCULATING ? 2 : 1;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = writeJobs(arena, jobs), out = arena.allocate(56L * n * m, 8), last = arena.allocate(JAVA_DOUBLE, (long) kinds * n * (36 + 6 * count)), partials = arena.allocate(JAVA_DOUBLE, (long) kinds * n * m * (36 + 6 * count));
            long failed = (long) PROPAGATE_PARTIALS.invokeExact(c.handle, set.write(arena), (long) n, all, (long) m, RustTles.epochs(arena, dates), out, (long) count, parameters(arena, parameters), last, partials);
            if (failed < 0) throw new IllegalArgumentException("parameters " + parameters);
            Changes changes = null;
            for (int kind = kinds - 1; kind >= 0; kind--) {
                int own = kind;
                changes = new Changes(result(all, out, n, m), IntStream.range(0, n).mapToObj(i -> matrix(last, (long) kinds * i + own, count)).toArray(double[][][]::new),
                    IntStream.range(0, n).mapToObj(i -> IntStream.range(0, m).mapToObj(k -> matrix(partials, kinds * ((long) i * m + k) + own, count)).toArray(double[][][]::new)).toArray(double[][][][]::new), changes);
            }
            return changes;
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Elements and mass of the first job. */
    static double[] state(MemorySegment jobs) { return jobs.asSlice(32, 56).toArray(JAVA_DOUBLE); }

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
            return result(all, out, n, m);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    static Result result(MemorySegment jobs, MemorySegment out, int n, int m) {
        double[][][] sampled = new double[n][m][];
        for (int i = 0; i < n; i++) for (int k = 0; k < m; k++) sampled[i][k] = out.asSlice(56L * (i * m + k), 56).toArray(JAVA_DOUBLE);
        return new Result(IntStream.range(0, n).mapToObj(i -> jobs.asSlice((long) JOB * i + 32, 56).toArray(JAVA_DOUBLE)).toArray(double[][]::new), sampled);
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
            s.set(ADDRESS, 232, j.values == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_LONG, j.values.code()));
            s.set(JAVA_LONG, 240, j.values == null ? 0 : j.values.code().length);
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
