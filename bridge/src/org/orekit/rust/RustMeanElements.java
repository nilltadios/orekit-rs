package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.orekit.forces.gravity.potential.UnnormalizedSphericalHarmonicsProvider;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** Semi-analytical propagation of mean elements in GCRF: the counterpart of a {@code DSSTPropagator} of type MEAN. */
public final class RustMeanElements {
    private static final MethodHandle RATES = Native.bind("orekit_rs_mean_rates", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate_mean", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final int JOB = 32 + 21 * 8;

    private RustMeanElements() { }

    /**
     * Forces and limits of the steps (s). Fields, taken at one date, are null where they are not wanted; Orekit must add its models in this order, for the same bits,
     * and the bodies in that of {@link RustEphemeris.Body}.
     * @param rate turning rate of the Earth (rad/s)
     */
    public record Settings(double mu, UnnormalizedSphericalHarmonicsProvider zonal, UnnormalizedSphericalHarmonicsProvider tesseral, UnnormalizedSphericalHarmonicsProvider j2Squared,
        AbsoluteDate fieldDate, double rate, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, double minStep, double maxStep) {
        private MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(76, 8);
            s.set(JAVA_DOUBLE, 0, mu);
            UnnormalizedSphericalHarmonicsProvider[] fields = {zonal, tesseral, j2Squared};
            for (int i = 0; i < 3; i++) s.set(ADDRESS, 8 + 8 * i, fields[i] == null ? MemorySegment.NULL : field(arena, fields[i]));
            s.set(ADDRESS, 32, ephemeris == null ? MemorySegment.NULL : ephemeris.handle);
            MemorySegment.copy(new double[] {rate, minStep, maxStep}, 0, s, JAVA_DOUBLE, 40, 3);
            s.set(JAVA_INT, 64, RustEphemeris.bits(bodies));
            return s;
        }

        private MemorySegment field(Arena arena, UnnormalizedSphericalHarmonicsProvider f) {
            int degree = f.getMaxDegree(), width = degree + 1;
            var harmonics = f.onDate(fieldDate);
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
    }

    /** Mean elements a, ex, ey, hx, hy, mean longitude argument, at a date. */
    public record Mean(AbsoluteDate date, double[] elements) { }

    /** One satellite with its mass, and tolerances by element and for the mass. */
    public record Job(Mean start, double mass, AbsoluteDate end, double[][] tolerances) { }

    /** Elements and mass at the end and, by satellite and date, between; not numbers where a propagation failed. */
    public record Result(double[][] last, double[][][] sampled) { }

    /** Rates by all forces but the central attraction. Orbits like the {@code first} decide how many terms count. */
    public static double[][] rates(RustContext c, Settings set, List<Mean> first, List<Mean> at) {
        int n = at.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(48L * n, 8);
            RATES.invokeExact(c.handle, set.write(arena), (long) n, write(arena, first), write(arena, at), out);
            return IntStream.range(0, n).mapToObj(i -> out.asSlice(48L * i, 48).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** @param dates where to give intermediate elements, going from the start towards the end of the jobs; may be empty */
    public static Result propagate(RustContext c, Settings set, List<Job> jobs, List<AbsoluteDate> dates) {
        int n = jobs.size(), m = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = arena.allocate((long) JOB * n, 8), out = arena.allocate(56L * n * m, 8);
            for (int i = 0; i < n; i++) {
                Job j = jobs.get(i);
                MemorySegment s = all.asSlice((long) JOB * i, JOB);
                MemorySegment.copy(RustTles.epochs(arena, List.of(j.start.date, j.end)), 0, s, 0, 32);
                MemorySegment.copy(j.start.elements, 0, s, JAVA_DOUBLE, 32, 6);
                s.set(JAVA_DOUBLE, 80, j.mass);
                for (int k = 0; k < 2; k++) MemorySegment.copy(j.tolerances[k], 0, s, JAVA_DOUBLE, 88 + 56 * k, 7);
            }
            long failed = (long) PROPAGATE.invokeExact(c.handle, set.write(arena), (long) n, all, (long) m, RustTles.epochs(arena, dates), out);
            double[][][] sampled = new double[n][m][];
            for (int i = 0; i < n; i++) for (int k = 0; k < m; k++) sampled[i][k] = out.asSlice(56L * (i * m + k), 56).toArray(JAVA_DOUBLE);
            return new Result(IntStream.range(0, n).mapToObj(i -> all.asSlice((long) JOB * i + 32, 56).toArray(JAVA_DOUBLE)).toArray(double[][]::new), sampled);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static MemorySegment write(Arena arena, List<Mean> all) {
        MemorySegment s = arena.allocate(64L * all.size(), 8);
        for (int i = 0; i < all.size(); i++) {
            MemorySegment.copy(RustTles.epochs(arena, List.of(all.get(i).date)), 0, s, 64L * i, 16);
            MemorySegment.copy(all.get(i).elements, 0, s, JAVA_DOUBLE, 64L * i + 16, 6);
        }
        return s;
    }
}
