package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.RealMatrix;
import org.orekit.bodies.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.gnss.SatInSystem;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * What is made of GNSS observations: integer ambiguities ({@code LambdaMethod}, {@code ModifiedLambdaMethod}, {@code IntegerBootstrapping}, {@code AmbiguitySolver}),
 * cycle slips ({@code GeometryFreeCycleSlipDetector}, {@code PhaseMinusCodeCycleSlipDetector}), smoothed ranges ({@code SingleFrequencySmoother},
 * {@code DualFrequencySmoother}) and dilution of precision ({@code DOPComputer}).
 */
public final class RustGnssProcessing {
    private static final MethodHandle CANDIDATES = Native.bind("orekit_rs_ambiguities",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIX = Native.bind("orekit_rs_fix_ambiguities", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle CORRECTIONS = Native.bind("orekit_rs_ambiguity_corrections", FunctionDescriptor.of(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle PLACES = Native.bind("orekit_rs_ambiguity_places", FunctionDescriptor.of(JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle SLIPS = Native.bind("orekit_rs_cycle_slips", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle SMOOTH = Native.bind("orekit_rs_smoothed_ranges",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_BYTE, JAVA_INT, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, ADDRESS, JAVA_LONG));
    private static final MethodHandle DOP = Native.bind("orekit_rs_dop",
        FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));

    /** In the order of the Rust side. */
    public enum Method { LAMBDA, MODIFIED_LAMBDA, BOOTSTRAPPING }

    /** What smooths ranges, in the order of the Rust side. */
    public enum Aid { PHASE, DOPPLER, TWO_PHASES }

    /** A signal of a satellite, when it was seen and when it slipped. */
    public record Track(char system, int prn, String signal, AbsoluteDate begin, AbsoluteDate end, List<AbsoluteDate> slips) { }

    /** A smoothed range: row in the file, place of its type in the row, value. */
    public record Smoothed(int row, int place, double value) { }

    private RustGnssProcessing() { }

    /** The covariance of some ambiguities by rows. */
    private static MemorySegment covariance(Arena arena, int[] places, RealMatrix covariance) {
        int n = places.length;
        MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) n * n);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) out.setAtIndex(JAVA_DOUBLE, (long) i * n + j, covariance.getEntry(places[i], places[j]));
        return out;
    }

    /**
     * The best integers for ambiguities at some places of a covariance, as {@code solveILS}; null if the covariance is not positive definite or there is no result.
     * @param probability of success that bootstrapping needs
     */
    public static IntegerLeastSquareSolution[] candidates(Method method, double probability, int count, double[] estimates, int[] places, RealMatrix covariance) {
        int n = estimates.length;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment integers = arena.allocate(JAVA_LONG, (long) count * n), distances = arena.allocate(JAVA_DOUBLE, count);
            int found = (int) CANDIDATES.invokeExact(method.ordinal(), probability, (long) count, (long) n, arena.allocateFrom(JAVA_DOUBLE, estimates), covariance(arena, places, covariance), integers, distances);
            return found < 0 ? null : IntStream.range(0, found).mapToObj(i -> new IntegerLeastSquareSolution(integers.asSlice(8L * i * n, 8L * n).toArray(JAVA_LONG),
                distances.getAtIndex(JAVA_DOUBLE, i))).toArray(IntegerLeastSquareSolution[]::new);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The integers at which {@code AmbiguitySolver} with {@code SimpleRatioAmbiguityAcceptance} fixes all ambiguities; empty if the best ones are not clearly the best. */
    public static Optional<long[]> fix(Method method, double probability, double ratio, double[] estimates, int[] places, RealMatrix covariance) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment integers = arena.allocate(JAVA_LONG, estimates.length);
            return switch ((int) FIX.invokeExact(method.ordinal(), probability, ratio, (long) estimates.length, arena.allocateFrom(JAVA_DOUBLE, estimates), covariance(arena, places, covariance), integers)) {
                case 1 -> Optional.of(integers.toArray(JAVA_LONG));
                case 0 -> Optional.empty();
                default -> throw new IllegalArgumentException("covariance is singular or not positive definite");
            };
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** @param corrections what to subtract from the other parameters, in the order of their places in the covariance */
    public record Fixed(long[] integers, double[] corrections) { }

    /**
     * Fixes some ambiguities and corrects the other parameters of the same estimation, among which may be ambiguities that stay as they are. {@code AmbiguitySolver} fails if there are any.
     * @param estimates of the ambiguities to fix
     * @param places of these in the covariance
     * @return empty if the acceptance test refuses the candidates or there are too few
     */
    public static Optional<Fixed> fix(Method method, double probability, AmbiguityAcceptance acceptance, double[] estimates, int[] places, RealMatrix covariance) {
        IntegerLeastSquareSolution[] found = candidates(method, probability, acceptance.numberOfCandidates(), estimates, places, covariance);
        if (found == null) throw new IllegalArgumentException("covariance is not positive definite");
        IntegerLeastSquareSolution best = found.length < acceptance.numberOfCandidates() ? null : acceptance.accept(found);
        if (best == null) return Optional.empty();
        int n = places.length;
        int[] others = IntStream.range(0, covariance.getRowDimension()).filter(i -> Arrays.stream(places).noneMatch(p -> p == i)).toArray();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment cross = arena.allocate(JAVA_DOUBLE, (long) n * others.length), out = arena.allocate(JAVA_DOUBLE, others.length);
            for (int i = 0; i < others.length; i++) for (int k = 0; k < n; k++) cross.setAtIndex(JAVA_DOUBLE, (long) i * n + k, covariance.getEntry(others[i], places[k]));
            if ((int) CORRECTIONS.invokeExact((long) n, arena.allocateFrom(JAVA_DOUBLE, estimates), arena.allocateFrom(JAVA_LONG, best.getSolution()), covariance(arena, places, covariance), (long) others.length, cross, out) != 0)
                throw new IllegalArgumentException("covariance is singular");
            return Optional.of(new Fixed(best.getSolution(), out.toArray(JAVA_DOUBLE)));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** An ambiguity, as {@code AmbiguityDriver}. */
    public record Ambiguity(String emitter, String receiver, double wavelength) { }

    /** Places of ambiguities among all different ones, and the names of the parameters for these, as from {@code AmbiguityCache}. */
    public record Places(long[] places, List<String> names) { }

    public static Places places(List<Ambiguity> all) {
        try (Arena arena = Arena.ofConfined()) {
            byte[] text = all.stream().map(a -> a.emitter + "\n" + a.receiver + "\n").collect(Collectors.joining()).getBytes(java.nio.charset.StandardCharsets.UTF_8);
            long room = text.length + 400L * all.size();
            MemorySegment places = arena.allocate(JAVA_LONG, all.size()), names = arena.allocate(room);
            long length = (long) PLACES.invokeExact((long) all.size(), arena.allocateFrom(JAVA_BYTE, text), (long) text.length, arena.allocateFrom(JAVA_DOUBLE, all.stream().mapToDouble(Ambiguity::wavelength).toArray()),
                places, names, room);
            if (length < 0 || length > room) throw new IllegalArgumentException("names with line breaks");
            return new Places(places.toArray(JAVA_LONG), new String(names.asSlice(0, length).toArray(JAVA_BYTE), java.nio.charset.StandardCharsets.UTF_8).lines().toList());
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Cycle slips in a file with observations.
     * @param degree of the polynomial for phases minus ranges; -1 for the geometry-free combination
     * @param gap longest time between observations without a slip (s)
     * @param threshold longest distance from the curve without a slip (m)
     * @param count number of observations for the curve
     */
    public static List<Track> slips(RustGnssFiles file, int degree, double gap, double threshold, int count) {
        try (Arena arena = Arena.ofConfined()) {
            long n = (long) SLIPS.invokeExact(file.handle, degree, gap, threshold, (long) count, MemorySegment.NULL, 0L);
            if (n < 0) throw new IllegalArgumentException(n == -1 ? "not a file with observations" : "no curve can be fitted");
            MemorySegment out = arena.allocate(24 * n, 8);
            n = (long) SLIPS.invokeExact(file.handle, degree, gap, threshold, (long) count, out, n);
            List<Track> tracks = new ArrayList<>();
            for (long at = 0; at < 24 * n; at += 24) {
                AbsoluteDate date = date(out, at + 8);
                if (out.get(JAVA_BYTE, at + 7) == 2) tracks.getLast().slips.add(date);
                else if (out.get(JAVA_BYTE, at + 7) == 0)
                    tracks.add(new Track((char) out.get(JAVA_BYTE, at), out.get(JAVA_SHORT, at + 2), new String(out.asSlice(at + 4, 3).toArray(JAVA_BYTE), StandardCharsets.US_ASCII), date, date(out, at + 32), new ArrayList<>()));
            }
            return tracks;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static AbsoluteDate date(MemorySegment from, long at) { return new AbsoluteDate(new TimeOffset(from.get(JAVA_LONG, at), from.get(JAVA_LONG, at + 8))); }

    /**
     * Ranges of a satellite, smoothed by observations of one type, or two for {@link Aid#TWO_PHASES}, in order of time.
     * @param interval time between observations, for Doppler shifts (s)
     */
    public static List<Smoothed> smooth(RustGnssFiles file, SatInSystem satellite, Aid aid, List<String> types, double interval, double threshold, int window) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment names = arena.allocateFrom(String.format("%-3s%-3s", types.getFirst(), types.getLast()));
            byte system = (byte) satellite.getSystem().getKey();
            long n = (long) SMOOTH.invokeExact(file.handle, system, satellite.getPRN(), aid.ordinal(), names, interval, threshold, window, MemorySegment.NULL, 0L);
            if (n < 0) throw new IllegalArgumentException("not a file with observations");
            MemorySegment out = arena.allocate(16 * n, 8);
            n = (long) SMOOTH.invokeExact(file.handle, system, satellite.getPRN(), aid.ordinal(), names, interval, threshold, window, out, n);
            List<Smoothed> all = new ArrayList<>((int) n);
            for (long at = 0; at < 16 * n; at += 16) all.add(new Smoothed(out.get(JAVA_INT, at), out.get(JAVA_INT, at + 4), out.get(JAVA_DOUBLE, at + 8)));
            return all;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Number of satellites in view and geometric, position, horizontal, vertical and time dilution of precision for each date, not numbers where there are none.
     * @param mask pairs of azimuth and elevation, or null to use the lowest elevation in all directions
     * @param satellites Earth-fixed positions for each date, equally many
     */
    public static double[][] dop(OneAxisEllipsoid earth, GeodeticPoint place, double lowest, double[][] mask, Vector3D[][] satellites) {
        try (Arena arena = Arena.ofConfined()) {
            int n = satellites.length, m = satellites[0].length, points = mask == null ? 0 : mask.length;
            MemorySegment in = arena.allocate(24L * n * m, 8), out = arena.allocate(48L * n, 8), pairs = arena.allocate(16L * points, 8);
            for (int i = 0; i < points; i++) MemorySegment.copy(mask[i], 0, pairs, JAVA_DOUBLE, 16L * i, 2);
            for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) MemorySegment.copy(satellites[i][j].toArray(), 0, in, JAVA_DOUBLE, 24L * (i * m + j), 3);
            if ((int) DOP.invokeExact(earth.getEquatorialRadius(), earth.getFlattening(), arena.allocateFrom(JAVA_DOUBLE, place.getLatitude(), place.getLongitude(), place.getAltitude()), lowest,
                (long) points, pairs, (long) n, (long) m, in, out) != 0) throw new IllegalArgumentException("two elevations for one azimuth");
            return IntStream.range(0, n).mapToObj(i -> out.asSlice(48L * i, 48).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
