package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.time.*;
import org.orekit.utils.TimeStampedPVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/**
 * Stations, satellites, ambiguities and other parameters of measurements with their names: the counterparts of {@code GroundStation}, {@code EarthBasedStation}, {@code ObservableSatellite}, {@code ObserverSatellite} and their {@code ClockModel}s, and
 * of {@code AmbiguityCache}, for {@link RustMeasurements} and {@link RustEstimation}.
 */
public final class RustNamed implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_named", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle FREE = Native.bind("orekit_rs_named_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle TELL = Native.bind("orekit_rs_named_tell", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle PARTICIPANT = Native.bind("orekit_rs_named_participant", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle TAKE = Native.bind("orekit_rs_named_take", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle FIX = Native.bind("orekit_rs_named_fix", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle UNFIX = Native.bind("orekit_rs_named_unfix", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG));
    private static final MethodHandle OBSERVE = Native.bind("orekit_rs_observe", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    private final MemorySegment handle;

    /** @param code what there is, as {@code Named::read} in {@code src/ffi/named.rs} has it, written with {@link RustEvents#code} */
    RustNamed(long[] code) {
        try (Arena arena = Arena.ofConfined()) { handle = (MemorySegment) NEW.invokeExact(arena.allocateFrom(JAVA_LONG, code), (long) code.length); } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IllegalArgumentException("unknown parameters");
    }

    /** What the parameters are now, as {@code Named::tell} has it. */
    long[] tell() {
        try (Arena arena = Arena.ofConfined()) {
            for (long room = 1 << 14; ; ) {
                MemorySegment out = arena.allocate(JAVA_LONG, room);
                long n = (long) TELL.invokeExact(handle, out, room);
                if (n <= room) return out.asSlice(0, 8 * n).toArray(JAVA_LONG);
                room = n;
            }
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A station or satellite for {@link RustMeasurements.Details}, as long as nothing is {@linkplain #take taken} and this is open. */
    MemorySegment participant(int i) {
        try { return (MemorySegment) PARTICIPANT.invokeExact(handle, (long) i); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Gives the parameters that were looked for the values that were found, in the order in which they are among the numbers of an orbit determination. */
    void take(double[] values) {
        try (Arena arena = Arena.ofConfined()) { TAKE.invokeExact(handle, arena.allocateFrom(JAVA_DOUBLE, values), (long) values.length); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * The counterpart of {@code AmbiguitySolver} with {@code SimpleRatioAmbiguityAcceptance} for all ambiguities that this was made with.
     * @param method 0 for LAMBDA, 1 for the modified one, 2 for bootstrapping with at {@code least} such a probability
     * @param first how many numbers of the {@code covariance} come before those of the measurements
     * @return the places of the fixed ones among the numbers that were looked for, or null where it refuses
     */
    int[] fix(int method, double least, double ratio, int first, double[][] covariance) {
        int n = covariance.length;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment fixed = arena.allocate(JAVA_LONG, n + 1);
            long count = (long) FIX.invokeExact(handle, method, least, ratio, (long) first, arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(covariance).flatMapToDouble(Arrays::stream).toArray()), (long) n, fixed);
            unknown = count == -1;
            return count < 0 ? null : LongStream.of(fixed.asSlice(0, 8 * count).toArray(JAVA_LONG)).mapToInt(x -> (int) x).toArray();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Whether {@link #fix} refused the last time because an ambiguity was not among the numbers that were looked for. */
    boolean unknown;

    /** Lets the ambiguity {@code k} have any value again. */
    void unfix(int k) { try { UNFIX.invokeExact(handle, (long) k); } catch (Throwable t) { throw new IllegalStateException(t); } }

    /** Values alone, and again with their derivatives by position and velocity of each of two satellites and by each number that is to be found. */
    record Values(double[] alone, double[] value, double[][][] byState, double[][] byNumber) { }

    /** @param states of both satellites for each observation, the second one null if there is none
     * @param others the values of the numbers that are to be found */
    static List<Values> observe(RustContext c, OneAxisEllipsoid earth, double mu, List<RustEstimation.Observation> all, List<List<TimeStampedPVCoordinates>> states, double[] others) {
        int n = all.size(), each = 12 + 72;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(176L * n, 8), out = arena.allocate(8L * each * n, 8), numbers = arena.allocate(48L * n * others.length + 8, 8);
            for (int i = 0; i < n; i++) for (int k = 0; k < 2; k++) {
                TimeStampedPVCoordinates s = states.get(i).get(Math.min(k, states.get(i).size() - 1));
                MemorySegment.copy(RustEvents.code(s.getDate(), s.getPosition(), s.getVelocity(), s.getAcceleration()), 0, in, JAVA_LONG, 176L * i + 88 * k, 11);
            }
            if ((int) OBSERVE.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), mu, RustEstimation.observations(arena, all, List.of()), in, arena.allocateFrom(JAVA_DOUBLE, others), (long) others.length, out, numbers) != 0)
                throw new IllegalArgumentException("unknown measurement, effect or number");
            double[] values = out.toArray(JAVA_DOUBLE), by = numbers.toArray(JAVA_DOUBLE);
            return IntStream.range(0, n).mapToObj(i -> {
                int at = each * i;
                double[][][] slopes = IntStream.range(0, 2).mapToObj(k -> IntStream.range(0, 6).mapToObj(j -> Arrays.copyOfRange(values, at + 12 + 36 * k + 6 * j, at + 18 + 36 * k + 6 * j)).toArray(double[][]::new)).toArray(double[][][]::new);
                return new Values(Arrays.copyOfRange(values, at, at + 6), Arrays.copyOfRange(values, at + 6, at + 12), slopes,
                    IntStream.range(0, others.length).mapToObj(k -> Arrays.copyOfRange(by, 6 * (i * others.length + k), 6 * (i * others.length + k) + 6)).toArray(double[][]::new));
            }).toList();
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
}
