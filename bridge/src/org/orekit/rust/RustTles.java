package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.List;
import java.util.stream.IntStream;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.TimeStampedPVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** A batch of two-line elements propagated by Rust, with the same results as Orekit's TLEPropagator. */
public final class RustTles implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_tles_new", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_tles_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle FIELDS = Native.bind("orekit_rs_tles_fields", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS));
    private static final MethodHandle RUN = Native.bind("orekit_rs_tles_propagate",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle FROM_STATES = Native.bind("orekit_rs_tles_from_states", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    final MemorySegment handle;
    private final int size;

    public RustTles(RustContext context, List<TLE> tles) {
        size = tles.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment text = arena.allocate(138L * size), bad = arena.allocate(JAVA_LONG);
            for (int i = 0; i < size; i++) {
                byte[] b = (tles.get(i).getLine1() + tles.get(i).getLine2()).getBytes(StandardCharsets.US_ASCII);
                if (b.length != 138) throw new IllegalArgumentException("TLE " + i + " does not have two 69-character lines");
                MemorySegment.copy(b, 0, text, JAVA_BYTE, 138L * i, 138);
            }
            handle = (MemorySegment) NEW.invokeExact(context.handle, (long) size, text, bad);
            if (handle.address() == 0) throw new IllegalArgumentException("cannot parse TLE " + bad.get(JAVA_LONG, 0));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** What was read, twelve numbers for each element set: number of the satellite, mean motion with its two derivatives, e, i, argument of perigee, node,
     * mean anomaly, B*, number of the set and revolution. */
    public void fields(double[] out) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocate(JAVA_DOUBLE, 12L * size);
            FIELDS.invokeExact(handle, s);
            MemorySegment.copy(s, JAVA_DOUBLE, 0, out, 0, 12 * size);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Both lines, blank if there are none, and mean motion, e, i, argument of perigee, node and mean anomaly before they are rounded. */
    public record Made(String line1, String line2, double[] elements) { }

    /** Elements that give these states in TEME at their dates, as from a {@code FixedPointTleGenerationAlgorithm}. */
    public static List<Made> fromStates(RustContext context, List<TLE> templates, List<TimeStampedPVCoordinates> states) {
        int n = states.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment text = arena.allocate(138L * n), s = arena.allocate(48L * n, 8);
            for (int i = 0; i < n; i++) {
                MemorySegment.copy((templates.get(i).getLine1() + templates.get(i).getLine2()).getBytes(StandardCharsets.US_ASCII), 0, text, JAVA_BYTE, 138L * i, 138);
                MemorySegment.copy(states.get(i).getPosition().toArray(), 0, s, JAVA_DOUBLE, 48L * i, 3);
                MemorySegment.copy(states.get(i).getVelocity().toArray(), 0, s, JAVA_DOUBLE, 48L * i + 24, 3);
            }
            long failed = (long) FROM_STATES.invokeExact(context.handle, (long) n, epochs(arena, states.stream().map(TimeStampedPVCoordinates::getDate).toList()), text, s);
            return IntStream.range(0, n).mapToObj(i -> {
                String both = new String(text.asSlice(138L * i, 138).toArray(JAVA_BYTE), StandardCharsets.US_ASCII);
                return new Made(both.substring(0, 69), both.substring(69), s.asSlice(48L * i, 48).toArray(JAVA_DOUBLE));
            }).toList();
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    public static MemorySegment epochs(SegmentAllocator arena, List<AbsoluteDate> dates) {
        MemorySegment s = arena.allocate(JAVA_LONG, 2L * dates.size());
        for (int i = 0; i < dates.size(); i++) {
            s.setAtIndex(JAVA_LONG, 2L * i, dates.get(i).getSeconds());
            s.setAtIndex(JAVA_LONG, 2L * i + 1, dates.get(i).getAttoSeconds());
        }
        return s;
    }

    /** Fills out with x, y, z, vx, vy, vz per (TLE, date); returns how many points failed (they are NaN). */
    public long propagate(MemorySegment epochs, long dates, MemorySegment out, int threads) {
        if (out.byteSize() < 48L * size * dates || epochs.byteSize() < 16 * dates) throw new IllegalArgumentException("buffer too small");
        try { return (long) RUN.invokeExact(handle, dates, epochs, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
