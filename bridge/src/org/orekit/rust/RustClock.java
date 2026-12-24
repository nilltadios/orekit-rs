package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import org.orekit.time.AbsoluteDate;
import org.orekit.time.TimeOffset;

import static java.lang.foreign.ValueLayout.*;

/**
 * A clock model of org.orekit.time.clocks: offset (s), rate and acceleration, as plain numbers or with four derivatives. A number with
 * derivatives is five doubles, the value first; an offset is three of them. A date has the four derivatives (s) alone.
 */
public final class RustClock implements AutoCloseable {
    private static final MethodHandle CONSTANT = Native.bind("orekit_rs_clock_constant", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle POLYNOMIAL = Native.bind("orekit_rs_clock_polynomial", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle SAMPLED = Native.bind("orekit_rs_clock_sampled", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle COMBINED = Native.bind("orekit_rs_clock_combined", FunctionDescriptor.of(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_clock_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle VALIDITY = Native.bind("orekit_rs_clock_validity", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle OFFSETS = Native.bind("orekit_rs_clock_model_offsets", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle INTERPOLATE = Native.bind("orekit_rs_clock_interpolate", FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG,
        JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle VALUES = Native.bind("orekit_rs_clock_values", FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    /** Dates with their derivatives, and the offsets there. The rate or the acceleration may be NaN if it is not known. */
    public record Samples(long n, MemorySegment epochs, MemorySegment slopes, MemorySegment values) {
        public Samples { RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, slopes, 4); RustTroposphere.check(n, values, 15); }
    }

    private interface Maker { MemorySegment make(Arena arena) throws Throwable; }

    private final MemorySegment handle;

    private RustClock(Maker maker) {
        try (Arena arena = Arena.ofConfined()) { handle = maker.make(arena); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        if (handle.address() == 0) throw new IllegalArgumentException("not a clock");
    }

    public static RustClock constant(double[] offset) {
        if (offset.length != 5) throw new IllegalArgumentException("not a number with four derivatives");
        return new RustClock(a -> (MemorySegment) CONSTANT.invokeExact(a.allocateFrom(JAVA_DOUBLE, offset)));
    }

    /** One term, five doubles, for each power of the time since the reference date; that may be null for a single term. */
    public static RustClock polynomial(AbsoluteDate reference, double[] slopes, double[] terms) {
        if (slopes.length != 4 || terms.length % 5 != 0) throw new IllegalArgumentException("not numbers with four derivatives");
        return new RustClock(a -> (MemorySegment) POLYNOMIAL.invokeExact((MemorySegment) (reference == null ? MemorySegment.NULL : RustTles.epochs(a, List.of(reference))),
            a.allocateFrom(JAVA_DOUBLE, slopes), terms.length / 5L, a.allocateFrom(JAVA_DOUBLE, terms)));
    }

    public static RustClock sampled(Samples s, int points) { return new RustClock(a -> (MemorySegment) SAMPLED.invokeExact(s.n, s.epochs, s.slopes, s.values, (long) points)); }

    public static RustClock sum(RustClock a, RustClock b) { return combined(0, List.of(a, b), null); }

    public static RustClock difference(RustClock a, RustClock b) { return combined(1, List.of(a, b), null); }

    /** Each clock from its start on; null for none. */
    public static RustClock aggregated(List<RustClock> clocks, List<AbsoluteDate> starts) {
        if (clocks.size() != starts.size()) throw new IllegalArgumentException("not one start for each clock");
        return combined(2, clocks, starts);
    }

    private static RustClock combined(int kind, List<RustClock> clocks, List<AbsoluteDate> starts) {
        return new RustClock(a -> {
            MemorySegment all = a.allocate(ADDRESS, clocks.size());
            for (int i = 0; i < clocks.size(); i++) all.setAtIndex(ADDRESS, i, clocks.get(i) == null ? MemorySegment.NULL : clocks.get(i).handle);
            return (MemorySegment) COMBINED.invokeExact(kind, (long) clocks.size(), all, (MemorySegment) (starts == null ? MemorySegment.NULL : RustTles.epochs(a, starts)));
        });
    }

    /** First and last date, null if there is none. */
    public AbsoluteDate[] validity() {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocate(JAVA_LONG, 4);
            if ((int) VALIDITY.invokeExact(handle, s) != 0) return null;
            return new AbsoluteDate[] {date(s, 0), date(s, 2)};
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private static AbsoluteDate date(MemorySegment s, long i) {
        long seconds = s.getAtIndex(JAVA_LONG, i), attos = s.getAtIndex(JAVA_LONG, i + 1);
        // infinite dates have a negative second part
        return attos < 0 ? seconds < 0 ? AbsoluteDate.PAST_INFINITY : AbsoluteDate.FUTURE_INFINITY : new AbsoluteDate(new TimeOffset(seconds, attos));
    }

    /** Offset, rate and acceleration at dates, NaN where the model has none; with derivatives, so 15 doubles, if slopes are given. */
    public void offsets(long n, MemorySegment epochs, MemorySegment slopes, MemorySegment out, int threads) {
        check(n, epochs, slopes, out);
        try { OFFSETS.invokeExact(handle, n, epochs, slopes, out, threads); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** As ClockOffsetHermiteInterpolator with so many points, for samples sorted by date. */
    public static void interpolate(Samples s, int points, double threshold, long n, MemorySegment epochs, MemorySegment slopes, MemorySegment out, int threads) {
        check(n, epochs, slopes, out);
        try { INTERPOLATE.invokeExact(s.n, s.epochs, s.slopes, s.values, (long) points, threshold, n, epochs, slopes, out, threads); }
        catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** Each offset continued to another date with its rate and acceleration: as plain number, then with derivatives, so six doubles. */
    public static void values(Samples s, MemorySegment epochs, MemorySegment slopes, MemorySegment out) {
        RustTroposphere.check(s.n, epochs, 2); RustTroposphere.check(s.n, slopes, 4); RustTroposphere.check(s.n, out, 6);
        try { VALUES.invokeExact(s.n, s.epochs, s.slopes, s.values, epochs, slopes, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private static void check(long n, MemorySegment epochs, MemorySegment slopes, MemorySegment out) {
        boolean plain = slopes.equals(MemorySegment.NULL);
        RustTroposphere.check(n, epochs, 2);
        if (!plain) RustTroposphere.check(n, slopes, 4);
        RustTroposphere.check(n, out, plain ? 3 : 15);
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }
}
