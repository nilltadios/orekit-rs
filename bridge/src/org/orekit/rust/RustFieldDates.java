package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;

/** Dates and time scales with derivatives and the Earth orientation at such dates, computed in Rust. Dates are two integers and a number whose derivatives are those of the date. */
final class RustFieldDates {
    private static final MethodHandle RESULTS = Native.bind("orekit_rs_field_date_results", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle DATES = Native.bind("orekit_rs_field_dates", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle OFFSETS = Native.bind("orekit_rs_field_offsets", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle ORIENTATION = Native.bind("orekit_rs_field_orientation", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    /** Numbers and integers for each item of {@link #dates}. */
    static final int GIVEN = 7, COUNTS = 15;
    /** Results of each item: dates, numbers and integers of {@link #dates}, and numbers of {@link #orientation}. */
    static final int DATE_RESULTS = results(0), NUMBERS = results(1), INTEGERS = results(2), ORIENTATIONS = results(3);

    private RustFieldDates() { }

    private static int results(int what) { try { return (int) (long) RESULTS.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** Doubles of one item of {@link #dates}, where each integer has two. */
    static int row(FieldKind<?> kind) { return (DATE_RESULTS + NUMBERS) * kind.size + 2 * (2 * DATE_RESULTS + INTEGERS); }

    static void dates(RustContext c, MemorySegment clocks, FieldKind<?> kind, long n, MemorySegment x, MemorySegment integers, MemorySegment p, MemorySegment out) {
        RustTroposphere.check(n, x, (long) GIVEN * kind.size); RustTroposphere.check(n, integers, COUNTS); RustTroposphere.check(n, p, 4); RustTroposphere.check(n, out, row(kind));
        RustTroposphere.check(1, clocks, 11);
        try { DATES.invokeExact(c.handle, clocks, kind.code, n, x, integers, p, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    static void offsets(RustContext c, MemorySegment clocks, FieldKind<?> kind, int scale, long n, MemorySegment epochs, MemorySegment shifts, MemorySegment out, int threads) {
        RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, shifts, kind.size); RustTroposphere.check(n, out, kind.size); RustTroposphere.check(1, clocks, 11);
        try { OFFSETS.invokeExact(c.handle, clocks, kind.code, scale, n, epochs, shifts, out, threads); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    static void orientation(RustContext c, FieldKind<?> kind, long n, MemorySegment epochs, MemorySegment shifts, MemorySegment ut1MinusTai, MemorySegment out) {
        RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, shifts, kind.size); RustTroposphere.check(n, ut1MinusTai, 1); RustTroposphere.check(n, out, (long) ORIENTATIONS * kind.size);
        try { ORIENTATION.invokeExact(c.handle, kind.code, n, epochs, shifts, ut1MinusTai, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }
}
