package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.*;
import org.orekit.data.PolynomialParser;
import org.orekit.time.*;
import org.orekit.utils.IERSConventions;

import static java.lang.foreign.ValueLayout.*;

/** Tables in the form of those of the IERS conventions, read from files. The results are lines of values, see {@code src/ffi/iers.rs}. */
public final class RustIers {
    private static final MethodHandle POLYNOMIALS = Native.bind("orekit_rs_iers_polynomials", FunctionDescriptor.of(ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_LONG));
    private static final MethodHandle ARGUMENTS = Native.bind("orekit_rs_iers_arguments", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle SERIES = Native.bind("orekit_rs_iers_series", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));

    private RustIers() { }

    /** Columns of sine and cosine with their factors. */
    public record Amplitudes(int sin, double sinFactor, int cos, double cosFactor) { }

    /** What the columns of a table hold, counted from 1 or -1, as in {@code PoissonSeriesParser}; {@code unit} is null without a polynomial. */
    public record Columns(int total, int optional, int gamma, int doodson, int number, int delaunay, int planetary, char variable, PolynomialParser.Unit unit, List<Amplitudes> amplitudes) { }

    @FunctionalInterface private interface Call { MemorySegment run(Arena arena) throws Throwable; }

    private static byte[] take(Call call) throws IOException {
        try (Arena arena = Arena.ofConfined()) { return RustCcsds.take(call.run(arena)); } catch (IOException | RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static int count(IERSConventions c) { return switch (c) { case null -> 0; case IERS_1996 -> 1996; case IERS_2003 -> 2003; case IERS_2010 -> 2010; }; }

    /** Dates, and the derivatives of each, as a number of a kind that is zero. */
    public record Dates(List<AbsoluteDate> dates, FieldKind<?> kind, double[] shifts) { }

    /** Without conventions there is no sidereal time. */
    private static MemorySegment dates(Arena arena, IERSConventions conventions, TimeScale ut1, Dates at) {
        List<AbsoluteDate> dates = at.dates;
        MemorySegment all = arena.allocate(40, 8);
        all.set(JAVA_INT, 0, count(conventions));
        all.set(JAVA_INT, 4, dates.size());
        all.set(ADDRESS, 8, arena.allocateFrom(JAVA_LONG, dates.stream().flatMapToLong(d -> LongStream.of(d.getSeconds(), d.getAttoSeconds())).toArray()));
        all.set(ADDRESS, 16, arena.allocateFrom(JAVA_DOUBLE, dates.stream().mapToDouble(d -> ut1.offsetFromTAI(d).toDouble()).toArray()));
        all.set(ADDRESS, 24, arena.allocateFrom(JAVA_DOUBLE, at.shifts));
        all.set(JAVA_INT, 32, at.kind.code);
        return all;
    }

    /** A line for each line of the text. */
    public static byte[] polynomials(char variable, PolynomialParser.Unit unit, String text) throws IOException {
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        return take(a -> (MemorySegment) POLYNOMIALS.invokeExact((int) variable, unit.ordinal(), a.allocateFrom(JAVA_BYTE, bytes), (long) bytes.length));
    }

    public static byte[] arguments(byte[] file, IERSConventions conventions, TimeScale ut1, Dates dates) throws IOException {
        return take(a -> (MemorySegment) ARGUMENTS.invokeExact(dates(a, conventions, ut1, dates), a.allocateFrom(JAVA_BYTE, file), (long) file.length));
    }

    public static byte[] series(byte[] arguments, IERSConventions conventions, TimeScale ut1, Dates dates, List<Columns> columns, List<byte[]> tables) throws IOException {
        ByteArrayOutputStream text = new ByteArrayOutputStream();
        text.writeBytes(arguments);
        for (byte[] t : tables) { text.write(0); text.writeBytes(t); }
        IntStream.Builder numbers = IntStream.builder();
        for (Columns c : columns) {
            for (int n : new int[] {c.total, c.optional, c.gamma, c.doodson, c.number, c.delaunay, c.planetary, c.unit == null ? -1 : c.variable, c.unit == null ? -1 : c.unit.ordinal(), c.amplitudes.size()}) numbers.add(n);
            for (Amplitudes x : c.amplitudes) numbers.add(x.sin).add(x.cos);
        }
        double[] factors = columns.stream().flatMap(c -> c.amplitudes.stream()).flatMapToDouble(x -> DoubleStream.of(x.sinFactor, x.cosFactor)).toArray();
        return take(a -> (MemorySegment) SERIES.invokeExact(dates(a, conventions, ut1, dates), a.allocateFrom(JAVA_INT, numbers.build().toArray()), a.allocateFrom(JAVA_DOUBLE, factors), a.allocateFrom(JAVA_BYTE, text.toByteArray()), (long) text.size()));
    }
}
