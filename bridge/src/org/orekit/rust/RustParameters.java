package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** Parameters, lists and sequences of them in Rust, which do what a script says. */
final class RustParameters {
    private static final MethodHandle RUN = Native.bind("orekit_rs_parameters", FunctionDescriptor.of(JAVA_LONG, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));

    private static final MethodHandle ZENITH = Native.bind("orekit_rs_zenith_parameters", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));

    private RustParameters() { }

    /** What to do, as numbers and names. */
    static final class Script {
        private final List<long[]> code = new ArrayList<>();
        private final Map<String, Integer> names = new LinkedHashMap<>();

        /** Adds numbers, dates as in {@link RustEvents#code}, and names. */
        Script add(Object... parts) {
            for (Object p : parts) code.add(p instanceof String s ? new long[] {names.computeIfAbsent(s, k -> names.size())} : RustEvents.code(p));
            return this;
        }
        long[] code() { return code.stream().flatMapToLong(Arrays::stream).toArray(); }
    }

    /** The results as the Rust side writes them. */
    static long[] run(Script script) { return run(-1, script); }

    /** The same for a kind of numbers with derivatives. */
    static long[] run(int kind, Script script) {
        long[] code = script.code();
        byte[] names = String.join("\0", script.names.keySet()).getBytes(StandardCharsets.UTF_8);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment c = arena.allocateFrom(JAVA_LONG, code), s = arena.allocateFrom(JAVA_BYTE, names);
            for (long room = 1 << 14; ; ) {
                MemorySegment out = arena.allocate(JAVA_LONG, room);
                long n = (long) RUN.invokeExact(kind, c, (long) code.length, s, (long) names.length, out, room);
                // a script that makes no sense
                if (n < 0) return new long[] {n};
                if (n <= room) return out.asSlice(0, 8 * n).toArray(JAVA_LONG);
                room = n;
            }
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A delay at zenith (m) for all dates, and what is changed of its parameter. */
    record Delay(double delay, List<RustForces.Adjusted> parameters) implements RustEvents.Part {
        @Override public long[] code() { return RustEvents.code(delay, parameters); }
    }

    /** From a date on, model {@code model} of those that were given holds with this delay, which is number {@code found} of those to be found, or -1. */
    record Span(AbsoluteDate since, int model, double delay, int found) { }

    /** All parameters in the order of Orekit, written as by {@link RustForces#describe}, and the spans of time. */
    record Zenith(long[] drivers, List<Span> spans) { }

    /** What TimeSpanEstimatedModel makes of a model for all dates and of those that take its place later on. {@code names} are those of the numbers to be found. */
    static Zenith zenith(RustContext ctx, List<String> names, Delay first, List<RustForces.Change<Delay>> changes) {
        long[] code = RustEvents.code(names, first, changes);
        try (Arena arena = Arena.ofConfined()) {
            long room = 1 << 14;
            MemorySegment out = arena.allocate(JAVA_LONG, room);
            long n = (long) ZENITH.invokeExact(ctx.handle, arena.allocateFrom(JAVA_LONG, code), (long) code.length, out, room);
            if (n < 0 || n > room) throw new IllegalArgumentException("models that make no sense, or too many");
            long[] all = out.asSlice(0, 8 * n).toArray(JAVA_LONG);
            List<Span> spans = new ArrayList<>();
            int at = 1;
            for (; spans.size() < all[0]; at += 5) {
                var since = all[at] == Long.MIN_VALUE ? AbsoluteDate.PAST_INFINITY : new AbsoluteDate(new TimeOffset(all[at], all[at + 1]));
                spans.add(new Span(since, (int) all[at + 2], Double.longBitsToDouble(all[at + 3]), (int) all[at + 4]));
            }
            return new Zenith(Arrays.copyOfRange(all, at, all.length), spans);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
