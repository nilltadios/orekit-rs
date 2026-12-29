package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import org.orekit.bodies.OneAxisEllipsoid;

import static java.lang.foreign.ValueLayout.*;

/** The interface of all propagators in Rust, which does what a list of orders says; src/ffi/propagator.rs explains the numbers. Serves the comparisons only. */
final class RustPropagator {
    private static final MethodHandle RUN = Native.bind("orekit_rs_propagator",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));

    private static final MethodHandle TOGETHER = Native.bind("orekit_rs_propagators_together", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG));

    private RustPropagator() { }

    /** What a handler of several propagators sees: null if the orders make no sense, and nothing at all if one cannot be made. */
    static long[] together(RustContext context, RustFrameTree tree, RustEphemeris ephemeris, int ground, OneAxisEllipsoid earth, java.util.List<long[]> orders, org.orekit.time.AbsoluteDate start, org.orekit.time.AbsoluteDate target,
                           java.util.List<org.orekit.time.AbsoluteDate> stops, double every, double[] parts) {
        long room = 1 << 16;
        int n = orders.size();
        while (true) try (Arena arena = Arena.ofConfined()) {
            MemorySegment codes = arena.allocate(8L * n, 8), lengths = arena.allocate(8L * n, 8), ends = arena.allocate(16L * n, 8), out = arena.allocate(JAVA_LONG, room);
            for (int i = 0; i < n; i++) {
                long[] all = RustEvents.code(earth.getEquatorialRadius(), earth.getFlattening(), orders.get(i));
                codes.setAtIndex(ADDRESS, i, arena.allocateFrom(JAVA_LONG, all));
                lengths.setAtIndex(JAVA_LONG, i, all.length);
                ends.setAtIndex(JAVA_LONG, 2L * i, stops.get(i).getSeconds()); ends.setAtIndex(JAVA_LONG, 2L * i + 1, stops.get(i).getAttoSeconds());
            }
            MemorySegment dates = arena.allocateFrom(JAVA_LONG, start.getSeconds(), start.getAttoSeconds(), target.getSeconds(), target.getAttoSeconds());
            long found = (long) TOGETHER.invokeExact(context.handle, tree.handle, ephemeris.handle, ground, (long) n, codes, lengths, dates, ends, every, (long) parts.length, arena.allocateFrom(JAVA_DOUBLE, parts), out, room);
            if (found == -2) return new long[0];
            if (found < 0) return null;
            if (found <= room) return out.asSlice(0, 8 * found).toArray(JAVA_LONG);
            room = found;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** What happened, or null if the orders make no sense. */
    static long[] run(RustContext context, RustFrameTree tree, RustEphemeris ephemeris, int ground, OneAxisEllipsoid earth, long[] orders) {
        long[] all = RustEvents.code(earth.getEquatorialRadius(), earth.getFlattening(), orders);
        long room = 1 << 14;
        while (true) try (Arena arena = Arena.ofConfined()) {
            MemorySegment code = arena.allocateFrom(JAVA_LONG, all), out = arena.allocate(JAVA_LONG, room);
            MemorySegment bodies = ephemeris == null ? MemorySegment.NULL : ephemeris.handle;
            long n = (long) RUN.invokeExact(context.handle, tree.handle, bodies, ground, code, (long) all.length, out, room);
            if (n < 0) return null;
            if (n <= room) return out.asSlice(0, 8 * n).toArray(JAVA_LONG);
            room = n;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
