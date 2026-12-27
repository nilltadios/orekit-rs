package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import org.orekit.bodies.OneAxisEllipsoid;

import static java.lang.foreign.ValueLayout.*;

/** The interface of all propagators in Rust, which does what a list of orders says; src/ffi/propagator.rs explains the numbers. Serves the comparisons only. */
final class RustPropagator {
    private static final MethodHandle RUN = Native.bind("orekit_rs_propagator",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));

    private RustPropagator() { }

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
