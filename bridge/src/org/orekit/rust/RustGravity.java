package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** A gravity field held by Rust. */
public final class RustGravity implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_gravity_new",
        FunctionDescriptor.of(ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_gravity_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle ACCELERATION = Native.bind("orekit_rs_gravity_acceleration",
        FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    final MemorySegment handle;

    /** Copies the coefficients as they are at the given date. */
    public RustGravity(NormalizedSphericalHarmonicsProvider field, AbsoluteDate date) {
        int degree = field.getMaxDegree(), order = field.getMaxOrder();
        var harmonics = field.onDate(date);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment cs = arena.allocate(JAVA_DOUBLE, 2L * (order + 1) * (degree + 1));
            long i = 0;
            for (int m = 0; m <= order; m++) for (int n = Math.max(2, m); n <= degree; n++) {
                cs.setAtIndex(JAVA_DOUBLE, i++, harmonics.getNormalizedCnm(n, m));
                cs.setAtIndex(JAVA_DOUBLE, i++, harmonics.getNormalizedSnm(n, m));
            }
            handle = (MemorySegment) NEW.invokeExact((long) degree, (long) order, field.getAe(), field.getMu(), cs);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    public void acceleration(long n, MemorySegment positions, MemorySegment out) {
        if (positions.byteSize() < 24 * n || out.byteSize() < 24 * n) throw new IllegalArgumentException("buffer too small");
        try { ACCELERATION.invokeExact(handle, n, positions, out); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
