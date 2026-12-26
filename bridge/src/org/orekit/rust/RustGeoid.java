package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import org.orekit.models.earth.ReferenceEllipsoid;

import static java.lang.foreign.ValueLayout.*;

/** Height of the geoid above a reference ellipsoid, for many points at a time. */
public final class RustGeoid implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_geoid_new",
        FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_geoid_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle UNDULATION = Native.bind("orekit_rs_undulation", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private final MemorySegment handle;

    public RustGeoid(RustGravity.Coefficients k, ReferenceEllipsoid e) {
        try (Arena arena = Arena.ofConfined()) {
            handle = (MemorySegment) NEW.invokeExact(arena.allocateFrom(JAVA_DOUBLE, e.getEquatorialRadius(), e.getFlattening(), e.getGM(), e.getSpin()),
                (long) k.degree(), (long) k.order(), k.ae(), k.mu(), arena.allocateFrom(JAVA_DOUBLE, k.cs()));
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    MemorySegment handle() { return handle; }

    /** Heights (m) at points of latitude, longitude and an altitude that does not matter. */
    public void undulation(long n, MemorySegment points, MemorySegment out, int threads) {
        RustTroposphere.check(n, points, 3); RustTroposphere.check(n, out, 1);
        try { UNDULATION.invokeExact(handle, n, points, out, threads); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }
}
