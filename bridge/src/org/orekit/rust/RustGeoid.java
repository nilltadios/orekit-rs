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
    private static final MethodHandle POINTS = Native.bind("orekit_rs_geoid_points", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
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

    /**
     * Points and lines over the geoid. For each item 15 numbers: a point, a place (latitude, longitude, height above the geoid), two points of a line and one that is close to it. Gives 12: latitude, longitude and height above the geoid of the point
     * ({@code Geoid.transform}), the place as a point, the point of the geoid below the first one ({@code projectToGround}), and where the line meets the geoid ({@code getIntersectionPoint}), not a number if nowhere. All points are Earth-fixed.
     */
    public void points(long n, MemorySegment items, MemorySegment out, int threads) {
        RustTroposphere.check(n, items, 15); RustTroposphere.check(n, out, 12);
        try { POINTS.invokeExact(handle, n, items, out, threads); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }
}
