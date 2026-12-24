package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.spherical.twod.SphericalPolygonsSet;
import org.orekit.bodies.*;
import org.orekit.frames.StaticTransform;
import org.orekit.geometry.fov.PolygonalFieldOfView;

import static java.lang.foreign.ValueLayout.*;

/** Fields of view of any shape bounded by great circles, also with holes and separate parts: the counterpart of {@code PolygonalFieldOfView} and {@code DoubleDihedraFieldOfView}. */
public final class RustFieldOfView implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_field_of_view_new", FunctionDescriptor.of(ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_DOUBLE));
    private static final MethodHandle REGULAR = Native.bind("orekit_rs_field_of_view_regular", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_LONG, JAVA_INT, JAVA_DOUBLE));
    private static final MethodHandle DIHEDRA = Native.bind("orekit_rs_field_of_view_dihedra", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE));
    private static final MethodHandle REGION = Native.bind("orekit_rs_field_of_view_region", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle LOOK = Native.bind("orekit_rs_field_of_view_look", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FOOTPRINT = Native.bind("orekit_rs_field_of_view_footprint", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_field_of_view_free", FunctionDescriptor.ofVoid(ADDRESS));

    private MemorySegment handle;

    private interface Maker { MemorySegment make(Arena arena) throws Throwable; }
    private RustFieldOfView(Maker maker) {
        try (Arena arena = Arena.ofConfined()) { handle = maker.make(arena); } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new RustTessellation.Refused(3);
    }

    private static MemorySegment vectors(Arena arena, Vector3D... v) { return arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(v).flatMapToDouble(u -> Arrays.stream(u.toArray())).toArray()); }

    /** The counterpart of {@code new PolygonalFieldOfView(zone, margin)}. */
    public RustFieldOfView(SphericalPolygonsSet zone, double margin) {
        this(arena -> {
            double[] tree = RustTessellation.numbers(zone);
            return (MemorySegment) NEW.invokeExact(zone.getTolerance(), (long) tree.length, arena.allocateFrom(JAVA_DOUBLE, tree), margin);
        });
    }
    /** The counterpart of {@code new PolygonalFieldOfView(center, cone, meridian, radius, n, margin)} for up to 1000 sides. */
    public RustFieldOfView(Vector3D center, PolygonalFieldOfView.DefiningConeType cone, Vector3D meridian, double radius, int n, double margin) {
        this(arena -> (MemorySegment) REGULAR.invokeExact(vectors(arena, center, meridian), radius, (long) n, cone == PolygonalFieldOfView.DefiningConeType.INSIDE_CONE_TOUCHING_POLYGON_AT_EDGES_MIDDLE ? 1 : 0, margin));
    }
    /** The counterpart of {@code new DoubleDihedraFieldOfView(center, axis1, halfAperture1, axis2, halfAperture2, margin)}. */
    public RustFieldOfView(Vector3D center, Vector3D axis1, double halfAperture1, Vector3D axis2, double halfAperture2, double margin) {
        this(arena -> (MemorySegment) DIHEDRA.invokeExact(vectors(arena, center, axis1, axis2), arena.allocateFrom(JAVA_DOUBLE, halfAperture1, halfAperture2), margin));
    }

    /** The region as {@link RustTessellation#numbers} gives it, after its tolerance. */
    double[] region() {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment tolerance = arena.allocate(8, 8), n = arena.allocate(8, 8);
            double[] tree = RustTessellation.take((MemorySegment) REGION.invokeExact(handle, tolerance, n), n.get(JAVA_LONG, 0));
            return DoubleStream.concat(DoubleStream.of(tolerance.get(JAVA_DOUBLE, 0)), Arrays.stream(tree)).toArray();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** As {@code offsetFromBoundary} and {@code projectToBoundary} for many directions at once; radii are negative for VISIBLE_AS_SOON_AS_PARTIALLY_IN_FOV. */
    public RustGeometry.Look look(Vector3D[] sights, double[] radii) {
        int m = sights.length;
        if (radii.length != m) throw new IllegalArgumentException("one radius for each direction");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment offsets = arena.allocate(8L * m, 8), closest = arena.allocate(24L * m, 8);
            LOOK.invokeExact(handle, (long) m, vectors(arena, sights), arena.allocateFrom(JAVA_DOUBLE, radii), offsets, closest);
            double[] c = closest.toArray(JAVA_DOUBLE);
            return new RustGeometry.Look(offsets.toArray(JAVA_DOUBLE), IntStream.range(0, m).mapToObj(i -> new Vector3D(c[3 * i], c[3 * i + 1], c[3 * i + 2])).toArray(Vector3D[]::new));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** As {@code getFootprint}: lines around what is seen, none if nothing is seen; null from inside the body.
     * @param maxDistance of points where the body is missed, with extendedFootprint */
    public List<List<GeodeticPoint>> footprint(StaticTransform fovToBody, OneAxisEllipsoid body, double angularStep, boolean extendedFootprint, double maxDistance) {
        double[] p = footprintNumbers(fovToBody, body, angularStep, extendedFootprint, maxDistance);
        if (p == null) return null;
        List<List<GeodeticPoint>> lines = new ArrayList<>();
        for (int i = 0, k = 1 + (int) p[0]; i < (int) p[0]; i++) {
            List<GeodeticPoint> line = new ArrayList<>();
            for (int j = 0; j < (int) p[1 + i]; j++, k += 3) line.add(RustTessellation.ground(p[k], p[k + 1], p[k + 2]));
            lines.add(line);
        }
        return lines;
    }

    /** The number of lines, that of the points of each, then latitudes, longitudes and altitudes. */
    double[] footprintNumbers(StaticTransform fovToBody, OneAxisEllipsoid body, double angularStep, boolean extendedFootprint, double maxDistance) {
        try (Arena arena = Arena.ofConfined()) {
            Rotation r = fovToBody.getRotation();
            MemorySegment n = arena.allocate(8, 8);
            var out = (MemorySegment) FOOTPRINT.invokeExact(handle, vectors(arena, fovToBody.getTranslation()), arena.allocateFrom(JAVA_DOUBLE, r.getQ0(), r.getQ1(), r.getQ2(), r.getQ3()),
                arena.allocateFrom(JAVA_DOUBLE, body.getEquatorialRadius(), body.getFlattening()), angularStep, extendedFootprint ? maxDistance : Double.NaN, n);
            if (n.get(JAVA_LONG, 0) < 0) throw new RustTessellation.Refused(3);
            return out.address() == 0 ? null : RustTessellation.take(out, n.get(JAVA_LONG, 0));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        if (handle.address() == 0) return;
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
        handle = MemorySegment.NULL;
    }
}
