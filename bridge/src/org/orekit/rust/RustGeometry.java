package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.enclosing.EnclosingBall;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.spherical.twod.*;
import org.orekit.bodies.*;
import org.orekit.frames.StaticTransform;
import org.orekit.models.earth.ReferenceEllipsoid;

import static java.lang.foreign.ValueLayout.*;

/** Fields of view, what they show of a body, the smallest cap around a zone, and gravity on a reference ellipsoid. */
public final class RustGeometry {
    private static final MethodHandle CAP = Native.bind("orekit_rs_sphere_cap", FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle LOOK = Native.bind("orekit_rs_field_look", FunctionDescriptor.of(JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FOOTPRINT = Native.bind("orekit_rs_footprint",
        FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle GRAVITY = Native.bind("orekit_rs_reference_ellipsoid", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle REFERENCE = Native.bind("orekit_rs_reference", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS));

    private RustGeometry() { }

    /** The counterpart of {@code zone.getEnclosingCap()}. */
    public static EnclosingBall<Sphere2D, S2Point> cap(SphericalPolygonsSet zone) {
        double[] d = capNumbers(zone);
        return new EnclosingBall<>(point(d, 0), d[5], IntStream.range(0, (int) d[6]).mapToObj(i -> point(d, 7 + 5 * i)).toArray(S2Point[]::new));
    }
    /** The vector that Rust gives goes with these angles, up to rounding. */
    private static S2Point point(double[] d, int i) { return new S2Point(d[i], d[i + 1]); }

    /** Angles and vector of the center, radius, number of points that touch the edge, angles and vector of each. */
    static double[] capNumbers(SphericalPolygonsSet zone) {
        try (Arena arena = Arena.ofConfined()) {
            double[] tree = RustTessellation.numbers(zone);
            MemorySegment out = arena.allocate(27 * 8, 8);
            if ((int) CAP.invokeExact(zone.getTolerance(), (long) tree.length, arena.allocateFrom(JAVA_DOUBLE, tree), out) != 0) throw new RustTessellation.Refused();
            double[] d = out.toArray(JAVA_DOUBLE);
            return Arrays.copyOf(d, 7 + 5 * (int) d[6]);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Angles from the boundary and closest points of the boundary, null for polygons. */
    public record Look(double[] offsets, Vector3D[] closest) { }

    /** As {@code offsetFromBoundary} and {@code projectToBoundary} for many directions at once; radii are negative for VISIBLE_AS_SOON_AS_PARTIALLY_IN_FOV. */
    public static Look look(RustEvents.Field field, Vector3D[] sights, double[] radii) {
        try (Arena arena = Arena.ofConfined()) {
            int m = sights.length;
            if (radii.length != m) throw new IllegalArgumentException("one radius for each direction");
            MemorySegment offsets = arena.allocate(8L * m, 8), closest = arena.allocate(24L * m, 8);
            double[] in = Arrays.stream(sights).flatMapToDouble(v -> DoubleStream.of(v.getX(), v.getY(), v.getZ())).toArray();
            int status = (int) LOOK.invokeExact((long) field.code().length, arena.allocateFrom(JAVA_LONG, field.code()), (long) m, arena.allocateFrom(JAVA_DOUBLE, in),
                arena.allocateFrom(JAVA_DOUBLE, radii), offsets, closest);
            if (status != 0) throw new IllegalArgumentException("no such field of view");
            double[] c = closest.toArray(JAVA_DOUBLE);
            return new Look(offsets.toArray(JAVA_DOUBLE), IntStream.range(0, m).mapToObj(i -> new Vector3D(c[3 * i], c[3 * i + 1], c[3 * i + 2])).toArray(Vector3D[]::new));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** As {@code getFootprint} of round and elliptical fields of view: points around it, none if nothing is seen; an exception for polygons and from inside the body.
     * @param maxDistance of points where the body is missed, with extendedFootprint */
    public static List<GeodeticPoint> footprint(RustEvents.Field field, StaticTransform fovToBody, OneAxisEllipsoid body, double angularStep, boolean extendedFootprint, double maxDistance) {
        double[] p = footprintNumbers(field, fovToBody, body, angularStep, extendedFootprint, maxDistance);
        return IntStream.range(0, p.length / 3).mapToObj(i -> RustTessellation.ground(p[3 * i], p[3 * i + 1], p[3 * i + 2])).toList();
    }
    /** Latitudes, longitudes and altitudes. */
    static double[] footprintNumbers(RustEvents.Field field, StaticTransform fovToBody, OneAxisEllipsoid body, double angularStep, boolean extendedFootprint, double maxDistance) {
        try (Arena arena = Arena.ofConfined()) {
            Vector3D t = fovToBody.getTranslation();
            Rotation r = fovToBody.getRotation();
            MemorySegment n = arena.allocate(8, 8);
            var out = (MemorySegment) FOOTPRINT.invokeExact((long) field.code().length, arena.allocateFrom(JAVA_LONG, field.code()), arena.allocateFrom(JAVA_DOUBLE, t.getX(), t.getY(), t.getZ()),
                arena.allocateFrom(JAVA_DOUBLE, r.getQ0(), r.getQ1(), r.getQ2(), r.getQ3()), arena.allocateFrom(JAVA_DOUBLE, body.getEquatorialRadius(), body.getFlattening()),
                angularStep, extendedFootprint ? maxDistance : Double.NaN, n);
            if (out.address() == 0) throw new RustTessellation.Refused();
            return RustTessellation.take(out, n.get(JAVA_LONG, 0));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Gravity at latitudes and the coefficients C(2n, 0) for n from 1: {@code getNormalGravity} and {@code getC2n0}. */
    public record Normal(double[] gravity, double[] zonals) { }
    public static Normal normal(ReferenceEllipsoid e, double[] latitudes, int zonals) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment gravity = arena.allocate(8L * latitudes.length, 8), c = arena.allocate(8L * zonals, 8);
            GRAVITY.invokeExact(arena.allocateFrom(JAVA_DOUBLE, e.getEquatorialRadius(), e.getFlattening(), e.getGM(), e.getSpin()), (long) latitudes.length,
                arena.allocateFrom(JAVA_DOUBLE, latitudes), gravity, (long) zonals, c);
            return new Normal(gravity.toArray(JAVA_DOUBLE), c.toArray(JAVA_DOUBLE));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Radius, flattening, central attraction and angular velocity of WGS84, GRS80, IERS96, IERS2003 and IERS2010 in the Rust library. */
    static double[] reference(int which) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(32, 8);
            if ((int) REFERENCE.invokeExact(which, out) != 0) throw new IllegalArgumentException("no such ellipsoid");
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
