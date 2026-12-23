package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;

/**
 * Geometry on ellipsoids: the counterpart of {@code Ellipsoid}, {@code Ellipse}, {@code Loxodrome}, {@code LoxodromeArc}, most of {@code OneAxisEllipsoid}
 * and what {@code TopocentricFrame} does without other frames.
 * Each operation takes rows of numbers and gives rows of numbers, not numbers where Orekit throws or returns null.
 */
public enum RustShapes {
    /** Semi axes, point: 1 if it is inside. */
    INSIDE(6, 1),
    /** Semi axes, point and normal of a plane: center, two axes and semi axes of the section. */
    PLANE_SECTION(9, 11),
    /** Semi axes, observer, point outside: point on the limb. */
    LIMB(9, 3),
    /** Ellipse (center, axes, semi axes), angle, point in its plane: point at the angle, closest point and center of curvature there. */
    ELLIPSE(14, 7),
    /** Ellipse, position, velocity and acceleration of a point: the same for the closest point. */
    ELLIPSE_MOVING(20, 9),
    /** Radius, flattening, change to the frame of the body, point and direction of a line, close point: intersection, and its latitude, longitude and altitude. */
    INTERSECTION(30, 6),
    /** Radius, flattening, change of frame, point: closest point on the ground. */
    GROUND(24, 3),
    /** Radius, flattening, change of frame, position, velocity and acceleration: the same for the closest point on the ground. */
    GROUND_MOVING(30, 9),
    /** Radius, flattening, two points: latitude, longitude and altitude of the lowest point between them. */
    LOWEST(8, 3),
    /** Radius, flattening, change of frame, point and direction of a line, close point, altitude: point of the line. */
    AT_ALTITUDE(31, 3),
    /** Radius, flattening, latitude, longitude, altitude, azimuth, altitude of the line, distance: point there, isometric latitude of the first. */
    LOXODROME(8, 4),
    /** Radius, flattening, two points, altitude (NaN for the mean), fraction: azimuth, length, altitude, point at the fraction. */
    LOXODROME_ARC(10, 6),
    /** Latitude, longitude, altitude: zenith, north and east. */
    DIRECTIONS(3, 9),
    /** Radius, flattening, station, azimuth, elevation, distance: latitude, longitude and altitude of the point there, and its coordinates at the station. */
    POINT_SEEN(8, 6),
    /** Radius, flattening, station, distance from the center, azimuth, elevation: latitude, longitude and altitude of the point in that direction. */
    LIMIT_SEEN(8, 3),
    /** Radius, flattening, station, change to the frame of the body, point: azimuth, elevation, distance. */
    TRACKING(27, 3);

    private static final MethodHandle RUN = Native.bind("orekit_rs_shapes", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    /** Lengths of the rows. */
    public final int inputs, results;

    RustShapes(int inputs, int results) { this.inputs = inputs; this.results = results; }

    /** The results of all rows, one after the other. */
    public double[] run(double[] rows) {
        long n = rows.length / inputs;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, n * results);
            if ((int) RUN.invokeExact(ordinal(), n, (long) inputs, arena.allocateFrom(JAVA_DOUBLE, rows), (long) results, out) != 0) throw new IllegalStateException("operation " + this);
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
