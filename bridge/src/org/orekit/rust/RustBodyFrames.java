package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** Frames of the Sun, the Moon and the planets: the counterpart of the frames of {@code CelestialBody} and of {@code PredefinedIAUPoles}. */
public final class RustBodyFrames {
    /** The order matches the Rust side. */
    public enum Center { MERCURY, VENUS, EARTH_MOON, MARS, JUPITER, SATURN, URANUS, NEPTUNE, PLUTO, MOON, SUN, EARTH, SOLAR_SYSTEM_BARYCENTER }
    /**
     * Aligned with ICRF, along the equator of the body ({@code getInertiallyOrientedFrame}), or turning with it ({@code getBodyOrientedFrame}); with a
     * second body {@code L1Frame}, {@code L2Frame} and {@code CR3BPRotatingFrame}; {@code TopocentricFrame} for a station.
     */
    public enum Axes { ICRF, EQUATOR, FIXED, L1, L2, ROTATING, STATION }
    /** The vector that completes the field of the Earth in {@code LocalMagneticFieldFrame}. */
    public enum Reference { PLUS_POSITION, PLUS_VELOCITY, PLUS_MOMENTUM, MINUS_POSITION, MINUS_VELOCITY, MINUS_MOMENTUM }
    /** What a change of frame contains: {@code StaticTransform}, {@code KinematicTransform} or {@code Transform}. */
    public enum Detail { STATIC, KINEMATIC, FULL }
    /**
     * A frame of a body.
     * @param other the second body, for {@code L1}, {@code L2} and {@code ROTATING}
     * @param massRatio mass of the second body in units of both, or NaN for that of the ephemeris
     * @param station radius and flattening of the body, latitude, longitude and altitude, for {@code STATION}
     */
    public record BodyFrame(Center center, Axes axes, Center other, double massRatio, double... station) {
        public BodyFrame(Center center, Axes axes) { this(center, axes, center, Double.NaN, new double[5]); }
        public BodyFrame(Center center, Axes axes, Center other) { this(center, axes, other, Double.NaN, new double[5]); }
        public BodyFrame(Center center, double radius, double flattening, double latitude, double longitude, double altitude) {
            this(center, Axes.STATION, center, Double.NaN, radius, flattening, latitude, longitude, altitude);
        }
        MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(64, 8);
            s.set(JAVA_INT, 0, center.ordinal());
            s.set(JAVA_INT, 4, axes.ordinal());
            s.set(JAVA_LONG, 8, other.ordinal());
            s.set(JAVA_DOUBLE, 16, massRatio);
            for (int i = 0; i < 5; i++) s.set(JAVA_DOUBLE, 24 + 8 * i, station[i]);
            return s;
        }
    }

    private static final MethodHandle TRANSFORMS = Native.bind("orekit_rs_body_transforms", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_body_states", FunctionDescriptor.of(JAVA_DOUBLE, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle POLES = Native.bind("orekit_rs_poles", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MOON = Native.bind("orekit_rs_analytical_moon", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle STATION = Native.bind("orekit_rs_station_states", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MAGNETIC = Native.bind("orekit_rs_magnetic_axes", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    private RustBodyFrames() { }

    private interface Call { void run(Arena arena, MemorySegment epochs, MemorySegment out) throws Throwable; }

    private static double[][] rows(List<AbsoluteDate> dates, int width, Call call) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) width * dates.size());
            call.run(arena, RustTles.epochs(arena, dates), out);
            double[][] rows = new double[dates.size()][];
            for (int i = 0; i < rows.length; i++) rows[i] = out.asSlice(8L * width * i, 8L * width).toArray(JAVA_DOUBLE);
            return rows;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Quaternion, angular velocity and acceleration, translation, its velocity and acceleration for each date; zero where {@code detail} leaves them out. */
    public static double[][] transforms(RustEphemeris ephemeris, Detail detail, BodyFrame from, BodyFrame to, List<AbsoluteDate> dates) {
        return rows(dates, 19, (arena, epochs, out) -> {
            if ((int) TRANSFORMS.invokeExact(ephemeris.handle, detail.ordinal(), from.write(arena), to.write(arena), (long) dates.size(), epochs, out) != 0) throw new IllegalArgumentException("unknown frame");
        });
    }

    /** Position, velocity and acceleration in a frame, then the results of {@code getPosition} and {@code getVelocity}. */
    public static double[][] states(RustEphemeris ephemeris, Center body, BodyFrame frame, List<AbsoluteDate> dates) {
        return rows(dates, 15, (arena, epochs, out) -> { double gm = (double) STATES.invokeExact(ephemeris.handle, body.ordinal(), frame.write(arena), (long) dates.size(), epochs, out); });
    }

    /** Gravitational coefficient (m³/s²). */
    public static double gm(RustEphemeris ephemeris, Center body) {
        try (Arena arena = Arena.ofConfined()) {
            return (double) STATES.invokeExact(ephemeris.handle, body.ordinal(), new BodyFrame(Center.EARTH, Axes.ICRF).write(arena), 0L, arena.allocate(16), arena.allocate(8));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Pole, node and prime meridian for each date. */
    public static double[][] poles(Center body, List<AbsoluteDate> dates) {
        return rows(dates, 7, (arena, epochs, out) -> { int ok = (int) POLES.invokeExact(body.ordinal(), (long) dates.size(), epochs, out); });
    }

    /** The counterpart of {@code AnalyticalLunarPositionProvider}: positions in EME2000 and in GCRF. */
    public static double[][] analyticalMoon(RustContext context, List<AbsoluteDate> dates) {
        return rows(dates, 6, (arena, epochs, out) -> { MOON.invokeExact(context.handle, (long) dates.size(), epochs, out); });
    }

    /** Position and velocity in GCRF of a station fixed to the Earth. */
    public static double[][] station(RustContext context, double radius, double flattening, double latitude, double longitude, double altitude, List<AbsoluteDate> dates) {
        return rows(dates, 6, (arena, epochs, out) -> {
            STATION.invokeExact(context.handle, arena.allocateFrom(JAVA_DOUBLE, radius, flattening), arena.allocateFrom(JAVA_DOUBLE, latitude, longitude, altitude), (long) dates.size(), epochs, out);
        });
    }

    /** Quaternions from GCRF to the axes of {@code LocalMagneticFieldFrame}, for positions and velocities in GCRF, six numbers for each date. */
    public static double[][] magneticAxes(RustContext context, RustMagneticField field, Reference reference, List<AbsoluteDate> dates, double[] states) {
        return rows(dates, 4, (arena, epochs, out) -> {
            int ok = (int) MAGNETIC.invokeExact(context.handle, field.handle, reference.ordinal(), (long) dates.size(), epochs, arena.allocateFrom(JAVA_DOUBLE, states), out);
        });
    }
}
