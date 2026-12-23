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
    /** Aligned with ICRF, along the equator of the body ({@code getInertiallyOrientedFrame}), or turning with it ({@code getBodyOrientedFrame}). */
    public enum Axes { ICRF, EQUATOR, FIXED }
    /** What a change of frame contains: {@code StaticTransform}, {@code KinematicTransform} or {@code Transform}. */
    public enum Detail { STATIC, KINEMATIC, FULL }
    /** A frame of a body. */
    public record BodyFrame(Center center, Axes axes) {
        MemorySegment write(Arena arena) { return arena.allocateFrom(JAVA_INT, center.ordinal(), axes.ordinal()); }
    }

    private static final MethodHandle TRANSFORMS = Native.bind("orekit_rs_body_transforms", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_body_states", FunctionDescriptor.of(JAVA_DOUBLE, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle POLES = Native.bind("orekit_rs_poles", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MOON = Native.bind("orekit_rs_analytical_moon", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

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
}
