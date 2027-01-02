package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.*;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** Frames of the Sun, the Moon and the planets: the counterpart of the frames of {@code CelestialBody} and of {@code PredefinedIAUPoles}. */
public final class RustBodyFrames {
    /** The order matches the Rust side. */
    public enum Center { MERCURY, VENUS, EARTH_MOON, MARS, JUPITER, SATURN, URANUS, NEPTUNE, PLUTO, MOON, SUN, EARTH, SOLAR_SYSTEM_BARYCENTER }
    /**
     * Aligned with ICRF, along the equator of the body ({@code getInertiallyOrientedFrame}), or turning with it ({@code getBodyOrientedFrame}); with a
     * second body the frames of {@code L1TransformProvider} and {@code L2TransformProvider}, which are only turned, and {@code CR3BPRotatingFrame};
     * {@code TopocentricFrame} for a station; {@code L1Frame} and {@code L2Frame}, which move and depend on the dates asked for before in the same call.
     */
    public enum Axes { ICRF, EQUATOR, FIXED, L1, L2, ROTATING, STATION, MOVING_L1, MOVING_L2 }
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
        /** Whether both are the same frame; a record compares its arrays as objects. */
        boolean means(BodyFrame f) { return center == f.center && axes == f.axes && other == f.other && Double.compare(massRatio, f.massRatio) == 0 && java.util.Arrays.equals(station, f.station); }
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

    /** Adds {@code sine} times the sine and {@code cosine} times the cosine of an angle that starts at {@code start} and turns by {@code rate} (degrees). */
    public record Wave(double start, double rate, double sine, double cosine) { }
    /** An angle (degrees): three terms in units of {@code unit} seconds since J2000, and waves with their own unit of time. */
    public record Series(double[] terms, double unit, double waveUnit, Wave... waves) {
        void write(List<Double> out) {
            out.addAll(List.of(terms[0], terms[1], terms[2], unit, waveUnit, (double) waves.length));
            for (Wave w : waves) out.addAll(List.of(w.start, w.rate, w.sine, w.cosine));
        }
    }
    /** The counterpart of an {@code IAUPole}: north pole and node by right ascension and declination, and prime meridian; no node for the usual one. */
    public record Pole(Series alpha, Series delta, Series meridian, Series... node) { }

    private static final MethodHandle TRANSFORMS = Native.bind("orekit_rs_body_transforms", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_body_states", FunctionDescriptor.of(JAVA_DOUBLE, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle POLES = Native.bind("orekit_rs_poles", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle SET_POLE = Native.bind("orekit_rs_set_pole", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG));
    private static final MethodHandle LIBRATION = Native.bind("orekit_rs_libration", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle ANALYTICAL = Native.bind("orekit_rs_analytical_positions", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle STATION = Native.bind("orekit_rs_station_states", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MAGNETIC = Native.bind("orekit_rs_magnetic_frames", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    private static final MethodHandle INTERPOLATED = Native.bind("orekit_rs_interpolated_transforms",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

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

    private static final MethodHandle FIELD_COUNT = Native.bind("orekit_rs_field_tree_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle FIELD_PLACES = Native.bind("orekit_rs_field_body_places", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    /** Numbers of {@link #places}. */
    static final int PLACE;
    static { try { PLACE = (int) (long) FIELD_COUNT.invokeExact(1); } catch (Throwable t) { throw new ExceptionInInitializerError(t); } }

    /** The results of {@code getPosition}, {@code getVelocity} and {@code getPVCoordinates} of bodies at dates with derivatives, each in a frame of its own; NaN where the ephemeris ends. */
    static double[][] places(RustEphemeris ephemeris, FieldKind<?> kind, List<Center> bodies, List<BodyFrame> frames, List<AbsoluteDate> dates, List<double[]> shifts) {
        int n = bodies.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment who = arena.allocate(JAVA_INT, n), where = arena.allocate(64L * n, 8), ds = arena.allocate(JAVA_DOUBLE, 2L * n), xs = arena.allocate(JAVA_DOUBLE, (long) n * kind.size), out = arena.allocate(JAVA_DOUBLE, (long) n * PLACE * kind.size);
            for (int i = 0; i < n; i++) {
                who.setAtIndex(JAVA_INT, i, bodies.get(i).ordinal());
                MemorySegment.copy(frames.get(i).write(arena), 0, where, 64L * i, 64);
                FieldCoordinateCases.write(ds, 2L * i, dates.get(i));
                MemorySegment.copy(shifts.get(i), 0, xs, JAVA_DOUBLE, 8L * i * kind.size, kind.size);
            }
            if ((int) FIELD_PLACES.invokeExact(ephemeris.handle, kind.code, (long) n, who, where, ds, xs, out) != 0) throw new IllegalArgumentException("unknown frame");
            double[][] rows = new double[n][PLACE * kind.size];
            for (int i = 0; i < n; i++) MemorySegment.copy(out, JAVA_DOUBLE, 8L * i * PLACE * kind.size, rows[i], 0, PLACE * kind.size);
            return rows;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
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

    /** Turns a body by a pole of the user from now on. */
    public static void setPole(RustEphemeris ephemeris, Center body, Pole pole) {
        List<Double> numbers = new ArrayList<>();
        for (Series s : List.of(pole.alpha, pole.delta, pole.meridian)) s.write(numbers);
        for (Series s : pole.node) s.write(numbers);
        try (Arena arena = Arena.ofConfined()) {
            var segment = arena.allocateFrom(JAVA_DOUBLE, numbers.stream().mapToDouble(d -> d).toArray());
            if ((int) SET_POLE.invokeExact(ephemeris.handle, body.ordinal(), segment, (long) numbers.size()) != 0) throw new IllegalArgumentException("not a pole");
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The counterpart of {@code JPLLibration}: phi, theta and psi (rad). */
    public static double[][] libration(Path file, List<AbsoluteDate> dates) {
        return rows(dates, 3, (arena, epochs, out) -> {
            try (FileChannel channel = FileChannel.open(file)) {
                MemorySegment bytes = channel.map(FileChannel.MapMode.READ_ONLY, 0, channel.size(), arena);
                if ((int) LIBRATION.invokeExact(bytes, bytes.byteSize(), (long) dates.size(), epochs, out) != 0) throw new IllegalArgumentException(file + " has no libration at these dates");
            }
        });
    }

    /** The counterpart of {@code AnalyticalLunarPositionProvider} and {@code AnalyticalSolarPositionProvider}: positions in EME2000 and in GCRF. */
    public static double[][] analytical(RustContext context, boolean sun, List<AbsoluteDate> dates) {
        return rows(dates, 6, (arena, epochs, out) -> { ANALYTICAL.invokeExact(context.handle, sun ? 1 : 0, (long) dates.size(), epochs, out); });
    }

    /**
     * The counterpart of {@code InterpolatingTransformProvider} and {@code ShiftingTransformProvider} for the change from GCRF to CIRF or to ITRF, for dates in this order.
     * @param raw 0 for CIRF, 1 for ITRF, 2 for a frame that does not turn and whose origin moves with the cube of the time since J2000, for comparisons
     * @param conditions 1 for values, 2 with rates, 3 with accelerations, for the translation and the rotation
     * @param grid step, number of slots, longest span and interval for new slots
     */
    public static double[][] interpolated(RustContext context, int raw, boolean shifting, int points, int[] conditions, double[] grid, List<AbsoluteDate> dates) {
        return rows(dates, 19, (arena, epochs, out) -> {
            if ((int) INTERPOLATED.invokeExact(context.handle, raw, shifting ? 1 : 0, (long) points, arena.allocateFrom(JAVA_INT, conditions), arena.allocateFrom(JAVA_DOUBLE, grid),
                (long) dates.size(), epochs, out) != 0) throw new IllegalArgumentException("not a grid");
        });
    }

    /** Position and velocity in GCRF of a station fixed to the Earth, then position, velocity and acceleration. */
    public static double[][] station(RustContext context, double radius, double flattening, double latitude, double longitude, double altitude, List<AbsoluteDate> dates) {
        return rows(dates, 15, (arena, epochs, out) -> {
            STATION.invokeExact(context.handle, arena.allocateFrom(JAVA_DOUBLE, radius, flattening), arena.allocateFrom(JAVA_DOUBLE, latitude, longitude, altitude), (long) dates.size(), epochs, out);
        });
    }

    /** Changes from GCRF to {@code LocalMagneticFieldFrame} as {@link #transforms} gives them, for positions, velocities and accelerations in GCRF, nine numbers for each date. */
    public static double[][] magneticFrames(RustContext context, RustMagneticField field, Reference reference, List<AbsoluteDate> dates, double[] states) {
        return rows(dates, 19, (arena, epochs, out) -> {
            int ok = (int) MAGNETIC.invokeExact(context.handle, field.handle, reference.ordinal(), (long) dates.size(), epochs, arena.allocateFrom(JAVA_DOUBLE, states), out);
        });
    }
}
