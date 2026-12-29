package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.frames.*;
import org.orekit.orbits.Orbit;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * A tree of frames in Rust, the counterpart of {@code Frame}. Frames are numbers, {@value #GCRF} is the root. The contexts and ephemerides
 * must stay open as long as the tree. One thread at a time may add frames; then many may ask for transforms.
 */
public final class RustFrameTree implements AutoCloseable {
    public static final int GCRF = 0;
    /** Numbers of a change of frame: quaternion, angular velocity and acceleration, translation, its velocity and acceleration. */
    public static final int SIZE = 19;
    private static final int ROOM = 400;

    /** What there is to know about a frame; the parent of the root is -1. */
    public record About(String name, int parent, boolean inertial, int depth) { }

    private static final MethodHandle NEW = Native.bind("orekit_rs_tree_new", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_tree_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle EARTH = Native.bind("orekit_rs_tree_earth", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle UNCORRECTED = Native.bind("orekit_rs_tree_uncorrected", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT));
    private static final MethodHandle BODY = Native.bind("orekit_rs_tree_body", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle HANG = Native.bind("orekit_rs_tree_hang", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle ABOUT = Native.bind("orekit_rs_tree_about", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle ANCESTOR = Native.bind("orekit_rs_tree_ancestor", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG));
    private static final MethodHandle COMMON = Native.bind("orekit_rs_tree_common", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS));
    private static final MethodHandle ERROR = Native.bind("orekit_rs_tree_error", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle TRANSFORMS = Native.bind("orekit_rs_tree_transforms", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));

    private static final MethodHandle FIELD_CHANGES = Native.bind("orekit_rs_field_tree_changes", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle UPDATE = Native.bind("orekit_rs_tree_update", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle FROZEN = Native.bind("orekit_rs_tree_frozen", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle PEER = Native.bind("orekit_rs_tree_peer", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, JAVA_LONG));
    private static final MethodHandle ORPHAN = Native.bind("orekit_rs_tree_orphan", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle ADOPT = Native.bind("orekit_rs_tree_adopt", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle FRAME_OF = Native.bind("orekit_rs_tree_frame_of", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT));
    private static final MethodHandle STATION = Native.bind("orekit_rs_tree_station", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle SIGHTS = Native.bind("orekit_rs_tree_sights", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle LOOKS = Native.bind("orekit_rs_tree_looks", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle MOVER = Native.bind("orekit_rs_tree_mover", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, JAVA_INT));
    private static final MethodHandle LIKE = Native.bind("orekit_rs_tree_like", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, JAVA_INT));
    private static final MethodHandle LAGRANGE = Native.bind("orekit_rs_tree_lagrange", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle BARYCENTER = Native.bind("orekit_rs_tree_barycenter", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT));
    private static final MethodHandle STATES = Native.bind("orekit_rs_tree_states", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle ORBIT = Native.bind("orekit_rs_tree_orbit", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, ADDRESS));

    final MemorySegment handle;

    /** A tree with the root only; the leap seconds of the context serve the frames without Earth orientation data. */
    public RustFrameTree(RustContext context) {
        try { handle = (MemorySegment) NEW.invokeExact(context.handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    interface Call<T> { T run(Arena arena) throws Throwable; }

    static <T> T call(Call<T> call) {
        try (Arena arena = Arena.ofConfined()) { return call.run(arena); }
        catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static int known(int frame) { if (frame < 0) throw new IllegalArgumentException("unknown frame"); return frame; }

    /** The number of a frame, or an exception with the text of the error. */
    int checked(int frame) {
        if (frame >= 0) return frame;
        throw new IllegalArgumentException(RustFrameTree.<String>call(arena -> {
            MemorySegment text = arena.allocate(ROOM);
            long n = (long) ERROR.invokeExact(handle, text, text.byteSize());
            return new String(text.asSlice(0, Math.min(n, ROOM)).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
        }));
    }

    /** A frame of the Earth with the conventions and data of a context, by the ordinal of {@link RustEarthFrames.Name} or the year of an ITRF realization. */
    public int earth(RustContext context, int frame) { return call(arena -> known((int) EARTH.invokeExact(handle, context.handle, frame))); }

    /** The same without corrections. */
    public int uncorrected(IERSConventions c, int frame) { return call(arena -> known((int) UNCORRECTED.invokeExact(handle, Integer.parseInt(c.name().substring(5)), frame))); }

    public int teme() { return call(arena -> known((int) UNCORRECTED.invokeExact(handle, 0, 0))); }

    /** A frame of a body; those at Lagrange points stand still. */
    public int body(RustEphemeris ephemeris, BodyFrame frame) { return call(arena -> known((int) BODY.invokeExact(handle, ephemeris.handle, frame.write(arena)))); }

    /** Hangs a frame below another one. */
    public int fixed(int parent, Transform change, String name, boolean inertial) { return hang(parent, null, name, inertial, change); }

    /**
     * Hangs a frame below another one that moves with constant accelerations from the given date.
     * @param changes the change at this date, or three for transforms, kinematic transforms and static ones
     */
    public int moving(int parent, AbsoluteDate from, String name, boolean inertial, Transform... changes) { return hang(parent, from, name, inertial, changes); }

    private int hang(int parent, AbsoluteDate from, String name, boolean inertial, Transform... changes) {
        return call(arena -> {
            MemorySegment text = arena.allocateFrom(name), date = from == null ? MemorySegment.NULL : RustTles.epochs(arena, List.of(from));
            return (int) HANG.invokeExact(handle, parent, text, text.byteSize() - 1, inertial ? 1 : 0, date, changes.length, flat(arena, changes));
        });
    }

    /**
     * Changes of frame at dates with derivatives, one after the other with one memory of what interpolated frames keep, which is empty before.
     * @param asked 0 for static transforms, 1 for kinematic ones, 2 for full ones, or 3 more for the step to the second frame from its parent, and the two frames
     * @param shifts what each date is shifted by
     * @return position, velocity, acceleration, quaternion, angular velocity and acceleration, each with its derivatives; NaN after an error
     */
    double[][] changes(FieldKind<?> kind, int[][] asked, List<AbsoluteDate> dates, double[][] shifts) {
        return call(arena -> {
            int n = asked.length;
            MemorySegment what = arena.allocate(JAVA_INT, 3L * n), ds = arena.allocate(JAVA_DOUBLE, 2L * n), xs = arena.allocate(JAVA_DOUBLE, (long) n * kind.size), out = arena.allocate(JAVA_DOUBLE, (long) n * SIZE * kind.size);
            for (int i = 0; i < n; i++) {
                MemorySegment.copy(asked[i], 0, what, JAVA_INT, 12L * i, 3);
                FieldCoordinateCases.write(ds, 2L * i, dates.get(i));
                MemorySegment.copy(shifts[i], 0, xs, JAVA_DOUBLE, 8L * i * kind.size, kind.size);
            }
            FIELD_CHANGES.invokeExact(handle, kind.code, (long) n, what, ds, xs, out);
            return rows(out, n, SIZE * kind.size);
        });
    }

    /** As {@code UpdatableFrame.updateTransform}, for any frame that hangs by a fixed transform. */
    public void update(int frame, int from, int to, Transform change, AbsoluteDate date) {
        checked(call(arena -> (int) UPDATE.invokeExact(handle, frame, from, to, flat(arena, change), RustTles.epochs(arena, List.of(date)))));
    }

    /** As {@code getFrozenFrame}. */
    public int frozen(int frame, int reference, AbsoluteDate date, String name) {
        return call(arena -> { MemorySegment text = arena.allocateFrom(name); return (int) FROZEN.invokeExact(handle, frame, reference, RustTles.epochs(arena, List.of(date)), text, text.byteSize() - 1); });
    }

    /** As {@code setPeerCaching}, with -1 for none; returns the peer after that. */
    public int peer(int frame, int peer, int size) { return call(arena -> (int) PEER.invokeExact(handle, frame, peer, (long) size)); }

    /** The counterpart of {@code OrphanFrame}; these have numbers of their own. */
    public int orphan(String name) { return call(arena -> { MemorySegment text = arena.allocateFrom(name); return (int) ORPHAN.invokeExact(handle, text, text.byteSize() - 1); }); }

    /** As {@code addChild} of an orphan, or with {@code attach} {@code attachTo} a frame; {@code from} is null for a fixed transform. */
    public void adopt(int parent, boolean attach, int child, AbsoluteDate from, boolean inertial, Transform... changes) {
        checked(call(arena -> {
            MemorySegment date = from == null ? MemorySegment.NULL : RustTles.epochs(arena, List.of(from));
            return (int) ADOPT.invokeExact(handle, parent, attach ? 1 : 0, child, inertial ? 1 : 0, date, changes.length, flat(arena, changes));
        }));
    }

    /** As {@code OrphanFrame.getFrame}. */
    public int frameOf(int orphan) { return checked(call(arena -> (int) FRAME_OF.invokeExact(handle, orphan))); }

    /** The counterpart of {@code TopocentricFrame}. */
    public int station(int parent, double radius, double flattening, GeodeticPoint point, String name) {
        return call(arena -> {
            MemorySegment text = arena.allocateFrom(name);
            return (int) STATION.invokeExact(handle, parent, arena.allocateFrom(JAVA_DOUBLE, radius, flattening), arena.allocateFrom(JAVA_DOUBLE, point.getLatitude(), point.getLongitude(), point.getAltitude()), text, text.byteSize() - 1);
        });
    }

    /**
     * What first orbits need of observations from {@code observer} by angles in the frame {@code of}, azimuth and elevation if that is of a station: the direction to the satellite in the frame {@code to}, and there the position of the
     * observer, and once more its position, with the velocity and acceleration.
     */
    public double[][] sights(int of, boolean station, int observer, int to, List<AbsoluteDate> dates, double[][] angles) {
        return call(arena -> {
            int n = dates.size();
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 15L * n), in = arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(angles).flatMapToDouble(Arrays::stream).toArray());
            SIGHTS.invokeExact(handle, of, observer, to, station ? 1 : 0, (long) n, RustTles.epochs(arena, dates), in, out);
            return rows(out, n, 15);
        });
    }

    /** Azimuth, elevation, distance and its rate as seen from a station. */
    public double[][] looks(int station, int from, List<TimeStampedPVCoordinates> states) {
        return call(arena -> {
            int n = states.size();
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 4L * n), in = arena.allocate(JAVA_DOUBLE, 6L * n);
            for (int i = 0; i < n; i++) MemorySegment.copy(BodyFramesParity.join(states.get(i).getPosition(), states.get(i).getVelocity()), 0, in, JAVA_DOUBLE, 48L * i, 6);
            LOOKS.invokeExact(handle, station, from, (long) n, RustTles.epochs(arena, states.stream().map(TimeStampedPVCoordinates::getDate).toList()), in, out);
            return rows(out, n, 4);
        });
    }

    static double[][] rows(MemorySegment out, int n, int size) {
        double[][] rows = new double[n][];
        for (int i = 0; i < n; i++) rows[i] = out.asSlice(8L * size * i, 8L * size).toArray(JAVA_DOUBLE);
        return rows;
    }

    private int mover(int parent, int what, String axes, int source, RustInterpolation.Row orbit, MemorySegment tle, AbsoluteDate date, String name, boolean inertial) {
        return known(call(arena -> {
            MemorySegment text = arena.allocateFrom(name), lof = arena.allocateFrom(axes), row = orbit == null ? MemorySegment.NULL : RustInterpolation.write(arena, List.of(orbit));
            return (int) MOVER.invokeExact(handle, parent, what, lof, lof.byteSize() - 1, source, row, tle, RustTles.epochs(arena, List.of(date)), text, text.byteSize() - 1, inertial ? 1 : 0);
        }));
    }

    /** A local orbital frame, the counterpart of {@code LocalOrbitalFrame}, of an orbit that is given in the frame {@code source}; without axes, a frame along the parent. */
    public int atOrbit(int parent, LOFType axes, int source, Orbit orbit, String name) {
        return mover(parent, axes == null ? 1 : 0, axes == null ? "" : axes.name(), source, RustInterpolation.Row.of(orbit), MemorySegment.NULL, orbit.getDate(), name, false);
    }
    /** The same for two-line elements, which must stay open as long as the tree; {@code teme} is that frame. */
    public int atTle(int parent, LOFType axes, int teme, RustTles tle, String name) {
        return mover(parent, axes == null ? 1 : 0, axes == null ? "" : axes.name(), teme, null, tle.handle, AbsoluteDate.J2000_EPOCH, name, false);
    }
    /** The same for the origin of another frame, the counterpart of {@code FrameAdapter}. */
    public int atOrigin(int parent, LOFType axes, int source, String name) {
        return mover(parent, axes == null ? 1 : 0, axes == null ? "" : axes.name(), source, null, MemorySegment.NULL, AbsoluteDate.J2000_EPOCH, name, false);
    }
    /** The counterpart of {@code AngularTransformProvider}. */
    public int turned(int parent, int orientation, String name, boolean inertial) { return mover(parent, 2, "", orientation, null, MemorySegment.NULL, AbsoluteDate.J2000_EPOCH, name, inertial); }

    /** A frame that hangs as another one does. */
    public int like(int parent, int of, String name, boolean inertial) { return interpolated(parent, of, false, 0, new int[2], new double[4], name, inertial); }

    /** The same through an {@code InterpolatingTransformProvider} or a {@code ShiftingTransformProvider}; see {@link RustBodyFrames#interpolated}. */
    public int interpolated(int parent, int of, boolean shifting, int points, int[] conditions, double[] grid, String name, boolean inertial) {
        return known(call(arena -> {
            MemorySegment text = arena.allocateFrom(name);
            return (int) LIKE.invokeExact(handle, parent, of, shifting ? 1 : 0, (long) points, arena.allocateFrom(JAVA_INT, conditions), arena.allocateFrom(JAVA_DOUBLE, grid), text, text.byteSize() - 1, inertial ? 1 : 0);
        }));
    }

    /** The counterpart of {@code L1Frame} and {@code L2Frame}. */
    public int lagrange(RustEphemeris ephemeris, BodyFrame frame) { return known(call(arena -> (int) LAGRANGE.invokeExact(handle, ephemeris.handle, frame.write(arena)))); }

    /** The counterpart of {@code TwoBodiesBaryFrame}. */
    public int barycenter(RustEphemeris ephemeris, Center primary, Center secondary) { return known(call(arena -> (int) BARYCENTER.invokeExact(handle, ephemeris.handle, primary.ordinal(), secondary.ordinal()))); }

    /** What is brought from one frame to another. */
    public enum Given { POSITION, VELOCITY, ACCELERATION, ATTITUDE }

    /** Positions, these with velocities, with accelerations too, or attitudes (quaternion, angular velocity and acceleration), ten numbers each. */
    public double[][] states(Given what, int from, int to, List<AbsoluteDate> dates, double[][] given) {
        return call(arena -> {
            int n = given.length;
            MemorySegment in = arena.allocate(JAVA_DOUBLE, 10L * n), out = arena.allocate(JAVA_DOUBLE, 10L * n);
            for (int i = 0; i < n; i++) MemorySegment.copy(given[i], 0, in, JAVA_DOUBLE, 80L * i, given[i].length);
            STATES.invokeExact(handle, what.ordinal(), from, to, (long) n, RustTles.epochs(arena, dates), in, out);
            return rows(out, n, 10);
        });
    }

    /** As {@code Orbit.inFrame}. */
    public RustInterpolation.Row orbit(int from, int to, Orbit orbit) {
        return call(arena -> {
            List<RustInterpolation.Row> rows = List.of(RustInterpolation.Row.of(orbit));
            MemorySegment in = RustInterpolation.write(arena, rows), out = RustInterpolation.write(arena, rows);
            checked((int) ORBIT.invokeExact(handle, from, to, RustTles.epochs(arena, List.of(orbit.getDate())), in, out));
            return RustInterpolation.read(out, 1)[0];
        });
    }

    static MemorySegment flat(Arena arena, Transform... changes) {
        MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) SIZE * changes.length);
        for (int i = 0; i < changes.length; i++) MemorySegment.copy(flat(changes[i]), 0, out, JAVA_DOUBLE, 8L * SIZE * i, SIZE);
        return out;
    }

    static double[] flat(Transform t) {
        return BodyFramesParity.join(t.getRotation(), t.getRotationRate(), t.getRotationAcceleration(), t.getTranslation(), t.getVelocity(), t.getAcceleration());
    }

    public About about(int frame) {
        return call(arena -> {
            MemorySegment about = arena.allocate(JAVA_INT, 3), name = arena.allocate(ROOM);
            int parent = (int) ABOUT.invokeExact(handle, frame, about, name, name.byteSize());
            return new About(new String(name.asSlice(0, about.getAtIndex(JAVA_INT, 2)).toArray(JAVA_BYTE), StandardCharsets.UTF_8), parent, about.getAtIndex(JAVA_INT, 0) != 0, about.getAtIndex(JAVA_INT, 1));
        });
    }

    /** @throws IllegalArgumentException if the frame is not that deep */
    public int ancestor(int frame, int levels) { return checked(call(arena -> (int) ANCESTOR.invokeExact(handle, frame, (long) levels))); }

    /** The nearest frame above both. */
    public int common(int a, int b) { return call(arena -> (int) COMMON.invokeExact(handle, a, b, arena.allocate(JAVA_INT))); }

    public boolean isChildOf(int frame, int other) {
        return call(arena -> { MemorySegment below = arena.allocate(JAVA_INT); int common = (int) COMMON.invokeExact(handle, frame, other, below); return below.get(JAVA_INT, 0) != 0; });
    }

    /** Changes of frame at some dates, {@value #SIZE} numbers each. */
    public double[][] transforms(Detail detail, int from, int to, List<AbsoluteDate> dates) {
        return call(arena -> {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) SIZE * dates.size());
            TRANSFORMS.invokeExact(handle, detail.ordinal(), from, to, (long) dates.size(), RustTles.epochs(arena, dates), out);
            double[][] rows = new double[dates.size()][];
            for (int i = 0; i < rows.length; i++) rows[i] = out.asSlice(8L * SIZE * i, 8L * SIZE).toArray(JAVA_DOUBLE);
            return rows;
        });
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
}
