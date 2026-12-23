package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.*;
import org.orekit.frames.Frame;
import org.orekit.orbits.*;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Interpolation between states and covariances, as {@code SpacecraftStateInterpolator} and the covariance interpolators do, and covariances along a trajectory. */
public final class RustInterpolation {
    private static final MethodHandle ORBITS = Native.bind("orekit_rs_orbits", FunctionDescriptor.of(JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_INT, JAVA_INT, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_interpolate_states",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle COVARIANCES = Native.bind("orekit_rs_interpolate_covariances",
        FunctionDescriptor.of(JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle MAP = Native.bind("orekit_rs_map_covariances", FunctionDescriptor.of(JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    static final long ROW = 192;
    private static final List<OrbitParamsType> SETS = List.of(RustCovariance.SETS);
    private static final List<PositionAngleType> ANGLES = List.of(RustCovariance.ANGLES);

    private RustInterpolation() { }

    /**
     * An orbit: values and rates of its elements, or of its position and velocity. {@code forced} if other forces than the attraction of the central body act.
     * With {@code fromPlace} it is made from {@code place}, as by the constructors with {@code PVCoordinates}, and the values and rates may be null.
     * Without {@code rates}, no other forces act.
     */
    public record Row(OrbitParamsType type, PositionAngleType angle, boolean fromPlace, boolean forced, double mu, double[] values, double[] rates, PVCoordinates place) {
        /** An orbit made from elements, or a Cartesian one. */
        public static Row of(Orbit o) {
            PositionAngleType angle = o instanceof PositionAngleBased<?> p ? p.getCachedPositionAngleType() : PositionAngleType.MEAN;
            double[] values = new double[6], rates = new double[6];
            o.getType().mapOrbitToArray(o, angle, values, rates);
            return new Row(o.getType(), angle, false, o.hasNonKeplerianAcceleration(), o.getMu(), values, rates, o.getPVCoordinates());
        }

        public static Row through(OrbitParamsType type, PVCoordinates place, double mu) { return new Row(type, PositionAngleType.MEAN, true, false, mu, null, null, place); }

        /** The Java orbit, or null if there is none. */
        public Orbit orbit(Frame frame, AbsoluteDate date) {
            if (type == null) return null;
            if (type == OrbitParamsType.CARTESIAN) return new CartesianOrbit(place, frame, date, mu);
            double[] y = values, d = rates;
            return switch (type) {
                case KEPLERIAN -> new KeplerianOrbit(y[0], y[1], y[2], y[3], y[4], y[5], d[0], d[1], d[2], d[3], d[4], d[5], angle, frame, date, mu);
                case CIRCULAR -> new CircularOrbit(y[0], y[1], y[2], y[3], y[4], y[5], d[0], d[1], d[2], d[3], d[4], d[5], angle, frame, date, mu);
                default -> new EquinoctialOrbit(y[0], y[1], y[2], y[3], y[4], y[5], d[0], d[1], d[2], d[3], d[4], d[5], angle, frame, date, mu);
            };
        }
    }

    /** How an interpolation uses samples; {@code derivatives} is 0 for values alone, 1 with their rates, 2 also with their accelerations. */
    public record Use(int points, int derivatives, double threshold) { }

    /** States at some dates: orbits, or places with {@code orbits} null; masses, attitudes in the same frame and other values for each date, or null. */
    public record Samples(List<AbsoluteDate> dates, List<Row> orbits, List<? extends PVCoordinates> places, double[] masses, List<? extends AngularCoordinates> attitudes, double[][] extra) { }

    /** Interpolated state, not numbers where Orekit throws. */
    public record State(Row orbit, PVCoordinates place, double mass, double[] attitude, double[] extra) { }

    /** The orbits in other variables, {@code dt} seconds later, with this kind of angle. */
    public static Row[] convert(List<Row> orbits, OrbitParamsType type, PositionAngleType angle, double dt) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(ROW * orbits.size(), 8);
            long failed = (long) ORBITS.invokeExact((long) orbits.size(), write(arena, orbits), SETS.indexOf(type), ANGLES.indexOf(angle), dt, out);
            return read(out, orbits.size());
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /**
     * Interpolates between states. What has no {@code Use} is not interpolated.
     * @param threshold time that a date may be before the first state or after the last one, if there are more states than points
     */
    public static State[] states(Samples s, double threshold, Use path, Use mass, Use attitude, Use extra, List<AbsoluteDate> dates) {
        int m = dates.size(), width = s.extra == null ? 0 : s.extra[0].length;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = write(arena, s), uses = write(arena, path, mass, attitude, extra);
            MemorySegment rows = arena.allocate(ROW * m, 8), places = arena.allocate(JAVA_DOUBLE, 9L * m), masses = arena.allocate(JAVA_DOUBLE, m),
                attitudes = arena.allocate(JAVA_DOUBLE, 10L * m), others = arena.allocate(JAVA_DOUBLE, (long) width * m);
            long failed = (long) STATES.invokeExact(in, uses, threshold, (long) m, RustTles.epochs(arena, dates), rows, places, masses, attitudes, others);
            if (failed < 0) throw new IllegalArgumentException("orbits that Orekit refuses, or no points");
            Row[] orbits = read(rows, m);
            State[] out = new State[m];
            for (int i = 0; i < m; i++)
                out[i] = new State(orbits[i], place(places, 72L * i), masses.getAtIndex(JAVA_DOUBLE, i), doubles(attitudes, 80L * i, 10), doubles(others, 8L * width * i, width));
            return out;
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Orbit and covariance at a date; the orbit has no type and the covariance is not a number where Orekit throws. */
    public record Uncertain(Row orbit, RealMatrix covariance) { }

    /** Hermite interpolation, and blending with a quadratic step; {@code k >= 0} blends with the step of order {@code 2k + 1}. */
    public static final int HERMITE = -1, QUADRATIC = -2;

    /**
     * Interpolates between covariances about {@code from}, with results about {@code to}.
     * @param nodes the covariances used, two for blending, with their threshold
     * @param path the orbits used
     */
    public static Uncertain[] covariances(List<AbsoluteDate> dates, List<Row> orbits, RealMatrix[] covariances, Representation from, Representation to, int step, Use nodes, Use path, List<AbsoluteDate> at) {
        int n = dates.size(), m = at.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment rows = arena.allocate(ROW * m, 8), out = arena.allocate(JAVA_DOUBLE, 36L * m);
            long failed = (long) COVARIANCES.invokeExact((long) n, RustTles.epochs(arena, dates), write(arena, orbits), RustCovariance.write(arena, covariances), from.write(arena), to.write(arena),
                step, write(arena, nodes), write(arena, path), (long) m, RustTles.epochs(arena, at), rows, out);
            if (failed < 0) throw new IllegalArgumentException("orbits that Orekit refuses, or an unknown frame or method");
            Row[] found = read(rows, m);
            Uncertain[] all = new Uncertain[m];
            for (int i = 0; i < m; i++) all[i] = new Uncertain(found[i], matrix(out, i));
            return all;
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** A covariance with its kind of angle. */
    public record Mapped(RealMatrix covariance, PositionAngleType angle) { }

    /** The covariance at the first orbit moved to all others, one after the other, as {@code LinearKeplerianCovarianceHandler} does; not numbers from the first one on for which Orekit throws. */
    public static Mapped[] map(List<AbsoluteDate> dates, List<Row> orbits, RealMatrix covariance, Representation about) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = arena.allocate(JAVA_DOUBLE, 36L * n), angles = arena.allocate(JAVA_INT, n);
            MemorySegment.copy(RustCovariance.write(arena, new RealMatrix[] {covariance}), 0, all, 0, 288);
            long known = (long) MAP.invokeExact((long) n, RustTles.epochs(arena, dates), write(arena, orbits), about.write(arena), all, angles);
            if (known < 0) throw new IllegalArgumentException("orbits that Orekit refuses, or an unknown frame");
            Mapped[] out = new Mapped[n];
            for (int i = 0; i < n; i++) out[i] = new Mapped(matrix(all, i), ANGLES.get(angles.getAtIndex(JAVA_INT, i)));
            return out;
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    static MemorySegment write(Arena arena, Samples s) {
        MemorySegment in = arena.allocate(64, 8);
        in.set(JAVA_LONG, 0, s.dates.size());
        in.set(ADDRESS, 8, RustTles.epochs(arena, s.dates));
        in.set(ADDRESS, 16, s.orbits == null ? MemorySegment.NULL : write(arena, s.orbits));
        in.set(ADDRESS, 24, s.orbits != null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, s.places.stream().flatMapToDouble(p -> Arrays.stream(array(p))).toArray()));
        in.set(ADDRESS, 32, s.masses == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, s.masses));
        in.set(ADDRESS, 40, s.attitudes == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, s.attitudes.stream().flatMapToDouble(a -> Arrays.stream(array(a))).toArray()));
        in.set(ADDRESS, 48, s.extra == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(s.extra).flatMapToDouble(Arrays::stream).toArray()));
        in.set(JAVA_LONG, 56, s.extra == null ? 0 : s.extra[0].length);
        return in;
    }

    static MemorySegment write(Arena arena, Use... uses) {
        MemorySegment s = arena.allocate(24L * uses.length, 8);
        for (int i = 0; i < uses.length; i++) {
            if (uses[i] == null) continue;
            s.set(JAVA_LONG, 24L * i, uses[i].points);
            s.set(JAVA_LONG, 24L * i + 8, uses[i].derivatives);
            s.set(JAVA_DOUBLE, 24L * i + 16, uses[i].threshold);
        }
        return s;
    }

    static MemorySegment write(Arena arena, List<Row> rows) {
        MemorySegment s = arena.allocate(ROW * rows.size(), 8);
        for (int i = 0; i < rows.size(); i++) {
            Row r = rows.get(i);
            long at = ROW * i;
            s.set(JAVA_INT, at, SETS.indexOf(r.type));
            s.set(JAVA_INT, at + 4, ANGLES.indexOf(r.angle));
            s.set(JAVA_INT, at + 8, r.fromPlace ? 1 : r.rates == null ? 2 : 0);
            s.set(JAVA_DOUBLE, at + 16, r.mu);
            if (!r.fromPlace) {
                MemorySegment.copy(r.values, 0, s, JAVA_DOUBLE, at + 24, 6);
                if (r.rates != null) MemorySegment.copy(r.rates, 0, s, JAVA_DOUBLE, at + 72, 6);
            }
            if (r.place != null) MemorySegment.copy(array(r.place), 0, s, JAVA_DOUBLE, at + 120, 9);
        }
        return s;
    }

    static Row[] read(MemorySegment s, int n) {
        Row[] out = new Row[n];
        for (int i = 0; i < n; i++) {
            long at = ROW * i;
            int set = s.get(JAVA_INT, at);
            out[i] = new Row(set < 0 ? null : SETS.get(set), ANGLES.get(s.get(JAVA_INT, at + 4)), false, s.get(JAVA_INT, at + 12) == 1, s.get(JAVA_DOUBLE, at + 16),
                doubles(s, at + 24, 6), doubles(s, at + 72, 6), place(s, at + 120));
        }
        return out;
    }

    static double[] array(PVCoordinates pv) {
        Vector3D p = pv.getPosition(), v = pv.getVelocity(), a = pv.getAcceleration();
        return new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ(), a.getX(), a.getY(), a.getZ()};
    }

    static double[] array(AngularCoordinates c) {
        Rotation q = c.getRotation();
        Vector3D r = c.getRotationRate(), a = c.getRotationAcceleration();
        return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), r.getX(), r.getY(), r.getZ(), a.getX(), a.getY(), a.getZ()};
    }

    static double[] doubles(MemorySegment s, long at, int n) { return s.asSlice(at, 8L * n).toArray(JAVA_DOUBLE); }

    private static PVCoordinates place(MemorySegment s, long at) {
        double[] v = doubles(s, at, 9);
        return new PVCoordinates(new Vector3D(v[0], v[1], v[2]), new Vector3D(v[3], v[4], v[5]), new Vector3D(v[6], v[7], v[8]));
    }

    static RealMatrix matrix(MemorySegment s, int i) {
        double[][] m = new double[6][];
        for (int k = 0; k < 6; k++) m[k] = doubles(s, 288L * i + 48L * k, 6);
        return new Array2DRowRealMatrix(m, false);
    }
}
