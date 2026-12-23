package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Measurements from stations: the counterpart of {@code estimateWithoutDerivatives} and {@code estimate} for Range, RangeRate, AngularAzEl and AngularRaDec. */
public final class RustMeasurements {
    private static final MethodHandle MEASURE = Native.bind("orekit_rs_measure",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FILTER = Native.bind("orekit_rs_filter_measurements",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_DOUBLE, ADDRESS, ADDRESS, ADDRESS));
    private static final int SIZE = 176;

    private RustMeasurements() { }

    /** The order matches the Rust side. */
    public enum Kind { RANGE, RANGE_RATE, AZIMUTH_ELEVATION, RA_DEC }

    /**
     * A measurement of a satellite whose state in GCRF is known at {@code stateDate}.
     * If its acceleration is not zero, what it has more than the central attraction goes on until the signal.
     * @param date when the signal arrives at the station
     * @param near the first angle is given within half a turn of this one (rad)
     * @param axes rotation from GCRF to the frame of right ascension and declination
     */
    public record Measurement(Kind kind, boolean twoWay, AbsoluteDate date, AbsoluteDate stateDate, PVCoordinates state, GeodeticPoint station, double near, Rotation axes) { }

    /** Two values for each measurement, the second one zero for ranges and their rates. */
    public static double[][] values(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all) { return run(c, earth, mu, all, false); }

    /** The same two values, each followed by its derivatives with respect to the position and velocity of the satellite; rounded differently, as in Orekit. */
    public static double[][] valuesWithDerivatives(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all) { return run(c, earth, mu, all, true); }

    /** Whether {@code ElevationFilter} keeps each measurement: 1 or 0. It looks at the satellite at the date of its state. */
    public static int[] above(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, double elevation) { return filter(c, earth, mu, all, elevation, null, null); }

    /**
     * Whether {@code ResidualFilter} keeps each measurement: 1 or 0, or -1 if there is no orbit.
     * @param observed two values for each, the second one zero for ranges and their rates
     * @param limits how much they may differ from the expected ones
     */
    public static int[] close(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, double[][] observed, double[][] limits) { return filter(c, earth, mu, all, 0, observed, limits); }

    private static int[] filter(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, double elevation, double[][] observed, double[][] limits) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment keep = arena.allocate(JAVA_INT, all.size());
            if ((int) FILTER.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), mu, (long) all.size(), write(arena, all), elevation, pairs(arena, observed), pairs(arena, limits), keep) != 0)
                throw new IllegalArgumentException("unknown measurement");
            return keep.toArray(JAVA_INT);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static MemorySegment pairs(Arena arena, double[][] values) {
        return values == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(values).flatMapToDouble(v -> Arrays.stream(v, 0, 2)).toArray());
    }

    static MemorySegment write(Arena arena, List<Measurement> all) {
        int n = all.size();
        MemorySegment in = arena.allocate((long) SIZE * n, 8);
        MemorySegment dates = RustTles.epochs(arena, all.stream().map(Measurement::date).toList()), states = RustTles.epochs(arena, all.stream().map(Measurement::stateDate).toList());
        for (int i = 0; i < n; i++) {
            Measurement m = all.get(i);
            MemorySegment o = in.asSlice((long) SIZE * i, SIZE);
            o.set(JAVA_INT, 0, m.kind.ordinal());
            o.set(JAVA_INT, 4, m.twoWay ? 1 : 0);
            MemorySegment.copy(dates, 16L * i, o, 8, 16);
            MemorySegment.copy(states, 16L * i, o, 24, 16);
            Vector3D p = m.state.getPosition(), v = m.state.getVelocity(), a = m.state.getAcceleration();
            Rotation q = m.axes;
            double[] values = {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ(), a.getX(), a.getY(), a.getZ(), m.station.getLatitude(), m.station.getLongitude(), m.station.getAltitude(),
                m.near, q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()};
            MemorySegment.copy(values, 0, o, JAVA_DOUBLE, 40, values.length);
        }
        return in;
    }

    private static double[][] run(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, boolean derivatives) {
        int n = all.size(), size = derivatives ? 112 : 16;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = write(arena, all), out = arena.allocate((long) size * n, 8);
            MemorySegment plain = derivatives ? MemorySegment.NULL : out, partials = derivatives ? out : MemorySegment.NULL;
            if ((int) MEASURE.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), mu, (long) n, in, plain, partials) != 0) throw new IllegalArgumentException("unknown measurement");
            double[][] result = new double[n][];
            for (int i = 0; i < n; i++) result[i] = out.asSlice((long) size * i, size).toArray(JAVA_DOUBLE);
            return result;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
