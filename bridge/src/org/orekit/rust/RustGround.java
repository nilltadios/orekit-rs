package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Ground stations in Rust: the results of TopocentricFrame, and of ElevationDetector, EclipseDetector and NodeDetector
 * on a TLEPropagator or KeplerianPropagator, for many satellites and stations at once. Frames are the exact ones.
 */
public final class RustGround {
    /** Frame of the satellite states; the order matches the Rust side. */
    public enum Source { ITRF, GCRF, TEME }

    /** What to watch for. NODE is the xy plane of the satellite's own frame. The order matches the Rust side. */
    public enum Kind { ELEVATION, UMBRA, PENUMBRA, NODE, NODE_GCRF, NODE_ITRF }

    /** @param level minimum elevation or shadow margin (rad) */
    public record Watch(Kind kind, GeodeticPoint station, double level, double maxCheck, double threshold, int maxIter) {
        /** Rise and set with Orekit's default settings. */
        public static Watch elevation(GeodeticPoint station, double minimum) { return new Watch(Kind.ELEVATION, station, minimum, 600, 1e-6, 100); }
    }

    public enum Change { FAILED, DECREASING, INCREASING }

    /** FAILED marks a propagation that broke down at that date; its other events are left out. */
    public record Event(int satellite, int watch, AbsoluteDate date, Change change) { }

    private static final MethodHandle LOOKS = Native.bind("orekit_rs_looks", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE,
        JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle FIND = Native.bind("orekit_rs_events_find", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE,
        ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_events_free", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG));

    private RustGround() { }

    /**
     * Azimuth, elevation, range and range rate. States (x, y, z, vx, vy, vz) are ordered by satellite, then date, as
     * RustTles writes them; results by date, then station, then satellite. Dates come from {@link RustTles#epochs}.
     */
    public static void looks(RustContext c, OneAxisEllipsoid earth, Source source, List<GeodeticPoint> stations, long dates, MemorySegment epochs,
        long satellites, MemorySegment states, MemorySegment out, int threads) {
        if (epochs.byteSize() < 16 * dates || states.byteSize() < 48 * dates * satellites || out.byteSize() < 32 * dates * satellites * stations.size())
            throw new IllegalArgumentException("buffer too small");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment points = arena.allocateFrom(JAVA_DOUBLE, stations.stream()
                .flatMapToDouble(p -> java.util.stream.DoubleStream.of(p.getLatitude(), p.getLongitude(), p.getAltitude())).toArray());
            int rc = (int) LOOKS.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), source.ordinal(), (long) stations.size(), points,
                dates, epochs, satellites, states, out, threads);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Events of satellites on two-line elements, from one date to another, which may be earlier.
     * @param planets needed for shadows, else null
     * @param together one propagation per satellite, as if all detectors were added to one propagator, with events in
     * the order they are met; else one per satellite and watch. As in Orekit, times then differ within the threshold, and
     * an event of one watch can reveal a short pass of another that its own checks step over.
     * @param fast interpolate precession-nutation; false gives Orekit's results bit for bit (with exact frames)
     */
    public static List<Event> events(RustContext c, OneAxisEllipsoid earth, RustEphemeris planets, RustTles tles, List<Watch> watches,
        AbsoluteDate from, AbsoluteDate to, boolean together, boolean fast, int threads) {
        return find(c, earth, planets, tles.handle, 0, 0, MemorySegment.NULL, MemorySegment.NULL, watches, from, to, together, fast, threads);
    }

    /** The same for n Keplerian orbits in GCRF: elements with mean anomaly at their own start, as in {@link RustKepler#propagate}. */
    public static List<Event> events(RustContext c, OneAxisEllipsoid earth, RustEphemeris planets, double mu, long n, MemorySegment elements,
        MemorySegment starts, List<Watch> watches, AbsoluteDate from, AbsoluteDate to, boolean together, boolean fast, int threads) {
        if (elements.byteSize() < 48 * n || starts.byteSize() < 16 * n) throw new IllegalArgumentException("buffer too small");
        return find(c, earth, planets, MemorySegment.NULL, mu, n, elements, starts, watches, from, to, together, fast, threads);
    }

    private static List<Event> find(RustContext c, OneAxisEllipsoid earth, RustEphemeris planets, MemorySegment tles, double mu, long n,
        MemorySegment elements, MemorySegment starts, List<Watch> watches, AbsoluteDate from, AbsoluteDate to, boolean together, boolean fast, int threads) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment rows = arena.allocate(64L * watches.size(), 8), count = arena.allocate(JAVA_LONG);
            for (int i = 0; i < watches.size(); i++) {
                Watch w = watches.get(i);
                GeodeticPoint p = w.station == null ? GeodeticPoint.NORTH_POLE : w.station;
                double[] d = {p.getLatitude(), p.getLongitude(), p.getAltitude(), w.level, w.maxCheck, w.threshold};
                rows.setAtIndex(JAVA_LONG, 8L * i, w.kind.ordinal());
                MemorySegment.copy(d, 0, rows, JAVA_DOUBLE, 64L * i + 8, d.length);
                rows.setAtIndex(JAVA_LONG, 8L * i + 7, w.maxIter);
            }
            MemorySegment bodies = planets == null ? MemorySegment.NULL : planets.handle;
            MemorySegment found = (MemorySegment) FIND.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), bodies, tles,
                mu, n, elements, starts, (long) watches.size(), rows, RustTles.epochs(arena, List.of(from, to)), together ? 1 : 0, fast ? 1 : 0, threads, count);
            if (found.address() == 0) throw new IllegalArgumentException("shadows need an ephemeris");
            long size = count.get(JAVA_LONG, 0);
            MemorySegment e = found.reinterpret(40 * size);
            List<Event> out = new ArrayList<>(FastMath.toIntExact(size));
            for (long i = 0; i < size; i++) out.add(new Event((int) e.getAtIndex(JAVA_LONG, 5 * i), (int) e.getAtIndex(JAVA_LONG, 5 * i + 1),
                new AbsoluteDate(new TimeOffset(e.getAtIndex(JAVA_LONG, 5 * i + 2), e.getAtIndex(JAVA_LONG, 5 * i + 3))),
                Change.values()[(int) e.getAtIndex(JAVA_LONG, 5 * i + 4) + 1]));
            FREE.invokeExact(found, size);
            return out;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
