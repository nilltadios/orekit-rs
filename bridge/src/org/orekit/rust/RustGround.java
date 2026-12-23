package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.orekit.bodies.*;
import org.orekit.rust.RustEvents.*;
import org.orekit.time.*;
import org.orekit.utils.Constants;

import static java.lang.foreign.ValueLayout.*;

/**
 * Ground stations in Rust: the results of TopocentricFrame, and of ElevationDetector, EclipseDetector and NodeDetector
 * on a TLEPropagator or KeplerianPropagator, for many satellites and stations at once. Frames are the exact ones.
 * {@link RustEvents} has the other detectors.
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
        return find(c, earth, planets, RustEvents.Fleet.of(tles), watches, from, to, together, fast, threads);
    }

    /** The same for n Keplerian orbits in GCRF: elements with mean anomaly at their own start, as in {@link RustKepler#propagate}. */
    public static List<Event> events(RustContext c, OneAxisEllipsoid earth, RustEphemeris planets, double mu, long n, MemorySegment elements,
        MemorySegment starts, List<Watch> watches, AbsoluteDate from, AbsoluteDate to, boolean together, boolean fast, int threads) {
        return find(c, earth, planets, RustEvents.Fleet.kepler(mu, n, elements, starts), watches, from, to, together, fast, threads);
    }

    private static List<Event> find(RustContext c, OneAxisEllipsoid earth, RustEphemeris planets, RustEvents.Fleet fleet, List<Watch> watches,
        AbsoluteDate from, AbsoluteDate to, boolean together, boolean fast, int threads) {
        return RustEvents.find(new RustEvents.Scene(c, earth, planets), fleet, watches.stream().map(w -> detector(w, earth)).toList(), from, to, together, fast, threads)
            .stream().map(e -> new Event(e.satellite(), e.detector(), e.date(), Change.values()[e.change().ordinal()])).toList();
    }

    private static RustEvents.Detector detector(Watch w, OneAxisEllipsoid earth) {
        return new RustEvents.Detector(switch (w.kind) {
            case ELEVATION -> Measure.elevation(w.station, w.level, Air.NONE);
            case UMBRA, PENUMBRA -> Measure.eclipse(Target.SUN, Constants.SUN_RADIUS, Frame.ITRF, earth.getEquatorialRadius(), earth.getFlattening(), w.kind == Kind.UMBRA, w.level);
            case NODE -> Measure.node(Frame.OWN);
            case NODE_GCRF -> Measure.node(Frame.GCRF);
            case NODE_ITRF -> Measure.node(Frame.ITRF);
        }, w.maxCheck, w.threshold, w.maxIter);
    }
}
