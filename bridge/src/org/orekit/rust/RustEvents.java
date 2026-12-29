package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.spherical.twod.SphericalPolygonsSet;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.geometry.fov.PolygonalFieldOfView;
import org.orekit.orbits.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Event detectors in Rust, for many satellites at once: the dates of Orekit's detectors on exact frames. A detector is
 * a measure, whose sign changes are the events, with the settings for finding them; measures can be combined. Angles are in
 * rad, distances in m, times in s.
 */
public final class RustEvents {
    /** What the Rust side reads: doubles as their bits, dates as seconds and attoseconds, choices as numbers. */
    static long[] code(Object... parts) {
        LongStream.Builder out = LongStream.builder();
        for (Object p : parts) switch (p) {
            case Integer i -> out.add(i);
            case Long i -> out.add(i);
            case Boolean b -> out.add(b ? 1 : 0);
            case Double d -> out.add(Double.doubleToRawLongBits(d));
            case Enum<?> e -> out.add(e.ordinal());
            case long[] all -> { for (long x : all) out.add(x); }
            case double[] all -> { for (double x : all) out.add(Double.doubleToRawLongBits(x)); }
            case String s -> {
                byte[] text = s.getBytes(java.nio.charset.StandardCharsets.UTF_8);
                out.add(text.length);
                var padded = java.nio.ByteBuffer.allocate((text.length + 7) / 8 * 8).order(java.nio.ByteOrder.LITTLE_ENDIAN).put(0, text);
                while (padded.hasRemaining()) out.add(padded.getLong());
            }
            case AbsoluteDate d -> { out.add(d.getSeconds()); out.add(d.getAttoSeconds()); }
            case GeodeticPoint g -> { for (double x : new double[] {g.getLatitude(), g.getLongitude(), g.getAltitude()}) out.add(Double.doubleToRawLongBits(x)); }
            case Vector3D v -> { for (double x : v.toArray()) out.add(Double.doubleToRawLongBits(x)); }
            case Part c -> { for (long x : c.code()) out.add(x); }
            case Collection<?> all -> { out.add(all.size()); for (Object x : all) for (long y : code(x)) out.add(y); }
            default -> throw new IllegalArgumentException(p.toString());
        }
        return out.build().toArray();
    }

    /** Something that Rust can read. */
    interface Part { long[] code(); }

    /** A frame in which the satellite is looked at. */
    public record Frame(long[] code) implements Part {
        /** The one of the satellite's own coordinates; ITRF is the one of the Earth orientation data; MOON turns with the Moon around its centre. */
        public static final Frame OWN = new Frame(RustEvents.code(0)), GCRF = new Frame(RustEvents.code(1)), TEME = new Frame(RustEvents.code(2)),
            ITRF = new Frame(RustEvents.code(3)), MOON = new Frame(RustEvents.code(4));
        /** Any other frame of the Earth, by the ordinal of its {@link RustEarthFrames.Name}. */
        public static Frame earth(int id) { return new Frame(RustEvents.code(id + 5)); }
        /** A frame by its number in the tree of a {@link RustPlace}. */
        public static Frame tree(int i) { return new Frame(RustEvents.code(-2, i)); }
        /** The frame of any body or two bodies, which needs an ephemeris. */
        public static Frame of(RustBodyFrames.BodyFrame f) {
            try (Arena arena = Arena.ofConfined()) { return new Frame(RustEvents.code(-1, f.write(arena).toArray(JAVA_LONG))); }
        }
    }

    /** Something else than the satellite. */
    public record Target(long[] code) implements Part {
        public static final Target SUN = body(RustEphemeris.Body.SUN), MOON = body(RustEphemeris.Body.MOON);
        public static Target body(RustEphemeris.Body b) { return new Target(RustEvents.code(0, b)); }
        public static Target station(GeodeticPoint p) { return new Target(RustEvents.code(1, p)); }
        /** Another satellite, by its place in the list of others. */
        public static Target other(int satellite) { return new Target(RustEvents.code(2, satellite)); }
    }

    /** Bending of light or radio waves by the air. */
    public record Air(long[] code) implements Part {
        public static final Air NONE = new Air(RustEvents.code(0)), STANDARD = of(101000, 283);
        /** ITU-R P.834, altitude in metres. */
        public static Air ituP834(double altitude) { return new Air(RustEvents.code(2, altitude)); }
        public static Air of(double pressure, double temperature) { return new Air(RustEvents.code(1, pressure, temperature)); }
    }

    /** A field of view. */
    public record Field(long[] code) implements Part {
        /** As CircularFieldOfView. */
        public static Field circle(Vector3D center, double halfAperture, double margin) { return new Field(RustEvents.code(0, center, halfAperture, margin)); }
        /** As PolygonalFieldOfView with a regular polygon, whose radius must be less than 90 degrees; the cone touches it inside at the middle of the edges, or outside at the vertices. */
        public static Field polygon(Vector3D center, PolygonalFieldOfView.DefiningConeType cone, Vector3D meridian, double radius, int n, double margin) {
            return new Field(RustEvents.code(1, center, meridian, radius, n, cone == PolygonalFieldOfView.DefiningConeType.INSIDE_CONE_TOUCHING_POLYGON_AT_EDGES_MIDDLE, margin));
        }
        /** A PolygonalFieldOfView of any region, including one with a hole. */
        public static Field polygon(SphericalPolygonsSet zone, double margin) { return new Field(RustEvents.code(3, margin, Measure.region(zone))); }
        /** As EllipticalFieldOfView. */
        public static Field ellipse(Vector3D center, Vector3D primaryMeridian, double halfApertureAlongX, double halfApertureAlongY, double margin) {
            return new Field(RustEvents.code(2, center, primaryMeridian, halfApertureAlongX, halfApertureAlongY, margin));
        }
    }

    /** Longest time between checks. */
    public record Interval(long[] code) implements Part {
        public static Interval constant(double seconds) { return new Interval(RustEvents.code(0, seconds)); }
        /** A share of the period, but at most a limit: PeriodBasedAdaptableInterval. */
        public static Interval period(double share, double limit) { return new Interval(RustEvents.code(1, limit, share)); }
        /** Up to just past the next date: DateDetectionAdaptableIntervalFactory.getDatesDetectionInterval, which gives the gap as well. */
        public static Interval dates(double gap, List<AbsoluteDate> dates) { return new Interval(RustEvents.code(2, gap, dates.stream().sorted().toList())); }
        /** Intervals to the next apside, or specifically to periapsis or apoapsis. */
        public static Interval apside() { return new Interval(RustEvents.code(4, 0)); }
        public static Interval periapsis() { return new Interval(RustEvents.code(4, 1)); }
        public static Interval apoapsis() { return new Interval(RustEvents.code(4, 2)); }
        public static Interval elevation(GeodeticPoint station, double lower, double upper, double fine) {
            return new Interval(RustEvents.code(5, station, lower, upper, fine));
        }
        /** DateDetectionAdaptableIntervalFactory, which finds the gap itself: getDatesDetectionConstantInterval, and getDatesDetectionInterval. */
        public static Interval halfGap(List<AbsoluteDate> dates) { return new Interval(RustEvents.code(6, dates)); }
        public static Interval nextOf(List<AbsoluteDate> dates) { return new Interval(RustEvents.code(7, dates)); }
        /** ElevationDetectionAdaptableIntervalFactory with its two usual limits. */
        public static Interval nearHorizon(GeodeticPoint station, double fine) { return new Interval(RustEvents.code(8, station, fine)); }
        /** AdaptableInterval.of with a fixed upper bound. */
        public static Interval of(double limit, Interval... intervals) {
            return shortest(Stream.concat(Stream.of(constant(limit)), Arrays.stream(intervals)).toList());
        }
        public static Interval shortest(List<Interval> all) { return new Interval(RustEvents.code(3, all)); }
    }

    /** A function of the date and state; the detector that it stands for is named with each. */
    public record Measure(long[] code) implements Part {
        /** ApsideDetector. */
        public static Measure apside() { return new Measure(RustEvents.code(0)); }
        /** NodeDetector. */
        public static Measure node(Frame f) { return new Measure(RustEvents.code(1, f)); }
        /** PlaneCrossingDetector. */
        public static Measure plane(Frame f, Vector3D normal) { return new Measure(RustEvents.code(2, f, normal)); }
        /** AltitudeDetector. */
        public static Measure altitude(double limit) { return new Measure(RustEvents.code(3, limit)); }
        /** LatitudeCrossingDetector. */
        public static Measure latitude(double limit) { return new Measure(RustEvents.code(4, limit)); }
        /** LongitudeValueCrossingFunction, which also changes sign on the opposite meridian. */
        public static Measure longitude(double limit) { return new Measure(RustEvents.code(5, limit)); }
        /** LongitudeCrossingDetector. */
        public static Measure longitudeCrossing(double limit) { return new Measure(RustEvents.code(6, limit)); }
        /** LatitudeRangeCrossingDetector. */
        public static Measure latitudeRange(double from, double to) { return new Measure(RustEvents.code(7, from, to)); }
        /** LongitudeRangeCrossingDetector. */
        public static Measure longitudeRange(double from, double to) { return new Measure(RustEvents.code(8, from, to)); }
        /** LatitudeExtremumDetector. */
        public static Measure latitudeExtremum() { return new Measure(RustEvents.code(34)); }
        /** LongitudeExtremumDetector. */
        public static Measure longitudeExtremum() { return new Measure(RustEvents.code(35)); }
        /** SingleDateDetector. */
        public static Measure date(AbsoluteDate d) { return new Measure(RustEvents.code(9, d)); }
        /** DateDetector: refused if two dates are closer than the gap or one falls between earlier ones. */
        public static Measure dates(double minGap, List<AbsoluteDate> dates) { return new Measure(RustEvents.code(10, minGap, dates)); }
        /** TimeIntervalDetector. */
        public static Measure between(AbsoluteDate from, AbsoluteDate to) { return new Measure(RustEvents.code(11, from, to)); }
        /** ElevationDetector with a constant minimum. */
        public static Measure elevation(GeodeticPoint station, double minimum, Air air) { return new Measure(RustEvents.code(12, station, minimum, air)); }
        /** ElevationDetector with an ElevationMask, given as pairs of azimuth and elevation. */
        public static Measure elevation(GeodeticPoint station, double[][] mask, Air air) {
            return new Measure(RustEvents.code(13, station, air, mask.length, Stream.of(mask).flatMapToLong(p -> LongStream.of(RustEvents.code(p[0], p[1]))).toArray()));
        }
        /** ElevationExtremumDetector. */
        public static Measure elevationExtremum(GeodeticPoint station) { return new Measure(RustEvents.code(14, station)); }
        /** GroundAtNightDetector. */
        public static Measure night(GeodeticPoint station, Target sun, double dawnDuskElevation, Air air) { return new Measure(RustEvents.code(15, station, sun, dawnDuskElevation, air)); }
        /** EclipseDetector for an ellipsoid in the given frame, including the fixed frame of another planet. */
        public static Measure eclipse(Target occulted, double radius, Frame frame, double equatorialRadius, double flattening, boolean umbra, double margin) {
            return new Measure(RustEvents.code(16, occulted, radius, frame, equatorialRadius, flattening, umbra, margin));
        }
        /** Eclipse by a body turning about its pole. The ephemeris must include it and the source of light. */
        public static Measure eclipse(Target light, double radius, RustBodyFrames.Center by, double equatorialRadius, double flattening, boolean umbra, double margin) {
            Frame frame = Frame.of(new RustBodyFrames.BodyFrame(by, RustBodyFrames.Axes.FIXED));
            return eclipse(light, radius, frame, equatorialRadius, flattening, umbra, margin);
        }
        /** CylindricalShadowEclipseDetector. */
        public static Measure cylindricalShadow(Target sun, double radius) { return new Measure(RustEvents.code(17, sun, FastMath.abs(radius))); }
        /** BetaAngleDetector. */
        public static Measure beta(Target sun, Frame f, double threshold) { return new Measure(RustEvents.code(18, sun, f, threshold)); }
        /** AlignmentDetector. */
        public static Measure alignment(Target with, double angle) { return new Measure(RustEvents.code(19, with, angle)); }
        /** AngularSeparationDetector. */
        public static Measure separation(Target beacon, Target observer, double angle) { return new Measure(RustEvents.code(20, beacon, observer, angle)); }
        /** ExtremumAngularSeparationDetector, for bodies and stations in GCRF or TEME. */
        public static Measure separationRate(Target beacon, Target observer) { return new Measure(RustEvents.code(39, beacon, observer)); }
        /** AngularSeparationFromSatelliteDetector. */
        public static Measure separationFromSatellite(Target primary, Target secondary, double angle) { return new Measure(RustEvents.code(21, primary, secondary, angle)); }
        /** RelativeDistanceDetector. */
        public static Measure distance(Target other, double limit) { return new Measure(RustEvents.code(22, other, limit)); }
        /** ExtremumApproachDetector. */
        public static Measure approach(Target other) { return new Measure(RustEvents.code(23, other)); }
        /** InterSatDirectViewDetector. */
        public static Measure directView(Target other, double skimmingAltitude) { return new Measure(RustEvents.code(24, other, skimmingAltitude)); }
        /** FieldOfViewDetector; fully tells whether the whole target has to be in view. */
        public static Measure inView(Target target, double radius, boolean fully, Field field) { return new Measure(RustEvents.code(25, target, radius, fully, field)); }
        /** GroundFieldOfViewDetector in the topocentric frame of a station, or in ITRF if it is null. */
        public static Measure seen(GeodeticPoint station, Field field) { return new Measure(station == null ? RustEvents.code(26, 0, field) : RustEvents.code(26, 1, station, field)); }
        /** MagneticFieldDetector with a model of the scene, by its number there. */
        public static Measure magneticField(int model, double limit, boolean atSeaLevel) { return new Measure(RustEvents.code(36, model, atSeaLevel, limit)); }
        /** GeographicZoneDetector. */
        public static Measure zone(SphericalPolygonsSet zone, double margin) { return new Measure(RustEvents.code(37, margin, region(zone))); }
        /**
         * FootprintOverlapDetector, for a body in ITRF. Orekit's points can differ from one detector to the next (F176); these are always the same.
         * @param step distance of the points in the region from each other (m)
         */
        public static Measure footprint(Field field, OneAxisEllipsoid body, SphericalPolygonsSet zone, double step) {
            return new Measure(RustEvents.code(38, body.getEquatorialRadius(), body.getFlattening(), step, field, region(zone)));
        }
        private static long[] region(SphericalPolygonsSet zone) {
            var cap = zone.getEnclosingCap();
            return RustEvents.code(zone.getTolerance(), cap.getCenter().getTheta(), cap.getCenter().getPhi(), cap.getCenter().getVector(), cap.getRadius(), Arrays.stream(RustTessellation.numbers(zone)).boxed().toList());
        }
        /** PositionAngleDetector; type is KEPLERIAN, CIRCULAR or EQUINOCTIAL, and the threshold and iterations are the detector's own. */
        public static Measure positionAngle(OrbitParamsType type, PositionAngleType kind, double angle, double threshold, int maxIter) {
            int a = List.of(OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL).indexOf(type);
            return new Measure(RustEvents.code(27, a, List.of(PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE).indexOf(kind), angle, threshold, maxIter));
        }
        /** NegateDetector. */
        public Measure not() { return new Measure(RustEvents.code(28, this)); }
        /** BooleanDetector.andCombine. */
        public static Measure and(Measure... parts) { return new Measure(RustEvents.code(29, List.of(parts))); }
        /** BooleanDetector.orCombine. */
        public static Measure or(Measure... parts) { return new Measure(RustEvents.code(30, List.of(parts))); }
        /** EventShifter, for two-line elements and Keplerian orbits; useShiftedStates reports the dates of the shifted events, else those of the original ones. */
        public Measure shifted(boolean useShiftedStates, double increasing, double decreasing) { return new Measure(RustEvents.code(31, increasing, decreasing, useShiftedStates, this)); }
        /** EventSlopeFilter. */
        public Measure only(boolean increasing) { return new Measure(RustEvents.code(32, increasing, this)); }
        /** EventEnablingPredicateFilter, enabled while another measure is positive. */
        public Measure when(Measure enabled) { return new Measure(RustEvents.code(33, this, enabled)); }
    }

    /** What to do after an event. */
    public enum Response { CONTINUE, STOP, STOP_ON_INCREASING, STOP_ON_DECREASING, RESTART, STOP_INCREASING_ELSE_RESTART, STOP_DECREASING_ELSE_RESTART }

    public record Detector(Measure measure, Interval interval, double threshold, int maxIter, Response response) implements Part {
        /** With the settings that most of Orekit's detectors use if none are given. */
        public Detector(Measure measure) { this(measure, Interval.constant(600), 1e-6, 100, Response.CONTINUE); }
        public Detector(Measure measure, double maxCheck, double threshold, int maxIter) { this(measure, Interval.constant(maxCheck), threshold, maxIter, Response.CONTINUE); }
        public Detector with(Response r) { return new Detector(measure, interval, threshold, maxIter, r); }
        @Override public long[] code() { return RustEvents.code(threshold, maxIter, response, interval, measure); }
    }

    /** FAILED marks a propagation that broke down at that date, whose events are left out; STOPPED the end of one that the event before it stopped. */
    public enum Change { FAILED, DECREASING, INCREASING, STOPPED }
    public record Event(int satellite, int detector, AbsoluteDate date, Change change) { }

    private static final MethodHandle LOG = Native.bind("orekit_rs_events_log", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    /** All occurrences, the combined response and the counts and last date for the selected detector. */
    public record Log(List<Event> events, Response response, int count, int increasing, AbsoluteDate last) { }

    public static Log log(List<Event> events, int satellite, int detector, int start, List<Response> handlers) {
        long[] data = code(handlers, satellite, detector, start, events.stream().filter(e -> e.change != Change.FAILED)
            .map(e -> code(e.satellite, e.detector, e.date, e.change.ordinal() - 1)).toList());
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocate(56, 8);
            List<Event> recorded = take((MemorySegment) LOG.invokeExact((long) data.length, arena.allocateFrom(JAVA_LONG, data), s), s);
            long[] summary = s.toArray(JAVA_LONG);
            AbsoluteDate last = summary[4] == 0 ? null : new AbsoluteDate(new TimeOffset(summary[5], summary[6]));
            return new Log(recorded, Response.values()[(int) summary[1]], (int) summary[2], (int) summary[3], last);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Satellites that move by formula. What they are made from must stay open while they are used. */
    public record Fleet(int kind, MemorySegment models, double mu, long n, MemorySegment elements, MemorySegment starts) {
        public static final Fleet NONE = kepler(0, 0, MemorySegment.NULL, MemorySegment.NULL);
        public static Fleet of(RustTles tles) { return new Fleet(0, tles.handle, 0, 0, MemorySegment.NULL, MemorySegment.NULL); }
        /** @param mu central attraction of the model */
        public static Fleet of(RustAnalytical models, double mu) { return new Fleet(1, models.handle, mu, 0, MemorySegment.NULL, MemorySegment.NULL); }
        /** Orbits in GCRF: elements with mean anomaly at their own start, as in {@link RustKepler#propagate}. */
        public static Fleet kepler(double mu, long n, MemorySegment elements, MemorySegment starts) {
            if (n > 0 && (elements.byteSize() < 48 * n || starts.byteSize() < 16 * n)) throw new IllegalArgumentException("buffer too small");
            return new Fleet(2, MemorySegment.NULL, mu, n, elements, starts);
        }
        MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(48, 8);
            s.set(JAVA_LONG, 0, kind); s.set(ADDRESS, 8, models); s.set(JAVA_DOUBLE, 16, mu);
            s.set(JAVA_LONG, 24, n); s.set(ADDRESS, 32, elements); s.set(ADDRESS, 40, starts);
            return s;
        }
    }

    /**
     * Where satellites move: Earth orientation and shape, bodies (null if no detector needs them), the satellites that detectors compare with, and
     * the orientation of the watched ones for fields of view, seen from the frame in which they move.
     */
    public record Scene(RustContext context, OneAxisEllipsoid earth, RustEphemeris planets, Fleet others, RustManeuvers.Law attitude, List<RustMagneticField.Models> magnetic) {
        public Scene(RustContext context, OneAxisEllipsoid earth, RustEphemeris planets) { this(context, earth, planets, Fleet.NONE, new RustManeuvers.Law(0, Rotation.IDENTITY), List.of()); }
        public Scene with(Fleet others) { return new Scene(context, earth, planets, others, attitude, magnetic); }
        public Scene with(RustManeuvers.Law attitude) { return new Scene(context, earth, planets, others, attitude, magnetic); }
        /** At most two models of the magnetic field, for detectors that look at it. */
        public Scene with(List<RustMagneticField.Models> magnetic) { return new Scene(context, earth, planets, others, attitude, magnetic); }
    }

    private static final MethodHandle SAMPLE = Native.bind("orekit_rs_events_sample", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));

    /** Initial switching values and check intervals for one satellite, in pairs. */
    public static double[] sample(Scene scene, Fleet fleet, List<Detector> detectors, AbsoluteDate from, AbsoluteDate to) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(16L * detectors.size(), 8);
            int status = (int) SAMPLE.invokeExact(scene.context.handle, watcher(arena, scene, detectors), fleet.write(arena), RustTles.epochs(arena, List.of(from, to)),
                (long) detectors.size(), out);
            if (status < 0) throw new IllegalArgumentException("invalid detector");
            return status == 0 ? out.toArray(JAVA_DOUBLE) : null;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static final MethodHandle FIND = Native.bind("orekit_rs_events_find", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS,
        JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS));
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate_events", FunctionDescriptor.of(ADDRESS,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_events_free", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG));

    private RustEvents() { }

    static long[] code(List<Detector> detectors) { return code((Object) detectors); }

    /**
     * Events from one date to another, which may be earlier.
     * @param together one propagation per satellite, as if all detectors were added to one propagator, with events in
     * the order they are met; else one per satellite and detector. As in Orekit, times then differ within the threshold, and
     * an event of one detector can reveal a short excursion of another that its own checks step over.
     * @param fast interpolate precession-nutation; false gives Orekit's results bit for bit (with exact frames)
     */
    public static List<Event> find(Scene scene, Fleet fleet, List<Detector> detectors, AbsoluteDate from, AbsoluteDate to, boolean together, boolean fast, int threads) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment count = arena.allocate(JAVA_LONG);
            return take((MemorySegment) FIND.invokeExact(scene.context.handle, watcher(arena, scene, detectors), fleet.write(arena), RustTles.epochs(arena, List.of(from, to)),
                together ? 1 : 0, fast ? 1 : 0, threads, count), count);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Numerical propagations and the events met on the way, by satellite and in the order of the search; and derivatives, or null. */
    public record Watched(RustPropagation.Result result, List<Event> events, RustPartials.Result derivatives) { }

    /**
     * Propagates satellites numerically while all detectors watch each of them; if one of them stops a satellite, the last state is the one there. Shifted
     * measures and position angles are refused. Among events at the same time those of impulses come first, as if the impulses had been
     * added to Orekit's propagator before the detectors.
     * @param maneuvers those of each job, or null
     * @param dates where to give intermediate states, as in {@link RustPropagation#run}
     */
    public static Watched propagate(Scene scene, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<RustManeuvers.Maneuver>> maneuvers,
        List<Detector> detectors, List<AbsoluteDate> dates) {
        return propagate(scene, set, jobs, maneuvers, detectors, dates, null);
    }

    /** The same with the derivatives of {@link RustPartials#run} for these parameters; with none of them ({@code null}) there are no derivatives. */
    public static Watched propagate(Scene scene, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<RustManeuvers.Maneuver>> maneuvers,
        List<Detector> detectors, List<AbsoluteDate> dates, List<RustPartials.Parameter> parameters) {
        if (maneuvers != null && maneuvers.size() != jobs.size()) throw new IllegalArgumentException("one list of manoeuvres per job");
        List<Event> events = new ArrayList<>();
        int[] ids = parameters == null ? new int[0] : parameters.stream().mapToInt(RustPartials.Parameter::id).toArray();
        long each = parameters == null ? 0 : 8 * (dates.size() + 1L) * (36 + 6L * ids.length);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment count = arena.allocate(JAVA_LONG), watcher = watcher(arena, scene, detectors), plan = RustManeuvers.write(arena, maneuvers == null ? List.of() : maneuvers),
                wanted = arena.allocateFrom(JAVA_INT, ids), tangents = parameters == null ? MemorySegment.NULL : arena.allocate(each * jobs.size(), 8);
            var result = RustPropagation.run(set, jobs, dates, (s, n, all, m, epochs, out, calls) -> {
                events.addAll(take((MemorySegment) PROPAGATE.invokeExact(scene.context.handle, s, n, all, m, epochs, out, calls, plan.byteSize() / RustManeuvers.SIZE, plan, watcher, count,
                    (long) ids.length, wanted, tangents), count));
                return 0;
            });
            double[][] by = parameters == null ? null : IntStream.range(0, jobs.size()).mapToObj(i -> tangents.asSlice(each * i, each).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
            return new Watched(result, events, by == null ? null : new RustPartials.Result(result, ids.length, by));
        }
    }

    /** The scene without the satellites that are watched, and the detectors. */
    static MemorySegment watcher(Arena arena, Scene scene, List<Detector> detectors) { return watcher(arena, scene, code(detectors)); }

    static MemorySegment watcher(Arena arena, Scene scene, long[] code) {
        MemorySegment s = arena.allocate(104, 8);
        Rotation q = scene.attitude.rotation();
        s.set(JAVA_DOUBLE, 0, scene.earth.getEquatorialRadius());
        s.set(JAVA_DOUBLE, 8, scene.earth.getFlattening());
        s.set(ADDRESS, 16, scene.planets == null ? MemorySegment.NULL : scene.planets.handle);
        s.set(ADDRESS, 24, scene.others.write(arena));
        s.set(JAVA_LONG, 32, scene.attitude.id());
        MemorySegment.copy(new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()}, 0, s, JAVA_DOUBLE, 40, 4);
        for (int i = 0; i < scene.magnetic.size(); i++) s.set(ADDRESS, 72 + 8 * i, scene.magnetic.get(i).handle);
        s.set(JAVA_LONG, 88, code.length);
        s.set(ADDRESS, 96, arena.allocateFrom(JAVA_LONG, code));
        return s;
    }

    /** Which of the drivers of a ParameterDrivenDateIntervalDetector. */
    public enum Limit { START, STOP, MEDIAN, DURATION }

    /** An interval of dates with adjustable limits: ParameterDrivenDateIntervalDetector. */
    public record Driven(long[] first, List<long[]> steps) {
        private static final MethodHandle INTERVAL = Native.bind("orekit_rs_driven_interval", FunctionDescriptor.of(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

        public static Driven of(AbsoluteDate start, AbsoluteDate stop) { return new Driven(RustEvents.code(0, start, stop), List.of()); }
        public static Driven around(AbsoluteDate median, double duration) { return new Driven(RustEvents.code(1, median, duration), List.of()); }
        private Driven then(Object... step) { return new Driven(first, Stream.concat(steps.stream(), Stream.of(RustEvents.code(step))).toList()); }
        /** Changes the value of a driver. */
        public Driven set(Limit limit, double value) { return then(limit, 1, value); }
        /** Selects a driver or not. */
        public Driven select(Limit limit, boolean selected) { return then(limit, 0, selected); }

        /** The dates of start and stop, the values of the four drivers, and the detector with its settings. */
        public record Now(AbsoluteDate start, AbsoluteDate stop, double[] values, Detector detector) { }

        /** What is no date, as for an interval without length whose duration was selected, has a negative part of a second. */
        private static AbsoluteDate date(long seconds, long attos) {
            return new AbsoluteDate(attos >= 0 ? new TimeOffset(seconds, attos) : seconds == 0 ? TimeOffset.NaN : seconds < 0 ? TimeOffset.NEGATIVE_INFINITY : TimeOffset.POSITIVE_INFINITY);
        }

        /** Null if a date and the middle or the duration would be selected at once. */
        public Now now() {
            long[] code = RustEvents.code(first, steps.size(), steps.stream().flatMapToLong(LongStream::of).toArray());
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment dates = arena.allocate(32, 8), values = arena.allocate(32, 8), settings = arena.allocate(24, 8);
                if ((int) INTERVAL.invokeExact((long) code.length, arena.allocateFrom(JAVA_LONG, code), dates, values, settings) != 0) return null;
                AbsoluteDate[] d = new AbsoluteDate[2];
                for (int i = 0; i < 2; i++) d[i] = date(dates.getAtIndex(JAVA_LONG, 2 * i), dates.getAtIndex(JAVA_LONG, 2 * i + 1));
                double[] s = settings.toArray(JAVA_DOUBLE);
                // the checks stay those of the first dates
                Driven before = new Driven(first, List.of());
                List<AbsoluteDate> checks = steps.isEmpty() ? List.of(d) : Arrays.asList(before.now().start, before.now().stop);
                return new Now(d[0], d[1], values.toArray(JAVA_DOUBLE), new Detector(Measure.between(d[0], d[1]), Interval.dates(s[2], checks), s[0], (int) s[1], Response.CONTINUE));
            } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
        }
    }

    /** Copies events and frees them. */
    static List<Event> take(MemorySegment found, MemorySegment count) throws Throwable {
        if (found.address() == 0) throw new IllegalArgumentException(count.get(JAVA_LONG, 0) == -5 ? RustPropagation.NO_DERIVATIVES : "these detectors cannot be used here");
        long size = count.get(JAVA_LONG, 0);
        MemorySegment e = found.reinterpret(40 * size);
        List<Event> out = new ArrayList<>(FastMath.toIntExact(size));
        for (long i = 0; i < size; i++) out.add(new Event((int) e.getAtIndex(JAVA_LONG, 5 * i), (int) e.getAtIndex(JAVA_LONG, 5 * i + 1),
            new AbsoluteDate(new TimeOffset(e.getAtIndex(JAVA_LONG, 5 * i + 2), e.getAtIndex(JAVA_LONG, 5 * i + 3))),
            Change.values()[(int) e.getAtIndex(JAVA_LONG, 5 * i + 4) + 1]));
        FREE.invokeExact(found, size);
        return out;
    }
}
