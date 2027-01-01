package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.reflect.Method;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.ConcurrentHashMap;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.spherical.twod.*;
import org.hipparchus.ode.events.Action;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.geometry.fov.*;
import org.orekit.models.earth.ITURP834AtmosphericRefraction;
import org.orekit.models.earth.EarthStandardAtmosphereRefraction;
import org.orekit.models.earth.GeoMagneticFieldFactory.FieldModel;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.functions.*;
import org.orekit.propagation.events.handlers.*;
import org.orekit.propagation.events.intervals.*;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares event detectors with Orekit, bit for bit: random detectors on random satellites, alone and together, forward and backward, that go on or
 * stop, then the same with limits that the satellite only just reaches and with a start or end on an event.
 * Arguments: cases for each detector, the detectors to test (the start of their names, with commas between), and a number for other random cases.
 */
public final class EventParity {
    static final double MU = Constants.EIGEN5C_EARTH_MU, RADIUS = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS;
    static final Map<org.orekit.frames.Frame, org.orekit.frames.Frame> EXACT = new ConcurrentHashMap<>();
    static org.orekit.frames.Frame gcrf, itrf, teme, moonFixed;
    static OneAxisEllipsoid earth;
    static CelestialBody sun, moon, venus;

    /** An Orekit frame with all its parents and without interpolation. */
    static org.orekit.frames.Frame exact(org.orekit.frames.Frame f) {
        if (f.getParent() == null || f == FramesFactory.getEME2000()) return f;
        var known = EXACT.get(f);
        if (known != null) return known;
        try {
            Method peel = FramesFactory.class.getDeclaredMethod("peel", TransformProvider.class);
            peel.setAccessible(true);
            var made = new org.orekit.frames.Frame(exact(f.getParent()), new GroundParity.Memo((TransformProvider) peel.invoke(null, f.getTransformProvider())), "exact " + f.getName(), f.isPseudoInertial());
            EXACT.put(f, made);
            return made;
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** Semi-major axis of a satellite that is far away. */
    static final double AFAR = 7e8;

    /** How satellites move. */
    enum Motion { TLE, KEPLER, BROUWER_LYDDANE, ECKSTEIN_HECHLER, NUMERICAL }

    /** One satellite on both sides; {@code in} is the frame of a motion without a central body, or null, and {@code among} the frames of a tree to look from, of which the first is that of the motion. */
    record Satellite(Motion motion, TLE tle, KeplerianOrbit orbit, LocalFramesParity.Pair in, List<Looked> among) {
        Satellite(Motion motion, TLE tle, KeplerianOrbit orbit) { this(motion, tle, orbit, null); }
        Satellite(Motion motion, TLE tle, KeplerianOrbit orbit, LocalFramesParity.Pair in) { this(motion, tle, orbit, in, null); }
        AbstractAnalyticalPropagator java(AttitudeProvider law) {
            double[] c = AnalyticalParity.C;
            return switch (motion) {
                case TLE -> TLEPropagator.selectExtrapolator(tle, law, 1000, teme);
                case KEPLER -> new KeplerianPropagator(orbit, law, MU);
                case BROUWER_LYDDANE -> new BrouwerLyddanePropagator(orbit, law, 1000, RADIUS, MU, c[0], c[1], c[2], c[3], PropagationType.MEAN, 0);
                case ECKSTEIN_HECHLER -> new EcksteinHechlerPropagator(orbit, law, 1000, RADIUS, MU, c[0], c[1], c[2], c[3], c[4], PropagationType.MEAN);
                case NUMERICAL -> throw new IllegalStateException();
            };
        }
        org.orekit.frames.Frame frame() { return among != null ? among.getFirst().java : in != null ? in.orekit() : motion == Motion.TLE ? teme : gcrf; }
    }

    /** Several satellites of one kind for Rust. */
    record Models(Fleet fleet, List<AutoCloseable> open) implements AutoCloseable {
        static Models of(RustContext ctx, Arena arena, List<Satellite> all) {
            Motion motion = all.getFirst().motion;
            List<KeplerianOrbit> orbits = all.stream().map(Satellite::orbit).toList();
            double[] c = AnalyticalParity.C;
            switch (motion) {
                case TLE -> { RustTles t = new RustTles(ctx, all.stream().map(Satellite::tle).toList()); return new Models(Fleet.of(t), List.of(t)); }
                case BROUWER_LYDDANE -> { var m = RustAnalytical.brouwerLyddane(orbits, PropagationType.MEAN, RADIUS, MU, c[0], c[1], c[2], c[3], null, 1); return new Models(Fleet.of(m, MU), List.of(m)); }
                case ECKSTEIN_HECHLER -> { var m = RustAnalytical.ecksteinHechler(orbits, PropagationType.MEAN, RADIUS, MU, c[0], c[1], c[2], c[3], c[4], 1); return new Models(Fleet.of(m, MU), List.of(m)); }
                default -> { }
            }
            MemorySegment elements = arena.allocate(48L * all.size(), 8);
            for (int i = 0; i < all.size(); i++) {
                KeplerianOrbit k = orbits.get(i);
                MemorySegment.copy(new double[] {k.getA(), k.getE(), k.getI(), k.getPeriapsisArgument(), k.getRightAscensionOfAscendingNode(), k.getMeanAnomaly()}, 0, elements, JAVA_DOUBLE, 48L * i, 6);
            }
            return new Models(Fleet.kepler(MU, all.size(), elements, RustTles.epochs(arena, orbits.stream().map(KeplerianOrbit::getDate).toList())), List.of());
        }
        @Override public void close() throws Exception { for (AutoCloseable c : open) c.close(); }
    }

    /** A measure on both sides. The value falls by the limit times {@code sign}, unless that is 0 and there is no limit. */
    record Both(Function<EventHandler, EventDetector> java, Measure rust, double limit, int sign, DoubleFunction<Both> at) {
        Both(Function<EventHandler, EventDetector> java, Measure rust) { this(java, rust, 0, 0, null); }
        static Both of(double limit, int sign, DoubleFunction<Both> at) { Both b = at.apply(limit); return new Both(b.java, b.rust, limit, sign, at); }
    }

    /** What a case draws its detectors from: the satellite, the other ones, and dates of the propagation. */
    record World(SplittableRandom r, Satellite satellite, List<Satellite> others, List<AbstractAnalyticalPropagator> companions, AbsoluteDate from, AbsoluteDate to,
        EventDetectionSettings s, Interval interval) {
        double between(double a, double b) { return a + (b - a) * r.nextDouble(); }
        double angle(double most) { return between(-most, most); }
        /** Anywhere, or at the start, the end or the first check of the motion, exactly or within a few times the accuracy. */
        AbsoluteDate date() {
            double length = to.durationFrom(from);
            if (s == null || r.nextInt(3) > 0) return from.shiftedBy(between(-0.1, 1.1) * length);
            AbsoluteDate d = switch (r.nextInt(3)) { case 0 -> from; case 1 -> to; default -> from.shiftedBy(length / Math.ceil(Math.abs(length) / List.of(300, 600, 900).get(r.nextInt(3)))); };
            return r.nextBoolean() ? d : d.shiftedBy(between(-2, 2) * s.getThreshold());
        }
        GeodeticPoint station() {
            return r.nextInt(12) == 0 ? new GeodeticPoint(Math.PI / 2, angle(3), 2800) : new GeodeticPoint(angle(Math.PI / 2), angle(Math.PI), between(-100, 5000));
        }
        TopocentricFrame topo(GeodeticPoint p) { return new TopocentricFrame(earth, p, "station"); }
    }

    /** A target on both sides. */
    record Aim(PVCoordinatesProvider java, Target rust) { }

    static Aim aim(World w) {
        return switch (w.r.nextInt(5)) {
            case 0 -> new Aim(sun, Target.SUN);
            case 1 -> new Aim(moon, Target.MOON);
            case 2 -> { GeodeticPoint p = w.station(); yield new Aim(w.topo(p), Target.station(p)); }
            case 3 -> new Aim(venus, Target.body(RustEphemeris.Body.VENUS));
            default -> other(w);
        };
    }

    static Aim other(World w) { int k = w.r.nextInt(w.others.size()); return new Aim(w.companions.get(k), Target.other(k)); }

    record Looked(org.orekit.frames.Frame java, RustEvents.Frame rust) { }

    /** Those of other bodies, for motion without a central one. */
    static final java.util.function.Supplier<List<LocalFramesParity.Pair>> FRAMES = new java.util.function.Supplier<>() {
        private List<LocalFramesParity.Pair> all;
        @Override public synchronized List<LocalFramesParity.Pair> get() {
            try { return all == null ? all = FreeMotionParity.frames() : all; } catch (Exception e) { throw new IllegalStateException(e); }
        }
    };

    static Looked frame(World w, boolean inertial) {
        IERSConventions c = IERSConventions.IERS_2010;
        if (w.satellite.among != null) {
            var all = w.satellite.among.stream().filter(f -> !inertial || f.java.isPseudoInertial()).toList();
            return w.r.nextInt(5) == 0 ? new Looked(w.satellite.frame(), RustEvents.Frame.OWN) : all.get(w.r.nextInt(all.size()));
        }
        if (w.satellite.in != null && w.r.nextInt(3) == 0) {
            var f = FRAMES.get().get(w.r.nextInt(FRAMES.get().size()));
            return new Looked(f.orekit(), RustEvents.Frame.of(f.rust()));
        }
        return switch (w.r.nextInt(inertial ? 5 : 9)) {
            case 0 -> new Looked(w.satellite.frame(), RustEvents.Frame.OWN);
            case 1 -> new Looked(gcrf, RustEvents.Frame.GCRF);
            case 2 -> new Looked(FramesFactory.getEME2000(), RustEvents.Frame.earth(1));
            case 3 -> new Looked(exact(FramesFactory.getTOD(c, true)), RustEvents.Frame.earth(3));
            case 4 -> new Looked(teme, RustEvents.Frame.TEME);
            case 5 -> new Looked(exact(FramesFactory.getMOD(c)), RustEvents.Frame.earth(2));
            case 6 -> new Looked(exact(FramesFactory.getGTOD(c, true)), RustEvents.Frame.earth(4));
            case 7 -> new Looked(exact(FramesFactory.getTIRF(c, true)), RustEvents.Frame.earth(7));
            default -> new Looked(itrf, RustEvents.Frame.ITRF);
        };
    }

    /** A place from which the satellite passes the zenith at most at a fifth of a degree. */
    static GeodeticPoint below(World w) {
        // some comparisons say only how the satellite moves
        if (w.satellite.tle == null && w.satellite.orbit == null) return w.station();
        try {
            AbsoluteDate d = w.from.shiftedBy(w.r.nextDouble() * w.to.durationFrom(w.from));
            GeodeticPoint g = earth.transform(w.satellite.java(new FrameAlignedProvider(w.satellite.frame())).propagate(d).getPosition(earth.getBodyFrame()), earth.getBodyFrame(), d);
            double most = 0.0035 * g.getAltitude() / RADIUS;
            return new GeodeticPoint(Math.clamp(g.getLatitude() + w.angle(most), -1.57, 1.57), g.getLongitude(), 0);
        } catch (OrekitException e) { return w.station(); }
    }

    /** The model is null without refraction. */
    record Bending(org.orekit.models.AtmosphericRefractionModel java, Air rust) { }
    static Bending air(World w) {
        return switch (w.r.nextInt(3)) {
            case 0 -> new Bending(null, Air.NONE);
            case 1 -> new Bending(new EarthStandardAtmosphereRefraction(), Air.STANDARD);
            default -> { double p = w.between(6e4, 1.05e5), t = w.between(230, 310); yield new Bending(new EarthStandardAtmosphereRefraction(p, t), Air.of(p, t)); }
        };
    }

    static Vector3D direction(World w) { return new Vector3D(w.angle(Math.PI), Math.asin(w.angle(1))); }

    /** A field of view on both sides. */
    record Seeing(FieldOfView java, Field rust) { }

    /** A circle, an ellipse or a polygon. */
    static Seeing seeing(World w, Vector3D center, double half, double margin) {
        if (w.r.nextBoolean()) { var fov = new CircularFieldOfView(center, half, margin); return new Seeing(fov, Field.circle(fov.getCenter(), half, margin)); }
        if (w.r.nextInt(3) == 0) {
            Vector3D meridian = direction(w);
            double other = w.r.nextInt(5) == 0 ? half : half * w.between(0.2, 1);
            double x = w.r.nextBoolean() ? half : other, y = x == half ? other : half;
            return new Seeing(new EllipticalFieldOfView(center, meridian, x, y, margin), Field.ellipse(center, meridian, x, y, margin));
        }
        var cone = PolygonalFieldOfView.DefiningConeType.values()[w.r.nextInt(2)];
        int n = w.r.nextInt(3) == 0 ? 3 + w.r.nextInt(40) : 3 + w.r.nextInt(4);
        Vector3D meridian = direction(w);
        return new Seeing(new PolygonalFieldOfView(center, cone, meridian, half, n, margin), Field.polygon(center, cone, meridian, half, n, margin));
    }

    static final List<FieldModel> MODELS = List.of(FieldModel.WMM, FieldModel.IGRF);
    /** The files of Orekit's tests, which have both models of the magnetic field. */
    static final Path FIELDS = Path.of(System.getProperty("orekit.repo"), "src/test/resources/earth");
    static final LazyLoadedDataContext geomagnetic = new LazyLoadedDataContext();
    static List<RustMagneticField.Models> magnetic() throws Exception {
        geomagnetic.getDataProvidersManager().addProvider(new DirectoryCrawler(Setup.orekitData().toFile()));
        geomagnetic.getDataProvidersManager().addProvider(new DirectoryCrawler(FIELDS.toFile()));
        return List.of(new RustMagneticField.Models(FIELDS.resolve("WMM.COF")), new RustMagneticField.Models(FIELDS.resolve("IGRF.COF")));
    }

    /** An interval whose limits have been changed in the same way on both sides, if Orekit does not refuse that. */
    record Adjusted(ParameterDrivenDateIntervalDetector java, RustEvents.Driven rust, boolean refused) {
        List<ParameterDriver> drivers() { return List.of(java.getStartDriver(), java.getStopDriver(), java.getMedianDriver(), java.getDurationDriver()); }
    }

    static Adjusted adjusted(SplittableRandom r, java.util.function.Supplier<AbsoluteDate> date, double span) {
        AbsoluteDate a = date.get(), b = date.get();
        double most = Math.abs(span) / 4;
        if (r.nextInt(8) > 0 && b.isBefore(a)) { AbsoluteDate c = a; a = b; b = c; }
        double duration = r.nextInt(10) == 0 ? 0 : most * r.nextDouble();
        boolean around = r.nextInt(3) == 0;
        var both = new Adjusted(around ? new ParameterDrivenDateIntervalDetector("span", a, duration) : new ParameterDrivenDateIntervalDetector("span", a, b), around ? RustEvents.Driven.around(a, duration) : RustEvents.Driven.of(a, b), false);
        var rust = both.rust;
        for (int i = r.nextInt(9); i > 0; i--) {
            // mostly one of those that may be selected
            List<ParameterDriver> drivers = both.drivers();
            int k = r.nextInt(4);
            var limit = RustEvents.Limit.values()[k];
            if (r.nextInt(3) == 0) {
                boolean on = !drivers.get(k).isSelected();
                if (on && r.nextInt(20) > 0) for (int j = 0; j < 4; j++) if (j / 2 != k / 2 && drivers.get(j).isSelected()) { drivers.get(j).setSelected(false); rust = rust.select(RustEvents.Limit.values()[j], false); }
                rust = rust.select(limit, on);
                try { drivers.get(k).setSelected(on); } catch (OrekitException e) { return new Adjusted(both.java, rust, true); }
            } else {
                double value = drivers.get(k).getValue() + most * (2 * r.nextDouble() - 1);
                drivers.get(k).setValue(value);
                rust = rust.set(limit, value);
            }
        }
        return new Adjusted(both.java, rust, false);
    }

    /** The drivers and the settings of intervals with adjustable limits. */
    static long drivers(RustContext ctx, int n) {
        SplittableRandom r = Seeds.random(5);
        long bad = 0, refused = 0, met = 0;
        var orbit = new KeplerianOrbit(7e6, 0.001, 1, 0, 0, 0, PositionAngleType.MEAN, gcrf, epoch, MU);
        for (int i = 0; i < n; i++) {
            Adjusted a = adjusted(r, () -> epoch.shiftedBy(1e4 * r.nextDouble()), 1e4);
            var now = a.rust.now();
            if (a.refused || now == null) { refused++; if (a.refused != (now == null)) bad++; continue; }
            var d = a.java;
            double[] want = a.drivers().stream().mapToDouble(ParameterDriver::getValue).toArray();
            boolean same = Arrays.equals(want, now.values()) && now.start().equals(d.getStartDriver().getDate()) && now.stop().equals(d.getStopDriver().getDate())
                && now.detector().threshold() == d.getThreshold() && now.detector().maxIter() == d.getMaxIterationCount();
            List<Event> log = new ArrayList<>();
            var p = new KeplerianPropagator(orbit);
            p.addEventDetector(d.withHandler((s, x, up) -> { log.add(new Event(0, 0, s.getDate(), up ? Change.INCREASING : Change.DECREASING)); return Action.CONTINUE; }));
            boolean back = r.nextBoolean();
            AbsoluteDate from = epoch.shiftedBy(back ? 1.5e4 : -5e3), to = epoch.shiftedBy(back ? -5e3 : 1.5e4);
            p.propagate(from, to);
            try (Arena arena = Arena.ofConfined()) {
                var fleet = Fleet.kepler(MU, 1, arena.allocateFrom(ValueLayout.JAVA_DOUBLE, 7e6, 0.001, 1, 0, 0, 0), RustTles.epochs(arena, List.of(epoch)));
                same &= log.equals(RustEvents.find(new Scene(ctx, earth, null), fleet, List.of(now.detector()), from, to, true, false, 1));
            }
            met += log.size();
            if (!same && bad++ == 0) System.out.println("  first: " + i + " " + Arrays.toString(want) + " " + Arrays.toString(now.values()) + " " + log);
        }
        System.out.printf("%-4s drivers of adjustable intervals: %,d of %,d differ, %,d refused by both, %,d events%n", bad == 0 ? "PASS" : "FAIL", bad, n, refused, met);
        return bad;
    }

    static final String ENABLED_TURN = "turn while enabled";
    /** The same measure in both languages, for every detector. */
    static final Map<String, Function<World, Both>> KINDS = new LinkedHashMap<>();

    static {
        KINDS.put("apside", w -> new Both(h -> new ApsideDetector(w.s, h), Measure.apside()));
        KINDS.put("node", w -> { Looked f = frame(w, false); return new Both(h -> new NodeDetector(w.s, h, f.java), Measure.node(f.rust)); });
        KINDS.put("plane", w -> { Looked f = frame(w, false); Vector3D n = direction(w).scalarMultiply(w.between(0.5, 2)); return new Both(h -> new PlaneCrossingDetector(w.s, h, new PlaneCrossingFunction(n, f.java)), Measure.plane(f.rust, n)); });
        KINDS.put("altitude", w -> Both.of(w.r.nextInt(3) == 0 ? w.between(2e5, 3e7) : w.between(3e5, 1.5e6), 1, x -> new Both(h -> new AltitudeDetector(x, earth).withDetectionSettings(w.s).withHandler(h), Measure.altitude(x))));
        KINDS.put("latitude", w -> Both.of(w.angle(1.5), 1, x -> new Both(h -> new LatitudeCrossingDetector(earth, x).withDetectionSettings(w.s).withHandler(h), Measure.latitude(x))));
        KINDS.put("longitude", w -> { double x = w.angle(Math.PI); return new Both(h -> new LongitudeCrossingDetector(earth, x).withDetectionSettings(w.s).withHandler(h), Measure.longitudeCrossing(x)); });
        KINDS.put("raw longitude", w -> { double x = w.angle(Math.PI); return new Both(h -> EventDetector.of(new LongitudeValueCrossingFunction(earth, x), h, w.s), Measure.longitude(x)); });
        KINDS.put("latitude range", w -> { double a = w.angle(1.3), b = a + w.between(0.01, 0.8); return new Both(h -> new LatitudeRangeCrossingDetector(earth, a, b).withDetectionSettings(w.s).withHandler(h), Measure.latitudeRange(a, b)); });
        KINDS.put("longitude range", w -> { double a = w.angle(Math.PI), b = w.angle(Math.PI); return new Both(h -> new LongitudeRangeCrossingDetector(earth, a, b).withDetectionSettings(w.s).withHandler(h), Measure.longitudeRange(a, b)); });
        KINDS.put("highest latitude", w -> new Both(h -> new LatitudeExtremumDetector(earth).withDetectionSettings(w.s).withHandler(h), Measure.latitudeExtremum()));
        KINDS.put("extreme longitude", w -> new Both(h -> new LongitudeExtremumDetector(earth).withDetectionSettings(w.s).withHandler(h), Measure.longitudeExtremum()));
        KINDS.put("date", w -> { AbsoluteDate d = w.date(); return new Both(h -> new SingleDateDetector(new SingleDateEventFunction(d), w.s, h), Measure.date(d)); });
        KINDS.put("dates", w -> {
            List<AbsoluteDate> all = new ArrayList<>(List.of(w.date()));
            double gap = w.r.nextInt(3) == 0 ? 1 : w.between(1, 500);
            for (int i = w.r.nextInt(6); i > 0; i--) {
                double step = gap * (1 + 1e-9) + (w.r.nextInt(3) == 0 ? 0 : w.between(0, 5000));
                AbsoluteDate low = Collections.min(all), high = Collections.max(all);
                all.add(w.r.nextInt(8) == 0 ? all.get(0) : w.r.nextBoolean() ? low.shiftedBy(-step) : high.shiftedBy(step));
            }
            // a changed copy of a detector starts from the earliest date
            if (w.r.nextBoolean()) return new Both(h -> new DateDetector(gap, all.toArray(new TimeStamped[0])).withDetectionSettings(w.s).withHandler(h), Measure.dates(gap, all.stream().sorted().toList()));
            List<AbsoluteDate> each = all.stream().distinct().toList();
            return new Both(h -> {
                DateDetector d = new DateDetector(gap, each.getFirst()).withDetectionSettings(w.s).withHandler(h);
                each.stream().skip(1).forEach(d::addEventDate);
                return d;
            }, Measure.dates(gap, each));
        });
        KINDS.put("time interval", w -> {
            AbsoluteDate a = w.date(), b = w.date(), low = a.isBefore(b) ? a : b, high = a.isBefore(b) ? b : a;
            return new Both(h -> new TimeIntervalDetector(w.s, h, TimeInterval.of(low, high)), Measure.between(low, high));
        });
        KINDS.put("elevation", w -> {
            // sometimes right below the satellite at some time, near the end of the refraction at 89.89 degrees
            boolean below = w.satellite.motion != Motion.NUMERICAL && w.r.nextInt(8) == 0;
            GeodeticPoint p = below ? below(w) : w.station(); Bending air = air(w); TopocentricFrame topo = w.topo(p);
            return Both.of(below ? w.between(1.568, 1.5706) : w.between(-0.1, 0.8), 1, x -> new Both(h -> new ElevationDetector(topo).withConstantElevation(x).withRefraction(air.java).withDetectionSettings(w.s).withHandler(h), Measure.elevation(p, x, air.rust)));
        });
        KINDS.put("elevation mask", w -> {
            GeodeticPoint p = w.station(); Bending air = air(w); TopocentricFrame topo = w.topo(p);
            double[][] mask = Stream.generate(() -> new double[] {w.between(-7, 7), w.between(-0.05, 0.6)}).limit(1 + w.r.nextInt(8)).toArray(double[][]::new);
            return new Both(h -> new ElevationDetector(topo).withElevationMask(new ElevationMask(Stream.of(mask).map(double[]::clone).toArray(double[][]::new))).withRefraction(air.java).withDetectionSettings(w.s).withHandler(h), Measure.elevation(p, mask, air.rust));
        });
        KINDS.put("highest elevation", w -> { GeodeticPoint p = w.station(); TopocentricFrame topo = w.topo(p); return new Both(h -> new ElevationExtremumDetector(topo).withDetectionSettings(w.s).withHandler(h), Measure.elevationExtremum(p)); });
        KINDS.put("ground at night", w -> {
            GeodeticPoint p = w.station(); Bending air = air(w); TopocentricFrame topo = w.topo(p);
            return Both.of(w.between(-0.35, 0.8), -1, x -> new Both(h -> new GroundAtNightDetector(topo, sun, x, air.java).withDetectionSettings(w.s).withHandler(h), Measure.night(p, Target.SUN, x, air.rust)));
        });
        KINDS.put("radio refraction", w -> {
            GeodeticPoint p = w.station();
            TopocentricFrame topo = w.topo(p);
            double altitude = w.r.nextBoolean() ? p.getAltitude() : w.between(-400, 9000);
            var model = new ITURP834AtmosphericRefraction(altitude);
            Air air = Air.ituP834(altitude);
            switch (w.r.nextInt(3)) {
                case 0:
                    return Both.of(w.between(-0.35, 0.8), -1, x -> new Both(h -> new GroundAtNightDetector(topo, sun, x, model).withDetectionSettings(w.s).withHandler(h), Measure.night(p, Target.SUN, x, air)));
                case 1:
                    double[][] mask = Stream.generate(() -> new double[] {w.between(-7, 7), w.between(-0.3, 0.6)}).limit(1 + w.r.nextInt(8)).toArray(double[][]::new);
                    return new Both(h -> new ElevationDetector(topo).withElevationMask(new ElevationMask(Stream.of(mask).map(double[]::clone).toArray(double[][]::new))).withRefraction(model).withDetectionSettings(w.s).withHandler(h), Measure.elevation(p, mask, air));
                default:
                    return Both.of(w.between(-0.3, 0.8), 1, x -> new Both(h -> new ElevationDetector(topo).withConstantElevation(x).withRefraction(model).withDetectionSettings(w.s).withHandler(h), Measure.elevation(p, x, air)));
            }
        });
        KINDS.put("eclipse", w -> {
            boolean umbra = w.r.nextBoolean();
            int k = w.r.nextInt(4);
            Aim light = k == 0 ? new Aim(moon, Target.MOON) : k == 1 ? new Aim(venus, Target.body(RustEphemeris.Body.VENUS)) : new Aim(sun, Target.SUN);
            double radius = k == 0 ? Constants.MOON_EQUATORIAL_RADIUS : k == 1 ? 6.05e6 : Constants.SUN_RADIUS;
            // sometimes a larger body, which the orbit enters; there is no limb from the inside
            OneAxisEllipsoid by = w.r.nextInt(6) == 0 ? new OneAxisEllipsoid(w.between(6.4e6, 1.2e7), w.between(0, 0.1), earth.getBodyFrame()) : earth;
            return Both.of(w.r.nextInt(3) == 0 ? w.angle(0.3) : 0, -1, x -> new Both(h -> {
                EclipseDetector d = new EclipseDetector((CelestialBody) light.java, radius, by).withMargin(x).withDetectionSettings(w.s).withHandler(h);
                return umbra ? d.withUmbra() : d.withPenumbra();
            }, Measure.eclipse(light.rust, radius, RustEvents.Frame.ITRF, by.getEquatorialRadius(), by.getFlattening(), umbra, x)));
        });
        KINDS.put("eclipse by the Moon", w -> {
            boolean umbra = w.r.nextBoolean();
            double r = Constants.MOON_EQUATORIAL_RADIUS, f = w.r.nextInt(3) == 0 ? 0.0012 : 0;
            OneAxisEllipsoid body = new OneAxisEllipsoid(r, f, moonFixed);
            // the Moon rarely hides the Sun, so ask when they are within some angle
            return Both.of(-w.between(0, 2), -1, x -> new Both(h -> {
                EclipseDetector d = new EclipseDetector(sun, Constants.SUN_RADIUS, body).withMargin(x).withDetectionSettings(w.s).withHandler(h);
                return umbra ? d.withUmbra() : d.withPenumbra();
            }, Measure.eclipse(Target.SUN, Constants.SUN_RADIUS, RustEvents.Frame.MOON, r, f, umbra, x)));
        });
        KINDS.put("planet eclipse", w -> {
            RustBodyFrames.Center by = switch (w.r.nextInt(4)) {
                case 0 -> RustBodyFrames.Center.VENUS;
                case 1 -> RustBodyFrames.Center.MARS;
                case 2 -> RustBodyFrames.Center.JUPITER;
                default -> RustBodyFrames.Center.MERCURY;
            };
            double radius = switch (by) { case VENUS -> 6.052e6; case MARS -> 3.396e6; case JUPITER -> 7.1492e7; default -> 2.44e6; };
            double f = w.r.nextBoolean() ? 0 : w.between(0, 0.1);
            OneAxisEllipsoid body = new OneAxisEllipsoid(radius, f, BodyFramesParity.body(by).getBodyOrientedFrame());
            boolean umbra = w.r.nextBoolean(), solar = w.r.nextBoolean();
            double size = solar ? Constants.SUN_RADIUS : Constants.MOON_EQUATORIAL_RADIUS;
            // Large margins also give crossings for the distant planets.
            return Both.of(w.r.nextBoolean() ? 0 : -w.between(0, Math.PI), -1, x -> new Both(h -> {
                EclipseDetector d = new EclipseDetector(solar ? sun : moon, size, body).withMargin(x).withDetectionSettings(w.s).withHandler(h);
                return umbra ? d.withUmbra() : d.withPenumbra();
            }, Measure.eclipse(solar ? Target.SUN : Target.MOON, size, by, radius, f, umbra, x)));
        });
        KINDS.put("cylindrical shadow", w -> { double r = w.between(6.3e6, 6.5e6); return new Both(h -> new CylindricalShadowEclipseDetector(sun, r, w.s, h), Measure.cylindricalShadow(Target.SUN, r)); });
        KINDS.put("beta angle", w -> { Looked f = frame(w, true); return Both.of(w.angle(1.2), 1, x -> new Both(h -> new BetaAngleDetector(x, sun, f.java).withDetectionSettings(w.s).withHandler(h), Measure.beta(Target.SUN, f.rust, x))); });
        KINDS.put("alignment", w -> { Aim a = aim(w); double x = w.angle(3.1); return new Both(h -> new AlignmentDetector(w.s, a.java, x).withHandler(h), Measure.alignment(a.rust, x)); });
        KINDS.put("angular separation", w -> { Aim a = aim(w); GeodeticPoint p = w.station(); TopocentricFrame topo = w.topo(p);
            return Both.of(w.between(0.05, 2.5), 1, x -> new Both(h -> new AngularSeparationDetector(a.java, topo, x).withDetectionSettings(w.s).withHandler(h), Measure.separation(a.rust, Target.station(p), x))); });
        KINDS.put("extreme separation", w -> {
            Aim a = switch (w.r.nextInt(4)) {
                case 0 -> new Aim(sun, Target.SUN);
                case 1 -> new Aim(moon, Target.MOON);
                case 2 -> new Aim(venus, Target.body(RustEphemeris.Body.VENUS));
                default -> { GeodeticPoint p = w.station(); yield new Aim(w.topo(p), Target.station(p)); }
            };
            GeodeticPoint p = w.station();
            Aim b = w.r.nextBoolean() ? new Aim(w.topo(p), Target.station(p)) :
                    a.java == moon ? new Aim(sun, Target.SUN) : new Aim(moon, Target.MOON);
            return new Both(h -> new ExtremumAngularSeparationDetector(w.s, h, (ExtendedPositionProvider) a.java, (ExtendedPositionProvider) b.java),
                            Measure.separationRate(a.rust, b.rust));
        });
        KINDS.put("separation from satellite", w -> { Aim a = aim(w), b = aim(w); return Both.of(w.between(0.05, 2.5), 1, x -> new Both(h -> new AngularSeparationFromSatelliteDetector(a.java, b.java, x).withDetectionSettings(w.s).withHandler(h), Measure.separationFromSatellite(a.rust, b.rust, x))); });
        KINDS.put("distance", w -> { Aim a = w.r.nextInt(4) == 0 ? aim(w) : other(w); return Both.of(Math.pow(10, w.between(5, 7.5)), 1, x -> new Both(h -> new RelativeDistanceDetector(a.java, x).withDetectionSettings(w.s).withHandler(h), Measure.distance(a.rust, x))); });
        KINDS.put("closest approach", w -> { Aim a = w.r.nextInt(3) == 0 ? aim(w) : other(w); return new Both(h -> new ExtremumApproachDetector(a.java).withDetectionSettings(w.s).withHandler(h), Measure.approach(a.rust)); });
        KINDS.put("direct view", w -> { Aim a = w.r.nextInt(4) == 0 ? aim(w) : other(w); return Both.of(w.r.nextBoolean() ? 0 : w.between(-1e4, 5e5), 1, x -> new Both(h -> new InterSatDirectViewDetector(earth, a.java).withSkimmingAltitude(x).withDetectionSettings(w.s).withHandler(h), Measure.directView(a.rust, x))); });
        KINDS.put("field of view", w -> {
            Aim a = aim(w); Vector3D c = direction(w); double half = w.between(0.05, 1.5), margin = w.angle(0.05), radius = w.r.nextBoolean() ? 0 : w.between(0, a.java instanceof CelestialBody ? 5e6 : 1e3); boolean fully = w.r.nextBoolean();
            var trigger = fully ? VisibilityTrigger.VISIBLE_ONLY_WHEN_FULLY_IN_FOV : VisibilityTrigger.VISIBLE_AS_SOON_AS_PARTIALLY_IN_FOV;
            Seeing see = seeing(w, c, half, margin);
            return new Both(h -> new FieldOfViewDetector(a.java, radius, trigger, see.java).withDetectionSettings(w.s).withHandler(h), Measure.inView(a.rust, radius, fully, see.rust));
        });
        KINDS.put("ground field of view", w -> {
            GeodeticPoint p = w.r.nextInt(4) == 0 ? null : w.station(); double half = w.between(0.05, 1.5), margin = w.angle(0.05);
            Seeing see = seeing(w, p == null ? direction(w) : new Vector3D(w.angle(3), w.between(0.5, 1.57)), half, margin);
            org.orekit.frames.Frame f = p == null ? itrf : w.topo(p);
            return new Both(h -> new GroundFieldOfViewDetector(f, see.java).withDetectionSettings(w.s).withHandler(h), Measure.seen(p, see.rust));
        });
        for (boolean ground : new boolean[] {false, true}) KINDS.put(ground ? "polygon from ground" : "polygon from satellite", w -> {
            double size = w.between(0.02, 1.2), margin = w.angle(0.05);
            SphericalPolygonsSet zone;
            if (w.r.nextBoolean()) {
                S2Point centre = TessellationParity.point(w.r);
                var outer = new SphericalPolygonsSet(1e-10, TessellationParity.star(w.r, centre, size, 6 + w.r.nextInt(6), 0.25));
                var inner = new SphericalPolygonsSet(1e-10, TessellationParity.star(w.r, centre, size * w.between(0.1, 0.5), 5, 0.2));
                zone = TessellationParity.combine(RustTessellation.Operation.DIFFERENCE, outer, inner);
            } else {
                zone = region(w, size);
            }
            var view = new PolygonalFieldOfView(zone, margin);
            Field field = Field.polygon(zone, margin);
            if (ground) {
                GeodeticPoint p = w.r.nextInt(4) == 0 ? null : w.station();
                org.orekit.frames.Frame frame = p == null ? itrf : w.topo(p);
                return new Both(h -> new GroundFieldOfViewDetector(frame, view).withDetectionSettings(w.s).withHandler(h), Measure.seen(p, field));
            }
            Aim a = aim(w);
            double radius = w.r.nextBoolean() ? 0 : w.between(0, a.java instanceof CelestialBody ? 5e6 : 1e3);
            boolean fully = w.r.nextBoolean();
            var trigger = fully ? VisibilityTrigger.VISIBLE_ONLY_WHEN_FULLY_IN_FOV : VisibilityTrigger.VISIBLE_AS_SOON_AS_PARTIALLY_IN_FOV;
            return new Both(h -> new FieldOfViewDetector(a.java, radius, trigger, view).withDetectionSettings(w.s).withHandler(h), Measure.inView(a.rust, radius, fully, field));
        });
        KINDS.put("region below", w -> {
            SphericalPolygonsSet zone = region(w, w.between(0.02, 1.2));
            double margin = w.r.nextBoolean() ? 0 : w.angle(0.05);
            return new Both(h -> new GeographicZoneDetector(earth, zone, margin).withDetectionSettings(w.s).withHandler(h), Measure.zone(zone, margin));
        });
        KINDS.put("footprint", w -> {
            // Orekit's points vary for some regions (F176)
            for (int k = 0; ; k++) {
                double size = w.between(0.02, 0.3), step = size * 6.4e6 * w.between(0.1, 0.5);
                SphericalPolygonsSet zone = region(w, size);
                List<String> samples = Stream.generate(() -> sampled(zone, step)).limit(4).distinct().toList();
                if (samples.size() > 1 || samples.getFirst().isEmpty()) continue;
                Seeing see = seeing(w, w.r.nextBoolean() || w.satellite.orbit != null && w.satellite.orbit.getA() > AFAR ? Vector3D.PLUS_K : direction(w), w.between(0.05, 1.2), w.angle(0.05));
                return new Both(h -> new FootprintOverlapDetector(see.java, earth, zone, step).withDetectionSettings(w.s).withHandler(h), Measure.footprint(see.rust, earth, zone, step));
            }
        });
        KINDS.put("adjustable interval", w -> {
            // the comparison of the drivers has those that are refused
            Adjusted a = java.util.stream.Stream.generate(() -> adjusted(w.r, w::date, w.to.durationFrom(w.from))).filter(x -> !x.refused).findFirst().orElseThrow();
            Measure measure = a.rust.now().detector().measure();
            // an engine that this switches would have Orekit find derivatives by these dates, which no comparison asks for
            for (ParameterDriver d : a.drivers()) d.setSelected(false);
            return new Both(h -> a.java.withDetectionSettings(w.s).withHandler(h), measure);
        });
        KINDS.put("position angle", w -> {
            var type = new OrbitParamsType[] {OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL}[w.r.nextInt(3)];
            var kind = PositionAngleType.values()[w.r.nextInt(3)];
            double x = w.angle(7);
            return new Both(h -> new PositionAngleDetector(type, kind, x).withDetectionSettings(w.s).withHandler(h), Measure.positionAngle(type, kind, x, w.s.getThreshold(), w.s.getMaxIterationCount()));
        });
        List<String> leaves = List.copyOf(KINDS.keySet());
        // for other years than the rest
        for (String kind : List.of("adaptive apside", "adaptive periapsis", "adaptive apoapsis"))
            KINDS.put(kind, w -> new Both(h -> new ApsideDetector(w.s, h), Measure.apside()));
        KINDS.put("adaptive elevation", w -> KINDS.get("elevation").apply(w));
        KINDS.put("magnetic field", w -> {
            int model = w.r.nextInt(2);
            boolean low = w.r.nextBoolean();
            return Both.of(w.between(1e-5, 6e-5), 1, x -> new Both(h -> new MagneticFieldDetector(600, 1e-6, x, MODELS.get(model), earth, low, geomagnetic).withDetectionSettings(w.s).withHandler(h), Measure.magneticField(model, x, low)));
        });
        // the filters ask this measure, which has no memory
        List<String> plain = List.of("node", "altitude", "latitude range", "time interval", "elevation", "eclipse", "distance");
        List<String> combined = List.of("not", "and", "or", "one direction", "enabled", "later or earlier");
        Function<World, Both> any = w -> KINDS.get(w.r.nextInt(6) == 0 ? combined.get(w.r.nextInt(combined.size() - (shifts(w.satellite.motion) ? 0 : 1))) : pick(w, leaves)).apply(w);
        KINDS.put("not", w -> { Both b = any.apply(w); return new Both(h -> new NegateDetector(b.java.apply(h)).withHandler(h).withDetectionSettings(w.s), b.rust.not()); });
        for (boolean and : new boolean[] {true, false}) KINDS.put(and ? "and" : "or", w -> {
            List<Both> all = Stream.generate(() -> any.apply(w)).limit(2 + w.r.nextInt(2)).toList();
            Measure[] parts = all.stream().map(Both::rust).toArray(Measure[]::new);
            return new Both(h -> {
                List<EventDetector> d = all.stream().map(b -> b.java.apply(h)).toList();
                return (and ? BooleanDetector.andCombine(d) : BooleanDetector.orCombine(d)).withHandler(h).withDetectionSettings(w.s);
            }, and ? Measure.and(parts) : Measure.or(parts));
        });
        KINDS.put("later or earlier", w -> {
            Both b = turning(w, any);
            double up = w.r.nextInt(4) == 0 ? 0 : w.angle(2000), down = w.r.nextInt(3) == 0 ? up : w.angle(2000);
            boolean use = w.r.nextBoolean();
            return new Both(h -> new EventShifter(w.s, b.java.apply(h), use, up, down), b.rust.shifted(use, up, down));
        });
        KINDS.put("one direction", w -> { Both b = any.apply(w); boolean up = w.r.nextBoolean(); return new Both(h -> new EventSlopeFilter<>(w.s, b.java.apply(h), up ? FilterType.TRIGGER_ONLY_INCREASING_EVENTS : FilterType.TRIGGER_ONLY_DECREASING_EVENTS), b.rust.only(up)); });
        KINDS.put("enabled", w -> {
            Both b = any.apply(w), when = KINDS.get(plain.get(w.r.nextInt(plain.size()))).apply(w);
            return new Both(h -> { EventDetector e = when.java.apply(h); return new EventEnablingPredicateFilter(w.s, b.java.apply(h), (state, d, g) -> e.g(state) > 0); }, b.rust.when(when.rust));
        });
        // with a function of the velocity, whose sign an impulse can change at once
        KINDS.put(ENABLED_TURN, w -> {
            Both b = KINDS.get(pick(w, List.of("apside", "highest latitude", "extreme longitude"))).apply(w), when = KINDS.get(plain.get(w.r.nextInt(plain.size()))).apply(w);
            return new Both(h -> { EventDetector e = when.java.apply(h); return new EventEnablingPredicateFilter(w.s, b.java.apply(h), (state, d, g) -> e.g(state) > 0); }, b.rust.when(when.rust));
        });
    }

    /** All that can be asked at any time. */
    static List<String> common() { return KINDS.keySet().stream().filter(k -> !k.equals("magnetic field") && !k.equals(ENABLED_TURN)).toList(); }

    /** One that the motion of the satellite allows. */
    static String pick(World w, List<String> names) {
        while (true) { String name = names.get(w.r.nextInt(names.size())); if ((shifts(w.satellite.motion) || !name.equals("position angle")) && allowed(w.satellite, name)) return name; }
    }
    /** The port has the extrema of latitude and longitude in GCRF and TEME only. */
    static boolean allowed(Satellite s, String name) {
        if (s.among != null) return !List.of("highest latitude", "extreme longitude", "extreme separation").contains(name) && (s.in == null || !name.startsWith("adaptive "));
        return s.in == null || !name.startsWith("adaptive ") && (s.in.orekit() == gcrf || !name.equals("highest latitude") && !name.equals("extreme longitude") && !name.equals("extreme separation"));
    }
    /** Whether Rust can shift states of this motion, which Orekit does with the accelerations of the models. */
    static boolean shifts(Motion m) { return m == Motion.TLE || m == Motion.KEPLER; }
    /** A shifted attitude is not ported. */
    static Both turning(World w, Function<World, Both> any) {
        while (true) { Both b = any.apply(w); if (!attitude(b.java.apply(new ContinueOnEvent()))) return b; }
    }
    static boolean attitude(EventDetector d) {
        return d instanceof FieldOfViewDetector || d instanceof FootprintOverlapDetector || d instanceof BooleanDetector b && b.getDetectors().stream().anyMatch(EventParity::attitude)
            || d instanceof DetectorModifier m && attitude(m.getDetector()) || d instanceof EventSlopeFilter<?> f && attitude(f.getDetector());
    }

    /** A region on the ground, sometimes of several parts or with a hole. */
    private static SphericalPolygonsSet region(World w, double size) {
        for (;;) {
            var zone = shape(w, size);
            // Hipparchus fails for some regions that reach over more than half of the Earth (F228)
            try { zone.getEnclosingCap(); return zone; } catch (NullPointerException e) { }
        }
    }
    private static SphericalPolygonsSet shape(World w, double size) {
        S2Point centre = TessellationParity.point(w.r);
        var zone = new SphericalPolygonsSet(1e-10, TessellationParity.star(w.r, centre, size, 3 + w.r.nextInt(6), w.r.nextInt(3) == 0 ? 0 : 0.7));
        if (w.r.nextInt(3) > 0) return zone;
        boolean hole = w.r.nextBoolean();
        var other = new SphericalPolygonsSet(1e-10, TessellationParity.star(w.r, TessellationParity.away(centre, hole ? 0 : w.between(0, 2 * size), 1), 0.4 * size, 5, 0.3));
        return TessellationParity.combine(hole ? RustTessellation.Operation.DIFFERENCE : RustTessellation.Operation.UNION, zone, other);
    }

    /** The points of a footprint, or nothing if Orekit cannot make them, or Hipparchus cannot intersect its meshes. */
    private static String sampled(SphericalPolygonsSet zone, double step) {
        try {
            var points = new org.orekit.models.earth.tessellation.EllipsoidTessellator(earth, new org.orekit.models.earth.tessellation.DivertedSingularityAiming(zone), 1).sample(zone, step, step);
            return points.stream().flatMap(List::stream).map(p -> p.getLatitude() + " " + p.getLongitude()).sorted().toList().toString();
        } catch (OrekitException | NullPointerException e) { return ""; }
    }

    /** A detector with its answer to events. */
    record Asked(String kind, World world, Both both, Response response) {
        Detector rust() { return new Detector(both.rust, world.interval, world.s.getThreshold(), world.s.getMaxIterationCount(), response); }
    }
    record Result(List<Event> events, String error, RuntimeException why) {
        Result(List<Event> events, String error) { this(events, error, null); }
    }

    /** Orekit's detector, which writes down what it finds. */
    static EventDetector recording(Asked a, int index, List<Event> log, boolean[] stopped) {
        Response response = a.response;
        return a.both.java.apply((s, d, increasing) -> {
            log.add(new Event(0, index, s.getDate(), increasing ? Change.INCREASING : Change.DECREASING));
            boolean stop = response == Response.STOP || response == (increasing ? Response.STOP_ON_INCREASING : Response.STOP_ON_DECREASING);
            stopped[0] |= stop;
            return stop ? Action.STOP : Action.CONTINUE;
        });
    }

    /** Orekit can repeat a zero interval forever at an apside (F335). Keep the date to compare it too. */
    static final class Stalled extends RuntimeException {
        final AbsoluteDate date;
        Stalled(AbsoluteDate date) { this.date = date; }
    }

    static AdaptableInterval watched(AdaptableInterval interval) {
        return new AdaptableInterval() {
            AbsoluteDate last;
            int repeated;
            public double currentInterval(SpacecraftState state, boolean forward) {
                double dt = interval.currentInterval(state, forward);
                AbsoluteDate date = state.getDate();
                repeated = dt == 0 && date.equals(last) ? repeated + 1 : 0;
                if (repeated == 100) throw new Stalled(date);
                last = date;
                return dt;
            }
        };
    }

    static Result java(Case c) {
        List<Event> log = new ArrayList<>();
        boolean[] stopped = {false};
        try {
            AbstractAnalyticalPropagator p = c.satellite.java(c.law);
            for (int i = 0; i < c.detectors.size(); i++) p.addEventDetector(recording(c.detectors.get(i), i, log, stopped));
            AbsoluteDate end = p.propagate(c.from, c.to).getDate();
            if (stopped[0]) log.add(new Event(0, log.getLast().detector(), end, Change.STOPPED));
            return new Result(log, null);
        } catch (Stalled e) {
            return new Result(List.of(new Event(0, 0, e.date, Change.FAILED)), "repeated zero interval");
        } catch (OrekitException | OrekitIllegalArgumentException | OrekitInternalError | org.hipparchus.exception.MathRuntimeException e) { if (ONE >= 0) e.printStackTrace(System.out); return new Result(List.of(new Event(0, 0, null, Change.FAILED)), reasons(e), e); }
    }

    /** What it says, and what the exceptions that led to it say: a search for a root hides why it ended. */
    static String reasons(Throwable e) { return Stream.iterate(e, Objects::nonNull, Throwable::getCause).map(Throwable::getMessage).distinct().collect(Collectors.joining(", caused by: ")); }

    record Case(Satellite satellite, List<Satellite> others, AttitudeProvider law, Law rustLaw, List<Asked> detectors, AbsoluteDate from, AbsoluteDate to) {
        Case with(AbsoluteDate a, AbsoluteDate b) { return new Case(satellite, others, law, rustLaw, detectors, a, b); }
    }

    static List<Event> rust(Tools t, Case c) throws Exception {
        try (Arena arena = Arena.ofConfined(); Models m = Models.of(t.ctx, arena, List.of(c.satellite)); Models o = Models.of(t.ctx, arena, c.others)) {
            Scene scene = new Scene(t.ctx, earth, t.planets).with(o.fleet).with(c.rustLaw).with(t.magnetic);
            return RustEvents.find(scene, m.fleet, c.detectors.stream().map(Asked::rust).toList(),
                c.from, c.to, true, false, 1);
        }
    }

    record Tools(RustContext ctx, RustEphemeris planets, List<RustMagneticField.Models> magnetic) { }

    /** Counts for one kind of detector. */
    static final class Count { long cases, events, stops, failed, borders, tangents, refused, bad, texts; String first, text; }

    /** Whether Orekit could not compute the rate of an attitude that points to the Earth, which it does for some orbits even if nothing needs the rate (F75). */
    static boolean refused(AttitudeProvider law, String error) { return law instanceof GroundPointing && error != null && error.contains("is larger than the maximum (0)"); }

    static List<Event> check(Tools t, Case c, Count n, String what) throws Exception {
        Result want = java(c);
        if (refused(c.law, want.error)) { synchronized (n) { n.refused++; } return List.of(); }
        List<Event> got;
        String error = null;
        try { got = settle(rust(t, c)); error = RustErrors.noted(t.ctx).get(0); } catch (IllegalArgumentException e) { got = null; }
        String other = want.why == null || got == null ? null : RustErrors.difference(RustErrors.line(want.why), error);
        List<Event> events = settle(want.events);
        boolean failed = !events.isEmpty() && events.getFirst().change() == Change.FAILED;
        boolean same = got != null && got.size() == events.size() && (failed && events.getFirst().date() == null ? got.getFirst().change() == Change.FAILED : got.equals(events));
        synchronized (n) {
            n.cases++; n.events += failed ? 0 : events.size();
            if (failed) n.failed++;
            if (other != null && n.texts++ == 0) n.text = what + " " + c.satellite.motion + ", " + c.detectors.stream().map(Asked::kind).toList() + ": " + other;
            if (!failed && !events.isEmpty() && events.getLast().change() == Change.STOPPED) n.stops++;
            if (!same) {
                String text = what + " " + c.satellite.motion + (c.from.isBefore(c.to) ? " forward" : " backward") + ", " + c.detectors.stream().map(Asked::kind).toList() + describe(events, got) + (want.error == null ? "" : " (" + want.error + ")");
                if (n.bad++ == 0) n.first = text;
                if (VERBOSE) System.out.println("  " + text);
            }
        }
        return failed ? List.of() : events;
    }

    static String describe(List<Event> a, List<Event> b) {
        if (b == null) return ": refused by Rust";
        int k = 0;
        while (k < a.size() && k < b.size() && a.get(k).equals(b.get(k))) k++;
        return ", event " + k + "\n  java=" + (k < a.size() ? a.get(k) : null) + " of " + a.size() + "\n  rust=" + (k < b.size() ? b.get(k) : null) + " of " + b.size();
    }

    /** Orders events at the same instant by detector: Orekit's order then depends on the insides of its queue. */
    static List<Event> settle(List<Event> events) {
        List<Event> out = new ArrayList<>(events);
        for (int i = 1; i < out.size(); i++) for (int j = i; j > 0 && out.get(j).date() != null && out.get(j).date().equals(out.get(j - 1).date()) && out.get(j).change() != Change.STOPPED
            && out.get(j).detector() < out.get(j - 1).detector(); j--) Collections.swap(out, j, j - 1);
        return out;
    }

    /** With -Dalone=true every propagation has one detector. */
    static final boolean ALONE = Boolean.getBoolean("alone");
    /** With -Dverbose=true all differences are told instead of the first of each kind. */
    static final boolean VERBOSE = Boolean.getBoolean("verbose");
    /** With -Dcase=7 only that case. */
    static final int ONE = Integer.getInteger("case", -1);
    static AbsoluteDate epoch;

    static Satellite satellite(SplittableRandom r, Motion motion, Satellite near, AbsoluteDate epoch) {
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate at = epoch.shiftedBy((r.nextDouble() * 6 - 3) * 86400);
        if (motion == Motion.TLE) return new Satellite(motion, Satellites.random(1 + r.nextInt(7), r, utc, at), null);
        double[] k;
        if (near != null && near.orbit != null && r.nextBoolean()) {
            KeplerianOrbit o = near.orbit;
            k = new double[] {o.getA() * (1 + 1e-3 * r.nextDouble()), o.getE(), o.getI() + 0.01 * r.nextDouble(), o.getPeriapsisArgument(), o.getRightAscensionOfAscendingNode() + 0.1 * r.nextDouble(), o.getMeanAnomaly()};
            at = o.getDate();
        } else if (motion == Motion.KEPLER && r.nextInt(3) == 0) {
            do k = KeplerParity.elements(r); while (k[1] > 0.95 && k[1] < 1.1 || k[1] > 1 && r.nextInt(3) > 0);
        } else {
            double e = motion == Motion.BROUWER_LYDDANE && r.nextBoolean() ? 0.3 * r.nextDouble() : 0.02 * r.nextDouble();
            k = new double[] {(6.7e6 + 1.2e6 * r.nextDouble()) / (1 - e), e, 0.1 + 2.9 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble()};
        }
        return new Satellite(motion, null, new KeplerianOrbit(k[0], k[1], k[2], k[3], k[4], k[5], PositionAngleType.MEAN, gcrf, at, MU));
    }

    static Asked asked(SplittableRandom r, Satellite s, List<Satellite> others, AbsoluteDate from, AbsoluteDate to, String kind) {
        double maxCheck = r.nextInt(8) == 0 ? r.nextDouble(100, 1500) : new double[] {600, 300, 900}[r.nextInt(3)], threshold = r.nextInt(4) == 0 ? Math.pow(10, -10 + 9 * r.nextDouble()) : 1e-6;
        AdaptableInterval java = AdaptableInterval.of(maxCheck);
        Interval rust = Interval.constant(maxCheck);
        if (r.nextInt(6) == 0) {
            double share = 0.02 + 0.3 * r.nextDouble();
            java = new PeriodBasedAdaptableInterval(share, maxCheck * 3);
            rust = Interval.period(share, maxCheck * 3);
        }
        if (kind.startsWith("adaptive ")) {
            switch (kind) {
                case "adaptive apside" -> {
                    java = ApsideDetectionAdaptableIntervalFactory.getApsideDetectionAdaptableInterval();
                    rust = Interval.apside();
                }
                case "adaptive periapsis" -> {
                    java = ApsideDetectionAdaptableIntervalFactory.getPeriapsisDetectionAdaptableInterval();
                    rust = Interval.periapsis();
                }
                case "adaptive apoapsis" -> {
                    java = ApsideDetectionAdaptableIntervalFactory.getApoapsisDetectionAdaptableInterval();
                    rust = Interval.apoapsis();
                }
                default -> {
                    GeodeticPoint p = new GeodeticPoint(r.nextDouble(-1.57, 1.57), r.nextDouble(-3.14, 3.14), r.nextDouble(-100, 5000));
                    double lower = r.nextDouble(-0.5, 0), upper = r.nextDouble(0, 1.3), fine = r.nextDouble(10, 180);
                    java = ElevationDetectionAdaptableIntervalFactory.getAdaptableInterval(new TopocentricFrame(earth, p, "station"), lower, upper, fine);
                    rust = Interval.elevation(p, lower, upper, fine);
                }
            }
            if (!kind.equals("adaptive elevation")) java = watched(java);
            if (r.nextBoolean()) {
                java = AdaptableInterval.of(maxCheck, java);
                rust = Interval.of(maxCheck, rust);
            }
        }
        World w = new World(r, s, others, others.stream().map(o -> o.java(new FrameAlignedProvider(o.frame()))).toList(), from, to, new EventDetectionSettings(java, threshold, 100), rust);
        return new Asked(kind, w, KINDS.get(kind).apply(w), r.nextInt(3) > 0 ? Response.CONTINUE : Response.values()[1 + r.nextInt(3)]);
    }

    static void one(Tools t, String kind, long seed, Count n, String name) throws Exception {
        SplittableRandom r = Seeds.random(seed);
        boolean shifts = kind.equals("position angle") || kind.equals("later or earlier");
        Motion[] motions = {Motion.TLE, Motion.TLE, Motion.KEPLER, Motion.KEPLER, Motion.BROUWER_LYDDANE, Motion.ECKSTEIN_HECHLER};
        Case c = null;
        // the magnetic field is another one each year, and its models end in 2020
        AbsoluteDate epoch = !kind.equals("magnetic field") ? EventParity.epoch : new AbsoluteDate(2016 + r.nextInt(5), 1, 1, TimeScalesFactory.getUTC()).shiftedBy(r.nextBoolean() ? -43200 - 0.25 * r.nextInt(2) : -1e7);
        while (c == null) {
            // from more than 100 radii of the Earth, a region is seen until it is almost 90 degrees away
            boolean afar = kind.equals("footprint") && r.nextInt(5) == 0;
            Satellite s = afar ? new Satellite(Motion.KEPLER, null, new KeplerianOrbit(AFAR * (1.1 + 5 * r.nextDouble()), 0.05 * r.nextDouble(), 0.5 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), PositionAngleType.MEAN, gcrf, epoch, MU))
                : satellite(r, motions[r.nextInt(shifts ? 4 : 6)], null, epoch);
            Motion other = Motion.values()[r.nextInt(2)];
            List<Satellite> others = Stream.generate(() -> satellite(r, other, s, epoch)).limit(1 + r.nextInt(3)).toList();
            // few different dates, so that both sides meet the same frames again
            AbsoluteDate from = epoch.shiftedBy(43200.25 * r.nextInt(3)), to = from.shiftedBy((r.nextBoolean() ? 1 : -1) * new double[] {12345.678, 30000, 86400}[r.nextInt(8) == 0 ? 2 : r.nextInt(2)]);
            // a far one hardly moves around the Earth, and can look at it without turning
            Rotation q = afar ? new Rotation(s.orbit.shiftedBy(from.durationFrom(epoch)).getPosition().negate(), Vector3D.PLUS_K) : new Rotation(direction(new World(r, s, others, null, from, to, null, null)), r.nextDouble() * 6, RotationConvention.VECTOR_OPERATOR);
            LOFType lof = LOFType.values()[r.nextInt(LOFType.values().length)];
            record Laws(AttitudeProvider java, Law rust) { }
            Laws law = switch (afar ? 0 : r.nextInt(4)) {
                case 0 -> new Laws(new FrameAlignedProvider(q, s.frame()), new Law(0, q));
                case 2 -> new Laws(new NadirPointing(s.frame(), earth), new Law(1, Rotation.IDENTITY));
                case 3 -> new Laws(new BodyCenterPointing(s.frame(), earth), new Law(2, Rotation.IDENTITY));
                default -> new Laws(new LofOffset(s.frame(), lof), Law.of(new LofOffset(gcrf, lof)));
            };
            try { s.java(law.java); } catch (OrekitException e) { continue; }
            List<Asked> all = new ArrayList<>(List.of(asked(r, s, others, from, to, kind)));
            while (!ALONE && epoch == EventParity.epoch && r.nextInt(3) == 0) {
                if (r.nextInt(3) == 0) { Asked a = all.getFirst(); all.add(new Asked(a.kind, a.world, a.both, a.response)); continue; }
                String more = common().get(r.nextInt(KINDS.size() - 2));
                if (shifts(s.motion) || !(more.equals("position angle") || more.equals("later or earlier"))) all.add(asked(r, s, others, from, to, more));
            }
            c = new Case(s, others, law.java, law.rust, all, from, to);
        }
        List<Event> events = check(t, c, n, name + "random");
        if (!events.isEmpty()) {
            // start or end where something happens
            AbsoluteDate d = events.get(r.nextInt(events.size())).date();
            Case border = r.nextBoolean() ? c.with(d, c.to) : c.with(c.from, d);
            if (!border.from.equals(border.to)) { check(t, border, n, name + "at an event"); synchronized (n) { n.borders++; } }
        }
        Asked a = c.detectors.getFirst();
        if (a.both.sign != 0) {
            Double x = extreme(c, a);
            if (x != null) {
                double limit = a.both.limit + a.both.sign * x, moved = switch (r.nextInt(4)) { case 0 -> limit; case 1 -> Math.nextUp(limit); case 2 -> Math.nextDown(limit); default -> limit * (1 + (r.nextDouble() - 0.5) * Math.pow(10, -8 - 6 * r.nextDouble())); };
                Case touching = new Case(c.satellite, c.others, c.law, c.rustLaw, List.of(new Asked(a.kind, a.world, a.both.at.apply(moved), a.response)), c.from, c.to);
                check(t, touching, n, name + "tangent");
                synchronized (n) { n.tangents++; }
            }
        }
    }

    /** The value of a detector at one of its extrema during a propagation. */
    static Double extreme(Case c, Asked a) {
        AbstractAnalyticalPropagator p = c.satellite.java(c.law);
        EventDetector d = a.both.java.apply(new ContinueOnEvent());
        double span = c.to.durationFrom(c.from), step = Math.copySign(600, span);
        DoubleUnaryOperator g = x -> d.g(p.propagate(c.from.shiftedBy(x)));
        try {
            int n = (int) (span / step);
            double[] v = IntStream.range(0, n).mapToDouble(i -> g.applyAsDouble(step * i)).toArray();
            List<Integer> turns = IntStream.range(1, n - 1).filter(i -> (v[i] - v[i - 1]) * (v[i] - v[i + 1]) > 0).boxed().toList();
            if (turns.isEmpty()) return null;
            int k = turns.get(a.world.r.nextInt(turns.size()));
            double sign = v[k] > v[k - 1] ? 1 : -1, low = step * (k - 1), high = step * (k + 1);
            for (int i = 0; i < 45; i++) {
                double x = low + (high - low) / 3, y = high - (high - low) / 3;
                if (sign * g.applyAsDouble(x) < sign * g.applyAsDouble(y)) low = x; else high = y;
            }
            return g.applyAsDouble((low + high) / 2);
        } catch (OrekitException | OrekitIllegalArgumentException | OrekitInternalError | org.hipparchus.exception.MathRuntimeException e) { return null; }
    }

    static void frames() throws Exception {
        GroundParity.frames();
        gcrf = FramesFactory.getGCRF();
        itrf = GroundParity.itrf;
        teme = exact(FramesFactory.getTEME());
        earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        sun = CelestialBodyFactory.getSun(); moon = CelestialBodyFactory.getMoon(); venus = CelestialBodyFactory.getVenus();
        moonFixed = moon.getBodyOrientedFrame();
    }

    /** Send occurrences to the actual Orekit handlers and compare their effects with the list returned on the Rust side. */
    static long handlers(int cases, long series) {
        var initial = new SpacecraftState(new KeplerianOrbit(7e6, 0.01, 0.7, 0.1, 0.2, 0.3, PositionAngleType.MEAN, gcrf, epoch, MU));
        long bad = 0;
        for (int i = 0; i < cases; ++i) {
            SplittableRandom r = Seeds.random(series + 71_051L * i);
            int start = i % 10 == 0 ? Integer.MAX_VALUE : r.nextInt();
            var count = new CountAndContinue(start);
            var rising = new CountingHandler(start, Action.CONTINUE) {
                @Override protected boolean doesCount(SpacecraftState s, EventDetector d, boolean up) { return up; }
            };
            var record = new RecordAndContinue();
            var last = new RecallLastOccurrence(record);
            var all = new EventMultipleHandler().addHandler(count).addHandler(rising).addHandler(last);
            List<Response> handlers = new ArrayList<>();
            for (int k = r.nextInt(6); k > 0; --k) {
                Response response = Response.values()[r.nextInt(5)];
                handlers.add(response);
                all.addHandler(switch (response) {
                    case STOP -> new StopOnEvent();
                    case STOP_ON_INCREASING -> new StopOnIncreasing();
                    case STOP_ON_DECREASING -> new StopOnDecreasing();
                    case RESTART -> new ResetDerivativesOnEvent();
                    default -> new ContinueOnEvent();
                });
            }
            var logger = new EventsLogger();
            EventDetector raw = new ApsideDetector(EventDetectionSettings.getDefaultEventDetectionSettings(), all);
            EventDetector d = logger.monitorDetector(raw);
            boolean forward = r.nextBoolean();
            AbsoluteDate target = epoch.shiftedBy(forward ? 3600 : -3600);
            d.init(initial, target);
            var events = new ArrayList<Event>();
            var actions = new ArrayList<Action>();
            for (int k = 0, n = r.nextInt(9); k < n; ++k) {
                boolean up = r.nextBoolean();
                var state = initial.shiftedBy((forward ? 1 : -1) * (k + r.nextDouble()));
                actions.add(d.getHandler().eventOccurred(state, d, up));
                events.add(new Event(0, 0, state.getDate(), up ? Change.INCREASING : Change.DECREASING));
                if (actions.getLast() == Action.STOP) { events.add(new Event(0, 0, state.getDate().shiftedBy(1e-9), Change.STOPPED)); break; }
            }
            var got = RustEvents.log(events, 0, 0, start, handlers);
            var logged = logger.getLoggedEvents();
            var recorded = record.getEvents();
            AbsoluteDate recalled = got.last() != null ? got.last() : forward ? AbsoluteDate.PAST_INFINITY : AbsoluteDate.FUTURE_INFINITY;
            boolean same = count.getCount() == got.count() && rising.getCount() == got.increasing() && last.getLastOccurrence().equals(recalled)
                && recorded.size() == got.events().size() && logged.size() == recorded.size() && actions.size() == recorded.size();
            for (int k = 0; same && k < recorded.size(); k++) {
                var event = got.events().get(k);
                boolean up = event.change() == Change.INCREASING;
                Action action = switch (got.response()) {
                    case STOP -> Action.STOP;
                    case CONTINUE -> Action.CONTINUE;
                    case STOP_ON_INCREASING -> up ? Action.STOP : Action.CONTINUE;
                    case STOP_ON_DECREASING -> up ? Action.CONTINUE : Action.STOP;
                    case STOP_INCREASING_ELSE_RESTART -> up ? Action.STOP : Action.RESET_DERIVATIVES;
                    case STOP_DECREASING_ELSE_RESTART -> up ? Action.RESET_DERIVATIVES : Action.STOP;
                    case RESTART -> Action.RESET_DERIVATIVES;
                };
                same = event.satellite() == 0 && event.detector() == 0 && recorded.get(k).getState().getDate().equals(event.date())
                    && recorded.get(k).isIncreasing() == up && logged.get(k).getDate().equals(event.date()) && logged.get(k).isIncreasing() == up
                    && logged.get(k).getEventDetector() == raw && logged.get(k).getAction() == action && actions.get(k) == action;
            }
            if (!same && bad++ == 0) System.out.println("first handler difference at " + i + " " + handlers + " " + got);
        }
        System.out.printf("%s handlers: %,d cases, %,d differ%n", bad == 0 ? "PASS" : "FAIL", cases, bad);
        return bad;
    }

    /** A beacon almost opposite the satellite, where the angle comes from the cross product. */
    static Asked opposite(Satellite s, AbsoluteDate from, AbsoluteDate to) {
        var point = earth.transform(s.orbit.getPosition(), gcrf, from);
        var station = new GeodeticPoint(point.getLatitude(), point.getLongitude(), 0);
        var beacon = new GeodeticPoint(-point.getLatitude(), point.getLongitude() + Math.PI + 0.001, 0);
        var settings = new EventDetectionSettings(300, 1e-6, 100);
        var w = new World(null, s, List.of(), List.of(), from, to, settings, Interval.constant(300));
        var both = new Both(h -> new ExtremumAngularSeparationDetector(settings, h, w.topo(beacon), w.topo(station)),
                            Measure.separationRate(Target.station(beacon), Target.station(station)));
        return new Asked("extreme separation", w, both, Response.CONTINUE);
    }

    /** A short interval starting at a check. The shift by the threshold rounds up to the next attosecond. */
    static void closeDates(Tools t, Count n) throws Exception {
        var s = satellite(Seeds.random(17), Motion.KEPLER, null, epoch);
        double threshold = 1.0000000000006e-6;
        var settings = new EventDetectionSettings(300, threshold, 100);
        for (int direction : new int[] {-1, 1}) {
            var end = epoch.shiftedBy(direction * 600);
            var w = new World(null, s, List.of(), List.of(), epoch, end, settings, Interval.constant(300));
            var first = epoch.shiftedBy(direction * 300);
            var date = new Both(h -> new SingleDateDetector(new SingleDateEventFunction(first), settings, h), Measure.date(first));
            var at = new Asked("date", w, date, Response.CONTINUE);
            // A decreasing event at the same instant as two others.
            var reverse = new Both(h -> new NegateDetector(date.java.apply(h)).withHandler(h).withDetectionSettings(settings), date.rust.not());
            var stop = new Asked("not date", w, reverse, Response.STOP);
            for (var all : List.of(List.of(at, stop, at), List.of(at, at, stop), List.of(at, stop, at, at))) {
                check(t, new Case(s, List.of(s), new FrameAlignedProvider(gcrf), new Law(0, Rotation.IDENTITY), all, epoch, end), n, "tied dates");
            }
            // The function touches zero at the first date and crosses twice between checks.
            if (direction == 1) for (double dt : new double[] {0.1, 1e-5, threshold, 1.8 * threshold, 12.3, 113.00001, 234.5}) {
                var exit = first.shiftedBy(dt);
                var next = exit.shiftedBy(12);
                var back = exit.shiftedBy(25);
                var later = new Asked("date", w, new Both(h -> new SingleDateDetector(new SingleDateEventFunction(next), settings, h), Measure.date(next)), Response.CONTINUE);
                var touch = new Both(h -> BooleanDetector.orCombine(reverse.java.apply(h), new TimeIntervalDetector(settings, h, TimeInterval.of(first, exit)), new SingleDateDetector(new SingleDateEventFunction(back), settings, h)).withHandler(h).withDetectionSettings(settings),
                                     Measure.or(reverse.rust, Measure.between(first, exit), Measure.date(back)));
                var then = new Asked("or", w, touch, Response.CONTINUE);
                for (var all : List.of(List.of(at, then, later), List.of(then, at, later), List.of(at, at, then, later))) {
                    check(t, new Case(s, List.of(s), new FrameAlignedProvider(gcrf), new Law(0, Rotation.IDENTITY), all, epoch, end), n, "touch before " + dt);
                }
            }
            for (double width : new double[] {threshold, 2 * threshold, 300}) {
                var second = first.shiftedBy(direction * width);
                var a = direction > 0 ? first : second;
                var b = direction > 0 ? second : first;
                var interval = new Both(h -> new TimeIntervalDetector(settings, h, TimeInterval.of(a, b)), Measure.between(a, b));
                var between = new Asked("time interval", w, interval, Response.CONTINUE);
                for (var all : List.of(List.of(between), List.of(at, between), List.of(between, at), List.of(at, at, between))) {
                    check(t, new Case(s, List.of(s), new FrameAlignedProvider(gcrf), new Law(0, Rotation.IDENTITY), all, epoch, end), n, "interval of " + width);
                }
            }
        }
    }

    /** The decreasing crossing is half a microsecond before the first check. An increasing filter must hide it. */
    static void justBeforeCheck(Tools t, Count n) throws Exception {
        var s = satellite(Seeds.random(7), Motion.KEPLER, null, epoch);
        var end = epoch.shiftedBy(600);
        var a = epoch.shiftedBy(-100);
        var b = epoch.shiftedBy(300 - 5e-7);
        var settings = new EventDetectionSettings(300, 1e-8, 100);
        var w = new World(null, s, List.of(), List.of(), epoch, end, settings, Interval.constant(300));
        var both = new Both(h -> new EventSlopeFilter<>(settings, new TimeIntervalDetector(settings, h, TimeInterval.of(a, b)),
                            FilterType.TRIGGER_ONLY_INCREASING_EVENTS), Measure.between(a, b).only(true));
        var asked = new Asked("one direction", w, both, Response.CONTINUE);
        check(t, new Case(s, List.of(s), new FrameAlignedProvider(gcrf), new Law(0, Rotation.IDENTITY), List.of(asked), epoch, end), n, "just before first check");
    }

    /** Compare switching functions and intervals directly, even when the function never changes sign. */
    static long samples(Tools t, String kind, int cases, long series) {
        int count = kind.equals("extreme separation") ? cases + 1 : cases;
        long bad = IntStream.range(0, count).parallel().filter(i -> {
            SplittableRandom r = Seeds.random(1_000_003L * kind.hashCode() + i + 1_000_000_007L * series);
            Satellite s = satellite(r, Motion.values()[r.nextInt(4)], null, epoch);
            var others = List.of(satellite(r, Motion.KEPLER, s, epoch));
            AbsoluteDate from = epoch.shiftedBy(86400 * r.nextDouble()), to = from.shiftedBy(r.nextBoolean() ? 86400 : -86400);
            Asked a;
            if (i == cases) {
                s = new Satellite(Motion.KEPLER, null, new KeplerianOrbit(7e6, 0.01, 0.1, 0, 0, 0, PositionAngleType.MEAN, gcrf, from, MU));
                a = opposite(s, from, to);
            } else a = asked(r, s, others, from, to, kind);
            try (Arena arena = Arena.ofConfined(); Models m = Models.of(t.ctx, arena, List.of(s)); Models o = Models.of(t.ctx, arena, others)) {
                Scene scene = new Scene(t.ctx, earth, t.planets).with(o.fleet);
                double[] got = RustEvents.sample(scene, m.fleet, List.of(a.rust()), from, to);
                double[] want;
                try {
                    SpacecraftState state = s.java(new FrameAlignedProvider(s.frame())).propagate(from);
                    EventDetector d = a.both.java.apply(new ContinueOnEvent());
                    d.init(state, to);
                    want = new double[] {d.g(state), d.getMaxCheckInterval().currentInterval(state, to.isAfter(from))};
                } catch (OrekitException | OrekitIllegalArgumentException | OrekitInternalError | org.hipparchus.exception.MathRuntimeException ex) {
                    want = null;
                }
                if (Arrays.equals(want, got)) return false;
                if (i < 100 || VERBOSE) System.err.println(kind + " " + i + " " + s.motion + " Java " + Arrays.toString(want) + " Rust " + Arrays.toString(got));
                return true;
            } catch (Exception ex) { throw new IllegalStateException(kind + " " + i, ex); }
        }).count();
        System.out.printf("%s %s: %,d samples, %,d differ%n", bad == 0 ? "PASS" : "FAIL", kind, count, bad);
        return bad;
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 250;
        String only = args.length > 1 ? args[1] : "";
        long series = args.length > 2 ? Long.parseLong(args[2]) : 0, bad = 0;
        Path data = Setup.orekitData();
        frames();
        epoch = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, TimeScalesFactory.getUTC());
        try (RustContext ctx = new RustContext(data); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data),
            EnumSet.allOf(RustEphemeris.Body.class), epoch.shiftedBy(-5 * 86400), epoch.shiftedBy(5 * 86400))) {
            Tools t = new Tools(ctx, planets, magnetic());
            if (Stream.of(only.split(",", -1)).anyMatch("drivers"::startsWith)) bad += drivers(ctx, 40 * cases);
            if (Stream.of(only.split(",", -1)).anyMatch("handlers"::startsWith)) bad += handlers(cases, series);
            for (String kind : KINDS.keySet()) {
                if (Stream.of(only.split(",", -1)).noneMatch(kind::startsWith)) continue;
                if (Boolean.getBoolean("samples") || args.length > 3 && args[3].equals("samples")) { bad += samples(t, kind, cases, series); continue; }
                Count n = new Count();
                if (kind.equals("time interval") && ONE < 0) closeDates(t, n);
                if (kind.equals("one direction") && ONE < 0) justBeforeCheck(t, n);
                long began = System.nanoTime();
                IntStream.range(ONE < 0 ? 0 : ONE, ONE < 0 ? cases : ONE + 1).parallel().forEach(i -> {
                    long seed = 1_000_003L * kind.hashCode() + i + 1_000_000_007L * series;
                    try { one(t, kind, seed, n, "case " + i + ", "); } catch (Exception | Error e) { synchronized (n) { if (n.bad++ == 0) { n.first = "case " + i + ": " + e; e.printStackTrace(); } } }
                });
                bad += n.bad + n.texts;
                if (n.texts > 0) System.out.println("FAIL " + n.texts + " other errors of " + kind + ", first: " + n.text);
                System.out.printf("%-4s %s: %,d propagations (%,d from or to an event, %,d tangent, %,d stopped, %,d failed, %,d left out for their attitude), %,d events, %,d propagations differ, %.1f s%n%s", n.bad == 0 ? "PASS" : "FAIL", kind,
                    n.cases, n.borders, n.tangents, n.stops, n.failed, n.refused, n.events, n.bad, (System.nanoTime() - began) / 1e9, n.bad == 0 ? "" : "  first: " + n.first + "\n");
            }
        }
        System.out.println(RustErrors.compared());
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " PROPAGATIONS DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }
}
