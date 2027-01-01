package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.events.Action;
import org.orekit.bodies.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.geometry.fov.PolygonalFieldOfView;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.EventHandler;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.RustEvents.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Times event detectors for many satellites on two-line elements and in numerical propagation. Orekit runs as it is usually set up, with its
 * interpolated frames, one task per satellite on as many threads as Rust. Argument: number of satellites.
 */
public final class EventBench {
    static final int THREADS = PiecesBench.THREADS;

    /** Detectors on both sides. */
    record Watch(String name, List<Function<EventHandler, EventDetector>> java, List<Detector> rust) { }

    static Watch join(String name, Watch... all) {
        return new Watch(name, Stream.of(all).flatMap(w -> w.java.stream()).toList(), Stream.of(all).flatMap(w -> w.rust.stream()).toList());
    }

    static final int[] FOUND = new int[2];

    static void show(String what, Watch w, String unit, double java, double[] rust, int n) {
        System.out.printf("%-52s Orekit %9.3f %s, Rust exact %8.3f (%4.1fx), fast %8.3f (%4.1fx), %.1f and %.1f events per satellite%n", what + ", " + w.name, java, unit,
            rust[0], java / rust[0], rust[1], java / rust[1], FOUND[0] / (double) n, FOUND[1] / (double) n);
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 256;
        Path data = Setup.orekitData();
        AbsoluteDate from = new AbsoluteDate(2023, 3, 17, TimeScalesFactory.getUTC()), to = from.shiftedBy(86400);
        org.orekit.frames.Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true), teme = FramesFactory.getTEME();
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        CelestialBody sun = CelestialBodyFactory.getSun();
        var settings = new EventDetectionSettings(60, 1e-6, 100);
        SplittableRandom r = new SplittableRandom(8);
        List<GeodeticPoint> stations = Stream.generate(() -> new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6 * r.nextDouble() - 3, 100)).limit(10).toList();
        double low = Math.toRadians(5);
        Watch passes = new Watch("10 stations", stations.stream().map(p -> new TopocentricFrame(earth, p, "station")).map(p -> (Function<EventHandler, EventDetector>) h ->
            new ElevationDetector(p).withConstantElevation(low).withDetectionSettings(settings).withHandler(h)).toList(),
            stations.stream().map(p -> new Detector(Measure.elevation(p, low, Air.NONE), 60, 1e-6, 100)).toList());
        Watch eclipses = new Watch("umbra", List.of(h -> new EclipseDetector(sun, Constants.SUN_RADIUS, earth).withUmbra().withDetectionSettings(settings).withHandler(h)),
            List.of(new Detector(Measure.eclipse(Target.SUN, Constants.SUN_RADIUS, RustEvents.Frame.ITRF, earth.getEquatorialRadius(), earth.getFlattening(), true, 0), 60, 1e-6, 100)));
        Watch ground = new Watch("node, latitude, altitude", List.of(h -> new NodeDetector(settings, h, itrf), h -> new LatitudeCrossingDetector(earth, 0.5).withDetectionSettings(settings).withHandler(h),
            h -> new AltitudeDetector(7e5, earth).withDetectionSettings(settings).withHandler(h)),
            Stream.of(Measure.node(RustEvents.Frame.ITRF), Measure.latitude(0.5), Measure.altitude(7e5)).map(m -> new Detector(m, 60, 1e-6, 100)).toList());
        var cone = PolygonalFieldOfView.DefiningConeType.INSIDE_CONE_TOUCHING_POLYGON_AT_EDGES_MIDDLE;
        var square = new PolygonalFieldOfView(Vector3D.PLUS_K, cone, Vector3D.PLUS_I, 1.2, 4, 0);
        Watch views = new Watch("square views of 10 stations", stations.stream().map(p -> new TopocentricFrame(earth, p, "station")).map(p -> (Function<EventHandler, EventDetector>) h ->
            new GroundFieldOfViewDetector(p, square).withDetectionSettings(settings).withHandler(h)).toList(),
            stations.stream().map(p -> new Detector(Measure.seen(p, RustEvents.Field.polygon(Vector3D.PLUS_K, cone, Vector3D.PLUS_I, 1.2, 4, 0)), 60, 1e-6, 100)).toList());
        try (RustContext ctx = new RustContext(data); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), from.shiftedBy(-86400), to.shiftedBy(86400))) {
            Scene scene = new Scene(ctx, earth, planets);
            List<TLE> tles = IntStream.range(0, n).mapToObj(i -> Satellites.random(1, r, TimeScalesFactory.getUTC(), from)).toList();
            try (RustTles rust = new RustTles(ctx, tles)) {
                Fleet fleet = Fleet.of(rust);
                for (Watch w : List.of(passes, eclipses, ground, views, join("all of these", passes, eclipses, ground, views))) {
                    int[] found = new int[n];
                    TleBench.Job orekit = PiecesBench.parallel(n, i -> {
                        TLEPropagator p = TLEPropagator.selectExtrapolator(tles.get(i), teme);
                        found[i] = 0;
                        for (var d : w.java) p.addEventDetector(d.apply((s, e, up) -> { found[i]++; return Action.CONTINUE; }));
                        p.propagate(from, to);
                    });
                    double java = TleBench.TURNED ? 0 : PiecesBench.seconds(orekit) * 1e3 / n;
                    double[] t = new double[2];
                    for (int k = 0; k < 2; k++) {
                        boolean fast = k == 1;
                        FOUND[k] = RustEvents.find(scene, fleet, w.rust, from, to, true, fast, THREADS).size();
                        t[k] = PiecesBench.seconds(() -> RustEvents.find(scene, fleet, w.rust, from, to, true, fast, THREADS)) * 1e3 / n;
                    }
                    if (TleBench.TURNED) java = PiecesBench.seconds(orekit) * 1e3 / n;
                    FOUND[0] = Arrays.stream(found).sum();
                    show(n + " satellites on TLE, one day", w, "ms/satellite", java, t, n);
                }
            }
            int few = Math.min(n, 32);
            var field = GravityFieldFactory.getConstantNormalizedProvider(36, 36, from);
            double mu = field.getMu();
            List<KeplerianOrbit> orbits = IntStream.range(0, few).mapToObj(i -> PiecesBench.orbit(r, from, mu)).toList();
            List<RustPropagation.Job> jobs = orbits.stream().map(o -> new RustPropagation.Job(from, o.getPVCoordinates(), 500,
                ToleranceProvider.getDefaultToleranceProvider(0.01).getTolerances(o, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE), to)).toList();
            try (RustGravity g = new RustGravity(field, from)) {
                Watch w = join("10 stations and umbra", passes, eclipses);
                int[] found = new int[few];
                TleBench.Job orekit = PiecesBench.parallel(few, i -> {
                    NumericalPropagator p = PropagationParity.java(new CartesianOrbit(orbits.get(i)), jobs.get(i).tolerances(), itrf, field);
                    found[i] = 0;
                    for (var d : w.java) p.addEventDetector(d.apply((s, e, up) -> { found[i]++; return Action.CONTINUE; }));
                    p.propagate(to);
                });
                double java = TleBench.TURNED ? 0 : PiecesBench.seconds(orekit) * 1e3 / few;
                double[] t = new double[2];
                for (int k = 0; k < 2; k++) {
                    var set = new RustPropagation.Settings(g, null, Set.of(), false, null, 4, mu, earth.getEquatorialRadius(), earth.getFlattening(), 0.001, 1000, k == 1, THREADS);
                    FOUND[k] = RustEvents.propagate(scene, set, jobs, null, w.rust, List.of()).events().size();
                    t[k] = PiecesBench.seconds(() -> RustEvents.propagate(scene, set, jobs, null, w.rust, List.of())) * 1e3 / few;
                }
                if (TleBench.TURNED) java = PiecesBench.seconds(orekit) * 1e3 / few;
                FOUND[0] = Arrays.stream(found).sum();
                show(few + " satellites, numerical, gravity 36x36, one day", w, "ms/satellite", java, t, few);
            }
        }
    }
}
