package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.ode.events.Action;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Times passes, eclipses, analytical models, and numerical propagation with drag and tides. Orekit runs as it is usually
 * set up, with its interpolated Earth frame and tides, one task per satellite on as many threads as Rust.
 */
public final class PiecesBench {
    static final int THREADS = 8;

    interface PerSatellite { void run(int satellite) throws Exception; }

    static TleBench.Job parallel(int n, PerSatellite one) {
        return () -> IntStream.range(0, n).parallel().forEach(i -> { try { one.run(i); } catch (Exception e) { throw new IllegalStateException(e); } });
    }

    /** Lets the JVM finish compiling, then takes the median. */
    static double seconds(TleBench.Job job) throws Throwable {
        for (long begin = System.nanoTime(); System.nanoTime() - begin < 3e9; ) job.run();
        return TleBench.seconds(job);
    }

    static void show(String what, String unit, double java, double rust, String more) {
        System.out.printf("%-58s Orekit %9.3f %s, Rust %9.3f, %4.1fx%s%n", what, java, unit, rust, java / rust, more);
    }

    static void events(RustContext ctx, RustEphemeris planets, OneAxisEllipsoid earth, AbsoluteDate from) throws Throwable {
        AbsoluteDate to = from.shiftedBy(3 * 86400);
        SplittableRandom r = new SplittableRandom(3);
        List<TLE> tles = IntStream.range(0, 32).mapToObj(i -> Satellites.random(1, r, TimeScalesFactory.getUTC(), from)).toList();
        Frame teme = FramesFactory.getTEME();
        List<GeodeticPoint> stations = List.of(GroundParity.point(48.1, 11.3, 600), GroundParity.point(-0.2, -78.5, 2800), GroundParity.point(-77.8, 166.7, 10), GroundParity.point(28.5, -80.6, 3));
        for (boolean passes : new boolean[] {true, false}) {
            var watches = passes ? stations.stream().map(p -> RustGround.Watch.elevation(p, Math.toRadians(5))).toList()
                : List.of(new RustGround.Watch(RustGround.Kind.UMBRA, null, 0, 600, 1e-6, 100));
            int[] found = new int[tles.size()];
            var job = parallel(tles.size(), i -> {
                TLEPropagator p = TLEPropagator.selectExtrapolator(tles.get(i), teme);
                found[i] = 0;
                for (var w : watches) {
                    var settings = new EventDetectionSettings(w.maxCheck(), w.threshold(), w.maxIter());
                    p.addEventDetector(passes
                        ? new ElevationDetector(new TopocentricFrame(earth, w.station(), "station")).withConstantElevation(w.level()).withDetectionSettings(settings).withHandler((s, d, up) -> { found[i]++; return Action.CONTINUE; })
                        : new EclipseDetector(CelestialBodyFactory.getSun(), Constants.SUN_RADIUS, earth).withUmbra().withDetectionSettings(settings).withHandler((s, d, up) -> { found[i]++; return Action.CONTINUE; }));
                }
                p.propagate(from, to);
            });
            double java = TleBench.TURNED ? 0 : seconds(job) * 1e3 / tles.size();
            int[] n = new int[2];
            double[] t = new double[2];
            try (RustTles rust = new RustTles(ctx, tles)) {
                for (int k = 0; k < 2; k++) {
                    boolean fast = k == 1;
                    n[k] = RustGround.events(ctx, earth, planets, rust, watches, from, to, true, fast, THREADS).size();
                    t[k] = TleBench.seconds(() -> RustGround.events(ctx, earth, planets, rust, watches, from, to, true, fast, THREADS)) * 1e3 / tles.size();
                }
            }
            if (TleBench.TURNED) java = seconds(job) * 1e3 / tles.size();
            for (int k = 0; k < 2; k++)
                show((passes ? "passes over 4 stations, 3 days" : "umbra entries and exits, 3 days") + (k == 1 ? ", fast" : ", exact"), "ms/satellite", java, t[k], String.format(" (%d and %d events)", Arrays.stream(found).sum(), n[k]));
        }
    }

    static KeplerianOrbit orbit(SplittableRandom r, AbsoluteDate date, double mu) {
        return new KeplerianOrbit(6.778e6 + r.nextDouble() * 6e5, 0.002, 0.3 + r.nextDouble() * 0.5, r.nextDouble() * 6, r.nextDouble() * 6, r.nextDouble() * 6, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, mu);
    }

    static void analytical(AbsoluteDate date) throws Throwable {
        double radius = AnalyticalParity.RADIUS, mu = AnalyticalParity.MU;
        double[] c = AnalyticalParity.C;
        int n = 64, m = 2000;
        SplittableRandom r = new SplittableRandom(4);
        List<Orbit> orbits = IntStream.range(0, n).mapToObj(i -> (Orbit) new KeplerianOrbit(7.3e6 + r.nextDouble() * 6e5, 0.02, 0.3 + r.nextDouble() * 0.5, r.nextDouble() * 6, r.nextDouble() * 6, r.nextDouble() * 6, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, mu)).toList();
        List<AbsoluteDate> dates = IntStream.range(0, m).mapToObj(j -> date.shiftedBy(60.0 * j)).toList();
        var attitude = new FrameAlignedProvider(FramesFactory.getGCRF());
        try (Arena arena = Arena.ofShared()) {
            MemorySegment epochs = RustTles.epochs(arena, dates), out = arena.allocate(48L * n * m, 8);
            double[] sum = new double[n];
            for (boolean circular : new boolean[] {false, true}) {
                var java = new AbstractAnalyticalPropagator[n];
                for (int i = 0; i < n; i++) java[i] = circular ? new EcksteinHechlerPropagator(orbits.get(i), attitude, 1000, radius, mu, c[0], c[1], c[2], c[3], c[4], PropagationType.OSCULATING)
                    : new BrouwerLyddanePropagator(orbits.get(i), attitude, 1000, radius, mu, c[0], c[1], c[2], c[3], PropagationType.OSCULATING, 0);
                // propagateOrbit gives states without building attitudes, like the Rust code
                TleBench.Job job = () -> { for (int i = 0; i < n; i++) for (AbsoluteDate d : dates) sum[i] += propagated(java[i], d).getPosition().getX(); };
                try (RustAnalytical rust = circular ? RustAnalytical.ecksteinHechler(orbits, PropagationType.OSCULATING, radius, mu, c[0], c[1], c[2], c[3], c[4], 1)
                        : RustAnalytical.brouwerLyddane(orbits, PropagationType.OSCULATING, radius, mu, c[0], c[1], c[2], c[3], null, 1)) {
                    double[] t = TleBench.inTurn(() -> seconds(job), () -> TleBench.seconds(() -> rust.states(epochs, m, out, 1)));
                    show((circular ? "Eckstein-Hechler" : "Brouwer-Lyddane") + ", 1 thread", "ns/point", t[0] * 1e9 / (n * m), t[1] * 1e9 / (n * m), "");
                }
            }
        }
    }

    static PVCoordinates propagated(AbstractAnalyticalPropagator p, AbsoluteDate d) {
        return p instanceof EcksteinHechlerPropagator e ? e.propagateOrbit(d).getPVCoordinates() : ((BrouwerLyddanePropagator) p).propagateOrbit(d).getPVCoordinates();
    }

    static void numerical(RustContext ctx, RustEphemeris planets, OneAxisEllipsoid earth, AbsoluteDate date, byte[] tideFile) throws Throwable {
        int n = 16;
        var field = GravityFieldFactory.getConstantNormalizedProvider(36, 36, date);
        double mu = field.getMu(), ae = field.getAe();
        var ut1 = TimeScalesFactory.getUT1(IERSConventions.IERS_2010, true);
        Frame itrf = earth.getBodyFrame();
        SplittableRandom r = new SplittableRandom(6);
        List<KeplerianOrbit> orbits = IntStream.range(0, n).mapToObj(i -> orbit(r, date, mu)).toList();
        for (String name : new String[] {"Moon, Sun, relativity, drag", "Moon, Sun, relativity, drag, equinoctial", "Moon, Sun, relativity, drag, solid and ocean tides 20x20"}) {
            boolean tidal = name.contains("tides");
            OrbitParamsType set = name.contains("equinoctial") ? OrbitParamsType.EQUINOCTIAL : OrbitParamsType.CARTESIAN;
            List<RustPropagation.Job> jobs = new ArrayList<>();
            for (var o : orbits) jobs.add(new RustPropagation.Job(date, o.getPVCoordinates(), 500, ToleranceProvider.getDefaultToleranceProvider(0.01).getTolerances(o, set, PositionAngleType.ECCENTRIC), date.shiftedBy(86400), 0, 0, 5, 2.2));
            PVCoordinates[] pv = new PVCoordinates[n];
            TleBench.Job orekit = parallel(n, i -> {
                NumericalPropagator p = PropagationParity.java(new CartesianOrbit(orbits.get(i)), jobs.get(i).tolerances(), itrf, field, PropagationParity.extra(mu));
                p.setOrbitParamsType(set);
                p.setPositionAngleType(PositionAngleType.ECCENTRIC);
                p.addForceModel(new DragForce(new HarrisPriester(CelestialBodyFactory.getSun(), earth), new IsotropicDragBuilder(5).addDragCoeff(2.2).build()));
                if (tidal) {
                    p.addForceModel(new SolidTides(itrf, ae, mu, field.getTideSystem(), IERSConventions.IERS_2010, ut1, CelestialBodyFactory.getSun(), CelestialBodyFactory.getMoon()));
                    p.addForceModel(new OceanTides(itrf, ae, mu, 20, 20, IERSConventions.IERS_2010, ut1));
                }
                pv[i] = p.propagate(date.shiftedBy(86400)).getPVCoordinates();
            });
            double java = TleBench.TURNED ? 0 : seconds(orekit) * 1e3 / n;
            if (TleBench.TURNED) orekit.run();
            try (RustGravity g = new RustGravity(field, date); RustTides tides = tidal ? new RustTides(ae, mu, new RustTides.Solid(field.getTideSystem() == TideSystem.ZERO_TIDE, true), new RustTides.Ocean(tideFile, 20, 20, true)) : null) {
                double[] t = new double[2], apart = new double[2];
                for (int k = 0; k < 2; k++) {
                    var settings = new RustPropagation.Settings(g, planets, EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN), true, null, 4, mu,
                        Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 1000, k == 1, THREADS, tides).integrating(set, PositionAngleType.ECCENTRIC, false);
                    double[][] last = RustPropagation.run(ctx, settings, jobs, List.of()).last();
                    for (int i = 0; i < n; i++) apart[k] = Math.max(apart[k], pv[i].getPosition().subtract(new org.hipparchus.geometry.euclidean.threed.Vector3D(last[i][0], last[i][1], last[i][2])).getNorm());
                    t[k] = TleBench.seconds(() -> RustPropagation.run(ctx, settings, jobs, List.of())) * 1e3 / n;
                }
                if (TleBench.TURNED) java = seconds(orekit) * 1e3 / n;
                for (int k = 0; k < 2; k++) show("one day, 36x36, " + name + (k == 1 ? ", fast" : ", exact"), "ms/satellite", java, t[k], String.format(" (apart by up to %.1e m)", apart[k]));
            }
        }
    }

    public static void main(String[] args) throws Throwable {
        System.setProperty("java.util.concurrent.ForkJoinPool.common.parallelism", String.valueOf(THREADS - 1));
        Path data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-5 * 86400), date.shiftedBy(9 * 86400))) {
            analytical(date);
            events(ctx, planets, earth, date);
            numerical(ctx, planets, earth, date, Files.readAllBytes(data.resolve("fes2004_Cnm-Snm.dat")));
        }
        System.exit(0);
    }
}
