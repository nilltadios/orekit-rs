package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.MemorySegment;
import java.nio.file.*;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.models.earth.ionosphere.*;
import org.orekit.models.earth.ionosphere.nequick.*;
import org.orekit.time.*;
import org.orekit.utils.Constants;

/** Compares ionospheric delays with Orekit, bit for bit; then their speed. */
public final class IonosphereParity {
    static final double[] NONE = new double[0];
    static final double AE = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, F = Constants.WGS84_EARTH_FLATTENING, L1 = 1575.42e6;

    /** A frame at a point and the two ends of a signal seen from it. */
    record Signal(TopocentricFrame frame, Vector3D p1, Vector3D p2) {
        double[] row() { GeodeticPoint g = frame.getPoint(); return new double[] {g.getLatitude(), g.getLongitude(), g.getAltitude(), p1.getX(), p1.getY(), p1.getZ(), p2.getX(), p2.getY(), p2.getZ()}; }
        double delay(IonosphericModel m, AbsoluteDate d) { return m.pathDelay(p1, p2, frame, d, L1, NONE); }
    }

    static Vector3D sight(EnvironmentCheck c, double elevation, double distance) { return new Vector3D(distance, new Vector3D(c.uniform(0, 2 * FastMath.PI), elevation)); }

    /** Mostly satellites seen from a receiver; also signals that graze the base, or go up from it at both ends, or are below. */
    static Signal[] signals(EnvironmentCheck c, OneAxisEllipsoid earth, GeodeticPoint[] points) {
        double[] elevations = c.elevations(points.length);
        Signal[] s = new Signal[points.length];
        for (int i = 0; i < s.length; i++) {
            Vector3D p = sight(c, elevations[i], c.uniform(3e5, 4e7)), q = Vector3D.ZERO;
            switch (i % 11) {
                case 0 -> { double a = c.uniform(0, 6); p = new Vector3D(2e7 * FastMath.cos(a), 2e7 * FastMath.sin(a), 0); q = p.scalarMultiply(-0.2); }
                case 1 -> q = sight(c, c.uniform(0.01, 1.5), 3e6);
                case 2 -> p = sight(c, c.uniform(-0.5, 0), 2e7);
                case 3 -> { p = q; q = sight(c, 0.5, 2e7); }
                default -> { }
            }
            s[i] = new Signal(new TopocentricFrame(earth, points[i], "base"), p, q);
        }
        return s;
    }

    static boolean refused(RustContext context, Path... files) {
        try (var m = new RustIonosphere.Maps(context, files)) { return false; } catch (IOException e) { return true; }
    }

    public static void main(String[] args) throws Exception {
        var data = Setup.orekitData();
        Path resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources"), ionex = resources.resolve("ionex");
        TimeScale utc = TimeScalesFactory.getUTC();
        OneAxisEllipsoid earth = new OneAxisEllipsoid(AE, F, new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF"));
        EnvironmentCheck c = new EnvironmentCheck(32);
        try (RustContext context = new RustContext(data)) {
            int scale = args.length > 0 ? Integer.parseInt(args[0]) : 1, n = 20_000 * scale;
            GeodeticPoint[] points = c.points(n, -300, 9000);
            List<AbsoluteDate> dates = c.dates(n, 1998, 2030, utc);
            Signal[] signals = signals(c, earth, points);
            double[] elevations = c.elevations(n), azimuths = new double[n];
            for (int i = 0; i < n; i++) azimuths[i] = c.uniform(0, 2 * FastMath.PI);
            MemorySegment epochs = RustTles.epochs(c.arena, dates), p = c.segment(points), paths = c.rows(n, i -> signals[i].row()),
                sights = c.rows(n, i -> new double[] {azimuths[i], elevations[i]}), out = c.allocate(n);

            Path navigation = resources.resolve("klobuchar-ionospheric-coefficients/CGIM0010.17N");
            var loader = new KlobucharIonoCoefficientsLoader(".*");
            try (var in = Files.newInputStream(navigation)) { loader.loadData(in, "navigation"); }
            double[] alphaBeta = RustIonosphere.klobuchar(navigation);
            c.expect("Klobuchar coefficients read from a file", Arrays.equals(Arrays.copyOf(alphaBeta, 4), loader.getAlpha()) && Arrays.equals(Arrays.copyOfRange(alphaBeta, 4, 8), loader.getBeta()));
            for (double[] k : new double[][] {alphaBeta, {.3820e-07, .1490e-07, -.1790e-06, 0, .1430e+06, 0, -.3280e+06, .1130e+06}}) {
                KlobucharIonoModel java = new KlobucharIonoModel(earth, Arrays.copyOf(k, 4), Arrays.copyOfRange(k, 4, 8));
                RustIonosphere.klobuchar(k, L1, n, epochs, p, sights, out, 3);
                c.compare("Klobuchar", n, out, i -> new double[] {java.pathDelay(dates.get(i), points[i], elevations[i], azimuths[i], L1, NONE)});
                RustIonosphere.klobucharPath(k, L1, n, epochs, paths, out, 3);
                c.compare("Klobuchar along paths", n, out, i -> new double[] {signals[i].delay(java, dates.get(i))});
            }

            // the maps are for 2019-01-15, with dates of maps and halfway between them among the others, and dates outside
            AbsoluteDate start = new AbsoluteDate(2019, 1, 15, utc);
            List<AbsoluteDate> day = new ArrayList<>();
            for (int i = 0; i < n; i++) day.add(start.shiftedBy(i % 9 == 0 ? 1800 * c.random.nextInt(-2, 54) : i % 9 == 1 ? c.uniform(-3600, 93600) : c.uniform(0, 86400)));
            MemorySegment inDay = RustTles.epochs(c.arena, day);
            Path[][] sets = {{ionex.resolve("gpsg0150.19i")}, {ionex.resolve("split-1.19i"), ionex.resolve("split-2.19i"), ionex.resolve("split-3.19i")}, {ionex.resolve("gpsg0150.19i"), ionex.resolve("split-2.19i")}};
            for (Path[] files : sets) try (var maps = new RustIonosphere.Maps(context, files)) {
                for (var how : RustIonosphere.Interpolation.values()) {
                    if (files.length > 1 && how != RustIonosphere.Interpolation.SIMPLE_LINEAR) continue;
                    var java = new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.valueOf(how.name()),
                        Arrays.stream(files).map(f -> new DataSource(f.toFile())).toArray(DataSource[]::new));
                    maps.delay(AE, F, how, L1, n, inDay, paths, out, 3);
                    c.compare("maps from " + files.length + " files, " + how, n, out, i -> {
                        try { return new double[] {signals[i].delay(java, day.get(i))}; } catch (OrekitException e) { return new double[] {Double.NaN}; }
                    });
                    if (files.length == 1 && how == RustIonosphere.Interpolation.SIMPLE_LINEAR) {
                        // one receiver, for which both sides make the frame only once
                        int k = 5000;
                        Signal[] one = new Signal[k];
                        for (int i = 0; i < k; i++) one[i] = new Signal(signals[9].frame(), Vector3D.ZERO, sight(c, elevations[i], 2.2e7));
                        List<AbsoluteDate> times = new ArrayList<>();
                        for (int i = 0; i < k; i++) times.add(start.shiftedBy(i * 17.0));
                        MemorySegment ones = c.rows(k, i -> one[i].row()), t = RustTles.epochs(c.arena, times);
                        maps.delay(AE, F, how, L1, k, t, ones, out, 3);
                        c.compare("maps for one receiver", k, out, i -> new double[] {one[i].delay(java, times.get(i))});
                        EnvironmentCheck.speed("maps for one receiver", k, () -> {
                            double sum = 0;
                            for (int i = 0; i < k; i++) sum += one[i].delay(java, times.get(i));
                            if (sum == 0) throw new IllegalStateException();
                        }, () -> maps.delay(AE, F, how, L1, k, t, ones, out, 1));
                    }
                }
            }
            try (var files = Files.list(ionex)) {
                for (Path f : files.sorted().toList()) {
                    boolean java;
                    try { new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.SIMPLE_LINEAR, new DataSource(f.toFile())); java = false; } catch (RuntimeException e) { java = true; }
                    c.expect((java ? "refuses " : "reads ") + f.getFileName() + " like Orekit", refused(context, f) == java);
                }
            }

            int m = 300 * scale;
            double[][] settings = {{63.7}, {121.5}, {193}, {250.5}, {2.580271, 0.127628236, 0.0252748384}, {236.831641, -0.39362878, 0.00402826613}, {0, 0, 0}, {500, 0, 0}};
            GeodeticPoint[][] pairs = new GeodeticPoint[n][];
            for (int i = 0; i < n; i++) {
                double low = switch (i % 5) { case 0 -> c.uniform(1e6, 2e6); case 1 -> c.uniform(2e6, 3e6); default -> points[i].getAltitude(); };
                double high = switch (i % 4) { case 0 -> c.uniform(3e6, 4e6); case 1 -> c.uniform(1.2e6, 2e6); default -> c.uniform(1.9e7, 4e7); };
                GeodeticPoint a = new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), low);
                // right above, or somewhere that is mostly in view
                pairs[i] = new GeodeticPoint[] {a, i % 7 == 0 ? new GeodeticPoint(a.getLatitude(), a.getLongitude(), high)
                    : new GeodeticPoint(FastMath.max(-1.57, FastMath.min(1.57, a.getLatitude() + c.uniform(-0.3, 0.3))), a.getLongitude() + c.uniform(-0.4, 0.4), high)};
            }
            MemorySegment rays = c.rows(n, i -> new double[] {pairs[i][0].getLatitude(), pairs[i][0].getLongitude(), pairs[i][0].getAltitude(), pairs[i][1].getLatitude(), pairs[i][1].getLongitude(), pairs[i][1].getAltitude()});
            double[] levels = new double[n];
            GeodeticPoint[] places = c.points(n, 0, 1.2e6);
            for (int i = 0; i < n; i++) levels[i] = i % 10 == 0 ? 63.7 : c.uniform(1, 400);
            MemorySegment level = c.rows(n, i -> new double[] {levels[i]}), place = c.segment(places);
            for (var version : RustIonosphere.Version.values()) {
                NeQuickModel java = version == RustIonosphere.Version.ITU ? new NeQuickItu(earth, 100, utc) : new NeQuickGalileo(earth, new double[3], utc);
                RustIonosphere.nequickDensity(context, version, n, epochs, level, place, out, 3);
                c.compare("NeQuick density " + version, n, out, i -> new double[] {java.electronDensity(dates.get(i).getComponents(utc), levels[i], places[i].getLatitude(), places[i].getLongitude(), places[i].getAltitude())});
            }
            for (double[] k : settings) {
                var version = k.length == 1 ? RustIonosphere.Version.ITU : RustIonosphere.Version.GALILEO;
                NeQuickModel java = k.length == 1 ? new NeQuickItu(earth, k[0], utc) : new NeQuickGalileo(earth, k, utc);
                RustIonosphere.nequick(context, version, k, m, epochs, rays, out, 4);
                c.compare("NeQuick content " + version + " " + Arrays.toString(k), m, out, i -> new double[] {java.stec(dates.get(i), pairs[i][0], pairs[i][1])});
                RustIonosphere.nequickPath(context, version, k, AE, F, L1, m, epochs, paths, out, 4);
                c.compare("NeQuick along paths " + version + " " + Arrays.toString(k), m, out, i -> new double[] {signals[i].delay(java, dates.get(i))});
                if (k[0] == 193 || k[0] == 236.831641) EnvironmentCheck.speed("NeQuick content " + version, 100, () -> {
                    double sum = 0;
                    for (int i = 0; i < 100; i++) sum += java.stec(dates.get(i), pairs[i][0], pairs[i][1]);
                    if (sum == 0) throw new IllegalStateException();
                }, () -> RustIonosphere.nequick(context, version, k, 100, epochs, rays, out, 1));
            }
        }
        c.finish();
    }
}
