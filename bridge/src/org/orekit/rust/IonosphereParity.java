package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.*;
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
        double delay(IonosphericModel m, AbsoluteDate d) { return delay(m, d, L1); }
        double delay(IonosphericModel m, AbsoluteDate d, double frequency) { return m.pathDelay(p1, p2, frame, d, frequency, NONE); }
    }

    static Vector3D sight(EnvironmentCheck c, double elevation, double distance) { return new Vector3D(distance, new Vector3D(c.uniform(0, 2 * FastMath.PI), elevation)); }

    /** Receivers and satellites, with three special rays from number `first` on and after every `step` among the first `m`; the ends of the nearly vertical ones are higher and higher by `rise` for each number. */
    static GeodeticPoint[][] pairs(EnvironmentCheck c, GeodeticPoint[] points, int m, int first, int step, double rise) {
        int n = points.length;
        GeodeticPoint[][] pairs = new GeodeticPoint[n][];
        for (int i = 0; i < n; i++) {
            double low = switch (i % 5) { case 0 -> c.uniform(1e6, 2e6); case 1 -> c.uniform(2e6, 3e6); default -> points[i].getAltitude(); };
            double high = switch (i % 4) { case 0 -> c.uniform(3e6, 4e6); case 1 -> c.uniform(1.2e6, 2e6); default -> c.uniform(1.9e7, 4e7); };
            GeodeticPoint a = new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), low);
            // right above, or somewhere that is mostly in view
            pairs[i] = new GeodeticPoint[] {a, i % 7 == 0 ? new GeodeticPoint(a.getLatitude(), a.getLongitude(), high)
                : new GeodeticPoint(FastMath.max(-1.57, FastMath.min(1.57, a.getLatitude() + c.uniform(-0.3, 0.3))), a.getLongitude() + c.uniform(-0.4, 0.4), high)};
        }
        // rays closest to the centre of the Earth right above a pole, or at the satellite, and rays that are nearly vertical
        for (int i = first; i < m - 2; i += step) {
            double pole = c.random.nextBoolean() ? 1 : -1, longitude = c.uniform(-3, 3), lowest = NeQuickModel.RE + c.uniform(1e5, 1e6), end = rise * (i - first + 1), a = c.uniform(0.1, 0.5), b = c.uniform(0.6, 1.4);
            pairs[i] = new GeodeticPoint[] {new GeodeticPoint(pole * (FastMath.PI / 2 - a), longitude, lowest / FastMath.cos(a) - NeQuickModel.RE),
                new GeodeticPoint(pole * (FastMath.PI / 2 - b), longitude + FastMath.PI, lowest / FastMath.cos(b) - NeQuickModel.RE)};
            // the cosine of the angle between both directions can come out above 1
            GeodeticPoint up = pairs[i + 1][0], top;
            double cosine;
            do {
                up = new GeodeticPoint(c.uniform(-1.5, 1.5), up.getLongitude(), up.getAltitude());
                top = new GeodeticPoint(up.getLatitude() + FastMath.pow(10, c.uniform(-10, -7)), up.getLongitude() + FastMath.pow(10, c.uniform(-10, -7)), up.getAltitude() + FastMath.pow(10, c.uniform(3, 7)));
                SinCos a1 = FastMath.sinCos(up.getLatitude()), a2 = FastMath.sinCos(top.getLatitude());
                cosine = a1.sin() * a2.sin() + a1.cos() * a2.cos() * FastMath.cos(top.getLongitude() - up.getLongitude());
            } while (cosine <= 1 && i % 2 == 0);
            pairs[i + 1] = new GeodeticPoint[] {up, top};
            pairs[i + 2] = new GeodeticPoint[] {new GeodeticPoint(0.5, longitude, (NeQuickModel.RE + end) / FastMath.cos(a) - NeQuickModel.RE), new GeodeticPoint(0.5 - a, longitude, end)};
        }
        return pairs;
    }

    /** Ionization levels and places, whose longitudes can be beyond a half turn. */
    record Places(double[] levels, GeodeticPoint[] points, double[] longitudes) { }

    static Places places(EnvironmentCheck c, List<AbsoluteDate> dates, TimeScale utc) throws ReflectiveOperationException {
        int n = dates.size();
        double[] levels = new double[n];
        GeodeticPoint[] places = c.points(n, 0, 1.2e6);
        for (int i = 0; i < n; i++) levels[i] = i % 10 == 0 ? 63.7 : c.uniform(1, 400);
        // some of them where the F1 layer is about to end
        for (int i = 5; i < n; i += 40) {
            levels[i] = c.uniform(100, 300);
            double longitude = endOfF1(dates.get(i).getComponents(utc), 0.5 * places[i].getLatitude(), levels[i], c.uniform(0.4, 0.8));
            places[i] = new GeodeticPoint(0.5 * places[i].getLatitude(), longitude, 0.3 * places[i].getAltitude());
        }
        // others far above the satellites, or with longitudes beyond a half turn
        for (int i = 6; i < n; i += 40) places[i] = new GeodeticPoint(places[i].getLatitude(), places[i].getLongitude(), c.uniform(2e7, 2e8));
        double[] longitudes = Arrays.stream(places).mapToDouble(GeodeticPoint::getLongitude).toArray();
        for (int i = 7; i < n; i += 40) longitudes[i] = c.uniform(-9.9, 9.9);
        return new Places(levels, places, longitudes);
    }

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

    /** A file of maps with any grid. The first of the dates is some seconds after a start; `odd` is a change that makes most files unusable. */
    static String madeUpMaps(EnvironmentCheck c, AbsoluteDate start, int odd, TimeScale utc) {
        SplittableRandom r = c.random;
        StringBuilder s = new StringBuilder();
        BiConsumer<String, String> line = (text, label) -> s.append(String.format(Locale.US, "%-60s%s%n", text, label));
        Function<AbsoluteDate, String> date = d -> {
            DateTimeComponents t = d.getComponents(utc);
            return String.format(Locale.US, "%6d%6d%6d%6d%6d%13.7f", t.getDate().getYear(), t.getDate().getMonth(), t.getDate().getDay(), t.getTime().getHour(), t.getTime().getMinute(), t.getTime().getSecond());
        };
        int maps = odd == 1 ? 1 : r.nextInt(2, 6);
        List<AbsoluteDate> dates = new ArrayList<>();
        AbsoluteDate d = start;
        for (int i = 0; i < maps; i++) { dates.add(d); d = d.shiftedBy(odd == 2 && (i == 0 || r.nextInt(3) == 0) ? r.nextBoolean() ? 0 : -1800 : r.nextBoolean() ? 3600 : r.nextInt(1, 20_000)); }
        double[][] latitudes = {{87.5, -87.5, -2.5}, {-90, 90, 30}, {80, -80, -20}, {20, -21, -0.7}, {-60, 75, 7.5}, {90, -90, 0.25 * r.nextInt(80, 200)}};
        double[][] longitudes = {{-180, 180, 5}, {-180, 180, 45}, {180, -180, -30}, {-180, 185, 36.5}, {0, 360, 20}, {-180, 180, 0.5 * r.nextInt(40, 130)}};
        double[] x = latitudes[r.nextInt(latitudes.length)], y = longitudes[r.nextInt(longitudes.length)];
        if (odd != 3) line.accept(date.apply(dates.get(0)), "EPOCH OF FIRST MAP");
        if (odd != 4) line.accept(date.apply(d), "EPOCH OF LAST MAP");
        if (maps > 1 || r.nextBoolean()) line.accept(String.format("%6d", odd == 5 ? maps + 1 : maps), "# OF MAPS IN FILE");
        line.accept("  " + List.of("NONE", "COSZ", "QFAC").get(r.nextInt(3)), "MAPPING FUNCTION");
        line.accept(String.format(Locale.US, "%8.1f", r.nextBoolean() ? 6371.0 : c.uniform(6300, 6400)), "BASE RADIUS");
        double height = r.nextBoolean() ? 450 : c.uniform(100, 1500);
        line.accept(String.format(Locale.US, "%8.1f%6.1f%6.1f", height, height, 0.0), "HGT1 / HGT2 / DHGT");
        // the height of maps in several layers is not used
        if (r.nextInt(3) == 0) line.accept("   200.0 800.0  55.5", "HGT1 / HGT2 / DHGT");
        if (odd != 6) line.accept(String.format(Locale.US, "  %6.1f%6.1f%6.1f", x[0], x[1], x[2]), "LAT1 / LAT2 / DLAT");
        if (odd != 7) line.accept(String.format(Locale.US, "  %6.1f%6.1f%6.1f", y[0], y[1], y[2]), "LON1 / LON2 / DLON");
        if (r.nextInt(3) > 0) line.accept(String.format("%6d", r.nextInt(-4, 3)), "EXPONENT");
        line.accept("", "END OF HEADER");
        double[] step = {Math.abs(Double.parseDouble(String.format(Locale.US, "%.1f", x[2]))), Math.abs(Double.parseDouble(String.format(Locale.US, "%.1f", y[2])))};
        int rows = (int) (Math.abs(x[0] - x[1]) / step[0]) + 1, columns = (int) (Math.abs(y[0] - y[1]) / step[1]) + 1;
        for (int i = 0; i < maps; i++) {
            line.accept(String.format("%6d", i + 1), "START OF TEC MAP");
            if (odd != 8 || i != 1) line.accept(date.apply(dates.get(i)), "EPOCH OF CURRENT MAP");
            for (int j = 0; j < rows; j++) {
                line.accept("    some latitude", "LAT/LON1/LON2/DLON/H");
                int n = columns + (odd == 9 && i == 0 && j == 1 ? 1 : odd == 10 && i == 0 && j == 1 ? -1 : 0);
                for (int k = 0; k < n; k++) s.append(String.format("%5d", r.nextInt(30) == 0 ? 9999 : r.nextInt(-20, 2000))).append(k % 16 == 15 || k == n - 1 ? (odd == 11 && i == 0 && j == 0 ? "  " : "") + "\n" : "");
            }
            // a last number with one digit less
            if (odd == 12 && i == 0) s.setLength(s.length() - 1);
            if (odd == 12 && i == 0) s.setCharAt(s.length() - 1, '\n');
            line.accept(String.format("%6d", i + 1), "END OF TEC MAP");
        }
        return s.toString();
    }

    /** Whether Rust refuses files as Orekit does, and with the same error, if it does. */
    static boolean refused(EnvironmentCheck c, RustContext context, RuntimeException java, Path... files) {
        try (var m = new RustIonosphere.Maps(context, files)) { return false; } catch (IOException e) {
            if (java != null) same(c, context, java, e, files);
            return true;
        }
    }

    /** Compares the errors of files of which one, whose number is at the start of the message, is refused by both. */
    static void same(EnvironmentCheck c, RustContext context, RuntimeException java, IOException rust, Path... files) {
        String other = RustErrors.difference(java, context, files[Integer.parseInt(rust.getMessage().split(" ")[1]) - 1].getFileName().toString(), true);
        if (other != null) c.expect("has the same error, not " + other, false);
    }

    /** Longitude in the evening where the first estimate of the critical frequency of the F1 layer has a wanted value. */
    static double endOfF1(DateTimeComponents time, double latitude, double level, double wanted) throws ReflectiveOperationException {
        var methods = new java.lang.reflect.Method[] {
            NeQuickParameters.class.getDeclaredMethod("computeEffectiveSolarAngle", int.class, double.class, double.class, double.class),
            NeQuickParameters.class.getDeclaredMethod("computefoE", int.class, double.class, double.class, double.class)};
        for (var m : methods) m.setAccessible(true);
        var any = new NeQuickParameters(time, new double[1976], new double[882], 0, 0, level, 0);
        int month = time.getDate().getMonth();
        double hours = time.getTime().getSecondsInUTCDay() / 3600, noon = FastMath.toRadians(15 * (12 - hours)), day = noon, night = noon + FastMath.PI;
        for (int i = 0; i < 60; i++) {
            double middle = 0.5 * (day + night), angle = (double) methods[0].invoke(any, month, hours, latitude, middle);
            double e = (double) methods[1].invoke(any, month, level, angle, latitude);
            double f1 = 1.4 * e / (1 + FastMath.exp(1000 * (2 - e)));
            if (e > 2 && f1 / (1 + FastMath.exp(1000 * (e - f1))) > wanted) day = middle; else night = middle;
        }
        return day;
    }

    public static void main(String[] args) throws Exception {
        var data = Setup.orekitData();
        Path resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources"), ionex = resources.resolve("ionex");
        TimeScale utc = TimeScalesFactory.getUTC();
        OneAxisEllipsoid earth = new OneAxisEllipsoid(AE, F, new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF"));
        EnvironmentCheck c = new EnvironmentCheck(32);
        try (RustContext context = new RustContext(data)) {
            int scale = args.length > 0 && !args[0].equals("maps") ? Integer.parseInt(args[0]) : 1, n = 20_000 * scale;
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
            // made-up maps on all kinds of grids; files that are added later count where they overlap with others
            Path folder = Files.createTempDirectory("maps");
            int rows = 200, rounds = 120;
            Map<String, Integer> outcomes = new TreeMap<>();
            List<double[]> expected = new ArrayList<>(), found = new ArrayList<>();
            for (int round = 0; round < rounds; round++) {
                Path[] files = new Path[c.random.nextInt(1, 4)];
                int odd = files.length == 1 || c.random.nextInt(6) == 0 ? round % 13 : 0;
                for (int i = 0; i < files.length; i++) files[i] = Files.writeString(folder.resolve("made-up-" + i), madeUpMaps(c, start.shiftedBy(3600 * c.random.nextInt(0, 6)), i == 0 ? odd : 0, utc));
                var how = RustIonosphere.Interpolation.values()[round % 3];
                double frequency = c.random.nextBoolean() ? 1176.45e6 : c.uniform(1e8, 1e10);
                GlobalIonosphereMapModel java = null;
                RuntimeException why = null;
                try { java = new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.valueOf(how.name()), Arrays.stream(files).map(f -> new DataSource(f.toFile())).toArray(DataSource[]::new)); } catch (RuntimeException e) { why = e; }
                try (var maps = new RustIonosphere.Maps(context, files)) {
                    outcomes.merge((java == null ? "only Orekit refuses" : "read by both") + (odd == 2 ? ", change 2" : ""), 1, Integer::sum);
                    if (java == null) continue;
                    List<AbsoluteDate> times = new ArrayList<>();
                    for (int i = 0; i < rows; i++) times.add(start.shiftedBy(i % 3 == 0 ? 3600 * c.random.nextInt(0, 12) : c.uniform(0, 40_000)));
                    maps.delay(AE, F, how, frequency, rows, RustTles.epochs(c.arena, times), paths, out, 1);
                    for (int i = 0; i < rows; i++) {
                        double v = Double.NaN;
                        try { v = signals[i].delay(java, times.get(i), frequency); } catch (OrekitException e) {
                            try (Arena arena = Arena.ofConfined()) {
                                maps.delay(AE, F, how, frequency, 1, RustTles.epochs(arena, times.subList(i, i + 1)), paths.asSlice(72L * i), arena.allocate(8), 1);
                            }
                            String other = RustErrors.difference(e, context, String.join(", ", Arrays.stream(files).map(f -> f.getFileName().toString()).toList()), false);
                            if (other != null) c.expect("has the same error, not " + other, false);
                        }
                        expected.add(new double[] {v});
                        found.add(new double[] {out.getAtIndex(ValueLayout.JAVA_DOUBLE, i)});
                    }
                } catch (IOException e) {
                    outcomes.merge(java == null ? "refused by both" : "only Rust refuses change " + odd, 1, Integer::sum);
                    if (why != null) same(c, context, why, e, files);
                }
            }
            System.out.println("     made-up maps: " + outcomes);
            c.compare("made-up maps", found.size(), c.rows(found.size(), found::get), expected::get);
            // Orekit reads files with more values than the grid has places, and maps that are not in the order of their dates
            c.expect("reads the same made-up maps as Orekit", outcomes.keySet().stream().noneMatch(k -> k.startsWith("only") && !k.endsWith("change 2") && !k.endsWith("change 9")));
            c.expect("does not read maps that are not in the order of their dates", outcomes.keySet().stream().noneMatch(k -> k.equals("read by both, change 2") || k.equals("only Orekit refuses, change 2")));
            for (int i = 0; i < 3; i++) Files.deleteIfExists(folder.resolve("made-up-" + i));
            Files.delete(folder);
            try (var files = Files.list(ionex)) {
                for (Path f : files.sorted().toList()) {
                    RuntimeException java = null;
                    try { new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.SIMPLE_LINEAR, new DataSource(f.toFile())); } catch (RuntimeException e) { java = e; }
                    c.expect((java != null ? "refuses " : "reads ") + f.getFileName() + " like Orekit", refused(c, context, java, f) == (java != null));
                }
            }
            System.out.println("     " + RustErrors.compared());

            // with the argument "maps" without NeQuick, which takes longest
            if (args.length > 0 && args[0].equals("maps")) { c.finish(); return; }
            int m = 300 * scale;
            double[][] settings = {{63.7}, {121.5}, {193}, {250.5}, {2.580271, 0.127628236, 0.0252748384}, {236.831641, -0.39362878, 0.00402826613}, {0, 0, 0}, {500, 0, 0}};
            // the special rays are not among those whose speed is measured
            GeodeticPoint[][] pairs = pairs(c, points, m, 106, 9, 1.5e5);
            MemorySegment rays = c.rows(n, i -> new double[] {pairs[i][0].getLatitude(), pairs[i][0].getLongitude(), pairs[i][0].getAltitude(), pairs[i][1].getLatitude(), pairs[i][1].getLongitude(), pairs[i][1].getAltitude()});
            Places awkward = places(c, dates, utc);
            double[] levels = awkward.levels, longitudes = awkward.longitudes;
            GeodeticPoint[] places = awkward.points;
            MemorySegment level = c.rows(n, i -> new double[] {levels[i]}), place = c.rows(n, i -> new double[] {places[i].getLatitude(), longitudes[i], places[i].getAltitude()});
            for (var version : RustIonosphere.Version.values()) {
                NeQuickModel java = version == RustIonosphere.Version.ITU ? new NeQuickItu(earth, 100, utc) : new NeQuickGalileo(earth, new double[3], utc);
                RustIonosphere.nequickDensity(context, version, n, epochs, level, place, out, 3);
                c.compare("NeQuick density " + version, n, out, i -> new double[] {java.electronDensity(dates.get(i).getComponents(utc), levels[i], places[i].getLatitude(), longitudes[i], places[i].getAltitude())});
            }
            for (double[] k : settings) {
                var version = k.length == 1 ? RustIonosphere.Version.ITU : RustIonosphere.Version.GALILEO;
                NeQuickModel java = k.length == 1 ? new NeQuickItu(earth, k[0], utc) : new NeQuickGalileo(earth, k, utc);
                RustIonosphere.nequick(context, version, k, m, epochs, rays, out, 4);
                c.compare("NeQuick content " + version + " " + Arrays.toString(k), m, out, i -> {
                    // Orekit fails where rounding makes the lowest point or the end of the integral NaN
                    try { return new double[] {java.stec(dates.get(i), pairs[i][0], pairs[i][1])}; } catch (ArrayIndexOutOfBoundsException e) { return new double[] {Double.NaN}; }
                });
                double frequency = k.length == 1 ? L1 : 1e6 * c.uniform(100, 3000);
                RustIonosphere.nequickPath(context, version, k, AE, F, frequency, m, epochs, paths, out, 4);
                c.compare("NeQuick along paths " + version + " " + Arrays.toString(k), m, out, i -> new double[] {signals[i].delay(java, dates.get(i), frequency)});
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
