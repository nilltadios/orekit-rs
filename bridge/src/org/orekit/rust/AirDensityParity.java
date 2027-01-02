package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.MemorySegment;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares JB2006, JB2008, DTM2000 and exponential air density with Orekit, bit for bit; then their speed. */
public final class AirDensityParity {
    static final double AE = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, F = Constants.WGS84_EARTH_FLATTENING;

    /** Indices by date, for all three models. */
    record Given(Map<AbsoluteDate, double[]> x) implements JB2006InputParameters, JB2008InputParameters, DTM2000InputParameters {
        @Override public AbsoluteDate getMinDate() { return AbsoluteDate.PAST_INFINITY; }
        @Override public AbsoluteDate getMaxDate() { return AbsoluteDate.FUTURE_INFINITY; }
        @Override public double getF10(AbsoluteDate d) { return x.get(d)[0]; }
        @Override public double getF10B(AbsoluteDate d) { return x.get(d)[1]; }
        @Override public double getS10(AbsoluteDate d) { return x.get(d)[2]; }
        @Override public double getS10B(AbsoluteDate d) { return x.get(d)[3]; }
        @Override public double getXM10(AbsoluteDate d) { return x.get(d)[4]; }
        @Override public double getXM10B(AbsoluteDate d) { return x.get(d)[5]; }
        @Override public double getY10(AbsoluteDate d) { return x.get(d)[6]; }
        @Override public double getY10B(AbsoluteDate d) { return x.get(d)[7]; }
        @Override public double getAp(AbsoluteDate d) { return x.get(d)[8]; }
        @Override public double getDSTDTC(AbsoluteDate d) { return x.get(d)[8]; }
        @Override public double getInstantFlux(AbsoluteDate d) { return x.get(d)[0]; }
        @Override public double getMeanFlux(AbsoluteDate d) { return x.get(d)[1]; }
        @Override public double getThreeHourlyKP(AbsoluteDate d) { return x.get(d)[2]; }
        @Override public double get24HoursKp(AbsoluteDate d) { return x.get(d)[3]; }
    }

    // the models without the positions of Earth and Sun
    static final class Open2006 extends JB2006 {
        Open2006(JB2006InputParameters x, ExtendedPositionProvider sun, BodyShape earth, TimeScale utc) { super(x, sun, earth, utc); }
        double at(AbsoluteDate d, GeodeticPoint s, GeodeticPoint p) { return computeDensity(d, s.getLongitude(), s.getLatitude(), p.getLongitude(), p.getLatitude(), p.getAltitude()); }
    }

    static final class Open2008 extends JB2008 {
        Open2008(JB2008InputParameters x, ExtendedPositionProvider sun, BodyShape earth, TimeScale utc) { super(x, sun, earth, utc); }
        double at(AbsoluteDate d, GeodeticPoint s, GeodeticPoint p) { return computeDensity(d, s.getLongitude(), s.getLatitude(), p.getLongitude(), p.getLatitude(), p.getAltitude()); }
    }

    static double[] orNaN(int n, Supplier<double[]> s) {
        try { return s.get(); } catch (OrekitException e) { double[] none = new double[n]; Arrays.fill(none, Double.NaN); return none; }
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData(), resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources/atmosphere");
        Frame body = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        OneAxisEllipsoid earth = new OneAxisEllipsoid(AE, F, body);
        TimeScale utc = TimeScalesFactory.getUTC();
        var sun = CelestialBodyFactory.getSun();
        EnvironmentCheck c = new EnvironmentCheck(34);
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, utc), to = new AbsoluteDate(2028, 1, 1, utc);
        try (RustContext context = new RustContext(data); RustWeather weather = new RustWeather(context, Setup.weather(data));
             RustEphemeris bodies = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), from, to)) {
            int n = args.length > 0 ? Integer.parseInt(args[0]) : 20_000;
            // where the models change their formulas, and next to it
            double[] steps = {90e3, 100e3, 105e3, 120e3, 125e3, 200e3, 240e3, 300e3, 500e3, 600e3, 800e3, 1000e3, 1500e3, 2000e3};
            GeodeticPoint[] points = c.points(n, 85e3, 1.1e6);
            Vector3D[] p = new Vector3D[n];
            for (int i = 0; i < n; i++) {
                double h = switch (i % 5) { case 0 -> steps[c.random.nextInt(steps.length)] + c.random.nextInt(-3, 4) * 1e-9; case 1 -> c.uniform(88e3, 130e3); case 2 -> c.uniform(1e6, 4e6); default -> points[i].getAltitude(); };
                p[i] = earth.transform(new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), h));
            }
            List<AbsoluteDate> dates = c.dates(n, 1996, 2027, utc);
            MemorySegment epochs = RustTles.epochs(c.arena, dates), positions = c.rows(n, i -> p[i].toArray()), out = c.allocate(9L * n);

            double[][] x = new double[n][];
            for (int i = 0; i < n; i++) {
                double base = i % 4 == 0 ? c.uniform(65, 75) : i % 4 == 1 ? c.uniform(230, 350) : c.uniform(70, 260);
                x[i] = new double[9];
                for (int j = 0; j < 8; j++) x[i][j] = base + c.uniform(-20, 20);
                x[i][8] = i % 3 == 0 ? c.uniform(50, 400) : i % 3 == 1 ? 0 : c.uniform(0, 30);
            }
            Map<AbsoluteDate, double[]> jacchia = new HashMap<>(), dtm = new HashMap<>();
            double[][] y = new double[n][];
            for (int i = 0; i < n; i++) {
                y[i] = new double[] {x[i][0], x[i][1], i % 5 == 0 ? 0 : c.uniform(0, 9), i % 5 == 1 ? 9 : c.uniform(0, 9)};
                // dates that occur twice get one set of indices
                x[i] = jacchia.computeIfAbsent(dates.get(i), d -> new double[0]).length == 0 ? x[i] : jacchia.get(dates.get(i));
                jacchia.put(dates.get(i), x[i]);
                y[i] = dtm.getOrDefault(dates.get(i), y[i]);
                dtm.put(dates.get(i), y[i]);
            }
            MemorySegment nine = c.rows(n, i -> x[i]), four = c.rows(n, i -> y[i]);
            for (var model : RustAirDensity.Model.values()) {
                // arguments choose models, or "files"
                if (args.length > 0 && !List.of(args).contains(model.toString())) continue;
                Atmosphere java = switch (model) {
                    case JB2006 -> new JB2006(new Given(jacchia), sun, earth, utc);
                    case JB2008 -> new JB2008(new Given(jacchia), sun, earth, utc);
                    case DTM2000 -> new DTM2000(new Given(dtm), sun, earth, utc);
                };
                MemorySegment given = model == RustAirDensity.Model.DTM2000 ? four : nine;
                RustAirDensity.density(context, bodies, model, AE, F, n, epochs, positions, given, out, 3);
                double[][] want = IntStream.range(0, n).parallel().mapToObj(i -> orNaN(1, () -> new double[] {java.getDensity(dates.get(i), p[i], body)})).toArray(double[][]::new);
                c.compare("density by " + model, n, out, i -> want[i]);
                System.out.printf("     %d of them too low for the model%n", Arrays.stream(want).filter(w -> Double.isNaN(w[0])).count());

                // the models by themselves, at one date: Orekit gets the angles, Rust also finds them from positions
                int k = Math.min(n, 2000);
                AbsoluteDate date = dates.get(7);
                GeodeticPoint noon = earth.transform(sun.getPosition(date, body), body, date);
                GeodeticPoint[] g = new GeodeticPoint[k];
                for (int i = 0; i < k; i++) g[i] = new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), 4.5e5);
                double[] now = model == RustAirDensity.Model.DTM2000 ? y[7] : x[7];
                MemorySegment same = RustTles.epochs(c.arena, Collections.nCopies(k, date)), at = c.rows(k, i -> earth.transform(g[i]).toArray()), indices = c.rows(k, i -> now);
                ToDoubleFunction<GeodeticPoint> alone = switch (model) {
                    case JB2006 -> { var m = new Open2006(new Given(jacchia), sun, earth, utc); yield q -> m.at(date, noon, q); }
                    case JB2008 -> { var m = new Open2008(new Given(jacchia), sun, earth, utc); yield q -> m.at(date, noon, q); }
                    case DTM2000 -> q -> ((DTM2000) java).getDensity(date.getComponents(utc).getDate().getDayOfYear(), q.getAltitude(), q.getLongitude(), q.getLatitude(), FastMath.PI + q.getLongitude() - noon.getLongitude(), now[0], now[1], now[2], now[3]);
                };
                EnvironmentCheck.speed(model + " at 450 km", k, () -> {
                    double sum = 0;
                    for (GeodeticPoint q : g) sum += alone.applyAsDouble(q);
                    if (sum == 0) throw new IllegalStateException();
                }, () -> RustAirDensity.density(context, bodies, model, AE, F, k, same, at, indices, out, 1));
            }

            Atmosphere exponential = new SimpleExponentialAtmosphere(earth, 0.0004, 42000, 7500);
            RustAirDensity.exponential(AE, F, 0.0004, 42000, 7500, n, positions, out);
            c.compare("exponential density", n, out, i -> new double[] {exponential.getDensity(dates.get(i), p[i], body)});

            // the files, with dates at their ends, on their entries and outside
            Path sol = data.resolve("Space-Environment-Data/SOLFSMY.TXT"), dtc = data.resolve("Space-Environment-Data/DTCFILE.TXT");
            // the same days, but given for another time than noon
            Path later = Files.createTempFile("SOLFSMY", ".txt");
            Files.write(later, Files.readAllLines(resources.resolve("SOLFSMY_trunc.txt")).stream().map(l -> l.startsWith("#") ? l : l.replaceFirst("(24\\d{5})\\.0", "$1.7"))
                // some days twice, with other values
                .flatMap(l -> l.startsWith("#") || c.random.nextInt(5) > 0 ? java.util.stream.Stream.of(l) : java.util.stream.Stream.of(l, l.substring(0, 21) + l.substring(21).replace('1', '2'))).toList());
            if (args.length == 0 || List.of(args).contains("files")) for (Path[] files : new Path[][] {{later, resources.resolve("DTCFILE_trunc.TXT")}, {sol, dtc}, {resources.resolve("SOLFSMY_trunc.txt"), resources.resolve("DTCFILE_trunc.TXT")}, {resources.resolve("SOLFSMY_trunc.txt"), dtc}, {sol, resources.resolve("DTCFILE_trunc.TXT")}}) {
                var java = new JB2008SpaceEnvironmentData(new DataSource(files[0].toFile()), new DataSource(files[1].toFile()), utc);
                List<AbsoluteDate> when = new ArrayList<>();
                for (int i = 0; i < n; i++) when.add(switch (i % 8) {
                    case 0 -> java.getMinDate().shiftedBy(c.uniform(-2, 7) * 86400);
                    case 1 -> java.getMaxDate().shiftedBy(c.uniform(-5, 2) * 86400);
                    case 2 -> java.getMinDate().shiftedBy(c.random.nextInt(1, 200) * 86400.0);
                    case 3 -> java.getMinDate().shiftedBy(c.random.nextInt(1, 5000) * 3600.0);
                    case 4 -> i % 16 == 4 ? java.getMaxDate() : java.getMinDate().shiftedBy(5 * 86400);
                    default -> java.getMinDate().shiftedBy(c.uniform(0, java.getMaxDate().durationFrom(java.getMinDate())));
                });
                try (var rust = new RustAirDensity.SolarIndices(context, files[0], files[1])) {
                    rust.at(n, RustTles.epochs(c.arena, when), out);
                    c.compare("indices from " + files[0].getFileName() + " and " + files[1].getFileName(), n, out, i -> orNaN(9, () -> {
                        AbsoluteDate d = when.get(i);
                        if (d.isBefore(java.getMinDate()) || d.isAfter(java.getMaxDate())) throw new OrekitException(OrekitMessages.NO_SOLAR_ACTIVITY_AT_DATE, d, d, d);
                        return new double[] {java.getF10(d), java.getF10B(d), java.getS10(d), java.getS10B(d), java.getXM10(d), java.getXM10B(d), java.getY10(d), java.getY10B(d), java.getDSTDTC(d)};
                    }));
                }
            }
            Files.delete(later);
            for (String[] names : new String[][] {{"SOLFSMY_badparse.txt", "DTCFILE_trunc.TXT"}, {"SOLFSMY_nodata.txt", "DTCFILE_trunc.TXT"}, {"SOLFSMY_trunc.txt", "DTCFILE_badparse.TXT"}, {"SOLFSMY_trunc.txt", "DTCFILE_empty.TXT"}}) {
                boolean refused = false;
                try (var rust = new RustAirDensity.SolarIndices(context, resources.resolve(names[0]), resources.resolve(names[1]))) { } catch (IOException e) { refused = true; }
                c.expect("refuses " + String.join(" with ", names), refused);
            }

            var cssi = new CssiSpaceWeatherData(new DataSource(Setup.weather(data).toFile()), utc);
            // one that keeps the days between two dates, also if the later one came first
            var wide = new CssiSpaceWeatherData(new DataSource(Setup.weather(data).toFile()), new org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherDataLoader(utc), utc, 5, 100 * 86400.0, 30 * 86400.0);
            List<AbsoluteDate> when = c.dates(n, 1957, 2070, utc);
            for (int i = 0; i < n; i += 3) when.set(i, new AbsoluteDate(2026, 6, 1, utc).shiftedBy(c.uniform(0, 400) * 86400));
            // in leap seconds, and where the file goes from one day to the next, from observations to predictions or months, or ends
            int[][] leaps = {{2005, 12, 31}, {2008, 12, 31}, {2012, 6, 30}, {2015, 6, 30}, {2016, 12, 31}};
            for (int i = 1; i < n; i += 9) { int[] d = leaps[i / 9 % 5]; when.set(i, new AbsoluteDate(d[0], d[1], d[2], 23, 59, 58 + c.uniform(0, 3), utc)); }
            List<String> lines = Files.readAllLines(Setup.weather(data));
            List<AbsoluteDate> changes = new ArrayList<>();
            for (int i = 1; i < lines.size(); i++) if (lines.get(i).startsWith("END ") || lines.get(i - 1).startsWith("BEGIN ")) {
                String day = lines.get(lines.get(i).startsWith("END ") ? i - 1 : i);
                if (day.length() == 130) changes.add(new AbsoluteDate(new DateComponents(Integer.parseInt(day.substring(0, 4)), Integer.parseInt(day.substring(5, 7).trim()), Integer.parseInt(day.substring(8, 10).trim())), utc));
            }
            for (int i = 4; i < n; i += 9) {
                AbsoluteDate d = i % 2 == 0 ? changes.get(c.random.nextInt(changes.size())) : new AbsoluteDate(when.get(i).getComponents(utc).getDate(), utc).shiftedBy(3600.0 * 3 * c.random.nextInt(8));
                when.set(i, switch (i / 9 % 4) { case 0 -> d; case 1 -> d.shiftedBy(TimeOffset.ATTOSECOND); case 2 -> d.shiftedBy(TimeOffset.ATTOSECOND.negate()); default -> d.shiftedBy(c.uniform(-2, 2) * 86400); });
            }
            RustAirDensity.indices(context, weather, n, RustTles.epochs(c.arena, when), out);
            c.compare("indices for DTM2000 from space weather", n, out, i -> orNaN(4, () -> {
                AbsoluteDate d = when.get(i);
                CssiSpaceWeatherData of = i % 2 == 0 ? cssi : wide;
                return new double[] {of.getInstantFlux(d), of.getMeanFlux(d), of.getThreeHourlyKP(d), of.get24HoursKp(d)};
            }));
        }
        c.finish();
    }
}
