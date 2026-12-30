package org.orekit.rust;

import java.io.*;
import java.lang.foreign.MemorySegment;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.DoubleSupplier;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.gnss.metric.messages.ssr.subtype.SsrIm201;
import org.orekit.gnss.metric.parser.*;
import org.orekit.models.earth.atmosphere.data.MarshallSolarActivityFutureEstimation;
import org.orekit.models.earth.ionosphere.SsrVtecIonosphericModel;
import org.orekit.models.earth.troposphere.*;
import org.orekit.models.earth.troposphere.iturp834.*;
import org.orekit.models.earth.weather.PressureTemperatureHumidity;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.JAVA_DOUBLE;

/** Compares the troposphere of ITU-R P.834, tables of delays, the ionosphere of SSR messages and predicted solar activity with Orekit, bit for bit; then their speed. */
public final class EarthModelsParity {
    static final double[] NONE = new double[0];
    static final double AE = IonosphereParity.AE, F = IonosphereParity.F, L1 = IonosphereParity.L1;
    static EnvironmentCheck c;
    static RustContext context;
    static TimeScale utc;

    /** Gives files to a loader of Orekit, in this order. */
    static DataProvidersManager files(byte[]... files) {
        DataProvidersManager manager = new DataProvidersManager();
        manager.addProvider((supported, visitor, m) -> {
            for (byte[] f : files) try { visitor.loadData(new ByteArrayInputStream(f), "file"); } catch (IOException | java.text.ParseException e) { throw new IllegalStateException(e); }
            return true;
        });
        return manager;
    }

    static double[] delays(TroposphericDelay d) { return new double[] {d.getZh(), d.getZw(), d.getSh(), d.getSw()}; }

    /** Of the repository of Orekit. */
    static byte[][] ituFiles(Path repo) throws IOException {
        byte[][] files = new byte[RustEarthModels.Itu.FILES.length][];
        for (int i = 0; i < files.length; i++) files[i] = Files.readAllBytes(repo.resolve("src/main/resources/assets/org/orekit/ITU-R-P.834").resolve(RustEarthModels.Itu.FILES[i]));
        return files;
    }

    static Path table(Path repo) { return repo.resolve("src/test/resources/atmosphere/tropospheric-delay.txt"); }

    static void itu(byte[][] files, int n) throws IOException {
        GeodeticPoint[] points = c.points(n, -400, 9000);
        for (int i = 0; i < n; i++) {
            // lines of the grids, and places close to them
            double lat = 1.5 * c.random.nextInt(-60, 61), lon = 1.5 * c.random.nextInt(-120, 121), other = 5 * c.random.nextInt(-37, 37) + 2.5;
            if (i % 9 == 7) points[i] = new GeodeticPoint(FastMath.toRadians(lat), c.random.nextBoolean() ? FastMath.toRadians(lon) : points[i].getLongitude(), points[i].getAltitude());
            if (i % 9 == 8) points[i] = new GeodeticPoint(FastMath.max(-1.57, FastMath.min(1.57, FastMath.toRadians(lat) + 1e-15)), FastMath.toRadians(c.random.nextBoolean() ? other : lon), points[i].getAltitude());
        }
        List<AbsoluteDate> dates = c.dates(n, 1998, 2030, utc);
        double[] e = c.elevations(n);
        ITURP834WeatherParametersProvider provider = new ITURP834WeatherParametersProvider(utc);
        ITURP834PathDelay delay = new ITURP834PathDelay(provider, utc);
        ITURP834MappingFunction mapping = new ITURP834MappingFunction(utc);
        MemorySegment epochs = RustTles.epochs(c.arena, dates), p = c.segment(points), elevations = c.rows(n, i -> new double[] {e[i]}), out = c.allocate(12L * n);
        try (var rust = new RustEarthModels.Itu(files)) {
            rust.at(context, n, epochs, p, elevations, out, 3);
            c.compare("ITU-R P.834: weather, mapping factors and delays", n, out, i -> {
                PressureTemperatureHumidity w = provider.getWeatherParameters(points[i], dates.get(i));
                TrackingCoordinates t = new TrackingCoordinates(1, e[i], 1e7);
                double[] m = mapping.mappingFactors(t, points[i], dates.get(i)), d = delays(delay.pathDelay(t, points[i], NONE, dates.get(i)));
                return new double[] {w.getAltitude(), w.getPressure(), w.getTemperature(), w.getWaterVaporPressure(), w.getTm(), w.getLambda(), m[0], m[1], d[0], d[1], d[2], d[3]};
            });
            int k = FastMath.min(n, 2000);
            if (n > 5000) EnvironmentCheck.speed("ITU-R P.834 delays", k, () -> {
                double sum = 0;
                for (int i = 0; i < k; i++) sum += delay.pathDelay(new TrackingCoordinates(1, e[i], 1e7), points[i], NONE, dates.get(i)).getDelay();
                if (sum == 0) throw new IllegalStateException();
            }, () -> rust.at(context, k, epochs, p, elevations, out, 1));
        }
        // each file in turn is damaged
        for (int i = 0; i < files.length; i++) {
            byte[][] damaged = files.clone();
            damaged[i] = Arrays.copyOf(files[i], files[i].length / 2);
            boolean refused = false;
            // half of the mapping factors is a file as good as another
            try (var rust = new RustEarthModels.Itu(damaged)) { refused = i == 16; } catch (IOException x) { refused = x.getMessage().contains(RustEarthModels.Itu.FILES[i]); }
            if (!refused) c.expect("notices half of " + RustEarthModels.Itu.FILES[i], false);
        }
    }

    /** A table with some places where Akima's splines are special: equal slopes, or straight lines. */
    static String randomTable() {
        int rows = c.random.nextInt(4, 12), columns = c.random.nextInt(4, 14);
        StringBuilder s = new StringBuilder("# comment\n// another\n\nTable: tropospheric delay\n\n      |");
        double e = c.random.nextBoolean() ? 0 : -5;
        for (int j = 0; j < columns; j++) { s.append(String.format(Locale.US, " %.2f |", e)); e = j + 2 == columns && c.random.nextInt(4) > 0 ? 90 : e + c.random.nextInt(1, 12) * 1.25; }
        s.append("\n-----\n");
        double h = c.random.nextInt(3) == 0 ? 100 : c.random.nextInt(-3, 1) * 100;
        int digits = c.random.nextInt(0, 5);
        for (int i = 0; i < rows; i++) {
            s.append(String.format(Locale.US, "%6.0f", h));
            h = i + 2 == rows && h < 5000 ? 5000 : h + c.random.nextInt(1, 10) * 125;
            for (int j = 0; j < columns; j++) s.append(String.format(Locale.US, " | %." + digits + "f", c.random.nextInt(4) == 0 ? 7 : c.uniform(-3, 30)));
            // now and then a line without its last value
            if (c.random.nextInt(60) == 0) s.setLength(s.lastIndexOf("|"));
            if (c.random.nextInt(9) == 0) s.append(" | 3.5");
            s.append(c.random.nextInt(9) == 0 ? "  # a comment\n" : "\n");
        }
        return s.toString();
    }

    static void tables(Path file, int n) throws IOException {
        int refused = 0, shorter = 0;
        List<double[]> want = new ArrayList<>(), got = new ArrayList<>();
        for (int k = 0; k < n / 50; k++) {
            byte[] text = k == 0 ? Files.readAllBytes(file) : randomTable().getBytes(StandardCharsets.UTF_8);
            FixedTroposphericDelay model;
            try { model = new FixedTroposphericDelay("file", files(text)); } catch (OrekitException | MathRuntimeException x) { model = null; }
            try (var rust = new RustEarthModels.Table(text)) {
                if (model == null) { c.expect("table refused only by Orekit\n" + new String(text), false); continue; }
                int m = 50;
                GeodeticPoint[] points = c.points(m, -500, 6000);
                double[] e = c.elevations(m);
                for (int i = 0; i < m; i++) {
                    if (i % 5 == 0) e[i] = FastMath.toRadians(c.random.nextInt(0, 73) * 1.25);
                    if (i % 7 == 0) e[i] = c.uniform(-0.1, 3.3);
                    if (i % 3 == 0) points[i] = new GeodeticPoint(0, 0, c.random.nextInt(0, 41) * 125);
                }
                MemorySegment out = c.allocate(4L * m);
                rust.delay(m, c.segment(points), c.rows(m, i -> new double[] {e[i]}), out);
                for (int i = 0; i < m; i++) {
                    double[] w;
                    try { w = delays(model.pathDelay(new TrackingCoordinates(0, e[i], 1e7), points[i], NONE, AbsoluteDate.J2000_EPOCH)); }
                    // Orekit refuses both delays if one is outside the table
                    catch (MathRuntimeException x) { w = null; }
                    double[] g = new double[4];
                    for (int j = 0; j < 4; j++) g[j] = out.getAtIndex(JAVA_DOUBLE, 4L * i + j);
                    if (w == null) { w = g.clone(); if (!Double.isNaN(g[0]) && !Double.isNaN(g[2])) w[0] = Double.NaN; }
                    want.add(w); got.add(g);
                }
            } catch (IOException x) {
                refused++;
                if (model == null) continue;
                // Orekit looks at the length of the first row only, and fails later when it needs a missing value
                InterpolationTableLoader table = new InterpolationTableLoader();
                try { table.loadData(new ByteArrayInputStream(text), "file"); } catch (java.text.ParseException y) { throw new IllegalStateException(y); }
                long missing = Arrays.stream(table.getValuesSamples()).filter(r -> r.length < table.getOrdinateGrid().length).count();
                if (missing == 0) c.expect("table refused only by Rust\n" + new String(text), false); else shorter++;
            }
        }
        c.compare("tables of delays (" + refused + " refused, " + shorter + " of them by Orekit only later)", want.size(), c.rows(got.size(), got::get), want::get);
        if (shorter == 0 || shorter == refused || refused > n / 80) c.expect("some tables are refused", false);
    }

    static byte[] message(SplittableRandom r) {
        byte[] bytes = new byte[2600];
        r.nextBytes(bytes);
        GnssMessageParity.put(bytes, 0, 12, 4076);
        GnssMessageParity.put(bytes, 15, 8, 201);
        // the layers start after the header and the quality; low degrees are as frequent as high ones
        return bytes;
    }

    /** One without a number that stands for a missing one, which Orekit cannot read (F113). */
    static byte[] readable(SplittableRandom r) {
        while (true) {
            byte[] bytes = message(r);
            try { DelayPartialsParity.ssr(bytes); return bytes; } catch (NullPointerException e) { }
        }
    }

    static void ionosphere(OneAxisEllipsoid earth, int n) throws Exception {
        TimeScales scales = DataContext.getDefault().getTimeScales();
        Frame gcrf = FramesFactory.getGCRF();
        // messages with a number that stands for a missing one, which Orekit cannot read (F113)
        int m = 100, lost = 0;
        List<double[]> want = new ArrayList<>(), got = new ArrayList<>();
        for (int k = 0; k < n / m; k++) {
            byte[] bytes = message(c.random);
            EncodedMessage encoded = new ByteArrayEncodedMessage(bytes);
            encoded.start();
            SsrVtecIonosphericModel java;
            try { java = new SsrVtecIonosphericModel(earth, (SsrIm201) new IgsSsrMessagesParser(List.of(201), scales, gcrf, gcrf).parse(encoded, false)); }
            catch (NullPointerException e) { lost++; continue; }
            var signals = IonosphereParity.signals(c, earth, c.points(m, -300, 9000));
            double frequency = k % 2 == 0 ? L1 : 1176.45e6;
            MemorySegment out = c.allocate(m);
            RustEarthModels.vtec(bytes, frequency, m, c.rows(m, i -> signals[i].row()), out, 1);
            for (int i = 0; i < m; i++) {
                want.add(new double[] {java.pathDelay(signals[i].p1(), signals[i].p2(), signals[i].frame(), AbsoluteDate.J2000_EPOCH, frequency, NONE)});
                got.add(new double[] {out.getAtIndex(JAVA_DOUBLE, i)});
            }
            if (k == 0 && n > 5000) {
                MemorySegment paths = c.rows(m, i -> signals[i].row());
                EnvironmentCheck.speed("ionosphere of SSR messages", m, () -> {
                    double sum = 0;
                    for (int i = 0; i < m; i++) sum += java.pathDelay(signals[i].p1(), signals[i].p2(), signals[i].frame(), AbsoluteDate.J2000_EPOCH, frequency, NONE);
                    if (sum == 0.1) throw new IllegalStateException();
                }, () -> RustEarthModels.vtec(bytes, frequency, m, paths, out, 1));
            }
        }
        c.compare("ionosphere of SSR messages, " + want.stream().filter(w -> w[0] > 0).count() + " with a delay" + (lost > 0 ? ", " + lost + " messages lost in Orekit" : ""), want.size(), c.rows(got.size(), got::get), want::get);
    }

    static double orNan(DoubleSupplier f) { try { return f.getAsDouble(); } catch (OrekitException e) { return Double.NaN; } }

    static void activity(String name, int n, byte[]... files) throws IOException {
        for (var strength : RustEarthModels.Forecast.Strength.values()) {
            MarshallSolarActivityFutureEstimation java;
            String why = "";
            try { java = new MarshallSolarActivityFutureEstimation("file", MarshallSolarActivityFutureEstimation.StrengthLevel.valueOf(strength.name()), files(files), utc); }
            catch (OrekitException e) { java = null; why = e.getMessage(); }
            try (var rust = new RustEarthModels.Forecast(context, strength, files)) {
                if (java == null) { c.expect(name + " is refused only by Orekit: " + why, false); continue; }
                var model = java;
                // the last midnight with a mean over 81 days, which Orekit has or not depending on what was asked before
                AbsoluteDate edge = java.getMaxDate().shiftedBy(-40 * 86400);
                AbsoluteDate first = java.getMinDate(), last = java.getMaxDate();
                List<AbsoluteDate> dates = new ArrayList<>();
                for (int i = 0; i < n; i++) {
                    AbsoluteDate d = first.shiftedBy(c.uniform(-60, 60 + last.durationFrom(first) / 86400) * 86400);
                    DateComponents day = d.getComponents(utc).getDate();
                    dates.add(switch (i % 8) {
                        case 0 -> new AbsoluteDate(day, utc);
                        case 1 -> new AbsoluteDate(day, utc).shiftedBy(c.random.nextBoolean() ? 1e-6 : -1e-6);
                        case 2 -> new AbsoluteDate(day.getYear(), day.getMonth(), 1, utc).shiftedBy(86400 * c.random.nextInt(-1, 2));
                        // the ends, and where the mean over 81 days begins and ends to exist
                        case 3 -> (c.random.nextBoolean() ? first.shiftedBy(86400 * c.random.nextInt(-1, 44)) : last.shiftedBy(86400 * c.random.nextInt(-44, 2))).shiftedBy(c.random.nextInt(-1, 2) * 0.5);
                        default -> d;
                    });
                }
                MemorySegment out = c.allocate(7L * n);
                rust.at(context, n, RustTles.epochs(c.arena, dates), out, 3);
                c.compare(name + ", " + strength, n, out, i -> {
                    AbsoluteDate d = dates.get(i);
                    DateComponents file;
                    try { file = model.getFileDate(d); } catch (OrekitException e) { file = null; }
                    return new double[] {orNan(() -> model.getInstantFlux(d)), orNan(() -> model.getAp(d)[3]), orNan(() -> model.get24HoursKp(d)), d.equals(edge) ? Double.NaN : orNan(() -> model.getAverageFlux(d)), orNan(() -> model.getDailyFlux(d)),
                        file == null ? Double.NaN : file.getYear(), file == null ? Double.NaN : file.getMonth()};
                });
            } catch (IOException e) { c.expect(name + ", " + strength + (java == null ? " is refused by both" : " is refused only by Rust: " + e.getMessage()), java == null); }
        }
    }

    /** Lines that are not quite right. */
    static void damagedActivity(byte[] text, int n) {
        String[] lines = new String(text, StandardCharsets.UTF_8).split("\n");
        int refused = 0, differ = 0;
        String first = "";
        for (int k = 0; k < n; k++) {
            String[] l = lines.clone();
            int at = c.random.nextInt(l.length);
            StringBuilder b = new StringBuilder(l[at]);
            for (int j = c.random.nextInt(1, 3); j > 0 && !b.isEmpty(); j--) {
                int x = c.random.nextInt(b.length());
                switch (c.random.nextInt(3)) { case 0 -> b.deleteCharAt(x); case 1 -> b.setCharAt(x, " .-+0J\t".charAt(c.random.nextInt(7))); default -> b.insert(x, " .-+0J\t".charAt(c.random.nextInt(7))); }
            }
            l[at] = b.toString();
            byte[] damaged = String.join("\n", l).getBytes(StandardCharsets.UTF_8);
            boolean java, rust;
            try { new MarshallSolarActivityFutureEstimation("file", MarshallSolarActivityFutureEstimation.StrengthLevel.AVERAGE, files(damaged), utc); java = true; } catch (RuntimeException e) { java = false; }
            try (var f = new RustEarthModels.Forecast(context, RustEarthModels.Forecast.Strength.AVERAGE, damaged)) { rust = true; } catch (IOException e) { rust = false; }
            if (!java) refused++;
            if (java != rust && differ++ == 0) first = ": " + l[at];
        }
        c.expect("damaged predictions: " + n + " files, " + refused + " refused by both, " + differ + " differ" + first, differ == 0 && refused > 0);
    }

    public static void main(String[] args) throws Exception {
        var data = Setup.orekitData();
        utc = TimeScalesFactory.getUTC();
        Path repo = Path.of(System.getProperty("orekit.repo")), resources = repo.resolve("src/test/resources"), atmosphere = resources.resolve("atmosphere");
        int n = args.length > 0 ? 20 * Integer.parseInt(args[0]) : 20_000;
        c = new EnvironmentCheck(args.length > 1 ? Long.parseLong(args[1]) : 834);
        context = new RustContext(data);
        OneAxisEllipsoid earth = new OneAxisEllipsoid(AE, F, new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF"));
        itu(ituFiles(repo), n);
        tables(table(repo), n);
        ionosphere(earth, n);
        byte[] january = Files.readAllBytes(atmosphere.resolve("Jan2011F10.txt")), december = Files.readAllBytes(atmosphere.resolve("Dec2010F10.txt")), november = Files.readAllBytes(atmosphere.resolve("Nov2010F10.txt")),
            october = Files.readAllBytes(resources.resolve("orbit-determination/W3B/Oct2010F10.txt"));
        activity("activity predicted in January", n / 2, january);
        activity("activity of four files", n / 2, november, january, october, december);
        damagedActivity(january, n / 40);
        for (String bad : List.of("Jan2011F10-extra-data.txt", "Jan2011F10-no-data.txt", "Jan2000F10-edited-data.txt")) activity(bad, 100, Files.readAllBytes(atmosphere.resolve(bad)));
        System.out.println(c.failures == 0 ? "ALL BIT-IDENTICAL" : c.failures + " VALUES DIFFER");
        System.exit(c.failures == 0 ? 0 : 1);
    }
}
