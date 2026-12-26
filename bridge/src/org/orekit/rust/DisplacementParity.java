package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.nio.file.*;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.errors.OrekitException;
import org.orekit.files.sinex.*;
import org.orekit.frames.*;
import org.orekit.models.earth.displacement.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares the displacement of stations by solid tides and ocean loading with Orekit, bit for bit; then their speed. */
public final class DisplacementParity {
    static double[] row(Vector3D v) { return v.toArray(); }

    static BodiesElements at(AbsoluteDate d) { return new BodiesElements(d, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0); }

    static void plates(EnvironmentCheck c, int cases, int n, TimeScale utc) {
        List<double[]> want = new ArrayList<>(), got = new ArrayList<>();
        for (int k = 0; k < cases; k++) {
            List<AbsoluteDate> dates = c.dates(n, 1980, 2040, utc);
            AbsoluteDate since = c.dates(1, 1980, 2040, utc).getFirst();
            dates.set(0, since);
            Vector3D v = new Vector3D(k % 5 == 0 ? 0 : c.uniform(-3e-9, 3e-9), c.uniform(-3e-9, 3e-9), k % 7 == 0 ? -0.0 : c.uniform(-3e-9, 3e-9));
            var java = new TectonicsDisplacement(since, v);
            MemorySegment out = c.allocate(3L * n);
            RustDisplacement.tectonic(since, v, n, RustTles.epochs(c.arena, dates), out);
            for (int i = 0; i < n; i++) {
                want.add(row(java.displacement(at(dates.get(i)), null, null)));
                got.add(out.asSlice(24L * i, 24).toArray(JAVA_DOUBLE));
            }
        }
        c.compare("motion with a plate", want.size(), c.rows(got.size(), got::get), want::get);
    }

    /** Motions after earthquakes: with the lists that are given or, if there are none, made here. */
    static void earthquakes(EnvironmentCheck c, String name, boolean onlyLast, List<List<PsdCorrection>> given, List<TimeSpanMap<List<PsdCorrection>>> maps, int n) {
        List<double[]> want = new ArrayList<>(), got = new ArrayList<>();
        for (int k = 0; k < given.size(); k++) {
            List<PsdCorrection> motions = given.get(k);
            TimeSpanMap<List<PsdCorrection>> map = maps == null ? new TimeSpanMap<>(null) : maps.get(k);
            if (maps == null) for (AbsoluteDate d : motions.stream().map(PsdCorrection::getEarthquakeDate).distinct().sorted().toList())
                map.addValidAfter(motions.stream().filter(m -> onlyLast ? m.getEarthquakeDate().equals(d) : m.getEarthquakeDate().isBeforeOrEqualTo(d)).toList(), d, false);
            GeodeticPoint station = c.points(16, -400, 9000)[k % 16];
            List<AbsoluteDate> dates = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                AbsoluteDate quake = motions.isEmpty() ? AbsoluteDate.J2000_EPOCH : motions.get(c.random.nextInt(motions.size())).getEarthquakeDate();
                // at an earthquake, just before and after, and in the years around it
                dates.add(quake.shiftedBy(i % 5 == 0 ? 0 : i % 5 == 1 ? c.uniform(-1e-6, 1e-6) : i % 5 == 2 ? c.uniform(-1e6, 1e6) : c.uniform(-1e8, 1e9)));
            }
            var java = new PostSeismicDeformation(station, map);
            MemorySegment out = c.allocate(3L * n);
            RustDisplacement.postSeismic(motions, onlyLast, station, n, RustTles.epochs(c.arena, dates), out);
            for (int i = 0; i < n; i++) {
                want.add(row(java.displacement(at(dates.get(i)), null, null)));
                got.add(out.asSlice(24L * i, 24).toArray(JAVA_DOUBLE));
            }
        }
        c.compare("motion after earthquakes, " + name, want.size(), c.rows(got.size(), got::get), want::get);
    }

    static void earthquakes(EnvironmentCheck c, int cases, int n, TimeScale utc, Path resources) {
        for (boolean onlyLast : new boolean[] {false, true}) {
            List<List<PsdCorrection>> made = new ArrayList<>();
            for (int k = 0; k < cases; k++) {
                List<AbsoluteDate> quakes = c.dates(1 + c.random.nextInt(4), 1990, 2030, utc);
                List<PsdCorrection> motions = new ArrayList<>();
                for (int i = c.random.nextInt(9); i > 0; i--) motions.add(new PsdCorrection(PsdCorrection.Axis.values()[c.random.nextInt(3)], PsdCorrection.TimeEvolution.values()[c.random.nextInt(2)],
                    quakes.get(c.random.nextInt(quakes.size())), c.random.nextInt(10) == 0 ? 0 : c.uniform(-0.5, 0.5), 86400 * Math.pow(10, c.uniform(-1, 4))));
                made.add(motions);
            }
            earthquakes(c, onlyLast ? "only the last" : "all", onlyLast, made, null, n);
        }
        // as Orekit reads them
        Sinex sinex = new SinexParser(DataContext.getDefault().getTimeScales()).parse(new DataSource(resources.resolve("sinex/ITRF2020-psd-gnss.snx").toFile()));
        List<List<PsdCorrection>> all = new ArrayList<>();
        List<TimeSpanMap<List<PsdCorrection>>> maps = new ArrayList<>();
        for (var station : new TreeMap<>(sinex.getStations()).values()) {
            List<PsdCorrection> motions = new ArrayList<>();
            station.getPsdTimeSpanMap().forEach(motions::addAll);
            if (motions.isEmpty()) continue;
            all.add(motions);
            maps.add(station.getPsdTimeSpanMap());
        }
        earthquakes(c, all.size() + " stations of ITRF2020", true, all, maps, n);
    }

    /** Sites anywhere, with altitudes, and with amplitudes that are zero, of very different sizes or very small. */
    static void madeUp(EnvironmentCheck c, RustContext ctx, OneAxisEllipsoid earth, Frame itrf, Path file, List<AbsoluteDate> dates, List<BodiesElements> elements, Vector3D[] points) throws Exception {
        SplittableRandom r = Seeds.random(11);
        StringBuilder text = new StringBuilder("$$ Ocean loading displacement\n$$ END HEADER\n");
        int k = 60, m = dates.size();
        for (int i = 0; i < k; i++) {
            text.append("$$\n  Site " + i + "\n$$").append(" ".repeat(r.nextInt(3))).append("Site " + i).append(r.nextBoolean() ? ",   RADI TANG  " : ", ").append("lon/lat:")
                .append(String.format(" %.4f %.4f %.3f%n", r.nextDouble(-180, 360), r.nextDouble(-90, 90), r.nextInt(4) == 0 ? 0 : r.nextDouble(-400, 9000)));
            for (int row = 0; row < 6; row++) {
                for (int j = 0; j < 11; j++) text.append(' ').append(row > 2 ? String.format("%.1f", r.nextDouble(-180, 360)) : r.nextInt(12) == 0 ? ".00000"
                    : i % 8 == 2 ? String.format("%.3e", 1e-160 * r.nextDouble())
                    : i % 4 == 0 ? String.format("%.3e", Math.pow(10, -r.nextDouble() * (i % 8 == 0 ? 12 : 170))) : String.format("%.5f", 0.05 * r.nextDouble()));
                text.append('\n');
            }
        }
        Files.writeString(file, text);
        var coefficients = new OceanLoadingCoefficientsBlqParser().parse(new DataSource(file.toFile()));
        try (var rust = new RustDisplacement.Ocean(file)) {
            boolean same = rust.size() == k && coefficients.size() == k;
            for (int i = 0; same && i < k; i++) same = rust.name(i).equals(coefficients.get(i).getSiteName()) && rust.site(i).equals(coefficients.get(i).getSiteLocation());
            c.expect("reads " + k + " made-up sites like Orekit", same);
            OceanLoading[] java = coefficients.stream().map(s -> new OceanLoading(earth, s)).toArray(OceanLoading[]::new);
            MemorySegment where = c.rows(k, i -> row(points[i % points.length])), which = c.arena.allocate(4L * k, 4), result = c.allocate(3L * k * m);
            for (int i = 0; i < k; i++) which.setAtIndex(JAVA_INT, i, i);
            rust.displacement(ctx, earth, m, RustTles.epochs(c.arena, dates), k, where, which, result, 3);
            c.compare("ocean loading, made-up sites", k * m, result, i -> row(java[i % k].displacement(elements.get(i / k), itrf, points[i % k % points.length])));
        }
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData(), blq = Path.of(System.getProperty("orekit.repo"), "src/test/resources/oso-blq");
        EnvironmentCheck c = new EnvironmentCheck(35);
        TimeScale utc = TimeScalesFactory.getUTC();
        Frame itrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        IERSConventions iers = IERSConventions.IERS_2010;
        FundamentalNutationArguments arguments = iers.getNutationArguments(TimeScalesFactory.getUT1(iers, true));
        var sun = CelestialBodyFactory.getSun();
        var moon = CelestialBodyFactory.getMoon();
        int scale = args.length > 0 ? Integer.parseInt(args[0]) : 1;
        plates(c, 100 * scale, 200, utc);
        earthquakes(c, 300 * scale, 60, utc, Path.of(System.getProperty("orekit.repo"), "src/test/resources"));
        double sunRatio = Constants.JPL_SSD_SUN_EARTH_PLUS_MOON_MASS_RATIO, moonRatio = Constants.JPL_SSD_EARTH_MOON_MASS_RATIO;

        int n = 40, m = 500 * scale;
        List<AbsoluteDate> dates = c.dates(m, 1991, 2025, utc);
        List<BodiesElements> elements = dates.stream().map(arguments::evaluateAll).toList();
        Vector3D[] points = new Vector3D[n];
        GeodeticPoint[] places = c.points(n, -400, 9000);
        for (int i = 0; i < n; i++) points[i] = earth.transform(places[i]);
        points[0] = new Vector3D(0, 0, 6356752.0); // exactly on the axis
        points[1] = new Vector3D(0, 0, -6356752.0);
        MemorySegment p = c.rows(n, i -> row(points[i])), out = c.allocate(3L * n * m);
        AbsoluteDate from = new AbsoluteDate(1990, 12, 1, utc), to = new AbsoluteDate(2025, 2, 1, utc);
        try (RustContext ctx = new RustContext(data);
             RustEphemeris bodies = new RustEphemeris(Setup.ephemeris(data), EnumSet.of(RustEphemeris.Body.SUN, RustEphemeris.Body.MOON), from, to)) {
            MemorySegment epochs = RustTles.epochs(c.arena, dates);
            for (boolean remove : new boolean[] {false, true}) {
                TidalDisplacement java = new TidalDisplacement(Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, sunRatio, moonRatio, sun, moon, iers, remove);
                RustDisplacement.solid(ctx, bodies, Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, sunRatio, moonRatio, remove, m, epochs, n, p, out, 3);
                c.compare("solid tides" + (remove ? " without the permanent deformation" : ""), n * m, out, i -> row(java.displacement(elements.get(i / n), itrf, points[i % n])));
                // with other masses and another radius
                SplittableRandom r = Seeds.random(7);
                for (int k = 0; k < 6; k++) {
                    double radius = 6.3e6 + 1e5 * r.nextDouble(), ofSun = sunRatio * (0.5 + r.nextDouble()), ofMoon = moonRatio * (0.5 + r.nextDouble());
                    TidalDisplacement other = new TidalDisplacement(radius, ofSun, ofMoon, sun, moon, iers, remove);
                    RustDisplacement.solid(ctx, bodies, radius, ofSun, ofMoon, remove, m / 10, epochs, n, p, out, 3);
                    c.compare("solid tides with other masses", n * m / 10, out, i -> row(other.displacement(elements.get(i / n), itrf, points[i % n])));
                }
                if (!remove) continue;
                // a day of consecutive dates; Orekit has its usual frame, which interpolates, unlike the one for exact results
                Frame usual = FramesFactory.getITRF(iers, true);
                List<AbsoluteDate> day = new ArrayList<>();
                for (int i = 0; i < m; i++) day.add(new AbsoluteDate(2020, 1, 1, utc).shiftedBy(170 * i));
                MemorySegment inDay = RustTles.epochs(c.arena, day);
                EnvironmentCheck.speed("solid tides, 40 stations at each date", n * m, () -> {
                    for (int i = 0; i < m; i++) {
                        BodiesElements e = arguments.evaluateAll(day.get(i));
                        for (int k = 0; k < n; k++) java.displacement(e, usual, points[k]);
                    }
                }, () -> RustDisplacement.solid(ctx, bodies, Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, sunRatio, moonRatio, remove, m, inDay, n, p, out, 1));
            }

            for (String name : new String[] {"hardisp.blq", "complete-format.blq"}) {
                var coefficients = new OceanLoadingCoefficientsBlqParser().parse(new DataSource(blq.resolve(name).toFile()));
                try (var rust = new RustDisplacement.Ocean(blq.resolve(name))) {
                    int k = rust.size();
                    boolean same = k == coefficients.size();
                    for (int i = 0; same && i < k; i++) same = rust.name(i).equals(coefficients.get(i).getSiteName()) && rust.site(i).equals(coefficients.get(i).getSiteLocation());
                    c.expect("reads the " + k + " sites of " + name + " like Orekit", same);
                    OceanLoading[] java = coefficients.stream().map(s -> new OceanLoading(earth, s)).toArray(OceanLoading[]::new);
                    // the sites themselves, then places anywhere
                    Vector3D[] at = new Vector3D[2 * k];
                    for (int i = 0; i < 2 * k; i++) at[i] = i < k ? earth.transform(coefficients.get(i).getSiteLocation()) : points[i - k];
                    MemorySegment where = c.rows(2 * k, i -> row(at[i])), which = c.arena.allocate(8L * k, 4), result = c.allocate(6L * k * m);
                    for (int i = 0; i < 2 * k; i++) which.setAtIndex(JAVA_INT, i, i % k);
                    rust.displacement(ctx, earth, m, epochs, 2 * k, where, which, result, 3);
                    c.compare("ocean loading, " + name, 2 * k * m, result, i -> row(java[i % k].displacement(elements.get(i / (2 * k)), itrf, at[i % (2 * k)])));
                    if (k > 2) EnvironmentCheck.speed("ocean loading, " + 2 * k + " stations at each date", 2 * k * 50, () -> {
                        for (int i = 0; i < 2 * k * 50; i++) java[i % k].displacement(elements.get(i / (2 * k)), itrf, at[i % (2 * k)]);
                    }, () -> rust.displacement(ctx, earth, 50, epochs, 2 * k, where, which, result, 1));
                }
            }
            Path made = Files.createTempFile("made", ".blq");
            try {
                madeUp(c, ctx, earth, itrf, made, dates.subList(0, 40), elements, points);
                // numbers without a place, which Orekit skips without a word
                Files.writeString(made, Files.readString(blq.resolve("hardisp.blq")) + "  1".repeat(11) + "\n");
                boolean refused = false;
                try (var o = new RustDisplacement.Ocean(made)) { } catch (IOException e) { refused = true; }
                c.expect("refuses numbers without a place", refused);
            } finally { Files.delete(made); }
            for (String name : new String[] {"corrupted.blq", "truncated.blq"}) {
                boolean java = false, rust = false;
                try { new OceanLoadingCoefficientsBlqParser().parse(new DataSource(blq.resolve(name).toFile())); } catch (OrekitException e) { java = true; }
                try (var o = new RustDisplacement.Ocean(blq.resolve(name))) { } catch (IOException e) { rust = true; }
                c.expect("refuses " + name + " like Orekit", java && rust);
            }
        }
        System.out.println(c.failures == 0 ? "ALL BIT-IDENTICAL" : c.failures + " VALUES DIFFER");
        System.exit(c.failures == 0 ? 0 : 1);
    }
}
