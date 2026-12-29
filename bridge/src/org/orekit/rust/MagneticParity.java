package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.data.*;
import org.orekit.errors.OrekitException;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.models.*;
import org.orekit.models.earth.*;
import org.orekit.time.AbsoluteDate;

/** Compares the magnetic field, the geoid and atmospheric refraction with Orekit, bit for bit; then their speed. */
public final class MagneticParity {
    static double[] row(GeoMagneticElements e) {
        var b = e.getFieldVector();
        return new double[] {b.getX(), b.getY(), b.getZ(), e.getInclination(), e.getDeclination(), e.getTotalIntensity(), e.getHorizontalIntensity()};
    }

    interface Source { GeoMagneticField in(double year); }

    /** A file with one model in the original format of WMM, or with several others, some for the same year; changes are given for all terms, also where they do not count. */
    static String madeUp(SplittableRandom r, boolean original) {
        StringBuilder text = new StringBuilder();
        double epoch = r.nextInt(1890, 2110) + (r.nextBoolean() ? 0 : 0.01 * r.nextInt(100));
        for (int k = original ? 1 : r.nextInt(1, 6); k > 0; k--) {
            int degree = original ? 12 : r.nextInt(1, r.nextInt(5) == 0 ? 40 : 16), changing = original ? 12 : r.nextInt(3) == 0 ? 0 : r.nextInt(degree + 1), year = List.of(1900, 2000, 2015, 2016, 2100).get(r.nextInt(5));
            if (original) {
                int month = r.nextInt(1, 13), day = r.nextInt(1, 29);
                epoch = year + (r.nextBoolean() ? 0 : -0.5);
                text.append(String.format("    %.1f            WMM-X        %02d/%02d/%d%n", epoch, month, day, year));
            } else text.append(String.format("   X%d  %.2f %d %d  0 %.2f %.2f    -1.0 600.0         X%d   0%n", k, epoch, degree, changing, epoch + 0.25 * r.nextInt(-3, 3), epoch + r.nextInt(1, 12), k));
            for (int n = 1; n <= degree; n++) for (int m = 0; m <= n; m++) text.append(String.format(" %2d %2d %9.2f %9.2f %8.2f %8.2f", n, m, r.nextDouble(-3e4, 3e4) / n, m == 0 ? 0 : r.nextDouble(-6e3, 6e3) / n,
                r.nextDouble(-90, 90), m == 0 ? 0 : r.nextDouble(-90, 90))).append(original ? "\n" : "                       X" + k + "  1\n");
            if (original) text.append(("9".repeat(48) + "\n").repeat(2));
            epoch += r.nextInt(3) == 0 ? 0 : 0.5 * r.nextInt(1, 14);
        }
        return text.toString();
    }

    static void madeUp(EnvironmentCheck c, GeodeticPoint[] points, MemorySegment p) throws Exception {
        SplittableRandom r = Seeds.random(12);
        int m = 30, refused = 0;
        List<double[]> want = new ArrayList<>(), got = new ArrayList<>();
        boolean same = true;
        MemorySegment out = c.allocate(7L * m);
        Path file = Files.createTempFile("made", ".COF");
        try {
            for (int k = 0; k < 400; k++) {
                byte[] text = madeUp(r, k % 2 == 0).getBytes(StandardCharsets.UTF_8);
                DataProvidersManager one = new DataProvidersManager();
                one.addProvider((supported, visitor, manager) -> {
                    try { visitor.loadData(new ByteArrayInputStream(text), "WMM.COF"); } catch (IOException | java.text.ParseException e) { throw new IllegalStateException(e); }
                    return true;
                });
                var lazy = new LazyLoadedGeoMagneticFields(one);
                // at the limits of each model and next to them
                List<Double> years = new ArrayList<>();
                for (GeoMagneticField f : new GeoMagneticModelParser().parse(new DataSource("WMM.COF", () -> new ByteArrayInputStream(text))))
                    for (double y : new double[] {f.getEpoch(), f.validFrom(), f.validTo()}) years.addAll(List.of(y, Math.nextUp(y), Math.nextDown(y), y + r.nextDouble(-3, 3)));
                Files.write(file, text);
                try (var models = new RustMagneticField.Models(file)) {
                    for (double year : years) {
                        GeoMagneticField java = null;
                        RustMagneticField rust = null;
                        try { java = lazy.getWMM(year); } catch (OrekitException e) { refused++; }
                        try { rust = models.in(year); } catch (IllegalArgumentException e) { }
                        same &= (java == null) == (rust == null);
                        if (rust != null) rust.at(m, p, out, 1);
                        for (int i = 0; i < m && java != null && rust != null; i++) {
                            want.add(row(java.calculateField(points[i].getLatitude(), points[i].getLongitude(), points[i].getAltitude())));
                            got.add(out.asSlice(56L * i, 56).toArray(ValueLayout.JAVA_DOUBLE));
                        }
                        if (rust != null) rust.close();
                    }
                }
            }
        } finally { Files.delete(file); }
        c.expect("made-up models: refuses the same " + refused + " years", same && refused > 0);
        c.compare("magnetic field from made-up models", want.size(), c.rows(want.size(), got::get), want::get);
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData(), earth = Path.of(System.getProperty("orekit.repo"), "src/test/resources/earth");
        EnvironmentCheck c = new EnvironmentCheck(33);
        int scale = args.length > 0 ? Integer.parseInt(args[0]) : 1, n = 20_000 * scale;
        GeodeticPoint[] points = c.points(n, -1000, 6e5);
        MemorySegment p = c.segment(points), out = c.allocate(7L * n);

        DataProvidersManager files = new DataProvidersManager();
        files.addProvider(new DirectoryCrawler(earth.toFile()));
        var lazy = new LazyLoadedGeoMagneticFields(files);
        var original = new GeoMagneticModelParser().parse(new DataSource(earth.resolve("WMM2015.COF").toFile())).get(0);
        Map<String, Source> sources = new LinkedHashMap<>();
        sources.put("IGRF.COF", lazy::getIGRF);
        sources.put("WMM.COF", lazy::getWMM);
        sources.put("WMM2015.COF", year -> { if (year < original.getEpoch()) throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.SIMPLE_MESSAGE, "early"); return original.getEpoch() < year ? original.transformModel(year) : original; });
        int m = 1500 * scale;
        for (var source : sources.entrySet()) try (var models = new RustMagneticField.Models(earth.resolve(source.getKey()))) {
            List<Double> years = new ArrayList<>(List.of(1899.99, 1900.0, 1905.0, 1944.999, 1995.0, 1997.5, 2000.0, 2004.9999, 2010.0, 2014.75, 2014.9, 2015.0, 2015.0001, 2017.37, 2019.999, 2020.0, 2020.01, 2035.0));
            for (int i = 0; i < 20; i++) years.add(c.uniform(1895, 2025));
            int refused = 0;
            double[][] want = new double[years.size() * m][];
            MemorySegment all = c.allocate(7L * want.length);
            boolean same = true;
            for (int y = 0; y < years.size(); y++) {
                GeoMagneticField java = null;
                RustMagneticField rust = null;
                try { java = source.getValue().in(years.get(y)); } catch (OrekitException e) { refused++; }
                try { rust = models.in(years.get(y)); } catch (IllegalArgumentException e) { }
                if ((java == null) != (rust == null)) { same = false; System.out.println("  " + years.get(y) + (java == null ? " is refused only by Orekit" : " is refused only by Rust")); }
                if (rust != null) { rust.at(m, p, out, 3); MemorySegment.copy(out, 0, all, 56L * m * y, 56L * m); rust.close(); }
                for (int i = 0; i < m; i++) {
                    want[m * y + i] = java == null || rust == null ? new double[7] : row(java.calculateField(points[i].getLatitude(), points[i].getLongitude(), points[i].getAltitude()));
                }
            }
            c.expect(source.getKey() + " refuses the same " + refused + " of " + years.size() + " years", same);
            c.compare("magnetic field from " + source.getKey(), want.length, all, i -> want[i]);
        }
        madeUp(c, points, p);
        try (var models = new RustMagneticField.Models(earth.resolve("IGRF.COF")); var rust = models.in(2017.4)) {
            GeoMagneticField java = lazy.getIGRF(2017.4);
            EnvironmentCheck.speed("magnetic field, degree 13", n, () -> {
                double sum = 0;
                for (GeodeticPoint q : points) sum += java.calculateField(q.getLatitude(), q.getLongitude(), q.getAltitude()).getTotalIntensity();
                if (sum == 0) throw new IllegalStateException();
            }, () -> rust.at(n, p, out, 1));
        }

        Frame itrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        int[][] sizes = {{0, 0}, {2, 0}, {8, 8}, {20, 5}, {60, 60}, {120, 120}};
        ReferenceEllipsoid[] references = {ReferenceEllipsoid.getWgs84(itrf), ReferenceEllipsoid.getGrs80(itrf), ReferenceEllipsoid.getIers2010(itrf)};
        for (int i = 0; i < sizes.length; i++) {
            int count = i < 4 ? n : 2000 * scale;
            var reference = references[i % 3];
            var field = GravityFieldFactory.getConstantNormalizedProvider(sizes[i][0], sizes[i][1], AbsoluteDate.J2000_EPOCH);
            Geoid java = new Geoid(field, reference);
            try (var rust = new RustGeoid(RustGravity.copy(field, AbsoluteDate.J2000_EPOCH), reference)) {
                rust.undulation(count, p, out, 3);
                // at the exact poles, where the longitude is lost, Orekit's result may be NaN
                c.compare("geoid of degree " + sizes[i][0] + ", order " + sizes[i][1], count, out, k -> new double[] {java.getUndulation(points[k].getLatitude(), points[k].getLongitude(), AbsoluteDate.J2000_EPOCH)});
                double[][] items = new double[count][];
                for (int k = 0; k < count; k++) {
                    // from space to a point on the ground, or past the Earth, close to the entry, to the exit or far away
                    Vector3D from = reference.transform(new GeodeticPoint(points[k].getLatitude(), points[k].getLongitude(), c.uniform(-400, 2e6))), to = reference.transform(new GeodeticPoint(c.uniform(-1.57, 1.57), c.uniform(-3.14, 3.14), c.uniform(-400, 9000)));
                    Vector3D target = switch (k % 4) { case 0 -> from.add(from.orthogonal().scalarMultiply(1e6)); case 1 -> from.add(new Vector3D(c.uniform(-1e6, 1e6), c.uniform(-1e6, 1e6), c.uniform(-1e6, 1e6))); default -> to; };
                    Vector3D near = switch (k % 3) { case 0 -> from; case 1 -> to; default -> from.scalarMultiply(c.uniform(-1.5, 1.5)); };
                    double[] x = {from.getX(), from.getY(), from.getZ(), points[k].getLatitude(), points[k].getLongitude(), points[k].getAltitude(), 0, 0, 0, 0, 0, 0, 0, 0, 0};
                    for (int j = 0; j < 3; j++) System.arraycopy(new Vector3D[] {from, target, near}[j].toArray(), 0, x, 6 + 3 * j, 3);
                    items[k] = x;
                }
                MemorySegment over = c.allocate(12L * count);
                rust.points(count, c.rows(count, k -> items[k]), over, 3);
                AbsoluteDate now = AbsoluteDate.J2000_EPOCH;
                c.compare("points and lines over the geoid of degree " + sizes[i][0], count, over, k -> {
                    double[] x = items[k];
                    Vector3D q = new Vector3D(x[0], x[1], x[2]);
                    GeodeticPoint high = java.transform(q, itrf, now), met = java.getIntersectionPoint(new org.hipparchus.geometry.euclidean.threed.Line(new Vector3D(x[6], x[7], x[8]), new Vector3D(x[9], x[10], x[11]), 0), new Vector3D(x[12], x[13], x[14]), itrf, now);
                    Vector3D place = java.transform(new GeodeticPoint(x[3], x[4], x[5])), below = java.projectToGround(q, now, itrf);
                    return new double[] {high.getLatitude(), high.getLongitude(), high.getAltitude(), place.getX(), place.getY(), place.getZ(), below.getX(), below.getY(), below.getZ(),
                        met == null ? Double.NaN : met.getLatitude(), met == null ? Double.NaN : met.getLongitude(), met == null ? Double.NaN : met.getAltitude()};
                });
                if (sizes[i][0] == 60) EnvironmentCheck.speed("geoid, degree 60", 500, () -> {
                    double sum = 0;
                    for (int k = 0; k < 500; k++) sum += java.getUndulation(points[k].getLatitude(), points[k].getLongitude(), AbsoluteDate.J2000_EPOCH);
                    if (sum == 0) throw new IllegalStateException();
                }, () -> rust.undulation(500, p, out, 1));
            }
        }

        double[] elevations = c.elevations(n);
        double[] ends = {-2, 89.89, 0, 90, -90, -6, 45, -5.11};
        for (int i = 0; i < n; i++) if (i % 3 == 0) elevations[i] = i % 9 == 0 ? FastMath.toRadians(ends[c.random.nextInt(ends.length)]) + c.random.nextInt(-1, 2) * 1e-16 : c.uniform(-1.6, 1.6);
        MemorySegment e = c.rows(n, i -> new double[] {elevations[i]});
        for (int k = 0; k < 6; k++) {
            double pressure = k == 0 ? 101000 : c.uniform(5e4, 1.1e5), temperature = k == 0 ? 283 : c.uniform(230, 320);
            var java = new EarthStandardAtmosphereRefraction(pressure, temperature);
            RustTroposphere.refraction(pressure, temperature, n, e, out);
            c.compare("refraction of light", n, out, i -> new double[] {java.getRefraction(elevations[i])});
        }
        // the lowest elevation of the radio formula is found by a search, which every altitude takes differently, at 5497 m with a step at the edge
        int altitudes = 400 * scale, each = 50;
        double[] h = new double[altitudes];
        MemorySegment radio = c.allocate((long) altitudes * each);
        AtmosphericRefractionModel[] models = new AtmosphericRefractionModel[altitudes];
        var lowest = ITURP834AtmosphericRefraction.class.getDeclaredField("elev_star");
        lowest.setAccessible(true);
        for (int k = 0; k < altitudes; k++) {
            h[k] = k < 6 ? new double[] {0, 1e-3, 100, 3000, 9000, 5497}[k] : c.uniform(-400, 9000);
            models[k] = new ITURP834AtmosphericRefraction(h[k]);
            // at the lowest elevation and close to it
            for (int i = 0; i < 9; i++) e.setAtIndex(ValueLayout.JAVA_DOUBLE, k * each + i, elevations[k * each + i] = lowest.getDouble(models[k]) + new double[] {0, 1e-17, -1e-17, 1e-9, -1e-9, 1e-7, -1e-7, 1e-4, -1e-4}[i]);
            RustTroposphere.radioRefraction(h[k], each, e.asSlice(8L * each * k), radio.asSlice(8L * each * k));
        }
        c.compare("refraction of radio waves", altitudes * each, radio, i -> new double[] {models[i / each].getRefraction(elevations[i])});
        c.finish();
    }
}
