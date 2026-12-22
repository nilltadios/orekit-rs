package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.*;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.models.earth.displacement.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares the displacement of stations by solid tides and ocean loading with Orekit, bit for bit; then their speed. */
public final class DisplacementParity {
    static double[] row(Vector3D v) { return v.toArray(); }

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
        double sunRatio = Constants.JPL_SSD_SUN_EARTH_PLUS_MOON_MASS_RATIO, moonRatio = Constants.JPL_SSD_EARTH_MOON_MASS_RATIO;

        int n = 40, m = 500;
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
            for (String name : new String[] {"corrupted.blq", "truncated.blq"}) {
                boolean java = false, rust = false;
                try { new OceanLoadingCoefficientsBlqParser().parse(new DataSource(blq.resolve(name).toFile())); } catch (OrekitException e) { java = true; }
                try (var o = new RustDisplacement.Ocean(blq.resolve(name))) { } catch (IllegalArgumentException e) { rust = true; }
                c.expect("refuses " + name + " like Orekit", java && rust);
            }
        }
        c.finish();
    }
}
