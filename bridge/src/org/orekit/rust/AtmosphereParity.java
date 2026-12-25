package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
import org.orekit.time.*;
import org.orekit.utils.Constants;

import static java.lang.foreign.ValueLayout.*;

/** Compares geodetic coordinates and air density with Orekit, bit for bit; then the speed of NRLMSISE-00. */
public final class AtmosphereParity {
    static long failures = 0;

    static void report(String name, long bad, long n) {
        failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, n, bad);
    }

    static Vector3D point(MemorySegment s, long i) {
        return new Vector3D(s.getAtIndex(JAVA_DOUBLE, 3 * i), s.getAtIndex(JAVA_DOUBLE, 3 * i + 1), s.getAtIndex(JAVA_DOUBLE, 3 * i + 2));
    }

    static void set(MemorySegment s, long i, Vector3D p) { MemorySegment.copy(p.toArray(), 0, s, JAVA_DOUBLE, 24 * i, 3); }

    /** NaN where Orekit refuses the altitude, as from Rust. */
    static double density(Atmosphere java, AbsoluteDate date, Vector3D p, Frame body) {
        try { return java.getDensity(date, p, body); } catch (org.orekit.errors.OrekitException e) { return Double.NaN; }
    }

    static boolean differ(double a, double b) { return Double.doubleToLongBits(a) != Double.doubleToLongBits(b); }

    public static void main(String[] args) throws Exception {
        var data = Setup.orekitData();
        double ae = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, f = Constants.WGS84_EARTH_FLATTENING;
        Frame gcrf = FramesFactory.getGCRF(), body = new Frame(gcrf, new ExactEarth(false), "exact ITRF");
        OneAxisEllipsoid earth = new OneAxisEllipsoid(ae, f, body);
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, utc), to = new AbsoluteDate(2027, 6, 1, utc);
        try (RustContext context = new RustContext(data); RustWeather weather = new RustWeather(context, Setup.weather(data));
             RustEphemeris sun = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), from, to); Arena arena = Arena.ofShared()) {
            SplittableRandom r = Seeds.random(11);
            // the argument is a number of positions, or the start of the name of the only model
            boolean number = args.length > 0 && args[0].matches("\\d+");
            int n = number ? Integer.parseInt(args[0]) : 100_000;
            String only = args.length > 0 && !number ? args[0] : "";
            MemorySegment p = arena.allocate(24L * n, 8), g = arena.allocate(24L * n, 8), back = arena.allocate(24L * n, 8), out = arena.allocate(8L * n, 8);
            for (int i = 0; i < n; i++) {
                Vector3D u = new Vector3D(2 * Math.PI * r.nextDouble(), Math.asin(2 * r.nextDouble() - 1));
                double size = switch (i % 4) { case 0 -> ae * r.nextDouble(); case 1 -> ae + 1e4 * r.nextDouble(); default -> ae + 4e7 * r.nextDouble(); };
                double tiny = Math.pow(10, -20 * r.nextDouble());
                set(p, i, i % 10 == 0 ? new Vector3D(size, 0, tiny * (r.nextDouble() - 0.5)) : i % 10 == 1 ? new Vector3D(tiny, 0, size * (r.nextBoolean() ? 1 : -1))
                    // on the antimeridian or next to it
                    : i % 10 == 2 ? new Vector3D(-size, (r.nextInt(3) - 1) * (r.nextBoolean() ? 0.0 : 1e-6 * tiny), size * (r.nextDouble() - 0.5)) : new Vector3D(size, u));
            }
            RustWeather.geodetic(ae, f, false, n, p, g);
            RustWeather.geodetic(ae, f, true, n, g, back);
            long[] bad = new long[2];
            for (int i = 0; i < n; i++) {
                GeodeticPoint q = earth.transform(point(p, i), body, from);
                Vector3D b = earth.transform(q);
                double[] want = {q.getLatitude(), q.getLongitude(), q.getAltitude()}, w = b.toArray();
                for (int j = 0; j < 3; j++) {
                    if (!MathParity.identical(want[j], g.getAtIndex(JAVA_DOUBLE, 3L * i + j))) bad[0]++;
                    if (!MathParity.identical(w[j], back.getAtIndex(JAVA_DOUBLE, 3L * i + j))) bad[1]++;
                }
            }
            report("position to latitude, longitude, altitude", bad[0], 3L * n);
            report("latitude, longitude, altitude to position", bad[1], 3L * n);

            int m = n / 5;
            for (String model : new String[] {"NRLMSISE-00, below 1000 km", "Harris-Priester, 100 to 1100 km"}) {
                // an argument leaves out the model whose name does not start with it
                if (!model.startsWith(only)) continue;
                boolean msis = model.startsWith("N");
                List<AbsoluteDate> dates = new ArrayList<>();
                // up to 2060 for NRLMSISE-00, to use the long-term predictions as well
                for (int i = 0; i < m; i++) dates.add(from.shiftedBy((msis && i % 4 == 0 ? 65 * 365.25 * 86400 : to.durationFrom(from)) * r.nextDouble()));
                // some at the start of a day or next to it
                if (msis) for (int i = 2; i < m; i += 9) dates.set(i, new AbsoluteDate(dates.get(i).getComponents(utc).getDate(), utc).shiftedBy(r.nextInt(-1, 2) * (r.nextBoolean() ? 0.5 : 1e-9)));
                for (int i = 0; i < m; i++) set(p, i, earth.transform(new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 2 * Math.PI * r.nextDouble() - Math.PI,
                    msis ? (i % 3 == 0 ? 1.4e5 : 1e6) * r.nextDouble() : 1.3e5 + 1e6 * r.nextDouble())));
                // exactly on the levels of the models and next to them
                double[] levels = {0, 10, 15, 20, 25, 30, 32.5, 42.5, 45, 55, 60, 62.5, 70, 72.5, 80, 90, 100, 110, 120, 123.4, 130, 160, 180, 200, 220, 250, 300, 400, 420, 450, 500, 780, 800, 960, 1000, 1000.1};
                for (int i = 0; i < m; i += 7) {
                    double h = 1e3 * levels[r.nextInt(msis ? 0 : 16, levels.length)] + r.nextInt(-1, 2) * 1e-9;
                    set(p, i, i % 2 == 0 ? new Vector3D(ae + h, 0, 0) : new Vector3D(0, -ae - h, 0));
                }
                // below the ground, where a trial step of a propagation can end
                if (msis) for (int i = 1; i < m; i += 11) set(p, i, new Vector3D((i % 2 == 0 ? 6.3e6 : 6.36e6) * (i % 4 < 2 ? r.nextDouble() : 1 - Math.pow(10, -6 * r.nextDouble())), new Vector3D(2 * Math.PI * r.nextDouble(), Math.asin(2 * r.nextDouble() - 1))));
                MemorySegment epochs = RustTles.epochs(arena, dates);
                if (msis) weather.density(context, ae, f, m, epochs, p, out); else RustWeather.harrisPriester(context, sun, 4, ae, f, m, epochs, p, out);
                CssiSpaceWeatherData activity = new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES);
                Atmosphere java = msis ? new NRLMSISE00(activity, CelestialBodyFactory.getSun(), earth) : new HarrisPriester(CelestialBodyFactory.getSun(), earth);
                double[] want = IntStream.range(0, m).parallel().mapToDouble(i -> density(java, dates.get(i), point(p, i), body)).toArray();
                long wrong = 0;
                double worst = 0;
                for (int i = 0; i < m; i++) if (differ(want[i], out.getAtIndex(JAVA_DOUBLE, i))) { wrong++; worst = Math.max(worst, Math.abs(out.getAtIndex(JAVA_DOUBLE, i) / want[i] - 1)); }
                report("density, " + model + (wrong == 0 ? "" : ", largest relative difference " + worst), wrong, m);
                int few = m / 5;
                if (!msis) for (double exponent : new double[] {2, 2.5, 3, 5, 6}) {
                    // the side of the Earth that is opposite to the bulge as well, two hours after the Sun
                    for (int i = 0; i < few; i += 5) {
                        Vector3D noon = CelestialBodyFactory.getSun().getPosition(dates.get(i), body), away = new Rotation(Vector3D.PLUS_K, Math.PI / 6, RotationConvention.VECTOR_OPERATOR).applyTo(noon).negate();
                        set(p, i, new Vector3D(ae + 1e5 + 9e5 * r.nextDouble(), new Vector3D(1, away.normalize(), Math.pow(10, -17 * r.nextDouble()), new Vector3D(r.nextDouble(), r.nextDouble(), r.nextDouble())).normalize()));
                    }
                    RustWeather.harrisPriester(context, sun, exponent, ae, f, few, epochs, p, out);
                    HarrisPriester other = new HarrisPriester(CelestialBodyFactory.getSun(), earth, exponent);
                    long bad2 = IntStream.range(0, few).parallel().filter(i -> differ(density(other, dates.get(i), point(p, i), body), out.getAtIndex(JAVA_DOUBLE, i))).count();
                    report("density, Harris-Priester with the exponent " + exponent, bad2, few);
                }
                if (msis && !number) {
                    // consecutive dates, as along an orbit; Orekit's own frame, which is quicker than the exact one
                    int k = 3000;
                    AbsoluteDate start = new AbsoluteDate(2024, 5, 1, utc);
                    dates.clear();
                    for (int i = 0; i < k; i++) { dates.add(start.shiftedBy(30.0 * i)); set(p, i, new Vector3D(ae + 4.5e5, new Vector3D(0.03 * i, Math.sin(0.03 * i)))); }
                    MemorySegment s = RustTles.epochs(arena, dates);
                    double[] best = {1e18, 1e18};
                    double sum = 0;
                    for (int round = 0; round < 20; round++) {
                        long t0 = System.nanoTime();
                        for (int i = 0; i < k; i++) sum += java.getDensity(dates.get(i), point(p, i), body);
                        long t1 = System.nanoTime();
                        weather.density(context, ae, f, k, s, p, out);
                        long t2 = System.nanoTime();
                        best[0] = Math.min(best[0], t1 - t0);
                        best[1] = Math.min(best[1], t2 - t1);
                    }
                    System.out.printf("NRLMSISE-00 at 450 km, one thread, per call: Orekit %.2f us, Rust %.2f us (%.1fx) %s%n", best[0] / k / 1e3, best[1] / k / 1e3, best[0] / best[1], sum > 0 ? "" : "!");
                }
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
