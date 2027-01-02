package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.forces.gravity.potential.GravityFieldFactory;
import org.orekit.frames.*;
import org.orekit.models.earth.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares air density with derivatives by all models, the velocity of the air, and points and lines over the geoid with Orekit bit for bit, for all types of numbers. Then the speed.
 * Arguments: [cases for each type].
 */
public final class FieldEnvironmentParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_environment_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle ALL = Native.bind("orekit_rs_field_environment",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final double AE = DensityGradientParity.AE, F = DensityGradientParity.F;
    private static final String[] MODELS = {"JB2006", "JB2008", "DTM2000", "Harris-Priester", "exponential", "NRLMSISE-00"};
    /** Where a model changes its formulas (km). */
    private static final double[] JACCHIA = {90, 100, 105, 120, 125, 200, 240, 300, 500, 600, 800, 1000, 1500, 2000};
    private static final double[][] STEPS = {JACCHIA, JACCHIA, {120, 200, 500}, {100, 120, 130, 140, 150, 180, 200, 300, 400, 500, 600, 700, 800, 900, 1000}, {0, 42},
        {0, 10, 15, 20, 32.5, 45, 55, 62.5, 72.5, 90, 100, 110, 120, 123.435, 160, 200, 240, 250, 300, 320, 450, 500}};

    private static UTCScale utc;
    private static Frame body;
    private static OneAxisEllipsoid earth;
    private static CelestialBody sun;
    private static NRLMSISE00 msis;
    private static Geoid geoid;

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** What the date is shifted by, a position, a place, a modified Julian day with the longitude and latitude of the Sun, an hour angle, two points of a line and one close to it; the model and whether the
     * positions are in GCRF; a day of the year, the indices of JB2008, the settings of a model, and the magnetic indices of DTM2000. */
    record Case(double[] x, AbsoluteDate date, int model, boolean inertial, int day, double[] indices, double[] settings, double[] kp) {
        double[] dtm() { return new double[] {indices[0], indices[1], kp[0], kp[1]}; }
        Atmosphere atmosphere(AbsoluteDate at) {
            var given = new AirDensityParity.Given(Map.of(at, model == 2 ? dtm() : indices));
            return switch (model) {
                case 0 -> new JB2006(given, sun, earth, utc);
                case 1 -> new JB2008(given, sun, earth, utc);
                case 2 -> new DTM2000(given, sun, earth, utc);
                case 3 -> new HarrisPriester(sun, earth, settings[0]);
                case 4 -> new SimpleExponentialAtmosphere(earth, settings[0], settings[1], settings[2]);
                default -> msis;
            };
        }
    }

    static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Case a) {
        Numbers<T> in = new Numbers<>(kind, a.x);
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, in.next());
        FieldVector3D<T> p = in.vector();
        FieldGeodeticPoint<T> place = FieldEarthCases.point(in);
        T mjd = in.next(), longitude = in.next(), latitude = in.next(), angle = in.next();
        FieldVector3D<T> first = in.vector(), second = in.vector(), close = in.vector();
        Frame frame = a.inertial ? FramesFactory.getGCRF() : body;
        double[] k = a.indices;
        Atmosphere atmosphere = a.atmosphere(date.toAbsoluteDate());
        Results<T> r = new Results<>(kind);
        FieldEarthCases.perhaps(r, 1, () -> r.put(atmosphere.getDensity(date, p, frame)));
        FieldEarthCases.perhaps(r, 1, () -> r.put(new JB2008(null, sun, earth, utc).getDensity(mjd, longitude, latitude, place.getLongitude(), place.getLatitude(), place.getAltitude(),
            k[0], k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8])));
        FieldEarthCases.perhaps(r, 1, () -> r.put(new DTM2000(null, sun, earth, utc).getDensity(a.day, place.getAltitude(), place.getLongitude(), place.getLatitude(), angle, k[0], k[1], a.kp[0], a.kp[1])));
        r.vector(atmosphere.getVelocity(date, p, frame));
        point(r, geoid.transform(p, frame, date));
        r.vector(geoid.transform(place));
        FieldEarthCases.perhaps(r, 3, () -> {
            var over = geoid.getIntersectionPoint(new FieldLine<>(first, second, 0), close, frame, date);
            if (over == null) throw new MathIllegalStateException(LocalizedCoreFormats.CONVERGENCE_FAILED);
            point(r, over);
        });
        return r.row(count(1));
    }

    private static <T extends CalculusFieldElement<T>> void point(Results<T> r, FieldGeodeticPoint<T> p) { r.put(p.getLatitude()); r.put(p.getLongitude()); r.put(p.getAltitude()); }

    private static double[][] rust(RustContext context, RustEphemeris bodies, RustWeather weather, RustGeoid over, FieldKind<?> kind, List<Case> all) {
        int n = all.size(), size = 16 + 14 * 8;
        return FieldEarthCases.run(n, count(1) * kind.size, (arena, out) -> {
            MemorySegment skies = arena.allocate((long) size * n, 8), x = FieldEarthCases.rows(arena, all.stream().map(Case::x).toList()), dates = FieldEarthCases.dates(arena, all.stream().map(Case::date).toList());
            for (int i = 0; i < n; i++) {
                Case a = all.get(i);
                MemorySegment sky = skies.asSlice((long) size * i, size);
                sky.set(JAVA_INT, 0, a.model);
                sky.set(JAVA_INT, 4, a.inertial ? 1 : 0);
                sky.set(JAVA_LONG, 8, a.day);
                MemorySegment.copy(a.indices, 0, sky, JAVA_DOUBLE, 16, 9);
                MemorySegment.copy(a.settings, 0, sky, JAVA_DOUBLE, 16 + 72, 3);
                MemorySegment.copy(a.kp, 0, sky, JAVA_DOUBLE, 16 + 96, 2);
            }
            try { RustTroposphere.status((int) ALL.invokeExact(context.handle, bodies.handle, weather.handle, over.handle(), kind.code, (long) n, x, dates, skies, AE, F, out)); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    /** So many numbers up or down. */
    private static double near(double x, int ulps) { return x + ulps * FastMath.ulp(x); }

    private static List<Case> cases(FieldEarthCases p, FieldKind<?> kind, int n, AbsoluteDate last) {
        EnvironmentCheck c = p.c;
        SplittableRandom r = p.r;
        GeodeticPoint[] points = c.points(n, 0, 1.1e6), others = c.points(n, -400, 9000);
        List<AbsoluteDate> dates = c.dates(n, 1996, 2027, utc);
        AbsoluteDate noon = new AbsoluteDate(2003, 6, 21, 12, 0, 0, utc);
        Vector3D bright = sun.getPosition(noon, body);
        List<Case> all = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            int model = r.nextInt(MODELS.length);
            boolean inertial = r.nextBoolean(), low = model == 5;
            double[] steps = STEPS[model];
            double h = switch (r.nextInt(5)) {
                case 0 -> 1e3 * steps[r.nextInt(steps.length)] + r.nextInt(-3, 4) * 1e-9;
                case 1 -> low ? c.uniform(-200, 130e3) : c.uniform(88e3, 130e3);
                case 2 -> !low ? c.uniform(1e6, 3e6) : r.nextBoolean() ? c.uniform(0, 32e3) : c.uniform(60e3, 520e3);
                case 3 -> c.uniform(120e3, 700e3);
                default -> points[i].getAltitude();
            };
            GeodeticPoint at = new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), h);
            double shift = r.nextInt(3) == 0 ? 0 : c.uniform(-100, 100);
            AbsoluteDate date = dates.get(i);
            // up to the end of the predicted weather and beyond, and before the first
            if (low && r.nextInt(12) == 0) date = r.nextBoolean() ? last.shiftedBy(c.uniform(-2, 2) * 86400) : new AbsoluteDate(r.nextInt(1950, 1960), 7, 1, utc);
            if (r.nextInt(40) == 0) {
                // right under the bulge or the Sun, or opposite
                double lag = r.nextBoolean() ? 0 : FastMath.toRadians(30), side = r.nextBoolean() ? 1 : -1;
                date = noon;
                shift = 0;
                at = new GeodeticPoint(side * bright.getDelta(), bright.getAlpha() + lag + (side < 0 ? FastMath.PI : 0), h);
            }
            Vector3D q = earth.transform(at);
            if (model == 3 && r.nextInt(20) == 0) {
                // on the other side of the Earth than the bulge, so exactly that the cosine is -1 in some cases
                date = noon;
                shift = 0;
                Vector3D d = bright.normalize();
                double cos = FastMath.cos(FastMath.toRadians(30)), sin = FastMath.sin(FastMath.toRadians(30));
                q = new Vector3D(d.getX() * cos - d.getY() * sin, d.getX() * sin + d.getY() * cos, d.getZ()).normalize().scalarMultiply(-6378137 - h);
            }
            if (r.nextInt(80) == 0) q = new Vector3D(0, 0, FastMath.copySign(earth.getC() + h, q.getZ()));
            // exactly where the lower atmosphere of NRLMSISE-00 ends, which only happens over a pole
            if (low && r.nextInt(8) == 0) {
                q = new Vector3D(0, 0, earth.getC() + 72500);
                for (int k = 0; k < 20 && earth.transform(q, body, date).getAltitude() / 1000 != 72.5; k++) q = new Vector3D(0, 0, FastMath.nextUp(q.getZ()));
            }
            Transform up = body.getTransformTo(FramesFactory.getGCRF(), date.shiftedBy(shift));
            if (inertial) q = up.transformPosition(q);
            double[] x = new double[count(0) * kind.size];
            p.put(kind, x, 0, 1, shift);
            p.put(kind, x, 1, r.nextInt(4) == 0 ? 1e5 : 10, q.toArray());
            GeodeticPoint place = r.nextInt(3) == 0 ? others[i] : new GeodeticPoint(others[i].getLatitude(), others[i].getLongitude(), r.nextInt(3) == 0 ? near(1e3 * JACCHIA[r.nextInt(JACCHIA.length)], r.nextInt(-2, 6)) : c.uniform(85e3, 2.5e6));
            p.put(kind, x, 4, 1, place.getLatitude(), place.getLongitude());
            p.put(kind, x, 6, 1e3, place.getAltitude());
            p.put(kind, x, 7, 1, r.nextInt(6) == 0 ? r.nextInt(48000, 62000) : c.uniform(48000, 62000), c.uniform(-FastMath.PI, FastMath.PI), c.uniform(-0.41, 0.41), c.uniform(0, 2 * FastMath.PI));
            // from space to a point on the ground, or past the Earth, close to the entry, to the exit or far away
            Vector3D from = earth.transform(new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), c.uniform(2e4, 2e6))), to = earth.transform(others[i]);
            Vector3D target = switch (r.nextInt(4)) {
                case 0 -> from.add(from.orthogonal().scalarMultiply(1e6));
                case 1 -> new Vector3D(1, from, 1e6, new Vector3D(c.uniform(-1, 1), c.uniform(-1, 1), c.uniform(-1, 1)));
                default -> to;
            };
            Vector3D near = switch (r.nextInt(3)) { case 0 -> from; case 1 -> to; default -> from.scalarMultiply(c.uniform(-1.5, 1.5)); };
            double[] line = new double[9];
            Vector3D[] three = {from, target, near};
            for (int j = 0; j < 3; j++) System.arraycopy((inertial ? up.transformPosition(three[j]) : three[j]).toArray(), 0, line, 3 * j, 3);
            p.put(kind, x, 11, 10, line);
            double base = r.nextInt(4) == 0 ? c.uniform(65, 75) : r.nextInt(3) == 0 ? c.uniform(230, 350) : c.uniform(70, 260);
            double[] indices = r.doubles(9, base - 20, base + 20).toArray();
            indices[8] = switch (r.nextInt(3)) { case 0 -> c.uniform(50, 400); case 1 -> 0; default -> c.uniform(0, 30); };
            double[] settings = model == 3 ? new double[] {r.nextInt(3) == 0 ? 2 : c.uniform(2, 6), 0, 0} : new double[] {c.uniform(1e-4, 1e-3), 42000, c.uniform(5e3, 9e4)};
            all.add(new Case(x, date, model, inertial, r.nextInt(1, 367), indices, settings, new double[] {r.nextInt(5) == 0 ? 0 : c.uniform(0, 9), r.nextInt(5) == 0 ? 9 : c.uniform(0, 9)}));
        }
        return all;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        Path data = Setup.orekitData();
        utc = TimeScalesFactory.getUTC();
        body = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        earth = new OneAxisEllipsoid(AE, F, body);
        sun = CelestialBodyFactory.getSun();
        var known = new CssiSpaceWeatherData(new DataSource(Setup.weather(data).toFile()), utc);
        msis = new NRLMSISE00(known, sun, earth);
        var field = GravityFieldFactory.getConstantNormalizedProvider(12, 12, AbsoluteDate.J2000_EPOCH);
        var reference = ReferenceEllipsoid.getWgs84(body);
        geoid = new Geoid(field, reference);
        FieldEarthCases p = new FieldEarthCases(143);
        AbsoluteDate from = new AbsoluteDate(1990, 2, 1, utc), to = new AbsoluteDate(2060, 1, 1, utc);
        try (RustContext context = new RustContext(data); RustWeather weather = new RustWeather(context, Setup.weather(data)); RustGeoid over = new RustGeoid(RustGravity.copy(field, AbsoluteDate.J2000_EPOCH), reference);
             RustEphemeris bodies = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), from, to)) {
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) {
                List<Case> cases = cases(p, kind, n, known.getMaxDate());
                for (int m = 0; m < MODELS.length; m++) {
                    int model = m;
                    List<Case> some = cases.stream().filter(a -> a.model == model).toList();
                    p.c.expect(MODELS[m] + " occurs", !some.isEmpty());
                    p.compare(MODELS[m], kind, some, a -> rust(context, bodies, weather, over, kind, a), a -> orekit(kind, a));
                }
            }
        }
        p.c.finish();
    }
}
