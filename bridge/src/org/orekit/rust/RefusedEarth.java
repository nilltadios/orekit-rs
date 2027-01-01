package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.BiConsumer;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.data.DataContext;
import org.orekit.frames.*;
import org.orekit.models.earth.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.time.*;
import org.orekit.time.clocks.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/** The parts of {@link RefusalsParity} about clocks, the shape of the Earth, its air and magnetic field, and the places of bodies. */
final class RefusedEarth {
    private static final AbsoluteDate DATE = AbsoluteDate.J2000_EPOCH;
    private static final Frame FRAME = FramesFactory.getGCRF();
    private static final Binary64Field FIELD = Binary64Field.getInstance();

    private RefusedEarth() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        parts.put("clocks", (p, n) -> { for (int i = 0; i < n; i++) clock(p); });
        parts.put("ellipsoids", (p, n) -> { for (int i = 0; i < n; i++) ellipsoid(p); });
        parts.put("air", (p, n) -> { for (int i = 0; i < n; i++) air(p); });
        parts.put("air at dates", (p, n) -> airAtDates(p, n / 20));
        parts.put("bodies", (p, n) -> bodies(p, n / 20));
        parts.put("magnetic field", (p, n) -> magneticField(p, n / 200));
    }

    // clocks

    /** A question, which grows with what it asks. */
    private static final class Question extends ArrayList<Object> {
        Question with(Object... more) { addAll(Arrays.asList(more)); return this; }
    }

    private static AbsoluteDate after(double seconds) { return DATE.shiftedBy(seconds); }

    /** Samples of a clock, some at the same date, some too few; what makes the model of them. */
    private static java.util.function.Supplier<ClockModel> samples(RefusalsParity.Part p, Question q) {
        int points = p.below(5), n = p.one(4) ? p.below(3) : 2 + p.below(5);
        q.with(points, n);
        List<ClockOffset> all = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            double[] x = {p.one(6) ? 20 : 10 * p.below(9), p.within(-1e-3, 1e-3), p.one(4) ? Double.NaN : p.within(-1e-6, 1e-6), p.one(3) ? Double.NaN : p.within(-1e-9, 1e-9)};
            for (double v : x) q.with(v);
            all.add(new ClockOffset(after(x[0]), x[1], x[2], x[3]));
        }
        return () -> new SampledClockModel(all, points);
    }

    private static void clock(RefusalsParity.Part p) {
        int kind = p.below(7);
        double dt = p.one(3) ? 10 * p.below(9) : p.within(-30, 120);
        AbsoluteDate at = after(dt);
        Question q = new Question().with(kind, dt);
        RefusalsParity.Try orekit;
        switch (kind) {
            case 0 -> {
                double[] terms = terms(p, p.below(6), q);
                orekit = () -> new ClockOffset(at, terms);
            }
            case 1 -> { var model = samples(p, q); orekit = () -> model.get().getOffset(at); }
            case 2 -> {
                int n = p.below(3);
                q.with(n);
                List<java.util.function.Supplier<ClockModel>> models = new ArrayList<>();
                double[] ends = new double[2 * n];
                for (int i = 0; i < n; i++) {
                    ends[2 * i] = 50 * i + 5; ends[2 * i + 1] = 50 * i + p.within(10, 50);
                    boolean sampled = p.one(3);
                    q.with(ends[2 * i], ends[2 * i + 1], sampled);
                    models.add(sampled ? samples(p, q) : () -> new ConstantClockModel(1));
                }
                orekit = () -> {
                    TimeSpanMap<ClockModel> map = new TimeSpanMap<>(null);
                    for (int i = 0; i < n; i++) map.addValidBetween(models.get(i).get(), after(ends[2 * i]), after(ends[2 * i + 1]));
                    new AggregatedClockModel(map).getOffset(at);
                };
            }
            case 3, 4 -> {
                var a = samples(p, q);
                var b = samples(p, q);
                orekit = () -> { ClockModel first = a.get(), second = b.get(); (kind == 3 ? new ClocksSum(first, second) : new ClocksDifference(first, second)).getOffset(at); };
            }
            case 5 -> {
                boolean dated = p.one(3);
                q.with(dated);
                double[] terms = terms(p, p.below(4), q);
                String name = p.one(2) ? "station" : "x-";
                q.with(name);
                orekit = () -> new PolynomialClockModel(dated ? at : null, name, terms);
            }
            default -> {
                String[] names = {"a-clock-bias", "a-clock-drift", "a-clock-acceleration", "b-clock-bias", "b-clock-drift", "a", "a-clock-3"};
                int n = p.below(5);
                q.with(n);
                ParameterDriver[] terms = new ParameterDriver[n];
                for (int i = 0; i < n; i++) {
                    String name = names[p.one(5) ? p.below(names.length) : i == 3 ? 6 : i];
                    q.with(name);
                    terms[i] = new ParameterDriver(name, 0, 1, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, TimeInterval.UNLIMITED);
                }
                orekit = () -> new PolynomialClockModel(terms);
            }
        }
        p.ask("clock", orekit, q.toArray());
    }

    private static double[] terms(RefusalsParity.Part p, int n, Question q) {
        double[] terms = new double[n];
        q.with(n);
        for (int i = 0; i < n; i++) q.with(terms[i] = p.within(-1, 1));
        return terms;
    }

    // the shape of the Earth

    private static Vector3D place(RefusalsParity.Part p, double radius) {
        if (p.one(30)) return Vector3D.ZERO;
        Vector3D x = new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5)).scalarMultiply(radius * (p.one(3) ? p.within(0.5, 1.1) : p.within(1, 5)));
        return p.one(60) ? new Vector3D(Double.NaN, 0, 0) : x;
    }

    private static FieldVector3D<Binary64> field(Vector3D v) { return new FieldVector3D<>(FIELD, v); }

    private static void ellipsoid(RefusalsParity.Part p) {
        int kind = p.below(5);
        boolean derivatives = kind < 4 && p.one(2);
        double radius = p.one(3) ? 6378137 : p.within(1e6, 7e7), flattening = p.one(3) ? 0 : p.within(0, 0.1);
        OneAxisEllipsoid earth = new OneAxisEllipsoid(radius, flattening, FRAME);
        if (kind == 4) {
            double[] x = {p.within(-1.5, 1.5), p.within(-4, 4), p.within(-1e3, 1e4), p.within(0.5, 4) * radius, p.within(0, 6), p.within(-1, 1.5)};
            p.ask("ellipsoid", () -> new TopocentricFrame(earth, new GeodeticPoint(x[0], x[1], x[2]), "x").computeLimitVisibilityPoint(x[3], x[4], x[5]), kind, 0, radius, flattening, x);
            return;
        }
        Vector3D a = place(p, radius), b = p.one(20) ? a : p.one(20) ? a.scalarMultiply(2) : place(p, radius);
        double altitude = p.one(10) ? -2 * radius : p.within(-0.1, 2) * radius;
        RefusalsParity.Try orekit = switch (kind) {
            case 0 -> derivatives ? () -> earth.pointOnLimb(field(a), field(b)) : () -> earth.pointOnLimb(a, b);
            case 1 -> derivatives ? () -> earth.getPlaneSection(field(a), field(b)) : () -> earth.getPlaneSection(a, b);
            case 2 -> derivatives ? () -> earth.lowestAltitudeIntermediate(field(a), field(b)) : () -> earth.lowestAltitudeIntermediate(a, b);
            default -> derivatives
                ? () -> earth.pointAtAltitude(new FieldLine<>(field(a), field(b), 1e-3), new Binary64(altitude), field(a), FRAME, new FieldAbsoluteDate<>(FIELD, DATE))
                : () -> earth.pointAtAltitude(new Line(a, b, 1e-3), altitude, a, FRAME, DATE);
        };
        p.ask("ellipsoid", orekit, kind, derivatives, radius, flattening, a, b, altitude);
    }

    // the air

    private static void air(RefusalsParity.Part p) {
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FRAME);
        int kind = p.below(4);
        if (kind == 0) {
            int number = p.below(30) - 3, value = p.below(3);
            p.ask("air", () -> new NRLMSISE00(null, null, earth, TimeScalesFactory.getUTC()).withSwitch(number, value), kind, number, value);
            return;
        }
        double altitude = p.one(4) ? (kind == 3 ? 9e4 : kind == 2 ? 1.2e5 : 1e5) + p.below(3) - 1 : p.within(-1e4, 2e6);
        if (kind == 1) {
            Vector3D sun = p.one(20) ? Vector3D.ZERO : new Vector3D(1.5e11, new Vector3D(p.within(-4, 4), p.within(-0.4, 0.4)));
            Vector3D x = p.one(40) ? Vector3D.ZERO : new Vector3D(altitude + 6378137 * (1 - p.below(2) * 0.002), new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5)));
            p.ask("air", () -> new HarrisPriester(null, earth).getDensity(sun, x), kind, sun, x);
            return;
        }
        double latitude = p.within(-1.5, 1.5), longitude = p.within(-3, 3);
        if (kind == 2) p.ask("air", () -> new DTM2000(null, null, earth, TimeScalesFactory.getUTC()).getDensity(100, altitude, longitude, latitude, 1, 150, 150, 2, 2), kind, latitude, longitude, altitude);
        else p.ask("air", () -> new JB2008(null, null, earth, TimeScalesFactory.getUTC()).getDensity(54_000.25, 1, 0.2, longitude, latitude, altitude, 150, 150, 150, 150, 150, 150, 150, 150, 20),
            kind, latitude, longitude, altitude);
    }

    /** The files that both read. */
    private static Object[] files() {
        Path data = Path.of(System.getProperty("orekit.data")), space = data.resolve("Space-Environment-Data");
        return new Object[] {Setup.weather(data), space.resolve("SOLFSMY.TXT"), space.resolve("DTCFILE.TXT"), Setup.ephemeris(data)};
    }

    /** A date, often at the ends of what files have: the last ones of space weather, of its indices and of the ephemeris. */
    private static AbsoluteDate date(RefusalsParity.Part p, AbsoluteDate[] ends) {
        if (p.one(3)) return new AbsoluteDate(p.below(300) + 1900, 1, 1, TimeScalesFactory.getUTC()).shiftedBy(p.within(0, 3e7));
        return ends[p.below(ends.length)].shiftedBy(switch (p.below(4)) { case 0 -> p.within(-1, 1); case 1 -> p.within(-1e5, 1e5); case 2 -> p.within(-5e6, 5e6); default -> 86400 * (p.below(61) - 30); });
    }

    private static Object[] with(Object[] first, Object... more) {
        Object[] all = Arrays.copyOf(first, first.length + more.length);
        System.arraycopy(more, 0, all, first.length, more.length);
        return all;
    }

    private static void airAtDates(RefusalsParity.Part p, int n) {
        UTCScale utc = TimeScalesFactory.getUTC();
        Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        CssiSpaceWeatherData weather = new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES);
        JB2008SpaceEnvironmentData indices = new JB2008SpaceEnvironmentData(JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_SOLFSMY, JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_DTC);
        AbsoluteDate[] ends = {weather.getMinDate(), weather.getMaxDate(), indices.getMinDate(), indices.getMaxDate(), new AbsoluteDate(1990, 1, 1, utc), new AbsoluteDate(2150, 1, 22, utc)};
        for (int i = 0; i < n; i++) {
            int kind = p.below(4);
            AbsoluteDate date = date(p, ends);
            Vector3D x = new Vector3D(6378137 + (p.one(3) ? p.within(5e4, 1.5e5) : p.within(1e5, 1e6)), new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5)));
            CelestialBody sun = fresh("SUN");
            Atmosphere model = switch (kind) { case 0 -> new HarrisPriester(sun, earth); case 1 -> new DTM2000(weather, sun, earth); case 2 -> new JB2008(indices, sun, earth); default -> new NRLMSISE00(weather, sun, earth); };
            p.ask("air", () -> model.getDensity(date, x, itrf), with(new Object[] {kind + 4, date, x}, files()));
        }
    }

    // bodies

    /** A body that was asked for one date far from the ends of the ephemeris: what Orekit says of others depends on the dates that it was asked for before. */
    private static CelestialBody fresh(String name) {
        var all = DataContext.getDefault();
        CelestialBody body = new LazyLoadedCelestialBodies(all.getDataProvidersManager(), all.getTimeScales(), FRAME).getBody(name);
        body.getPosition(DATE, FRAME);
        return body;
    }

    private static void bodies(RefusalsParity.Part p, int n) {
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate[] ends = {new AbsoluteDate(1990, 1, 1, utc), new AbsoluteDate(2150, 1, 22, utc)};
        String[] bodies = {"MERCURY", "VENUS", "EARTH_MOON", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE", "PLUTO", "MOON", "SUN"};
        for (int i = 0; i < n; i++) {
            int body = p.below(bodies.length);
            AbsoluteDate date = date(p, ends);
            CelestialBody known = fresh(body == 2 ? CelestialBodyFactory.EARTH_MOON : bodies[body]);
            p.ask("body", () -> known.getPosition(date, FRAME), with(new Object[] {body, date}, files()));
        }
    }

    // the magnetic field

    private static void magneticField(RefusalsParity.Part p, int n) {
        Path data = Path.of(System.getProperty("orekit.repo")).resolve("src/test/resources/earth");
        String[] names = {"IGRF.COF", "WMM.COF"};
        for (int i = 0; i < n; i++) {
            int kind = p.below(2);
            double year = p.one(3) ? 1895 + 5 * p.below(28) : p.within(1890, 2030);
            Path file = data.resolve(names[kind]);
            if (!java.nio.file.Files.exists(file)) throw new IllegalStateException("no file " + file);
            p.ask("magnetic field", () -> {
                var fields = new LazyLoadedGeoMagneticFields(EarthModelsParity.files(java.nio.file.Files.readAllBytes(file)));
                if (kind == 0) fields.getIGRF(year); else fields.getWMM(year);
            }, year, file);
        }
    }
}
