package org.orekit.rust;

import java.lang.foreign.MemorySegment;
import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.IntStream;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
import org.orekit.time.*;
import org.orekit.utils.Constants;

/** Compares air density with derivatives by position and date with Orekit, bit for bit; then the speed. */
public final class DensityGradientParity {
    static final double AE = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, F = Constants.WGS84_EARTH_FLATTENING;
    static final int N = 4;

    /** Where and when: value and derivatives of each coordinate, and derivatives of the date. */
    record Input(AbsoluteDate date, double[] slopes, double[][] p) {
        FieldAbsoluteDate<Gradient> when() { return new FieldAbsoluteDate<>(GradientField.getField(N), date).shiftedBy(new Gradient(0.0, slopes)); }
        FieldVector3D<Gradient> where() {
            Gradient[] g = new Gradient[3];
            for (int i = 0; i < 3; i++) g[i] = new Gradient(p[i][0], Arrays.copyOfRange(p[i], 1, N + 1));
            return new FieldVector3D<>(g);
        }
        double[] position() { return IntStream.range(0, 3).mapToObj(i -> p[i]).flatMapToDouble(Arrays::stream).toArray(); }
    }

    /** What the Rust side reads. */
    record Batch(List<Input> inputs, RustDensityGradient.Places places) { }

    static double[] slopes(EnvironmentCheck c, double size) {
        double[] d = new double[N];
        for (int i = 0; i < N; i++) d[i] = c.random.nextInt(6) == 0 ? 0 : c.uniform(-size, size);
        return d;
    }

    static Batch batch(EnvironmentCheck c, List<AbsoluteDate> dates, GeodeticPoint[] points, OneAxisEllipsoid earth, Frame gcrf, boolean inertial) {
        List<Input> inputs = new ArrayList<>();
        int n = points.length;
        for (int i = 0; i < n; i++) {
            Vector3D q = earth.transform(points[i]);
            if (inertial) q = earth.getBodyFrame().getStaticTransformTo(gcrf, dates.get(i)).transformPosition(q);
            double[][] p = new double[3][N + 1];
            // exactly on the axis
            if (i % 89 == 0) q = new Vector3D(0, 0, FastMath.copySign(earth.getB() + points[i].getAltitude(), q.getZ()));
            double[] v = q.toArray(), when;
            // by position and date, by random variables, or not by the date
            boolean plain = i % 3 == 0;
            for (int j = 0; j < 3; j++) {
                p[j][0] = v[j];
                if (plain) p[j][j + 1] = 1; else System.arraycopy(slopes(c, 10), 0, p[j], 1, N);
            }
            when = plain ? new double[] {0, 0, 0, 1} : i % 3 == 1 ? slopes(c, 1e-2) : new double[N];
            inputs.add(new Input(dates.get(i), when, p));
        }
        return new Batch(inputs, new RustDensityGradient.Places(AE, F, inertial, n, RustTles.epochs(c.arena, dates), c.rows(n, i -> inputs.get(i).slopes()), c.rows(n, i -> inputs.get(i).position())));
    }

    static double[] java(Atmosphere model, Input x, Frame frame) {
        return AirDensityParity.orNaN(N + 1, () -> {
            Gradient rho = model.getDensity(x.when(), x.where(), frame);
            double[] all = Arrays.copyOf(new double[] {rho.getValue()}, N + 1);
            System.arraycopy(rho.getGradient(), 0, all, 1, N);
            return all;
        });
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? 40 * Integer.parseInt(args[0]) : 16_000;
        Path data = Setup.orekitData();
        Frame gcrf = FramesFactory.getGCRF(), body = new Frame(gcrf, new ExactEarth(false), "exact ITRF");
        OneAxisEllipsoid earth = new OneAxisEllipsoid(AE, F, body);
        UTCScale utc = TimeScalesFactory.getUTC();
        var sun = CelestialBodyFactory.getSun();
        EnvironmentCheck c = new EnvironmentCheck(77);
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, utc), to = new AbsoluteDate(2028, 1, 1, utc);
        try (RustContext context = new RustContext(data); RustWeather weather = new RustWeather(context, Setup.weather(data));
             RustEphemeris bodies = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), from, to)) {
            // where a model changes its formulas (km)
            Map<String, double[]> steps = Map.of(
                "NRLMSISE-00", new double[] {0, 10, 15, 20, 32.5, 45, 55, 62.5, 72.5, 90, 100, 110, 120, 123.435, 160, 200, 240, 250, 300, 320, 450, 500},
                "Harris-Priester", new double[] {100, 120, 130, 140, 150, 180, 200, 300, 400, 500, 600, 700, 800, 900, 1000},
                "DTM2000", new double[] {120, 200, 500}, "exponential", new double[] {0, 42});
            double[] jacchia = {90, 100, 105, 120, 125, 200, 240, 300, 500, 600, 800, 1000, 1500, 2000};
            var cssi = new CssiSpaceWeatherData(new DataSource(Setup.weather(data).toFile()), utc);
            MemorySegment out = c.allocate((N + 1L) * n);
            for (String name : List.of("JB2006", "JB2008", "DTM2000", "Harris-Priester", "exponential", "NRLMSISE-00")) for (boolean inertial : new boolean[] {false, true}) {
                boolean msis = name.startsWith("N");
                double[] limits = steps.getOrDefault(name, jacchia);
                GeodeticPoint[] points = c.points(n, 0, 1.1e6);
                List<AbsoluteDate> dates = c.dates(n, 1996, 2027, utc);
                AbsoluteDate noon = new AbsoluteDate(2003, 6, 21, 12, 0, 0, utc);
                Vector3D bright = sun.getPosition(noon, body);
                for (int i = 0; i < n; i++) {
                    double h = switch (i % 5) {
                        case 0 -> 1e3 * limits[c.random.nextInt(limits.length)] + c.random.nextInt(-3, 4) * 1e-9;
                        case 1 -> msis ? c.uniform(-200, 130e3) : c.uniform(88e3, 130e3);
                        case 2 -> msis ? c.uniform(60e3, 520e3) : c.uniform(1e6, 3e6);
                        case 3 -> c.uniform(120e3, 700e3);
                        default -> points[i].getAltitude();
                    };
                    points[i] = new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), h);
                    // up to 2060 for NRLMSISE-00, to use the long-term predictions as well
                    if (msis && i % 6 == 0) dates.set(i, from.shiftedBy(c.uniform(0, 65 * 365.25 * 86400)));
                    if (msis && i % 101 == 1) dates.set(i, cssi.getMaxDate().shiftedBy(c.uniform(-2, 2) * 86400));
                    if (i % 97 == 0) {
                        // right under the bulge or the Sun, or opposite
                        double lag = i % 2 == 0 ? 0 : FastMath.toRadians(30), side = i % 4 < 2 ? 1 : -1;
                        dates.set(i, noon);
                        points[i] = new GeodeticPoint(side * bright.getDelta(), bright.getAlpha() + lag + (side < 0 ? FastMath.PI : 0), h);
                    }
                }
                Batch b = batch(c, dates, points, earth, gcrf, inertial);
                List<Input> x = b.inputs();
                Map<AbsoluteDate, double[]> indices = new HashMap<>();
                for (int i = 0; i < n; i++) {
                    double base = i % 4 == 0 ? c.uniform(65, 75) : i % 4 == 1 ? c.uniform(230, 350) : c.uniform(70, 260);
                    double[] given = c.random.doubles(9, base - 20, base + 20).toArray();
                    given[8] = i % 3 == 0 ? c.uniform(50, 400) : i % 3 == 1 ? 0 : c.uniform(0, 30);
                    if (name.equals("DTM2000")) given = new double[] {given[0], given[1], i % 5 == 0 ? 0 : c.uniform(0, 9), i % 5 == 1 ? 9 : c.uniform(0, 9)};
                    indices.putIfAbsent(dates.get(i), given);
                }
                var given = new AirDensityParity.Given(indices);
                MemorySegment known = c.rows(n, i -> indices.get(dates.get(i)));
                double exponent = inertial ? 2 : 4.5;
                Atmosphere java = switch (name) {
                    case "JB2006" -> new JB2006(given, sun, earth, utc);
                    case "JB2008" -> new JB2008(given, sun, earth, utc);
                    case "DTM2000" -> new DTM2000(given, sun, earth, utc);
                    case "Harris-Priester" -> new HarrisPriester(sun, earth, exponent);
                    case "exponential" -> new SimpleExponentialAtmosphere(earth, 0.0004, 42000, 7500);
                    default -> new NRLMSISE00(cssi, sun, earth);
                };
                BiConsumer<Batch, MemorySegment> rust = (at, to5) -> {
                    int threads = at == b ? 3 : 1;
                    MemorySegment one = at == b ? known : c.rows(at.inputs().size(), i -> indices.get(at.inputs().get(i).date()));
                    switch (name) {
                        case "Harris-Priester" -> RustDensityGradient.harrisPriester(context, bodies, exponent, at.places(), to5, threads);
                        case "exponential" -> RustDensityGradient.exponential(context, 0.0004, 42000, 7500, at.places(), to5, threads);
                        case "NRLMSISE-00" -> RustDensityGradient.nrlmsise00(context, weather, at.places(), to5, threads);
                        default -> RustDensityGradient.density(context, bodies, RustAirDensity.Model.valueOf(name), at.places(), one, to5, threads);
                    }
                };
                rust.accept(b, out);
                Frame frame = inertial ? gcrf : body;
                double[][] want = IntStream.range(0, n).parallel().mapToObj(i -> java(java, x.get(i), frame)).toArray(double[][]::new);
                c.compare(name + (inertial ? ", positions in GCRF" : ", Earth-fixed positions"), n, out, i -> want[i]);
                System.out.printf("     %d of them without density%n", Arrays.stream(want).filter(w -> Double.isNaN(w[0])).count());
                if (inertial || args.length > 0) continue;

                // one date and some places, as the frame is not what is measured
                int k = 1000;
                GeodeticPoint[] some = new GeodeticPoint[k];
                for (int i = 0; i < k; i++) some[i] = new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), 4.5e5);
                Batch same = batch(c, Collections.nCopies(k, dates.get(7)), some, earth, gcrf, false);
                List<FieldAbsoluteDate<Gradient>> when = same.inputs().stream().map(Input::when).toList();
                List<FieldVector3D<Gradient>> where = same.inputs().stream().map(Input::where).toList();
                EnvironmentCheck.speed(name + " at 450 km", k, () -> {
                    double sum = 0;
                    for (int i = 0; i < k; i++) sum += java.getDensity(when.get(i), where.get(i), body).getValue();
                    if (sum == -1) throw new IllegalStateException();
                }, () -> rust.accept(same, out));
            }
        }
        System.out.println(c.failures == 0 ? "ALL BIT-IDENTICAL" : c.failures + " VALUES DIFFER");
        System.exit(c.failures == 0 ? 0 : 1);
    }
}
