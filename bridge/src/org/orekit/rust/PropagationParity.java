package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.bodies.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares gravity accelerations and whole numerical propagations with Orekit, bit for bit. */
public final class PropagationParity {
    static CartesianOrbit orbit(SplittableRandom r, AbsoluteDate date, double mu) {
        double perigee = 6.378e6 + 250e3 + r.nextDouble() * (r.nextInt(3) == 0 ? 3e7 : 1e6), e = r.nextInt(3) == 0 ? r.nextDouble() * 0.7 : r.nextDouble() * 0.01;
        return new CartesianOrbit(new KeplerianOrbit(perigee / (1 - e), e, r.nextDouble() * 3.1, r.nextDouble() * 6, r.nextDouble() * 6, r.nextDouble() * 6,
            PositionAngleType.MEAN, FramesFactory.getGCRF(), date, mu));
    }

    /** Orekit's own propagator; body is the Earth-fixed frame, or null for two-body motion. */
    static NumericalPropagator java(CartesianOrbit o, double[][] tol, Frame body, NormalizedSphericalHarmonicsProvider field, ForceModel... more) {
        NumericalPropagator p = new NumericalPropagator(new DormandPrince853Integrator(0.001, 1000, tol[0], tol[1]));
        p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
        if (body != null) p.addForceModel(new HolmesFeatherstoneAttractionModel(body, field));
        for (ForceModel m : more) p.addForceModel(m);
        p.setInitialState(new SpacecraftState(o).withMass(500));
        return p;
    }

    static PVCoordinates java(CartesianOrbit o, double[][] tol, AbsoluteDate end, Frame body, NormalizedSphericalHarmonicsProvider field) {
        return java(o, tol, body, field).propagate(end).getPVCoordinates();
    }

    static double[] values(PVCoordinates pv) {
        double[] p = pv.getPosition().toArray(), v = pv.getVelocity().toArray();
        return new double[] {p[0], p[1], p[2], v[0], v[1], v[2]};
    }

    static ForceModel[] extra(double mu) {
        return new ForceModel[] {new ThirdBodyAttraction(CelestialBodyFactory.getMoon()), new ThirdBodyAttraction(CelestialBodyFactory.getSun()), new Relativity(mu)};
    }

    public static void main(String[] args) throws Throwable {
        int sats = args.length > 0 ? Integer.parseInt(args[0]) : 48, points = 4000;
        Path data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        long failures = 0;
        try (RustContext ctx = new RustContext(data); Arena arena = Arena.ofConfined()) {
            for (int[] size : new int[][] {{2, 0}, {8, 8}, {20, 10}, {50, 50}, {120, 120}, {240, 240}}) {
                var field = GravityFieldFactory.getConstantNormalizedProvider(size[0], size[1], date);
                var model = new HolmesFeatherstoneAttractionModel(FramesFactory.getGCRF(), field);
                SplittableRandom r = Seeds.random(size[0]);
                MemorySegment p = arena.allocate(JAVA_DOUBLE, 3L * points), a = arena.allocate(JAVA_DOUBLE, 3L * points);
                for (int i = 0; i < points; i++) {
                    double lat = i % 5 == 0 ? Math.PI / 2 - r.nextDouble() * 1e-3 : r.nextDouble() * Math.PI - Math.PI / 2;
                    double[] v = new Vector3D(6.4e6 + r.nextDouble() * (i % 3 == 0 ? 4e7 : 2e6), new Vector3D(r.nextDouble() * 6.28, lat)).toArray();
                    for (int j = 0; j < 3; j++) p.setAtIndex(JAVA_DOUBLE, 3L * i + j, v[j]);
                }
                long bad = 0;
                try (RustGravity g = new RustGravity(field, date)) {
                    g.acceleration(points, p, a);
                    for (int i = 0; i < points; i++) {
                        double[] want = model.gradient(date, new Vector3D(p.getAtIndex(JAVA_DOUBLE, 3L * i), p.getAtIndex(JAVA_DOUBLE, 3L * i + 1), p.getAtIndex(JAVA_DOUBLE, 3L * i + 2)), field.getMu());
                        for (int j = 0; j < 3; j++) if (!MathParity.same(want[j], a.getAtIndex(JAVA_DOUBLE, 3L * i + j))) bad++;
                    }
                }
                failures += bad;
                System.out.printf("%-4s gravity %dx%d: %,d positions, %,d values differ%n", bad == 0 ? "PASS" : "FAIL", size[0], size[1], points, bad);
            }
            Frame body = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
            RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400));
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, body);
            RustWeather weather = new RustWeather(ctx, Setup.weather(data));
            Atmosphere harris = new HarrisPriester(CelestialBodyFactory.getSun(), earth);
            Atmosphere msis = new NRLMSISE00(new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES), CelestialBodyFactory.getSun(), earth);
            for (String name : new String[] {"two-body", "gravity 8x8", "gravity 36x36", "gravity 12x12, Moon, Sun, relativity", "gravity 12x12, Moon, Sun, relativity, sunlight",
                "gravity 8x8, Harris-Priester drag", "gravity 8x8, NRLMSISE-00 drag"}) {
                int degree = name.startsWith("gravity") ? Integer.parseInt(name.replaceAll("gravity (\\d+)x.*", "$1")) : 0;
                boolean more = name.contains("Moon"), light = name.contains("sunlight"), drag = name.contains("drag");
                var field = degree == 0 ? null : GravityFieldFactory.getConstantNormalizedProvider(degree, degree, date);
                double mu = degree == 0 ? 3.986004418e14 : field.getMu();
                SplittableRandom r = Seeds.random(name.length());
                List<RustPropagation.Job> jobs = new ArrayList<>();
                List<CartesianOrbit> orbits = new ArrayList<>();
                List<List<AbsoluteDate>> dates = new ArrayList<>();
                for (int i = 0; i < sats; i++) {
                    CartesianOrbit o = orbit(r, date.shiftedBy(r.nextDouble() * 1e6), mu);
                    double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 2 == 0 ? 0.01 : 10).getTolerances(o, OrbitParamsType.CARTESIAN);
                    double days = (i % 3 == 0 ? -1 : 1) * r.nextDouble() * (degree == 0 ? 5 : 1);
                    orbits.add(o);
                    jobs.add(new RustPropagation.Job(o.getDate(), o.getPVCoordinates(), 500, tol, o.getDate().shiftedBy(days * 86400), light ? 1 + 20 * r.nextDouble() : 0, 1.3, drag ? 1 + 5 * r.nextDouble() : 0, 2.2));
                    double[] t = r.doubles(100).sorted().toArray();
                    List<AbsoluteDate> d = new ArrayList<>();
                    for (double x : t) d.add(o.getDate().shiftedBy(x * days * 86400));
                    dates.add(d);
                }
                double[][][] want = new double[sats][][];
                IntStream.range(0, sats).parallel().forEach(i -> {
                    RustPropagation.Job j = jobs.get(i);
                    NumericalPropagator p = java(orbits.get(i), j.tolerances(), degree == 0 ? null : body, field, more ? extra(mu) : new ForceModel[0]);
                    if (light) p.addForceModel(new SolarRadiationPressure(CelestialBodyFactory.getSun(), earth, new IsotropicRadiationSingleCoefficient(j.area(), j.reflection())));
                    if (drag) p.addForceModel(new DragForce(name.contains("NRLMSISE") ? msis : harris, new IsotropicDragBuilder(j.dragArea()).addDragCoeff(j.dragCoefficient()).build()));
                    EphemerisGenerator generator = p.getEphemerisGenerator();
                    PVCoordinates end = p.propagate(j.end()).getPVCoordinates();
                    var ephemeris = generator.getGeneratedEphemeris();
                    want[i] = new double[dates.get(i).size() + 1][];
                    want[i][0] = values(end);
                    for (int k = 1; k < want[i].length; k++) want[i][k] = values(ephemeris.propagate(dates.get(i).get(k - 1)).getPVCoordinates());
                });
                RustGravity g = degree == 0 ? null : new RustGravity(field, date);
                var settings = new RustPropagation.Settings(g, planets, more ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), more, name.contains("NRLMSISE") ? weather : null, 4, mu,
                    Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 1000, false, 8);
                RustPropagation.Result[] got = new RustPropagation.Result[sats];
                IntStream.range(0, sats).parallel().forEach(i -> got[i] = RustPropagation.run(ctx, settings, List.of(jobs.get(i)), dates.get(i)));
                var batch = RustPropagation.run(ctx, settings, jobs, List.of());
                if (g != null) g.close();
                long[] bad = new long[2];
                double[] worst = new double[2];
                for (int i = 0; i < sats; i++) for (int k = 0; k < want[i].length; k++) for (int j = 0; j < 6; j++) {
                    int kind = k == 0 ? 0 : 1;
                    double w = want[i][k][j], v = k == 0 ? batch.last()[i][j] : got[i].sampled()[0][k - 1][j];
                    if (!MathParity.same(w, v) || k == 0 && !MathParity.same(got[i].last()[0][j], w)) { bad[kind]++; worst[kind] = Math.max(worst[kind], Math.abs(w - v)); }
                }
                failures += bad[0] + bad[1];
                System.out.printf("%-4s %s: %d satellites forward and backward, %,d force evaluations; %,d final and %,d of %,d intermediate values differ%s%n",
                    bad[0] + bad[1] == 0 ? "PASS" : "FAIL", name, sats, batch.evaluations(), bad[0], bad[1], 600L * sats, bad[0] + bad[1] == 0 ? "" : ", worst " + Arrays.toString(worst));
            }
            planets.close();
            weather.close();
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
