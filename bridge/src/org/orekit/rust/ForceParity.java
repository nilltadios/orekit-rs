package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.inertia.InertialForces;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.EventDetectionSettings;
import org.orekit.rust.RustForces.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares the less common forces with Orekit, one at a time and in numerical propagation, bit for bit. */
public final class ForceParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING, REFERENCE = 4.56e-6 * 149597870000.0 * 149597870000.0;
    static final int SAMPLES = 12;
    static AbsoluteDate DATE;
    static long failures = 0;

    static CelestialBody sun, moon;
    static OneAxisEllipsoid earth;

    static void report(String name, long bad, long n, String more) {
        failures += bad;
        System.out.printf("%-4s %s: %,d of %,d values differ%s%n", bad == 0 ? "PASS" : "FAIL", name, bad, n, more);
    }

    static double uniform(SplittableRandom r, double a, double b) { return a + (b - a) * r.nextDouble(); }

    /** One force for both sides. */
    record Both(Force rust, ForceModel java) { }

    record Crafts(Craft rust, RadiationSensitive java) { }

    static Crafts craft(SplittableRandom r) {
        double area = uniform(r, 0.1, 30), a = r.nextDouble(), b = r.nextDouble();
        return switch (r.nextInt(3)) {
            case 0 -> new Crafts(Craft.sphere(area, 1 + a), new IsotropicRadiationSingleCoefficient(area, 1 + a));
            case 1 -> new Crafts(Craft.classical(area, a, b * (1 - a)), new IsotropicRadiationClassicalConvention(area, a, b * (1 - a)));
            default -> new Crafts(Craft.cnes95(area, a, b), new IsotropicRadiationCNES95Convention(area, a, b));
        };
    }

    /** The kinds of force below. */
    static final List<String> KINDS = List.of("Lense-Thirring", "de Sitter", "J2 only", "inertial forces", "sunlight with other bodies", "sunlight with the Moon's ellipsoid",
        "sunlight with a cone", "sunlight with a cylinder", "light from the Earth", "ECOM2");

    static Both draw(String kind, SplittableRandom r) {
        Crafts craft = craft(r);
        var settings = r.nextBoolean() ? null : new EventDetectionSettings(uniform(r, 20, 90), FastMath.pow(10, uniform(r, -9, -4)), 100);
        return switch (kind) {
            case "Lense-Thirring" -> new Both(Force.lenseThirring(Constants.EIGEN5C_EARTH_MU), new LenseThirringRelativity(Constants.EIGEN5C_EARTH_MU, earth.getBodyFrame()));
            case "de Sitter" -> new Both(Force.deSitter(sun.getGM()), new DeSitterRelativity(CelestialBodyFactory.getEarth(), sun));
            case "J2 only" -> {
                double j2 = uniform(r, 1.0e-3, 1.2e-3);
                yield new Both(Force.j2(Constants.EIGEN5C_EARTH_MU, RADIUS, j2), new J2OnlyPerturbation(Constants.EIGEN5C_EARTH_MU, RADIUS, j2, earth.getBodyFrame()));
            }
            case "inertial forces" -> new Both(Force.inertial(), new InertialForces(FramesFactory.getICRF()));
            case "sunlight with other bodies", "sunlight with the Moon's ellipsoid" -> {
                // sometimes a large or tiny Earth, and other bodies in any number
                double radius = r.nextInt(4) == 0 ? uniform(r, 1e5, 2e7) : RADIUS, dRef = r.nextBoolean() ? 149597870000.0 : 1.4e11, pRef = r.nextBoolean() ? 4.56e-6 : 4.5e-6;
                var body = new OneAxisEllipsoid(radius, FLATTENING, earth.getBodyFrame());
                var java = settings == null ? new SolarRadiationPressure(dRef, pRef, sun, body, craft.java) : new SolarRadiationPressure(dRef, pRef, sun, body, craft.java, settings);
                List<Hiding> all = new ArrayList<>(List.of(Hiding.earth(radius, FLATTENING)));
                if (kind.endsWith("ellipsoid")) {
                    double size = uniform(r, 1.7e6, 1e7);
                    java.addOccultingBody(new OneAxisEllipsoid(size, 0.0012, moon.getBodyOrientedFrame()));
                    all.add(Hiding.moon(size, 0.0012));
                } else for (int n = r.nextInt(3); n > 0; n--) {
                    boolean near = r.nextInt(4) > 0;
                    double size = near ? uniform(r, 1.7e6, 1e8) : uniform(r, 6e6, 1e10);
                    java.addOccultingBody(near ? moon : CelestialBodyFactory.getVenus(), size);
                    all.add(Hiding.sphere(near ? RustEphemeris.Body.MOON : RustEphemeris.Body.VENUS, size));
                }
                yield new Both(Force.light(pRef * dRef * dRef, Shadow.limbs(all), search(settings, Search.LIMBS), craft.rust), java);
            }
            case "sunlight with a cone" -> {
                double size = r.nextInt(3) == 0 ? uniform(r, 1e6, 3e9) : Constants.SUN_RADIUS;
                yield new Both(Force.light(REFERENCE, Shadow.cone(size, RADIUS), search(settings, Search.CONE), craft.rust), new RadiationPressureModel(settings == null
                    ? new ConicallyShadowedLightFluxModel(size, sun, RADIUS) : new ConicallyShadowedLightFluxModel(REFERENCE, size, sun, RADIUS, settings), craft.java));
            }
            case "sunlight with a cylinder" -> new Both(Force.light(REFERENCE, Shadow.cylinder(RADIUS), search(settings, Search.CYLINDER), craft.rust), new RadiationPressureModel(settings == null
                ? new CylindricallyShadowedLightFluxModel(sun, RADIUS) : new CylindricallyShadowedLightFluxModel(REFERENCE, sun, RADIUS, settings), craft.java));
            case "light from the Earth" -> {
                double resolution = r.nextInt(8) == 0 ? 7 : FastMath.toRadians(uniform(r, 10, 40));
                yield new Both(Force.rediffused(craft.rust, RADIUS, resolution, new AbsoluteDate(1981, 12, 22, TimeScalesFactory.getUTC())),
                    new KnockeRediffusedForceModel(sun, craft.java, RADIUS, resolution));
            }
            case "ECOM2" -> {
                int nD = r.nextInt(4), nB = r.nextInt(4);
                double[] c = r.doubles(2 * (nD + nB) + 3, -1e-7, 1e-7).toArray();
                var java = new ECOM2(nD, nB, 0, sun, RADIUS);
                for (int i = 0; i < c.length; i++) java.getParametersDrivers().get(i).setValue(c[i]);
                yield new Both(Force.ecom2(nD, nB, c, RADIUS), java);
            }
            default -> throw new IllegalArgumentException(kind);
        };
    }

    static Search search(EventDetectionSettings s, Search usual) {
        return s == null ? usual : new Search(s.getMaxCheckInterval().currentInterval(null, true), s.getThreshold());
    }

    /** Orbits, and places where the Earth hides the Sun in part, near the axis of its shadow or on the day side. */
    static CartesianOrbit state(SplittableRandom r, int i) {
        AbsoluteDate date = DATE.shiftedBy(uniform(r, -80, 80) * 86400);
        CartesianOrbit o = PropagationParity.orbit(r, date, Constants.EIGEN5C_EARTH_MU);
        if (i % 4 == 0) return o;
        Vector3D s = sun.getPosition(date, GCRF), axis = s.normalize(), aside = new Vector3D(1, axis.orthogonal(), uniform(r, -2, 2), Vector3D.crossProduct(axis, axis.orthogonal())).normalize();
        double behind = i % 4 == 1 ? uniform(r, 0, 1e7) : i % 4 == 2 ? FastMath.pow(10, uniform(r, 6, 9.5)) : -uniform(r, 0, 1e7);
        // the edges of umbra and penumbra
        double inner = RADIUS - behind * (Constants.SUN_RADIUS - RADIUS) / s.getNorm(), outer = RADIUS + behind * (Constants.SUN_RADIUS + RADIUS) / s.getNorm();
        double off = i % 3 == 0 ? uniform(r, 0, 1.2 * outer) : uniform(r, inner - 3e4, outer + 3e4);
        Vector3D p = new Vector3D(-behind, axis, off, aside);
        return p.getNorm() < 6.3e6 ? o : new CartesianOrbit(new PVCoordinates(p, o.getVelocity()), GCRF, date, o.getMu());
    }

    static double[] values(Orbit o, double mass) { double[] v = Arrays.copyOf(PropagationParity.values(o.getPVCoordinates()), 7); v[6] = mass; return v; }

    static long differences(Vector3D want, Vector3D got) {
        double[] a = want.toArray(), b = got.toArray();
        return IntStream.range(0, 3).filter(j -> !MathParity.same(a[j], b[j])).count();
    }

    /** Not a number where Orekit refuses, inside a body or for two bodies at one place. */
    static Vector3D acceleration(ForceModel force, SpacecraftState s) {
        try { return force.acceleration(s, force.getParameters()); } catch (OrekitException | MathRuntimeException e) { return Vector3D.NaN; }
    }

    /** Each force alone. */
    static void accelerations(RustContext ctx, RustPropagation.Settings settings, int forces, int states) {
        for (String kind : KINDS) {
            int n = kind.equals("light from the Earth") ? states / 10 : states;
            SplittableRandom seeds = new SplittableRandom(KINDS.indexOf(kind));
            long[] bad = new long[3];
            seeds.longs(forces).parallel().forEach(seed -> {
                SplittableRandom r = new SplittableRandom(seed);
                Both both = draw(kind, r);
                List<CartesianOrbit> orbits = IntStream.range(0, n).mapToObj(i -> state(r, i)).toList();
                double mass = uniform(r, 1, 5000);
                Vector3D[][] got = RustForces.accelerations(ctx, settings, List.of(both.rust), orbits.stream().map(Orbit::getDate).toList(), orbits.stream().map(o -> values(o, mass)).toArray(double[][]::new));
                long wrong = 0, zero = 0, none = 0;
                for (int i = 0; i < n; i++) {
                    Vector3D want = acceleration(both.java, new SpacecraftState(orbits.get(i)).withMass(mass));
                    long d = differences(want, got[i][0]);
                    if (d > 0 && wrong == 0) synchronized (bad) { if (bad[0] == 0) System.out.println("     want " + want + " got " + got[i][0]); }
                    wrong += d;
                    if (want.getNorm() == 0) zero++; else if (want.isNaN()) none++;
                }
                synchronized (bad) { bad[0] += wrong; bad[1] += zero; bad[2] += none; }
            });
            report("acceleration, " + kind, bad[0], 3L * n * forces, String.format(" (%,d are zero, %,d not a number)", bad[1], bad[2]));
        }
    }

    /** A satellite that sees the Sun partly behind both the Earth and another body, whose size is chosen for that. */
    static void overlaps(RustContext ctx, RustPropagation.Settings settings, int n) {
        SplittableRandom r = new SplittableRandom(3);
        long bad = 0, both = 0;
        for (int i = 0; i < n; i++) {
            CartesianOrbit o = state(r, 4 * i + 1);
            Vector3D p = o.getPosition(), s = sun.getPosition(o.getDate(), GCRF).subtract(p), m = moon.getPosition(o.getDate(), GCRF).subtract(p);
            double angle = Vector3D.angle(s, m) + uniform(r, -1.2, 1.2) * Constants.SUN_RADIUS / s.getNorm();
            if (angle > 1.4) continue;
            double size = m.getNorm() * FastMath.sin(angle);
            var java = new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(1, 1));
            java.addOccultingBody(moon, size);
            Force rust = Force.light(REFERENCE, Shadow.limbs(List.of(Hiding.earth(RADIUS, FLATTENING), Hiding.sphere(RustEphemeris.Body.MOON, size))), Search.LIMBS, Craft.sphere(1, 1));
            SpacecraftState state = new SpacecraftState(o).withMass(1);
            Vector3D want = acceleration(java, state);
            bad += differences(want, RustForces.accelerations(ctx, settings, List.of(rust), List.of(o.getDate()), new double[][] {values(o, 1)})[0][0]);
            double lit = Double.isNaN(want.getX()) ? 0 : java.getLightingRatio(state);
            if (lit > 0 && lit != 1) both++;
        }
        report("sunlight past two bodies at once", bad, 3L * n, String.format(" (%,d states see a part of the Sun)", both));
    }

    static void turning(RustContext ctx, int n) {
        SplittableRandom r = new SplittableRandom(4);
        Frame body = earth.getBodyFrame();
        var java = new InertialForces(GCRF);
        List<AbsoluteDate> dates = new ArrayList<>();
        double[][] states = new double[n][];
        Vector3D[] want = new Vector3D[n];
        for (int i = 0; i < n; i++) {
            CartesianOrbit o = PropagationParity.orbit(r, DATE.shiftedBy(uniform(r, -80, 80) * 86400), Constants.EIGEN5C_EARTH_MU);
            var pv = GCRF.getTransformTo(body, o.getDate()).transformPVCoordinates(o.getPVCoordinates());
            dates.add(o.getDate());
            states[i] = PropagationParity.values(pv);
            want[i] = java.acceleration(new SpacecraftState(new AbsolutePVCoordinates(body, o.getDate(), pv)), new double[0]);
        }
        Vector3D[] got = RustForces.inertial(ctx, dates, states);
        report("inertial forces in the Earth-fixed frame", IntStream.range(0, n).mapToLong(i -> differences(want[i], got[i])).sum(), 3L * n, "");
    }

    static void propagation(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, OrbitParamsType set, PositionAngleType angle, int cases) {
        long[] seeds = new SplittableRandom(10 + set.ordinal()).longs(cases).toArray();
        long[] bad = new long[3];
        IntStream.range(0, cases).parallel().forEach(i -> {
            SplittableRandom r = new SplittableRandom(seeds[i]);
            AbsoluteDate start = DATE.shiftedBy(r.nextDouble() * 1e6);
            CartesianOrbit o = PropagationParity.orbit(r, start, field.getMu());
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            double length = (i % 3 == 0 ? -1 : 1) * uniform(r, 1000, 6e4);
            AbsoluteDate end = start.shiftedBy(length);
            // one kind after the other, and others with it; half of the satellites also have the usual forces
            List<String> kinds = new ArrayList<>(List.of(KINDS.get(i % KINDS.size())));
            for (int n = r.nextInt(3); n > 0; n--) kinds.add(r.nextInt(kinds.size() + 1), KINDS.get(r.nextInt(KINDS.size())));
            List<Both> forces = kinds.stream().map(k -> draw(k, r)).toList();
            boolean usual = r.nextBoolean();
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, usual ? 1 + 20 * r.nextDouble() : 0, 1.3, 0, 0);
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(end);

            var p = PropagationParity.java(o, tol, usual ? earth.getBodyFrame() : null, field);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            if (usual) p.addForceModel(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
            for (Both b : forces) p.addForceModel(b.java);
            double[][] want = new double[SAMPLES + 1][];
            EphemerisGenerator generator = p.getEphemerisGenerator();
            String reason = "";
            try {
                want[SAMPLES] = ManeuverParity.result(p.propagate(end));
                var ephemeris = generator.getGeneratedEphemeris();
                for (int k = 0; k < SAMPLES; k++) want[k] = ManeuverParity.result(ephemeris.propagate(dates.get(k)));
            } catch (RuntimeException e) { reason = " (" + e.getMessage() + ")"; for (int k = 0; k <= SAMPLES; k++) want[k] = ElementsParity.nan(7); }
            var settings = settings(planets, usual ? gravity : null, field.getMu()).integrating(set, angle, false);
            var got = RustForces.run(ctx, settings, List.of(job), List.of(List.of()), List.of(forces.stream().map(Both::rust).toList()), dates);
            synchronized (bad) {
                long before = bad[0];
                for (int k = 0; k <= SAMPLES; k++) for (int j = 0; j < 7; j++) if (!MathParity.same(want[k][j], k == SAMPLES ? got.last()[0][j] : got.sampled()[0][k][j])) bad[0]++;
                if (bad[0] > before && bad[1]++ < 3) System.out.printf("     case %d, %s: %.3f s, want %s%s got %s%n", i, kinds, length, Arrays.toString(want[SAMPLES]), reason, Arrays.toString(got.last()[0]));
                if (Double.isNaN(want[SAMPLES][0])) bad[2]++;
            }
        });
        report(String.format("%s with %s angle, %d satellites", set, angle, cases), bad[0], 7L * (SAMPLES + 1) * cases, String.format(" (%d fail in Orekit)", bad[2]));
    }

    static RustPropagation.Settings settings(RustEphemeris planets, RustGravity gravity, double mu) {
        return new RustPropagation.Settings(gravity, planets, Set.of(), false, null, 4, mu, RADIUS, FLATTENING, 0.001, 1000, false, 1);
    }

    public static void main(String[] args) throws Throwable {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        Path data = Setup.orekitData();
        DATE = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        sun = CelestialBodyFactory.getSun();
        moon = CelestialBodyFactory.getMoon();
        earth = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, DATE);
        try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(field, DATE);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN, RustEphemeris.Body.MOON, RustEphemeris.Body.VENUS), DATE.shiftedBy(-90 * 86400), DATE.shiftedBy(90 * 86400))) {
            var settings = settings(planets, null, field.getMu());
            accelerations(ctx, settings, cases / 5, 400);
            overlaps(ctx, settings, 20 * cases);
            turning(ctx, 4000);
            propagation(ctx, planets, field, gravity, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, cases);
            propagation(ctx, planets, field, gravity, OrbitParamsType.EQUINOCTIAL, PositionAngleType.ECCENTRIC, cases);
            propagation(ctx, planets, field, gravity, OrbitParamsType.CIRCULAR, PositionAngleType.MEAN, cases / 2);
            propagation(ctx, planets, field, gravity, OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE, cases / 2);
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
