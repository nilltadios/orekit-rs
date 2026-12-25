package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.*;
import org.orekit.forces.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares orbital elements, and numerical propagation that integrates them, with Orekit, bit for bit. */
public final class ElementsParity {
    static final OrbitParamsType[] SETS = {OrbitParamsType.EQUINOCTIAL, OrbitParamsType.CIRCULAR, OrbitParamsType.KEPLERIAN};
    static final double MU = Constants.EIGEN5C_EARTH_MU;
    static final AbsoluteDate DATE = AbsoluteDate.J2000_EPOCH;
    static int N = 30_000;
    static long failures = 0;

    static void report(String name, long bad, long n, String more) {
        failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ%s%n", bad == 0 ? "PASS" : "FAIL", name, n, bad, more);
    }

    static double[] nan(int n) { double[] a = new double[n]; Arrays.fill(a, Double.NaN); return a; }

    /** What Orekit gives, or NaN where it throws. */
    static double[] attempt(int n, Supplier<double[]> f) { try { return f.get(); } catch (RuntimeException e) { return nan(n); } }

    static Orbit orbit(OrbitParamsType set, double[] e, PositionAngleType type, double mu, AbsoluteDate date) {
        return set.mapArrayToOrbit(e, null, type, date, mu, FramesFactory.getGCRF());
    }

    static double[] elements(OrbitParamsType set, Orbit o, PositionAngleType type) {
        double[] e = new double[6];
        set.mapOrbitToArray(o, type, e, null);
        return e;
    }

    /** Eccentricity and inclination: ordinary, or in one of the ranges where some elements are singular. */
    static double[] shape(SplittableRandom r, int i) {
        double e = switch (i % 5) { case 0 -> i % 50 == 0 ? 0 : Math.pow(10, -14 + 11 * r.nextDouble()); case 1 -> 1 - Math.pow(10, -5 * r.nextDouble()); default -> r.nextDouble() * 0.9; };
        double inc = switch (i / 5 % 6) { case 0 -> i % 4 == 0 ? 0 : Math.pow(10, -12 + 10 * r.nextDouble()); case 1 -> i % 4 == 0 ? Math.PI : Math.PI - Math.pow(10, -12 + 10 * r.nextDouble()); default -> Math.PI * r.nextDouble(); };
        return new double[] {e, inc};
    }

    /** Six elements of a random orbit. */
    static double[] draw(OrbitParamsType set, SplittableRandom r, int i) {
        double[] s = shape(r, i);
        double a = 6.6e6 + 4e7 * r.nextDouble(), w = 7 * r.nextDouble() - 3.5, node = 7 * r.nextDouble() - 3.5, angle = 14 * r.nextDouble() - 7;
        if (i % 97 == 0) s[0] = 1 + r.nextDouble();
        double ex = s[0] * Math.cos(w), ey = s[0] * Math.sin(w), h = Math.tan(s[1] / 2);
        return switch (set) {
            case EQUINOCTIAL -> new double[] {a, ex, ey, h * Math.cos(node), h * Math.sin(node), angle};
            case CIRCULAR -> new double[] {a, ex, ey, s[1], node, angle};
            default -> new double[] {s[0] > 1 && i % 2 == 0 ? -a : a, s[0], s[1], w, node, s[0] > 1 ? angle / 5 : angle};
        };
    }

    /** x, y, z, vx, vy, vz of a random orbit, sometimes a hyperbola. */
    static double[] state(SplittableRandom r, int i) {
        double[] s = shape(r, i);
        boolean open = i % 7 == 0;
        double e = open ? 1 + Math.pow(10, -4 + 5 * r.nextDouble()) : s[0], perigee = 6.6e6 + 3e7 * r.nextDouble();
        double[] state = PropagationParity.values(new KeplerianOrbit(perigee / (1 - e), e, s[1], 7 * r.nextDouble() - 3.5, 7 * r.nextDouble() - 3.5,
            open ? 0.95 * Math.acos(-1 / e) * (2 * r.nextDouble() - 1) : 14 * r.nextDouble() - 7, PositionAngleType.TRUE, FramesFactory.getGCRF(), DATE, MU).getPVCoordinates());
        // exactly in the equator
        if (i / 5 % 6 < 2 && i % 8 == 0) state[2] = state[5] = 0;
        return state;
    }

    static PVCoordinates pv(double[] s) { return new PVCoordinates(new Vector3D(s[0], s[1], s[2]), new Vector3D(s[3], s[4], s[5])); }

    /** Runs one comparison: rows of inputs, the Rust call on all of them and what Orekit gives for one. */
    static void compare(String name, double[][] in, int width, BiConsumer<MemorySegment, MemorySegment> rust, UnaryOperator<double[]> java) {
        try (Arena arena = Arena.ofShared()) {
            int k = in[0].length;
            MemorySegment x = arena.allocate(8L * k * N, 8), y = arena.allocate(8L * width * N, 8);
            for (int i = 0; i < N; i++) MemorySegment.copy(in[i], 0, x, JAVA_DOUBLE, 8L * k * i, k);
            rust.accept(x, y);
            long[] counts = new long[2];
            IntStream.range(0, N).parallel().mapToObj(i -> {
                double[] want = attempt(width, () -> java.apply(in[i]));
                long bad = 0, none = 0;
                for (int j = 0; j < width; j++) {
                    if (!MathParity.same(want[j], y.getAtIndex(JAVA_DOUBLE, (long) width * i + j))) bad++;
                    if (Double.isNaN(want[j])) none++;
                }
                return new long[] {bad, none};
            }).toList().forEach(c -> { counts[0] += c[0]; counts[1] += c[1]; });
            report(name, counts[0], (long) width * N, String.format(" (%,d are NaN or refused by Orekit)", counts[1]));
        }
    }

    static double[] jacobian(Orbit o, PositionAngleType type) {
        double[][] rows = new double[6][6];
        o.getJacobianWrtCartesian(type, rows);
        return Arrays.stream(rows).flatMapToDouble(Arrays::stream).toArray();
    }

    static double[][] rows(IntFunction<double[]> f) { return IntStream.range(0, N).mapToObj(f).toArray(double[][]::new); }

    static void conversions() {
        SplittableRandom r = Seeds.random(11);
        double[][] states = rows(i -> state(r, i));
        double[][] moves = rows(i -> { double[] s = Arrays.copyOf(states[i], 7); s[6] = i % 100 == 0 ? 0 : (i % 3 == 0 ? 1 : i % 3 == 1 ? 1e3 : 1e6) * (2 * r.nextDouble() - 1); return s; });
        compare("position and velocity shifted", moves, 12, (x, y) -> RustElements.shift(OrbitParamsType.CARTESIAN, MU, PositionAngleType.TRUE, N, x, y), s -> {
            double[] out = Arrays.copyOf(PropagationParity.values(new CartesianOrbit(pv(s), FramesFactory.getGCRF(), DATE, MU).shiftedBy(s[6]).getPVCoordinates()), 12);
            System.arraycopy(out, 0, out, 6, 6);
            return out;
        });
        for (OrbitParamsType set : SETS) {
            double[][] elements = rows(i -> draw(set, r, i));
            if (set != OrbitParamsType.KEPLERIAN) {
                double[][] angles = rows(i -> new double[] {elements[i][1], elements[i][2], elements[i][5]});
                for (PositionAngleType from : PositionAngleType.values()) for (PositionAngleType to : PositionAngleType.values())
                    compare(set + " angle, " + from + " to " + to, angles, 1, (x, y) -> RustElements.angle(set, from, to, N, x, y), e -> new double[] {set == OrbitParamsType.CIRCULAR
                        ? CircularLatitudeArgumentUtility.convertAlpha(from, e[2], e[0], e[1], to) : EquinoctialLongitudeArgumentUtility.convertL(from, e[2], e[0], e[1], to)});
            }
            double[][] shifts = rows(i -> { double[] s = Arrays.copyOf(elements[i], 7); s[6] = i % 100 == 0 ? 0 : (i % 3 == 0 ? 1 : 1e5) * (2 * r.nextDouble() - 1); return s; });
            for (PositionAngleType type : PositionAngleType.values()) {
                String name = set + " with " + type + " angle, ";
                compare(name + "to states", elements, 6, (x, y) -> RustElements.states(set, MU, type, N, x, y),
                    e -> PropagationParity.values(orbit(set, e, type, MU, DATE).getPVCoordinates()));
                compare(name + "from states", states, 6, (x, y) -> RustElements.elements(set, MU, type, N, x, y), s -> elements(set, switch (set) {
                    case EQUINOCTIAL -> new EquinoctialOrbit(pv(s), FramesFactory.getGCRF(), DATE, MU);
                    case CIRCULAR -> new CircularOrbit(pv(s), FramesFactory.getGCRF(), DATE, MU);
                    default -> new KeplerianOrbit(pv(s), FramesFactory.getGCRF(), DATE, MU);
                }, type));
                compare(name + "from Cartesian orbits", states, 6, (x, y) -> RustElements.elementsOfOrbit(set, MU, type, N, x, y),
                    s -> elements(set, new CartesianOrbit(pv(s), FramesFactory.getGCRF(), DATE, MU), type));
                compare(name + "partial derivatives", elements, 36, (x, y) -> RustElements.jacobian(set, false, MU, type, N, x, y), e -> jacobian(orbit(set, e, type, MU, DATE), type));
                compare(name + "partial derivatives from Cartesian orbits", states, 36, (x, y) -> RustElements.jacobian(set, true, MU, type, N, x, y),
                    s -> jacobian(set.convertType(new CartesianOrbit(pv(s), FramesFactory.getGCRF(), DATE, MU)), type));
                compare(name + "shifted", shifts, 12, (x, y) -> RustElements.shift(set, MU, type, N, x, y), e -> {
                    Orbit o = orbit(set, e, type, MU, DATE).shiftedBy(e[6]);
                    double[] out = Arrays.copyOf(elements(set, o, type), 12);
                    System.arraycopy(PropagationParity.values(o.getPVCoordinates()), 0, out, 6, 6);
                    return out;
                });
            }
        }
    }

    /** The forces and bodies shared by all propagations. */
    record World(RustContext ctx, RustEphemeris planets, Frame body, OneAxisEllipsoid earth, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, Atmosphere air) { }

    static double[] result(OrbitParamsType set, PositionAngleType angle, boolean raw, SpacecraftState s) {
        return raw ? elements(set, s.getOrbit(), angle) : PropagationParity.values(s.getPVCoordinates());
    }

    /**
     * Propagates in one set of variables. Half of the satellites start from a Cartesian orbit and are compared as
     * Cartesian states, the others start from the elements integrated and are compared as such.
     */
    static void propagation(World w, OrbitParamsType set, PositionAngleType angle, boolean forces, int sats) {
        double mu = w.field.getMu();
        SplittableRandom r = Seeds.random(set.ordinal() * 10 + angle.ordinal());
        List<RustPropagation.Job> jobs = new ArrayList<>();
        List<Orbit> orbits = new ArrayList<>();
        List<List<AbsoluteDate>> dates = new ArrayList<>();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        for (int i = 0; i < sats; i++) {
            boolean open = set == OrbitParamsType.KEPLERIAN && i % 8 == 7;
            AbsoluteDate start = date.shiftedBy(r.nextDouble() * 1e6);
            Orbit o = PropagationParity.orbit(r, start, mu);
            if (open) o = new CartesianOrbit(new KeplerianOrbit(-1e7, 1.7 + r.nextDouble(), 0.2 + 2 * r.nextDouble(), r.nextDouble(), r.nextDouble(), r.nextDouble() - 0.5, PositionAngleType.TRUE, FramesFactory.getGCRF(), start, mu));
            if (i % 2 == 1) o = orbit(set, elements(set, o, angle), angle, mu, start);
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            double days = (i % 3 == 0 ? -1 : 1) * r.nextDouble() * (forces ? 0.6 : 5);
            orbits.add(o);
            jobs.add(new RustPropagation.Job(start, i % 2 == 1 ? RustPropagation.pack(elements(set, o, angle)) : o.getPVCoordinates(), 500, tol, start.shiftedBy(days * 86400),
                forces ? 1 + 20 * r.nextDouble() : 0, 1.3, forces && !open ? 1 + 5 * r.nextDouble() : 0, 2.2));
            dates.add(r.doubles(50).sorted().mapToObj(x -> start.shiftedBy(x * days * 86400)).toList());
        }
        Map<String, Integer> reasons = new java.util.concurrent.ConcurrentSkipListMap<>();
        double[][][] want = new double[sats][51][], got = new double[sats][51][];
        IntStream.range(0, sats).parallel().forEach(i -> {
            RustPropagation.Job j = jobs.get(i);
            boolean raw = i % 2 == 1;
            NumericalPropagator p = PropagationParity.java(new CartesianOrbit(orbits.get(i)), j.tolerances(), forces ? w.body : null, w.field, forces ? PropagationParity.extra(mu) : new ForceModel[0]);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            p.setInitialState(new SpacecraftState(orbits.get(i)).withMass(500));
            if (j.area() != 0) p.addForceModel(new SolarRadiationPressure(CelestialBodyFactory.getSun(), w.earth, new IsotropicRadiationSingleCoefficient(j.area(), j.reflection())));
            if (j.dragArea() != 0) p.addForceModel(new DragForce(w.air, new IsotropicDragBuilder(j.dragArea()).addDragCoeff(j.dragCoefficient()).build()));
            EphemerisGenerator generator = p.getEphemerisGenerator();
            try {
                want[i][50] = result(set, angle, raw, p.propagate(j.end()));
                var ephemeris = generator.getGeneratedEphemeris();
                for (int k = 0; k < 50; k++) want[i][k] = result(set, angle, raw, ephemeris.propagate(dates.get(i).get(k)));
            } catch (RuntimeException e) { Arrays.fill(want[i], nan(6)); reasons.merge(String.valueOf(e.getMessage()).replaceAll("-?\\d[\\d.,E-]*", "#"), 1, Integer::sum); }
            var settings = new RustPropagation.Settings(forces ? w.gravity : null, w.planets, forces ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), forces, null, 4, mu,
                Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 1000, false, 1).integrating(set, angle, raw);
            var result = RustPropagation.run(w.ctx, settings, List.of(j), dates.get(i));
            System.arraycopy(result.sampled()[0], 0, got[i], 0, 50);
            got[i][50] = result.last()[0];
        });
        long[] bad = new long[2];
        int failed = 0;
        for (int i = 0; i < sats; i++) {
            if (Double.isNaN(want[i][50][0])) failed++;
            for (int k = 0; k < 51; k++) for (int j = 0; j < 6; j++) if (!MathParity.same(want[i][k][j], got[i][k][j])) bad[k / 50]++;
        }
        report(String.format("integrating %s with %s angle, %s, %d satellites", set, angle, forces ? "all forces" : "two-body", sats), bad[0] + bad[1], 306L * sats,
            String.format(" (%d final, %d intermediate; %d satellites fail in Orekit%s)", bad[1], bad[0], failed, failed == 0 ? "" : " " + reasons));
    }

    public static void main(String[] args) throws Throwable {
        // arguments: number of propagations of each kind, number of conversions
        int sats = args.length > 0 ? Integer.parseInt(args[0]) : 16;
        if (args.length > 1) N = Integer.parseInt(args[1]);
        Path data = Setup.orekitData();
        conversions();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame body = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, body);
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, date);
        try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(field, date);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            World w = new World(ctx, planets, body, earth, field, gravity, new HarrisPriester(CelestialBodyFactory.getSun(), earth));
            for (OrbitParamsType set : SETS) for (PositionAngleType angle : PositionAngleType.values()) {
                propagation(w, set, angle, false, sats);
                propagation(w, set, angle, true, sats);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
