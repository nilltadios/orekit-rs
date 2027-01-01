package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.atomic.LongAdder;
import java.util.stream.*;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.control.heuristics.*;
import org.orekit.errors.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.ImpulseProvider;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.conversion.osc2mean.*;
import org.orekit.propagation.semianalytical.dsst.forces.DSSTZonal;
import org.orekit.rust.RustImpulses.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares impulses whose size is found from the state with Orekit's package control.heuristics, bit for bit: for a semi-major axis, a mean one, and a circular orbit. First
 * alone, on random states, with the mean semi-major axes of Orekit's converter and their derivatives; then in the propagations of {@link ManeuverParity} (numerical, at
 * dates, nodes and apsides), {@link ImpulseParity} (analytical, at the events of all detectors), {@link MeanEventsParity} (mean elements) and {@link FreeManeuverParity} (without an orbit, where
 * Orekit refuses them), which draw such impulses here.
 * Arguments: the number of cases, a part (alone, numerical, analytical, mean or free) and what that part takes besides: the start of the names of the models.
 */
public final class AimParity {
    /** Whether the other comparisons draw sizes that depend on the state. */
    static boolean on = false;

    static final String[] KINDS = {"fixed", "semi-major axis", "circular", "mean by Brouwer-Lyddane", "mean by Eckstein-Hechler", "mean by SGP4", "mean by DSST"};
    /** By kind: computed, limited, not numbers, without a result, in a propagation backward. */
    static final LongAdder[][] SEEN = IntStream.range(0, 7).mapToObj(i -> Stream.generate(LongAdder::new).limit(5).toArray(LongAdder[]::new)).toArray(LongAdder[][]::new);

    /** The same size on both sides. */
    record Size(ImpulseProvider java, Aim rust) { }

    static Size size(SplittableRandom r, Orbit near, Vector3D change) { return size(r, near.getA(), near.getMu(), change); }

    /** That of mean elements with the zonal terms of a field: its radius, its attraction and C20 to C60. */
    static MeanTheory dsst(double[] field) {
        double[][] c = new double[7][7];
        c[0][0] = 1;
        for (int n = 2; n < 7; n++) c[n][0] = field[n];
        return new DSSTTheory(List.of(new DSSTZonal(GravityFieldFactory.getUnnormalizedProvider(field[0], field[1], TideSystem.TIDE_FREE, c, new double[7][7]))));
    }

    /** A random way to find the size, for an orbit near this one; {@code change} is a usual size. */
    static Size size(SplittableRandom r, double a, double mu, Vector3D change) {
        int kind = r.nextInt(12) == 0 ? 0 : 1 + r.nextInt(6);
        double most = switch (r.nextInt(8)) { case 0, 1, 2 -> change.getNorm2(); case 3 -> r.nextDouble(-50, 50); case 4 -> r.nextInt(4) == 0 ? 0 : 1; default -> Double.POSITIVE_INFINITY; };
        // mostly a small step, sometimes one that this orbit cannot make
        double wanted = r.nextInt(12) == 0 ? a * r.nextDouble(-1, 3) : a * (1 + (r.nextBoolean() ? 1 : -1) * Math.pow(10, -6 + 5 * r.nextDouble()));
        if (r.nextInt(8) == 0) wanted = r.nextDouble(6.6e6, 4.5e7);
        double[] field = {AnalyticalParity.RADIUS, r.nextInt(4) == 0 ? 3.986e14 : mu, 0, 0, 0, 0, 0};
        System.arraycopy(AnalyticalParity.C, 0, field, 2, 5);
        boolean usual = r.nextInt(3) > 0;
        double tolerance = usual ? 1e-12 : Math.pow(10, -13 + 5 * r.nextDouble()), damping = usual || r.nextBoolean() ? 1 : r.nextDouble(0.5, 1.2);
        int limit = usual ? 100 : r.nextInt(8) == 0 ? r.nextInt(4) : 60;
        MeanTheory theory = switch (kind) {
            case 3 -> new BrouwerLyddaneTheory(field[0], field[1], field[2], field[3], field[4], field[5], r.nextBoolean() ? 0 : 1e-13);
            case 4 -> new EcksteinHechlerTheory(field[0], field[1], field[2], field[3], field[4], field[5], field[6]);
            case 5 -> new TLETheory(TimeScalesFactory.getUTC(), EventParity.teme);
            case 6 -> dsst(field);
            default -> null;
        };
        ImpulseProvider java = switch (kind) {
            case 0 -> ImpulseProvider.of(change);
            case 1 -> new OsculatingSmaChangeImpulseProvider(most, wanted);
            case 2 -> new CircularizingImpulseProvider(most);
            default -> new MeanSmaChangeImpulseProvider(most, wanted, new FixedPointConverter(theory, tolerance, limit, damping));
        };
        Aim rust = switch (kind) {
            case 0 -> Aim.of(change);
            case 1 -> Aim.semiMajorAxis(most, wanted);
            case 2 -> Aim.circular(most);
            default -> Aim.meanSemiMajorAxis(most, wanted, new Mean(Theory.values()[kind - 3], kind == 5 ? new double[0] : field, tolerance, limit, damping));
        };
        ImpulseProvider counted = (state, forward) -> {
            LongAdder[] n = SEEN[kind];
            if (!forward) n[4].increment();
            try {
                Vector3D v = java.getImpulse(state, forward);
                n[0].increment();
                if (kind > 0 && Math.abs(v.getNorm2() - Math.abs(most)) <= 1e-12 * Math.abs(most)) n[1].increment();
                if (v.isNaN()) n[2].increment();
                return v;
            } catch (RuntimeException e) { n[3].increment(); throw e; }
        };
        return new Size(counted, rust);
    }

    static boolean known(RuntimeException e) { return e instanceof OrekitException || e instanceof OrekitIllegalArgumentException || e instanceof org.hipparchus.exception.MathRuntimeException; }

    static long failures = 0;

    static void report(String name, long bad, String text) { failures += bad; System.out.printf("%-4s %s: %s; %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, text, bad); }

    /** A satellite almost anywhere, mostly on an ellipse near the Earth. */
    static CartesianOrbit orbit(SplittableRandom r, Frame frame, AbsoluteDate date) {
        double mu = r.nextInt(4) == 0 ? Constants.WGS84_EARTH_MU : AnalyticalParity.MU;
        Orbit o = switch (r.nextInt(5)) {
            case 0 -> StateChangeParity.orbit(r, StateChangeParity.Model.KEPLER, date);
            case 1 -> StateChangeParity.orbit(r, StateChangeParity.Model.BROUWER_LYDDANE, date);
            default -> StateChangeParity.orbit(r, StateChangeParity.Model.ECKSTEIN_HECHLER, date);
        };
        Vector3D p = o.getPosition(), v = o.getPVCoordinates().getVelocity();
        // moving straight up or down, or at rest
        if (r.nextInt(40) == 0) v = p.scalarMultiply(new double[] {0, 1e-3, -5e-4}[r.nextInt(3)]);
        return new CartesianOrbit(new PVCoordinates(p, v), frame, date, mu);
    }

    static void alone(RustContext ctx, int cases) {
        SplittableRandom seeds = Seeds.random(77);
        List<Place> places = new ArrayList<>();
        List<Size> sizes = new ArrayList<>();
        List<CartesianOrbit> orbits = new ArrayList<>();
        for (int i = 0; i < cases; i++) {
            SplittableRandom r = seeds.split();
            boolean teme = r.nextInt(3) == 0;
            AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(8e8 * r.nextDouble());
            CartesianOrbit o = orbit(r, teme ? StateChangeParity.teme : StateChangeParity.gcrf, date);
            Size s = size(r, o, StateChangeParity.kick(r, Math.pow(10, 3 * r.nextDouble())));
            orbits.add(o); sizes.add(s);
            places.add(new Place(date, o.getPVCoordinates(), o.getMu(), teme, r.nextInt(3) > 0, s.rust, o.getPVCoordinates().getVelocity().getNorm2() * (r.nextInt(3) == 0 ? 1 : r.nextDouble(0.95, 1.05))));
        }
        List<Vector3D> got = RustImpulses.impulses(ctx, places);
        RustErrors.Reasons reasons = new RustErrors.Reasons();
        LongAdder bad = new LongAdder(), failed = new LongAdder();
        List<String> first = Collections.synchronizedList(new ArrayList<>());
        IntStream.range(0, cases).parallel().forEach(i -> {
            Vector3D want = null, x = got.get(i);
            try { want = sizes.get(i).java.getImpulse(new SpacecraftState(orbits.get(i)), places.get(i).forward()); } catch (RuntimeException e) { if (!known(e)) throw e; reasons.add(i, e); }
            if (want == null) failed.increment();
            if ((want == null) != (x == null) || want != null && !(MathParity.same(want.getX(), x.getX()) && MathParity.same(want.getY(), x.getY()) && MathParity.same(want.getZ(), x.getZ()))) {
                bad.increment();
                first.add("     case " + i + ", " + Arrays.toString(sizes.get(i).rust.numbers()) + "\n  java=" + want + "\n  rust=" + x);
            }
        });
        first.stream().sorted().limit(3).forEach(System.out::println);
        report("sizes alone", bad.sum() + reasons.compare("size", ctx), String.format("%,d impulses, %,d values, %,d without a result in Orekit", cases, 3 * (cases - failed.sum()), failed.sum()));
        axes(ctx, places, orbits, sizes);
    }

    /** What Orekit's Newton method works with, whose derivatives hardly show in where it ends. */
    static void axes(RustContext ctx, List<Place> places, List<CartesianOrbit> orbits, List<Size> sizes) {
        List<double[]> got = RustImpulses.meanAxes(ctx, places);
        long[][] n = new long[4][3];
        RustErrors.Reasons reasons = new RustErrors.Reasons();
        IntStream.range(0, places.size()).parallel().forEach(i -> {
            Place p = places.get(i);
            double[] x = p.aim().numbers();
            int kind = (int) x[0] - 3;
            if (kind < 0) return;
            MeanTheory theory = kind == 0 ? new BrouwerLyddaneTheory(x[6], x[7], x[8], x[9], x[10], x[11], 0) : kind == 1 ? new EcksteinHechlerTheory(x[6], x[7], x[8], x[9], x[10], x[11], x[12]) : kind == 2 ? new TLETheory(TimeScalesFactory.getUTC(), EventParity.teme) : dsst(Arrays.copyOfRange(x, 6, 13));
            UnivariateDerivative1 want = null, t = new UnivariateDerivative1(p.speed(), 1);
            var field = t.getField();
            CartesianOrbit o = orbits.get(i);
            String error = "";
            try {
                var velocity = new FieldVector3D<>(t, p.state().getVelocity().normalize());
                var orbit = new FieldCartesianOrbit<>(new FieldPVCoordinates<>(new FieldVector3D<>(field, o.getPosition()), velocity), o.getFrame(), new FieldAbsoluteDate<>(field, o.getDate()), field.getOne().newInstance(o.getMu()));
                want = new FixedPointConverter(theory, x[3], (int) x[4], x[5]).convertToMean(orbit).getA();
            } catch (RuntimeException e) { if (!known(e)) throw e; error = e.toString(); reasons.add(i, e); }
            double[] rust = got.get(i);
            boolean same = want == null ? rust == null : rust != null && MathParity.same(want.getValue(), rust[0]) && MathParity.same(want.getFirstDerivative(), rust[1]);
            synchronized (n) {
                n[kind][0]++;
                if (want == null) n[kind][1]++;
                if (!same && n[kind][2]++ < 3) System.out.println("     case " + i + (p.inTeme() ? " in TEME" : "") + "\n  java=" + (want == null ? error : want.getValue() + ", " + want.getFirstDerivative()) + "\n  rust=" + Arrays.toString(rust));
            }
        });
        for (int k = 0; k < 4; k++) report("mean semi-major axis with its derivative, " + KINDS[k + 3], n[k][2], String.format("%,d orbits, %,d refused by Orekit", n[k][0], n[k][1]));
        report("mean semi-major axis", reasons.compare("axis", ctx), "reasons of the refusals");
    }

    static void seen(String part) {
        for (int k = 0; k < 7; k++) {
            long[] n = Arrays.stream(SEEN[k]).mapToLong(LongAdder::sumThenReset).toArray();
            System.out.printf("INFO %s, %s: %,d computed (%,d cut to the limit, %,d not numbers), %,d without a result, %,d backward%n", part, KINDS[k], n[0], n[1], n[2], n[3], n[4]);
        }
    }

    static void numerical(RustContext ctx, Path data, int cases) throws Throwable {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(ManeuverParity.RADIUS, ManeuverParity.FLATTENING, new Frame(ManeuverParity.GCRF, new ExactEarth(false), "exact ITRF"));
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, date);
        try (RustGravity gravity = new RustGravity(field, date);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            for (var set : List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.EQUINOCTIAL, OrbitParamsType.CIRCULAR, OrbitParamsType.KEPLERIAN)) for (boolean forces : new boolean[] {false, true})
                ManeuverParity.propagation(ctx, planets, earth, field, gravity, set, PositionAngleType.values()[set.ordinal() % 3], forces, forces ? cases / 4 : cases);
        }
        failures += ManeuverParity.failures;
    }

    public static void main(String[] args) throws Throwable {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        String part = args.length > 1 ? args[1] : "", more = args.length > 2 ? args[2] : "";
        Path data = Setup.orekitData();
        on = true;
        EventParity.frames();
        StateChangeParity.gcrf = EventParity.gcrf; StateChangeParity.teme = EventParity.teme;
        try (RustContext ctx = new RustContext(data)) {
            if ("alone".startsWith(part)) { alone(ctx, 200 * cases); seen("alone"); }
            if ("numerical".startsWith(part)) { numerical(ctx, data, cases); seen("numerical"); }
        }
        if ("analytical".startsWith(part)) { failures += ImpulseParity.run(String.valueOf(3 * cases), more); seen("analytical"); }
        if ("mean".startsWith(part)) { failures += MeanEventsParity.run(more.isEmpty() ? new String[] {String.valueOf(cases / 4)} : new String[] {String.valueOf(cases / 4), more}); seen("mean elements"); }
        if ("free".startsWith(part)) { failures += FreeManeuverParity.run(String.valueOf(cases)); seen("without a central body"); }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
