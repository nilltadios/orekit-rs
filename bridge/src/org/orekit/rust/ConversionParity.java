package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.optim.nonlinear.vector.leastsquares.LevenbergMarquardtOptimizer;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.analytical.tle.generation.FixedPointTleGenerationAlgorithm;
import org.orekit.propagation.conversion.*;
import org.orekit.propagation.conversion.osc2mean.*;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.rust.InterpolationParity.Count;
import org.orekit.rust.RustConversion.*;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/** Compares models fitted to the states of others with Orekit, bit for bit. */
public final class ConversionParity {
    static final Frame GCRF = FramesFactory.getGCRF(), TEME = FramesFactory.getTEME();
    static final String M2 = BrouwerLyddanePropagator.M2_NAME, ATTRACTION = org.orekit.forces.gravity.NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT;

    enum Kind { KEPLERIAN, BROUWER_LYDDANE, ECKSTEIN_HECHLER, DSST, NUMERICAL, NUMERICAL_WITH_DERIVATIVES }

    /** Forces and tolerances of a case, and what is free. {@code tesseral} also decides whether a numerical orbit feels the gravity field. */
    record Setup(Kind kind, double scale, double tolerance, double m2, List<String> free, PropagationType given, PropagationType wanted, boolean tesseral) { }

    record World(RustContext ctx, Frame earth, NormalizedSphericalHarmonicsProvider normalized, UnnormalizedSphericalHarmonicsProvider field, RustGravity gravity) {
        PropagatorBuilder builder(Setup s, Orbit guess, PositionAngleType angle) {
            OrbitalStateFactory<? extends Orbit> factory = factory(guess, s.scale, angle);
            return switch (s.kind) {
                case KEPLERIAN -> new KeplerianPropagatorBuilder(factory);
                case BROUWER_LYDDANE -> new BrouwerLyddanePropagatorBuilder(factory, field, s.m2);
                case ECKSTEIN_HECHLER -> new EcksteinHechlerPropagatorBuilder(factory, field);
                case DSST -> {
                    var b = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory((EquinoctialOrbit) guess, s.scale, angle), new DormandPrince853IntegratorBuilder(100, 432000, s.tolerance), s.wanted, s.given);
                    b.addForceModel(new DSSTZonal(earth, field));
                    if (s.tesseral) b.addForceModel(new DSSTTesseral(earth, MeanElementsParity.RATE, field));
                    yield b;
                }
                default -> {
                    var b = new NumericalPropagatorBuilder(factory, new DormandPrince853IntegratorBuilder(0.001, 1000, s.tolerance));
                    if (s.tesseral) b.addForceModel(new HolmesFeatherstoneAttractionModel(earth, normalized));
                    yield b;
                }
            };
        }

        double[] zonal(AbsoluteDate date) {
            var harmonics = field.onDate(date);
            return IntStream.range(0, 7).mapToDouble(i -> i == 0 ? field.getAe() : i == 1 ? field.getMu() : harmonics.getUnnormalizedCnm(i, 0)).toArray();
        }

        Fit rust(Setup s, AbsoluteDate start, Row guess, List<Place> places, Request request) {
            var g = new Guess(start, guess, Propagator.DEFAULT_MASS, s.scale, s.m2, Set.of(), s.free, s.tolerance);
            double[] f = zonal(start), none = new double[7];
            var body = new double[] {Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING};
            return switch (s.kind) {
                case KEPLERIAN, BROUWER_LYDDANE, ECKSTEIN_HECHLER -> RustConversion.analytical(ctx, Model.values()[s.kind.ordinal()], s.kind == Kind.KEPLERIAN ? null : f, g, places, request);
                case DSST -> RustConversion.mean(ctx, new RustMeanElements.Settings(field.getMu(), field, s.tesseral ? field : null, null, start, MeanElementsParity.RATE, null, Set.of(), null, 4,
                        body[0], body[1], 100, 432000, s.given, s.wanted),
                    new RustMeanElements.Job(new RustMeanElements.Mean(start, new double[6], 1), start, new double[][] {none, none}, 0, 0, 0, 0), g, places, request);
                default -> RustConversion.numerical(ctx, new RustPropagation.Settings(s.tesseral ? gravity : null, null, Set.of(), false, null, 4, field.getMu(), body[0], body[1], 0.001, 1000, false, 1),
                    new RustPropagation.Job(start, PVCoordinates.ZERO, 1, new double[][] {none, none}, start), List.of(), s.kind == Kind.NUMERICAL_WITH_DERIVATIVES, g, places, request);
            };
        }
    }

    static OrbitalStateFactory<? extends Orbit> factory(Orbit guess, double scale, PositionAngleType angle) {
        return switch (guess) {
            case KeplerianOrbit o -> new KeplerianOrbitFactory(o, scale, angle);
            case CircularOrbit o -> new CircularOrbitFactory(o, scale, angle);
            case EquinoctialOrbit o -> new EquinoctialOrbitFactory(o, scale, angle);
            default -> new CartesianOrbitFactory((CartesianOrbit) guess, scale);
        };
    }

    /** Dates from the start on, or for some fits on both sides of it. */
    static List<AbsoluteDate> dates(SplittableRandom r, AbsoluteDate start, double span, int most, boolean forward) {
        int n = r.nextInt(20) == 0 ? 1 : 2 + r.nextInt(most - 1);
        List<AbsoluteDate> dates = new ArrayList<>();
        for (double x : r.doubles(n, forward || r.nextInt(3) > 0 ? 0 : -1, 1).sorted().toArray()) dates.add(start.shiftedBy(dates.isEmpty() && r.nextBoolean() ? 0 : span * x));
        if (!forward && r.nextInt(6) == 0) Collections.reverse(dates);
        return dates;
    }

    static Vector3D moved(SplittableRandom r, Vector3D v, double size) { return v.add(size == 0 ? Vector3D.ZERO : new Vector3D(r.nextDouble(-size, size), r.nextDouble(-size, size), r.nextDouble(-size, size))); }

    static SpacecraftState moved(SplittableRandom r, Orbit o, double size) {
        PVCoordinates p = o.getPVCoordinates();
        double rate = size * p.getVelocity().getNorm() / p.getPosition().getNorm();
        return new SpacecraftState(new CartesianOrbit(new PVCoordinates(moved(r, p.getPosition(), size), moved(r, p.getVelocity(), rate)), o.getFrame(), o.getDate(), o.getMu()));
    }

    /** The numbers of both, or not numbers after comparing why there are none. */
    static double[][] both(String what, int size, java.util.function.Supplier<double[]> orekit, java.util.function.Supplier<Fit> ours) {
        double[] want = InterpolationParity.tried(size + 2, orekit);
        RuntimeException why = InterpolationParity.why();
        Fit fit = ours.get();
        InterpolationParity.judge(what, why, array(fit, size), fit::why);
        return new double[][] {want, array(fit, size)};
    }

    static double[] array(Fit f, int size) {
        double[] out = new double[size + 2];
        Arrays.fill(out, Double.NaN);
        if (f.values() == null) return out;
        System.arraycopy(f.values(), 0, out, 0, size);
        out[size] = f.rms();
        out[size + 1] = f.evaluations();
        return out;
    }

    /** What Orekit finds, in the order of {@link Fit}. */
    static double[] orekit(PropagatorBuilder builder, boolean integrated, List<SpacecraftState> states, Request q, List<String> free) {
        var c = integrated ? new JacobianPropagatorConverter(builder, q.threshold(), q.iterations()) : new FiniteDifferencePropagatorConverter(builder, q.threshold(), q.iterations());
        c.convert(states, q.onlyPositions(), free);
        return DoubleStream.concat(DoubleStream.concat(builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().stream().mapToDouble(ParameterDriver::getValue),
            builder.getPropagationParametersDrivers().getDrivers().stream().filter(ParameterDriver::isSelected).mapToDouble(ParameterDriver::getValue)),
            DoubleStream.of(c.getRMS(), c.getEvaluations())).toArray();
    }

    static Request request(SplittableRandom r) { return new Request(Math.pow(10, -5 * r.nextDouble()), r.nextInt(12) == 0 ? 1 + r.nextInt(5) : 60, r.nextInt(3) == 0); }

    record Case(String what, Setup setup, AbsoluteDate start, Orbit guess, PositionAngleType angle, List<SpacecraftState> states, Request request) { }

    static Case draw(World w, SplittableRandom r, Kind kind, int i, AbsoluteDate start) {
        boolean analytical = kind.ordinal() < 3, dsst = kind == Kind.DSST, derivatives = kind == Kind.NUMERICAL_WITH_DERIVATIVES;
        OrbitParamsType type = dsst ? OrbitParamsType.EQUINOCTIAL : derivatives ? OrbitParamsType.CARTESIAN : InterpolationParity.TYPES[r.nextInt(4)];
        PositionAngleType angle = dsst ? PositionAngleType.MEAN : InterpolationParity.ANGLES[r.nextInt(3)];
        double mu = analytical && r.nextInt(4) == 0 ? Constants.WGS84_EARTH_MU : w.field.getMu();
        Orbit truth;
        do { truth = analytical ? AnalyticalParity.orbit(r, kind == Kind.ECKSTEIN_HECHLER, start) : PropagationParity.orbit(r, start, mu); } while (!(truth.getE() < 0.9 && truth.getA() * (1 - truth.getE()) > 6.45e6 && (truth.getI() < 3.1 || type == OrbitParamsType.KEPLERIAN)));
        List<String> free = new ArrayList<>();
        if (kind == Kind.BROUWER_LYDDANE && r.nextInt(3) == 0) free.add(M2);
        if (analytical && r.nextInt(4) == 0) free.add(ATTRACTION);
        PropagationType[] kinds = PropagationType.values();
        var setup = new Setup(kind, Math.pow(10, 1 - 3 * r.nextDouble()), Math.pow(10, 1 - 3 * r.nextDouble()), r.nextBoolean() ? 0 : 1e-13 * r.nextDouble(-1, 1), free, kinds[r.nextInt(2)], kinds[r.nextInt(2)], r.nextInt(3) == 0);

        // states of the same model or of two-body motion, often not exact
        double span = dsst ? 86400 : analytical ? 2 * 86400 : 10000;
        List<AbsoluteDate> dates = dates(r, start, span * Math.pow(10, -2 * r.nextDouble()), analytical ? 30 : dsst ? 5 : 10, derivatives);
        double error = switch (r.nextInt(4)) { case 0 -> 0; case 1 -> 1000 * r.nextDouble(); default -> 10 * r.nextDouble(); };
        Orbit exact = type.convertType(new CartesianOrbit(truth.getPVCoordinates(), GCRF, start, mu));
        Function<Propagator, List<SpacecraftState>> states = p -> dates.stream().map(d -> p.propagate(d)).toList();
        List<SpacecraftState> found;
        try { found = states.apply(r.nextInt(3) == 0 ? new KeplerianPropagator(exact) : w.builder(setup, exact, angle).buildPropagator()); } catch (RuntimeException e) { found = states.apply(new KeplerianPropagator(exact)); }
        List<SpacecraftState> moved = found.stream().map(s -> moved(r, s.getOrbit(), error)).toList();
        Orbit guess = type.convertType(moved(r, exact, Math.pow(10, 5 - 4 * r.nextDouble())).getOrbit());
        double[] y = new double[6];
        type.mapOrbitToArray(guess, angle, y, null);
        return new Case(i + " " + type + " " + angle + " " + setup + ", " + dates.size() + " dates, error " + error, setup, start, type.mapArrayToOrbit(y, null, angle, start, mu, GCRF), angle, moved, request(r));
    }

    static void fits(World w, int n, AbsoluteDate start, Kind kind) {
        SplittableRandom r = Seeds.random(kind.ordinal());
        List<Case> cases = IntStream.range(0, n).mapToObj(i -> draw(w, r, kind, i, start.shiftedBy(1e6 * r.nextDouble()))).toList();
        double[][][] both = cases.stream().parallel().map(c -> {
            int size = 6 + c.setup.free.size();
            double[] y = new double[6];
            c.guess.getType().mapOrbitToArray(c.guess, c.angle, y, null);
            Row guess = new Row(c.guess.getType(), c.angle, false, false, c.guess.getMu(), y, null, null);
            List<Place> places = c.states.stream().map(s -> new Place(s.getDate(), s.getPVCoordinates(), s.getOrbit().getMu())).toList();
            return both(c.what, size, () -> orekit(w.builder(c.setup, c.guess, c.angle), kind == Kind.NUMERICAL_WITH_DERIVATIVES, c.states, c.request, c.setup.free),
                () -> w.rust(c.setup, c.start, guess, places, c.request));
        }).toArray(double[][][]::new);
        Count count = new Count();
        for (int i = 0; i < n; i++) count.compare(cases.get(i).what, both[i][0], both[i][1]);
        count.report(kind + " fitted");
    }

    static void means(World w, int n, AbsoluteDate start, Model model) {
        SplittableRandom r = Seeds.random(40 + model.ordinal());
        MeanTheory theory = model == Model.BROUWER_LYDDANE ? new BrouwerLyddaneTheory(w.field, 0) : new EcksteinHechlerTheory(w.field);
        double[] field = w.zonal(start);
        Count count = new Count();
        for (int i = 0; i < n; i++) {
            double mu = r.nextInt(4) == 0 ? Constants.WGS84_EARTH_MU : w.field.getMu(), threshold = Math.pow(10, -8 * r.nextDouble());
            int most = r.nextInt(10) == 0 ? 1 + r.nextInt(4) : 100;
            Orbit exact = new CartesianOrbit(AnalyticalParity.orbit(r, model == Model.ECKSTEIN_HECHLER, start).getPVCoordinates(), GCRF, start, mu);
            // the other elements do not exist for orbits that leave the Earth, nor some of them for those opposite to its rotation
            Orbit orbit = exact.getI() > 3.1 || !exact.isElliptical() ? exact : InterpolationParity.TYPES[r.nextInt(4)].convertType(exact);
            String what = i + " " + orbit + ", threshold " + threshold + ", iterations " + most;
            double[] want = InterpolationParity.tried(8, () -> {
                var c = new LeastSquaresConverter(theory, new LevenbergMarquardtOptimizer(), threshold, most);
                return array(c.convertToMean(orbit), c.getRMS(), c.getIterationsNb());
            });
            RuntimeException why = InterpolationParity.why();
            Mean m = RustConversion.mean(w.ctx, model, field, new Place(start, orbit.getPVCoordinates(), mu), threshold, most);
            if (m == null) InterpolationParity.judge(what, why, new double[] {Double.NaN}, () -> RustErrors.last(w.ctx, ""));
            double[] got = InterpolationParity.tried(8, () -> array(theory.postprocessing(orbit, new CartesianOrbit(m.state(), GCRF, start, mu)), m.rms(), m.iterations()));
            count.compare(what, want, got);
        }
        count.report("mean elements by least squares, " + model);
    }

    static double[] array(Orbit o, double rms, int iterations) {
        double[] y = new double[6];
        o.getType().mapOrbitToArray(o, PositionAngleType.MEAN, y, null);
        return DoubleStream.concat(Arrays.stream(y), DoubleStream.of(rms, iterations)).toArray();
    }

    static void tles(RustContext ctx, int n, UTCScale utc) {
        for (int kind = 1; kind < Satellites.KINDS.length; kind++) {
            SplittableRandom r = Seeds.random(20 + kind);
            Count count = new Count();
            for (int i = 0; i < n; i++) {
                TLE t = Satellites.random(kind, r, utc);
                double near = Math.pow(10, -2 - 3 * r.nextDouble());
                double[] by = r.doubles(7, -near, near).toArray();
                TLE rough = new TLE(1, 'U', 2000, 1, "A", 0, 1, t.getDate(), t.getMeanMotion() * (1 + 0.01 * by[0]), 0, 0, Math.min(0.99, Math.abs(t.getE() + 0.1 * by[1])), Math.abs(t.getI() + by[2]),
                    t.getPerigeeArgument() + by[3], t.getRaan() + by[4], t.getMeanAnomaly() + by[5], 1, t.getBStar() * (1 + by[6]), utc);
                TLE guess = new TLE(rough.getLine1(), rough.getLine2(), utc);
                double error = r.nextBoolean() ? 0 : 1000 * r.nextDouble();
                List<SpacecraftState> states = new ArrayList<>();
                try {
                    var p = TLEPropagator.selectExtrapolator(t, TEME);
                    for (AbsoluteDate d : dates(r, t.getDate(), 86400 * 5 * r.nextDouble(), 30, false)) states.add(moved(r, p.propagateOrbit(d), error));
                } catch (RuntimeException e) { continue; }
                boolean drag = r.nextBoolean();
                Request request = request(r);
                List<Place> places = states.stream().map(s -> new Place(s.getDate(), s.getPVCoordinates(), s.getOrbit().getMu())).toList();
                String what = i + " " + Satellites.KINDS[kind] + ", " + states.size() + " dates, error " + error + ", " + request;
                double[][] both = both(what, drag ? 7 : 6, () -> orekit(new TLEPropagatorBuilder(new FixedPointTleGenerationAlgorithm(guess)), false, states, request, drag ? List.of("BSTAR") : List.of()),
                    () -> RustConversion.tle(ctx, guess, drag, places, request));
                count.compare(what, both[0], both[1]);
            }
            count.report("two-line elements fitted, " + Satellites.KINDS[kind]);
        }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 400;
        Path data = org.orekit.rust.Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int k = 0; k <= 100; k++) PolynomialsUtils.createJacobiPolynomial(1, v, k);
        var normalized = GravityFieldFactory.getConstantNormalizedProvider(6, 6, start);
        try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(normalized, start)) {
            World world = new World(ctx, new Frame(GCRF, new ExactEarth(false), "exact ITRF"), normalized, GravityFieldFactory.getUnnormalizedProvider(normalized), gravity);
            for (Kind kind : Kind.values()) fits(world, kind.ordinal() < 3 ? 2 * n : kind == Kind.DSST ? Math.max(8, n / 50) : Math.max(10, n / 20), start, kind);
            for (Model m : List.of(Model.BROUWER_LYDDANE, Model.ECKSTEIN_HECHLER)) means(world, 2 * n, start, m);
            tles(ctx, n / 4, TimeScalesFactory.getUTC());
        }
        System.out.println(RustErrors.compared());
        System.out.println(InterpolationParity.failures == 0 ? "ALL BIT-IDENTICAL" : InterpolationParity.failures + " VALUES DIFFER");
        System.exit(InterpolationParity.failures == 0 ? 0 : 1);
    }
}
