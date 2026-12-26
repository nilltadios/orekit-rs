package org.orekit.rust;

import java.util.*;
import java.util.function.Function;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.linear.RealVector;
import org.hipparchus.ode.ODEIntegrator;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.sequential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.DSSTForceModel;
import org.orekit.rust.EstimationParity.*;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares mean orbits found from simulated measurements with those that Orekit's SemiAnalyticalUnscentedKalmanEstimator and SemiAnalyticalKalmanEstimator find, bit for bit. */
public final class MeanEstimationParity {
    static final Frame GCRF = FramesFactory.getGCRF();

    /** The {@code world} makes the measurements for Orekit, which changes their order. */
    record Case(Job guess, List<String> parameters, double scale, PropagationType kind, List<Plan> plans, Function<Plan, ObservedMeasurement<?>> java, List<Observation> rust, double[][] covariance, double[][] noise, Growing growing, Spread spread) { }

    /** Always the same steps. */
    record Steps(Settings set, Job job) implements ODEIntegratorBuilder {
        ODEIntegrator integrator() { return new DormandPrince853Integrator(set.minStep(), set.maxStep(), job.tolerances()[0], job.tolerances()[1]); }
        @Override public ODEIntegrator buildIntegrator(Orbit o, OrbitParamsType type, PositionAngleType angle) { return integrator(); }
        @Override public ODEIntegrator buildIntegrator(Orbit o, OrbitParamsType type) { return integrator(); }
        @Override public ODEIntegrator buildIntegrator(AbsolutePVCoordinates pv) { return integrator(); }
    }

    /** Wrong elements to start from, by about {@code error} and with these standard deviations. */
    record Start(double error, double[] elements, double[] sigma) {
        static Start draw(SplittableRandom r, Mean truth) {
            double error = Math.pow(10, -7 + 3 * r.nextDouble());
            double[] e = truth.elements().clone(), sigma = new double[6];
            for (int j = 0; j < 6; j++) { sigma[j] = error * (j == 0 ? e[0] : 1); e[j] += 2 * sigma[j] * (r.nextDouble() - 0.5); }
            return new Start(error, e, sigma);
        }
    }

    /**
     * A date for the last measurement just before a tiny step, after which Orekit applies the last correction again (F217), or inside it: the start of the last step and its length do
     * not add up to the end. This needs a last step that is longer than the time before it, a first one that is not cut to a round length, and a date finer than a double. Null if
     * there is no such date.
     */
    static AbsoluteDate followed(SplittableRandom r, Settings set, Job guess, List<DSSTForceModel> models, AbsoluteDate first, AbsoluteDate before, double span, boolean inside) {
        var p = new DSSTPropagator(new Steps(set, guess).integrator(), PropagationType.MEAN);
        for (DSSTForceModel m : models) p.addForceModel(m);
        p.setInitialState(new SpacecraftState(MeanElementsParity.orbit(guess.start())).withMass(guess.start().mass()), PropagationType.MEAN);
        SpacecraftState there = p.propagate(first);
        var starts = new TreeSet<Double>();
        p.setStepHandler(step -> starts.add(step.getPreviousState().getDate().durationFrom(first)));
        p.propagate(first, before.shiftedBy(span));
        var steps = new TreeSet<>(starts);
        for (int k = 0; k < 20000; k++) {
            AbsoluteDate last = before.shiftedBy(span * r.nextDouble());
            double end = Math.nextUp(last.durationFrom(first)), start = steps.lower(end);
            if (start + (end - start) >= end) continue;
            starts.clear();
            p.resetInitialState(there);
            p.propagate(first, first.shiftedBy(end));
            if (first.shiftedBy(starts.last()).isAfter(last) != inside) return last;
        }
        return null;
    }

    static Case make(SplittableRandom r, int i, String name, boolean extended, boolean named, boolean twice, boolean lost, boolean moving, MeanElementsParity.World world, Settings set) {
        Mean truth = MeanElementsParity.random(r, world.date().shiftedBy(1e6 * r.nextDouble()));
        double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : 10).getTolerances(MeanElementsParity.orbit(truth), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
        // from hours, all within one step, to days
        double span = 86400 * Math.pow(10, 2 * r.nextDouble() - 1), away = i % 4 == 0 ? 0 : 86400 * (r.nextDouble() - 0.5);
        Job real = MeanElementsParity.job(r, truth, 1, tolerances, name);
        var p = new DSSTPropagator(new Steps(set, real).integrator(), PropagationType.OSCULATING);
        for (DSSTForceModel m : world.models(name, real)) p.addForceModel(m);
        p.setInitialState(new SpacecraftState(MeanElementsParity.orbit(truth)).withMass(truth.mass()), PropagationType.MEAN);
        AbsoluteDate start = truth.date().shiftedBy(away);
        if (away != 0) p.propagate(start);
        var generator = p.getEphemerisGenerator();
        p.propagate(start, start.shiftedBy(span + 1));
        var ephemeris = generator.getGeneratedEphemeris();

        int n = twice ? 3 + r.nextInt(3) : i % 7 == 6 ? 1 : 2 + r.nextInt(12);
        double[] when = r.doubles(n).toArray();
        Start from = null;
        AbsoluteDate end = null;
        if (twice) {
            Arrays.sort(when);
            from = Start.draw(r, truth);
            Job guess = new Job(new Mean(truth.date(), from.elements, truth.mass()), truth.date(), tolerances, real.area(), real.reflection(), real.dragArea(), real.dragCoefficient(), real.values());
            end = followed(r, set, guess, world.models(name, guess), start.shiftedBy(span * when[0]), start.shiftedBy(span * when[n - 2]), span * (1 - when[n - 2]), i % 2 == 0);
            if (end == null) return null;
        }
        Map<String, Given> numbers = new HashMap<>();
        // what the measurements depend on is known here
        Function<String, Given> number = x -> numbers.computeIfAbsent(x, y -> { double truly = y.startsWith("bias") ? 0 : EstimationParity.given(r, EstimationParity.ofEarth(y) ? i : 0, y).truth(); return new Given(truly, truly, 0); });
        List<GeodeticPoint> points = Stream.generate(() -> new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble())).limit(4).toList();
        List<CartesianOrbit> others = Stream.generate(() -> new CartesianOrbit(PropagationParity.orbit(r, start, set.mu()))).limit(3).toList();
        // some stations move, on an Earth that is turned
        List<List<Moving>> moves = points.stream().map(x -> moving ? Moving.some(r, x, start) : null).toList();
        List<Plan> plans = new ArrayList<>();
        var w = new EstimationParity.World(world.earth(), points, moves, others);
        for (int k = 0; k < n; k++) {
            AbsoluteDate date = twice && k == n - 1 ? end : k % 7 == 6 ? plans.get(k - 1).date() : start.shiftedBy(span * when[k]);
            Plan plan = EstimationParity.plan(r, i, k, date, true);
            double[] value = plan.whole(w, world.earth(), number, start, true).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {ephemeris.propagate(date)}).getEstimatedValue();
            for (int j = 0; j < value.length; j++) plan.value()[j] = value[j] + plan.sigma()[j] * (r.nextDouble() + r.nextDouble() - 1);
            plans.add(plan);
        }
        if (lost) {
            // the last position is so far away that the corrected orbit is no ellipse
            int k = IntStream.range(0, n).boxed().max(Comparator.comparing(j -> plans.get(j).date())).orElseThrow();
            AbsoluteDate date = plans.get(k).date();
            var there = ephemeris.propagate(date).getPosition().add(ManeuverParity.vector(r).normalize().scalarMultiply(Math.pow(10, 7 + 2 * r.nextDouble())));
            plans.set(k, new Plan(null, false, null, date, 0, 1, List.of(), 0, there.toArray(), new double[] {20, 20, 20}, new double[] {1, 1, 1}, null, null));
        }

        if (from == null) from = Start.draw(r, truth);
        double error = from.error;
        double[] e = from.elements, sigma = from.sigma;
        // which parameters to look for: one, some, or all, and none otherwise
        List<String> parameters = List.of();
        double area = real.reflection(), drag = real.dragCoefficient();
        if (named) {
            var all = MeanPartialsParity.parameters(world.models(name, real), 0, null);
            int which = i % 4;
            parameters = which == 0 ? all : all.stream().filter(x -> r.nextInt(all.size()) < which).toList();
            sigma = Arrays.copyOf(sigma, 6 + parameters.size());
            for (int j = 6; j < sigma.length; j++) sigma[j] = parameters.get(j - 6).endsWith("attraction coefficient") ? 1e9 * Math.pow(10, 3 * r.nextDouble()) : 0.01 + 0.2 * r.nextDouble();
            area += 0.2 * (r.nextDouble() - 0.5);
            drag += 0.2 * (r.nextDouble() - 0.5);
        }
        int size = sigma.length;
        double[][] covariance = new double[size][size], noise = new double[size][size];
        for (int j = 0; j < size; j++) for (int k = 0; k <= j; k++) {
            covariance[j][k] = covariance[k][j] = sigma[j] * sigma[k] * (j == k ? 1 : 0.1 * (r.nextDouble() - 0.5));
            noise[j][k] = noise[k][j] = i % 5 == 0 ? 0 : 1e-6 * covariance[j][k];
        }
        double[] local = sigma.clone();
        for (int j = 0; j < 6; j++) local[j] = error * (j < 3 ? e[0] : Math.sqrt(set.mu() / e[0]));
        var guess = new Job(new Mean(truth.date(), e, truth.mass()), truth.date(), tolerances, real.area(), area, real.dragArea(), drag, real.values());
        double scale = Math.pow(10, 2 * r.nextDouble());
        PropagationType kind = !twice && i % 3 == 1 ? PropagationType.OSCULATING : PropagationType.MEAN;
        if (!twice && !lost && i % 8 == 3) {
            // the last measurement hardly before the end of a step, after which there is one more without measurements
            var first = plans.stream().map(Plan::date).min(Comparator.naturalOrder()).get();
            var last = plans.stream().map(Plan::date).max(Comparator.naturalOrder()).get();
            var way = builder(guess, scale, kind, set, world.models(name, guess)).buildPropagator();
            way.propagate(first);
            List<AbsoluteDate> ends = new ArrayList<>();
            way.setStepHandler(s -> ends.add(s.getCurrentState().getDate()));
            way.propagate(first, last.shiftedBy(1e6));
            ends.removeIf(d -> d.isAfter(last));
            if (!ends.isEmpty()) {
                AbsoluteDate latest = ends.getLast().shiftedBy(TimeOffset.ATTOSECOND.negate());
                plans.removeIf(x -> x.date().isAfter(latest));
                Plan plan = EstimationParity.plan(r, i, 0, latest, true);
                double[] value = plan.whole(w, world.earth(), number, start, true).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {ephemeris.propagate(latest)}).getEstimatedValue();
                System.arraycopy(value, 0, plan.value(), 0, value.length);
                plans.add(plan);
            }
        }
        List<Observation> seen = plans.stream().map(x -> x.rust(x.whole(w, world.earth(), number, start, false), w, world.earth(), start, List.of())).toList();
        return new Case(guess, parameters, scale, kind, plans, x -> x.whole(w, world.earth(), number, start, false), seen, covariance, noise,
            i % 3 == 2 ? EstimationParity.growing(r, local) : null, extended ? null : r.nextBoolean() ? new Spread(0, 0, 2 * r.nextInt(2) * r.nextDouble()) : new Spread(r.nextBoolean() ? 0.5 : 0.1 + 0.9 * r.nextDouble(), 2, r.nextInt(2) * r.nextDouble()));
    }

    static DSSTPropagatorBuilder builder(Job guess, double scale, PropagationType kind, Settings set, List<DSSTForceModel> models) {
        var builder = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory(MeanElementsParity.orbit(guess.start()), scale, PositionAngleType.MEAN), new Steps(set, guess), PropagationType.MEAN, kind);
        builder.setMass(guess.start().mass());
        for (var f : models) builder.addForceModel(f);
        return builder;
    }

    /** As {@link MeanFiltered}, with the code 1 if Orekit throws. */
    static MeanFiltered orekit(Case c, Settings set, List<DSSTForceModel> models) {
        var builder = builder(c.guess, c.scale, c.kind, set, models);
        for (var d : builder.getPropagationParametersDrivers().getDrivers()) d.setSelected(c.parameters.contains(d.getName()));
        var provider = EstimationParity.provider(c.covariance, c.noise, c.growing, 6 + c.parameters.size());
        List<ObservedMeasurement<?>> all = new ArrayList<>(c.plans.stream().<ObservedMeasurement<?>>map(c.java).toList()), given = List.copyOf(all);
        double[][] after = new double[all.size()][];
        KalmanObserver observer = new KalmanObserver() {
            @Override public void evaluationPerformed(KalmanEstimation e) {
                double[] correction = (e instanceof SemiAnalyticalKalmanModel x ? x.getEstimate() : ((SemiAnalyticalUnscentedKalmanModel) e).getEstimate()).getState().toArray();
                // the extended filter scales it
                if (c.spread == null) for (int j = 0; j < correction.length; j++) correction[j] *= (j < 6 ? e.getEstimatedOrbitalParameters().getDrivers().get(j) : e.getEstimatedPropagationParameters().getDrivers().get(j - 6)).getScale();
                after[given.indexOf(e.getCorrectedMeasurement().getObservedMeasurement())] = EstimationParity.join(e instanceof SemiAnalyticalKalmanModel x ? corrected(x) : MeanElementsParity.elements(e.getCorrectedSpacecraftStates()[0].getOrbit()),
                    correction, EstimationParity.join(e.getPhysicalEstimatedCovarianceMatrix().getData()), EstimationParity.six(e.getPredictedMeasurement().getEstimatedValue()), EstimationParity.six(e.getCorrectedMeasurement().getEstimatedValue()));
            }
        };
        try {
            var last = (c.spread == null ? extended(builder, provider, observer) : unscented(builder, provider, observer, c.spread, 6 + c.parameters.size())).apply(all).getInitialState();
            return new MeanFiltered(0, last.getDate(), EstimationParity.join(MeanElementsParity.elements(last.getOrbit()),
                c.parameters.stream().mapToDouble(x -> builder.getPropagationParametersDrivers().findByName(x).getValue()).toArray()), after);
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return new MeanFiltered(1, null, null, after); }
    }

    /** The osculating elements, which the model shows nobody. */
    static double[] corrected(SemiAnalyticalKalmanModel model) {
        try {
            var method = SemiAnalyticalKalmanModel.class.getDeclaredMethod("computeOsculatingElements", RealVector.class);
            method.setAccessible(true);
            return (double[]) method.invoke(model, model.getEstimate().getState());
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    static Function<List<ObservedMeasurement<?>>, DSSTPropagator> extended(DSSTPropagatorBuilder builder, CovarianceMatrixProvider provider, KalmanObserver observer) {
        var filter = new SemiAnalyticalKalmanEstimatorBuilder().addPropagationConfiguration(builder, provider).build();
        filter.setObserver(observer);
        return filter::processMeasurements;
    }

    static Function<List<ObservedMeasurement<?>>, DSSTPropagator> unscented(DSSTPropagatorBuilder builder, CovarianceMatrixProvider provider, KalmanObserver observer, Spread s, int n) {
        var spread = s.alpha() == 0 ? new JulierUnscentedTransform(n, s.kappa()) : new MerweUnscentedTransform(n, s.alpha(), s.beta(), s.kappa());
        var filter = new SemiAnalyticalUnscentedKalmanEstimatorBuilder().addPropagationConfiguration(builder, provider).unscentedTransformProvider(spread).build();
        filter.setObserver(observer);
        return filter::processMeasurements;
    }

    record Result(long values, long bad, int missing, boolean thrown, int code, String text) { }

    static Result compared(RustContext ctx, Settings set, Case c, String name, int i, List<DSSTForceModel> models) {
        MeanFiltered java = orekit(c, set, models), rust = RustEstimation.filterMean(ctx, set.elements(c.kind, PropagationType.MEAN), c.guess, c.scale, c.parameters, c.rust, c.spread, c.covariance, c.noise, c.growing);
        var text = new StringBuilder();
        long values = 0, bad = 0;
        int missing = 0;
        for (int k : IntStream.range(0, c.rust.size()).boxed().sorted(Comparator.comparing(k -> c.plans.get(k).date())).toList()) {
            if (java.after()[k] == null) missing++;
            for (int j = 0; j < rust.after()[k].length; j++) {
                double w = java.after()[k] == null ? Double.NaN : java.after()[k][j], v = rust.after()[k][j];
                values++;
                if (w != v && !(Double.isNaN(w) && Double.isNaN(v)) && bad++ < 3) text.append("  %s %d, measurement %d of %d, value %d: Orekit %s, Rust %s%n".formatted(name, i, k, c.rust.size(), j, w, v));
            }
        }
        if ((java.code() == 0) != (rust.code() == 0)) { bad++; text.append("  %s %d: Orekit %s, Rust %d%n".formatted(name, i, java.code() == 0 ? "finds an orbit" : "throws", rust.code())); }
        else if (java.code() == 0) {
            if (!java.date().equals(rust.date())) { bad++; text.append("  %s %d: Orekit ends at %s, Rust at %s%n".formatted(name, i, java.date(), rust.date())); }
            for (int j = 0; j < rust.last().length; j++) { values++; if (!MathParity.same(java.last()[j], rust.last()[j]) && bad++ < 3) text.append("  %s %d, element %d at the end: Orekit %s, Rust %s%n".formatted(name, i, j, java.last()[j], rust.last()[j])); }
        }
        return new Result(values, bad, missing, java.code() != 0, rust.code(), text.toString());
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 100;
        // a title has spaces
        String titles = String.join(" ", args).replaceFirst("\\S+ ?", "");
        boolean compared = false;
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        long failures = 0;
        try (RustContext ctx = new RustContext(data); RustWeather weather = new RustWeather(ctx, Setup.weather(data));
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
            Moving.open(data, earth, date.shiftedBy(-60 * 86400), date.shiftedBy(60 * 86400));
            var world = MeanElementsParity.World.of(date, earth, planets, weather);
            for (String title : List.of("zonal 6", "tesseral 4x4", "sunlight", "all 6x6", "extended: zonal 6", "extended: J2 squared", "extended: tesseral 4x4", "extended: Moon", "extended: all 6x6",
                "extended: sunlight", "extended: Harris-Priester drag", "sunlight with parameters", "extended: zonal 6 with parameters", "extended: sunlight with parameters",
                "extended: Harris-Priester drag with parameters", "extended: NRLMSISE-00 drag with parameters", "extended: all 6x6 with parameters", "all 4x4 with own values", "extended: all 4x4 with own values with parameters",
                "zonal 6 of other attraction", "extended: zonal 6 of other attraction with parameters", "extended: tesseral 4x4 of other attraction with parameters", "extended: all 4x4 of other attraction with parameters")) {
                if (args.length > 1 && Arrays.stream(titles.split(",")).noneMatch(title::contains)) continue;
                compared = true;
                boolean extended = title.startsWith("extended: "), named = title.endsWith(" with parameters");
                String name = title.replace("extended: ", "").replace(" with parameters", "");
                Settings set = world.settings(name);
                // one more for every 20 has a tiny step at the last measurement, one loses the satellite there, and two have stations that move
                int more = (n + 19) / 20, known = name.equals("all 6x6") && !extended ? 1 : 0, total = n + 4 * more + known;
                var results = IntStream.range(0, total).parallel().mapToObj(i -> {
                    // the last one ends on a hyperbola, whose semi-major axis Orekit makes zero
                    boolean hyperbola = known > 0 && i == total - 1;
                    var r = hyperbola ? Seeds.random(title.hashCode() + 1_000_003L * 1277) : Seeds.random(title.hashCode() + 1_000_003L * i);
                    boolean twice = i >= n && i < n + more;
                    Settings mine = twice ? set.from(1e-3) : set;
                    Case c = null;
                    // some measurements cannot be made
                    while (c == null) try { c = make(r, hyperbola ? 1277 : i, name, extended, named, twice, i >= n + more && i < n + 2 * more, i >= n + 2 * more && !hyperbola, world, mine); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { }
                    return compared(ctx, mine, c, title, i, world.models(name, c.guess));
                }).toList();
                results.forEach(x -> System.out.print(x.text));
                long bad = results.stream().mapToLong(Result::bad).sum();
                System.out.printf("%-4s mean orbits by %s: %d filters (Orekit throws in %d, Rust says %s), %,d values, %,d differ (%d measurements not used)%n", bad == 0 ? "PASS" : "FAIL", title, total, results.stream().filter(Result::thrown).count(),
                    results.stream().filter(x -> x.code != 0).collect(Collectors.groupingBy(Result::code, TreeMap::new, Collectors.counting())), results.stream().mapToLong(Result::values).sum(), bad, results.stream().mapToInt(Result::missing).sum());
                failures += bad;
            }
        }
        if (!compared) throw new IllegalArgumentException("no title is one of " + titles);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
