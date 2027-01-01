package org.orekit.rust;

import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.exception.MathRuntimeException;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.errors.OrekitIllegalArgumentException;
import org.orekit.estimation.measurements.ObservedMeasurement;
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
import org.orekit.utils.drivers.ParameterDriver;

/** Compares orbits found by least squares with mean elements with those that Orekit's BatchLSEstimator finds with a DSSTPropagatorBuilder, bit for bit. */
public final class MeanBatchParity {
    static final Frame GCRF = FramesFactory.getGCRF();

    /** The first guess has elements of the type {@code given}; those of {@code kind} are compared with the measurements. */
    record Case(Job guess, PropagationType given, PropagationType kind, double scale, List<String> parameters, Supplier<List<ObservedMeasurement<?>>> java, List<Observation> rust, double[][] others, Method method, double threshold) { }

    /** The measurement at the next date before {@code last} at which its value is about zero, or else as given, with the correction for the clock only. */
    static Plan closest(Plan plan, AbsoluteDate last, ToDoubleFunction<Plan> value) {
        DoubleFunction<Plan> later = dt -> new Plan(plan.kind(), plan.twoWay(), plan.link(), plan.date().shiftedBy(dt), plan.from(), plan.second(), List.of(CorrectionParity.Sort.CLOCK), plan.seed(), plan.value(), plan.sigma(), plan.weight(), plan.biases(), plan.outlier());
        double sign = value.applyAsDouble(later.apply(0)), low = 0, high = 0;
        while (value.applyAsDouble(later.apply(high)) * sign > 0) {
            low = high;
            high += 120;
            if (high > 10000 || high > last.durationFrom(plan.date())) return later.apply(0);
        }
        for (int j = 0; j < 40; j++) if (value.applyAsDouble(later.apply((low + high) / 2)) * sign > 0) low = (low + high) / 2; else high = (low + high) / 2;
        return later.apply(high);
    }

    static Case make(SplittableRandom r, int i, String name, boolean named, boolean moving, MeanElementsParity.World world, Settings set) {
        Mean truth = MeanElementsParity.random(r, world.date().shiftedBy(1e6 * r.nextDouble()));
        PropagationType given = i % 2 == 0 ? PropagationType.MEAN : PropagationType.OSCULATING, kind = i % 4 < 2 ? PropagationType.OSCULATING : PropagationType.MEAN;
        double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : 10).getTolerances(MeanElementsParity.orbit(truth), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
        // from hours to days after the date of the orbit, before it, or on both sides, and sometimes too few measurements
        double span = 86400 * Math.pow(10, 2 * r.nextDouble() - 1), side = i % 3 == 0 ? 0 : i % 3 == 1 ? -1 : -r.nextDouble();
        // four steps of this length end one digit before four times the power of two above it, one second before the first measurement or after the last one
        double most = set.maxStep(), four = 4 * Math.ulp(most) + 4 * most;
        boolean equal = set.minStep() == most;
        if (equal) { span = 2 * four + 1; side = i % 3 == 1 ? -1 : 0; }
        int n = i % 11 == 5 ? 2 : i % 25 == 6 ? 500 : 6 + r.nextInt(40);
        Job real = MeanElementsParity.job(r, truth, 1, tolerances, name);
        var state = new SpacecraftState(MeanElementsParity.orbit(truth)).withMass(truth.mass());
        var p = new DSSTPropagator(new MeanEstimationParity.Steps(set, real).integrator(), kind);
        for (DSSTForceModel m : world.models(name, real)) p.addForceModel(m);
        p.setInitialState(state, PropagationType.MEAN);
        AbsoluteDate first = truth.date().shiftedBy(span * side - 10), last = truth.date().shiftedBy(span * (side + 1) + 10);
        p.propagate(first);
        // with these elements the way back needs no other type
        p.resetInitialState(p.getInitialState(), kind);
        var generator = p.getEphemerisGenerator();
        p.propagate(first, last);
        var ephemeris = generator.getGeneratedEphemeris();

        List<GeodeticPoint> points = Stream.generate(() -> new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble())).limit(4).toList();
        // some stations move, on an Earth that is turned
        List<List<Moving>> moves = points.stream().map(x -> moving ? Moving.some(r, x, truth.date()) : null).toList();
        AbsoluteDate reference = truth.date().shiftedBy(1000 * r.nextDouble());
        List<CartesianOrbit> others = Stream.generate(() -> new CartesianOrbit(PropagationParity.orbit(r, reference, set.mu()))).limit(3).toList();
        double[] when = r.doubles(n).toArray();
        Map<String, Given> numbers = new TreeMap<>();
        Set<String> own = new EstimationParity.World(world.earth(), points, others).satellite().getParametersDrivers().stream().map(ParameterDriver::getName).collect(Collectors.toSet());
        Function<String, Given> number = x -> numbers.computeIfAbsent(x, y -> {
            Given g = EstimationParity.given(r, i, y);
            // some clocks of satellites are minutes off, and then the satellite moves on that long by what its elements say
            double far = i % 9 == 4 && own.contains(y) && y.endsWith("bias") ? 2e5 : 1;
            return new Given(far * g.truth(), far * g.truth() + (g.guess() - g.truth()), g.scale());
        });
        EstimationParity.World truly = new EstimationParity.World(world.earth(), points, moves, others), guessed = new EstimationParity.World(world.earth(), points, moves, others);
        // Orekit fails for positions if the clock of the satellite is to be found (F195 in docs/UPSTREAM-FINDINGS.md)
        boolean positions = truly.satellite().getParametersDrivers().stream().noneMatch(d -> number.apply(d.getName()).scale() > 0);
        boolean seeksEarth = moving && EstimationParity.seeksEarth(number);
        List<Plan> plans = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            // some of the measurements are made at the same time
            // and in some cases the first one second after the date of the orbit, where Orekit then begins, or an attosecond later, which leaves a step whose points have the same dates
            AbsoluteDate date = k % 7 == 6 ? plans.get(k - 1).date() : truth.date().shiftedBy(equal ? (2 * side + 1) * (four * (k == 0 ? 1 : 1 + when[k]) + 1) : k == 0 && i % 9 == 3 ? 1 : span * (side + when[k]));
            if (k == 0 && i % 18 == 12 && !equal) date = date.shiftedBy(TimeOffset.ATTOSECOND);
            // Orekit fails if both stations look for the shift of the Earth (F278 in docs/UPSTREAM-FINDINGS.md)
            Plan any;
            do any = EstimationParity.plan(r, i, k, date, positions); while (seeksEarth && any.kind() != RustMeasurements.Kind.TURN_AROUND_RANGE && any.turned(moves));
            // where a satellite is closest its range hardly changes, and the last digits of the correction for its clock show
            Plan plan = i % 9 == 7 && any.kind() == RustMeasurements.Kind.RANGE_RATE ? closest(any, last.shiftedBy(-10), x -> x.whole(truly, world.earth(), number, reference, true).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {ephemeris.propagate(x.date())}).getEstimatedValue()[0]) : any;
            double[] value = plan.whole(truly, world.earth(), number, reference, true).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {ephemeris.propagate(plan.date())}).getEstimatedValue();
            for (int j = 0; j < value.length; j++) plan.value()[j] = value[j] + plan.sigma()[j] * (r.nextDouble() + r.nextDouble() - 1);
            plans.add(plan);
        }
        Supplier<List<ObservedMeasurement<?>>> java = () -> {
            var w = new EstimationParity.World(world.earth(), points, moves, others);
            return plans.stream().<ObservedMeasurement<?>>map(x -> x.whole(w, world.earth(), numbers::get, reference, false)).toList();
        };
        List<ObservedMeasurement<?>> all = plans.stream().<ObservedMeasurement<?>>map(x -> x.whole(guessed, world.earth(), numbers::get, reference, false)).toList();
        List<String> names = all.stream().flatMap(m -> m.getParametersDrivers().stream()).filter(ParameterDriver::isSelected).map(ParameterDriver::getName).distinct().sorted().toList();
        double[][] shown = names.stream().map(x -> EstimationParity.shown(x, numbers.get(x))).toArray(double[][]::new);
        List<Observation> seen = IntStream.range(0, n).mapToObj(k -> plans.get(k).rust(all.get(k), guessed, world.earth(), reference, names)).toList();

        double error = Math.pow(10, -7 + 4 * r.nextDouble()), area = real.reflection(), drag = real.dragCoefficient();
        double[] e = given == PropagationType.MEAN ? truth.elements().clone()
            : MeanElementsParity.elements(DSSTPropagator.computeOsculatingState(state, new FrameAlignedProvider(GCRF), world.models(name, real)).getOrbit());
        for (int j = 0; j < 6; j++) e[j] += 2 * error * (j == 0 ? e[0] : 1) * (r.nextDouble() - 0.5);
        // which parameters of the forces to look for: all, some or none
        List<String> parameters = List.of();
        if (named) {
            var known = MeanPartialsParity.parameters(world.models(name, real), 0, null);
            int which = r.nextInt(4);
            parameters = which == 0 ? known : known.stream().filter(x -> r.nextInt(known.size()) < which).toList();
            area += 0.2 * (r.nextDouble() - 0.5);
            drag += 0.2 * (r.nextDouble() - 0.5);
        }
        var guess = new Job(new Mean(truth.date(), e, truth.mass()), truth.date(), tolerances, real.area(), area, real.dragArea(), drag, real.values());
        return new Case(guess, given, kind, Math.pow(10, 2 * r.nextDouble()), parameters, java, seen, shown, r.nextBoolean() ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT, i % 5 == 0 ? 1e-6 : 1e-3);
    }

    static DSSTPropagatorBuilder builder(Case c, Settings set, List<DSSTForceModel> models) {
        var builder = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory(MeanElementsParity.orbit(c.guess.start()), c.scale, PositionAngleType.MEAN), new MeanEstimationParity.Steps(set, c.guess), c.kind, c.given);
        builder.setMass(c.guess.start().mass());
        for (var f : models) builder.addForceModel(f);
        for (var d : builder.getPropagationParametersDrivers().getDrivers()) d.setSelected(c.parameters.contains(d.getName()));
        return builder;
    }

    record Result(long values, long bad, double[] java, double[] rust, String text) { }

    static Result compared(RustContext ctx, Settings set, Case c, String name, int i, List<DSSTForceModel> models) {
        double[] java = EstimationParity.orNothing(EstimationParity.orekit(builder(c, set, models), c.java.get(), c.method, c.threshold, s -> MeanElementsParity.elements(s.getOrbit())));
        double[] rust = EstimationParity.numbers(RustEstimation.fitMean(ctx, set.elements(c.given, c.kind), c.guess, c.scale, c.parameters, c.others, c.rust, c.method, c.threshold, 30, 50));
        var text = new StringBuilder();
        long bad = 0;
        if (Double.isNaN(java[0]) != Double.isNaN(rust[0])) { bad++; text.append("  %s %d: Orekit %s, Rust %s%n".formatted(name, i, java[0], Double.isNaN(rust[0]) ? rust[1] : rust[0])); }
        else if (!Double.isNaN(java[0])) for (int j = 0; j < java.length; j++) if (!MathParity.same(java[j], rust[j]) && bad++ < 3)
            text.append("  %s %d (%s, %s to %s, %d measurements, %s and %d others), value %d: Orekit %s, Rust %s%n".formatted(name, i, c.method, c.given, c.kind, c.rust.size(), c.parameters, c.others.length, j, java[j], rust[j]));
        String reasons = EstimationParity.reasons(java, rust);
        if (reasons != null) { bad++; text.append("  %s %d: %s%n".formatted(name, i, reasons)); }
        return new Result(java.length, bad, java, rust, text.toString());
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 40;
        // a title has spaces
        String titles = String.join(" ", args).replaceFirst("\\S+ ?", "");
        boolean compared = false;
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        long failures = 0;
        try (RustContext ctx = new RustContext(data); RustWeather weather = new RustWeather(ctx, Setup.weather(data));
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), date.shiftedBy(-120 * 86400), date.shiftedBy(120 * 86400))) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
            Moving.open(data, earth, date.shiftedBy(-60 * 86400), date.shiftedBy(60 * 86400));
            var world = MeanElementsParity.World.of(date, earth, planets, weather);
            for (String title : List.of("zonal 6", "J2 squared", "tesseral 4x4", "Moon", "planets", "sunlight", "Harris-Priester drag", "all 6x6", "zonal 6 with parameters", "tesseral 4x4 with parameters", "Moon with parameters",
                "sunlight with parameters", "Harris-Priester drag with parameters", "NRLMSISE-00 drag with parameters", "all 6x6 with parameters", "all 4x4 with own values", "all 4x4 with own values with parameters", "zonal 6 in equal steps", "zonal 6 of other attraction", "zonal 6 of other attraction with parameters", "all 4x4 of other attraction with parameters")) {
                if (args.length > 1 && Arrays.stream(titles.split(",")).noneMatch(title::equals)) continue;
                compared = true;
                boolean named = title.endsWith(" with parameters");
                String name = title.replace(" with parameters", "").replace(" in equal steps", "");
                Settings given = world.settings(name), set = title.endsWith("equal steps") ? given.equalSteps(Math.nextDown(4096.0)) : given;
                // one more for every four has stations that move
                int total = n + (n + 3) / 4;
                var results = IntStream.range(0, total).parallel().mapToObj(i -> {
                    var r = Seeds.random(title.hashCode() + 1_000_003L * i);
                    Case c = null;
                    // some measurements cannot be made
                    while (c == null) try { c = make(r, i, name, named, i >= n, world, set); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { }
                    return compared(ctx, set, c, title, i, world.models(name, c.guess));
                }).toList();
                results.forEach(x -> System.out.print(x.text));
                long bad = results.stream().mapToLong(Result::bad).sum();
                System.out.printf("%-4s orbits by mean elements, %s: %d fits, %,d iterations, %,d values, %,d differ (Orekit throws for %d, Rust says %s; middle rms %.2f)%n", bad == 0 ? "PASS" : "FAIL", title, total, results.stream().filter(x -> !Double.isNaN(x.java[0])).mapToLong(x -> (long) x.java[0]).sum(),
                    results.stream().mapToLong(Result::values).sum(), bad, results.stream().filter(x -> Double.isNaN(x.java[0])).count(), results.stream().filter(x -> Double.isNaN(x.rust[0])).collect(Collectors.groupingBy(x -> (int) x.rust[1], TreeMap::new, Collectors.counting())),
                    results.stream().filter(x -> x.java.length > 8).mapToDouble(x -> x.java[8]).sorted().skip(results.stream().filter(x -> x.java.length > 8).count() / 2).findFirst().orElse(Double.NaN));
                failures += bad;
            }
        }
        if (!compared) throw new IllegalArgumentException("no title is one of " + titles);
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
