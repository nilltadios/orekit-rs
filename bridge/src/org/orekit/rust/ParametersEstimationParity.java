package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.attitudes.AttitudeProvider;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.errors.*;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.modifiers.RangeTroposphericDelayModifier;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.frames.Frame;
import org.orekit.models.earth.troposphere.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.rust.EstimationParity.Given;
import org.orekit.rust.ForceParity.Around;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustForces.*;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ForceParity.*;

/**
 * Compares orbit determination with parameters that change over time with Orekit, bit for bit: those of drag and empirical accelerations as in {@link ForceParametersParity}, and delays at zenith that follow each other in
 * time. Some of them are to be found, some have limits that are reached, and several forces share a name.
 */
public final class ParametersEstimationParity {
    private static final String[] WAYS = {"fits", "extended filters", "unscented filters", "smoothed after the extended", "smoothed after the unscented"};
    private static final String CENTRAL = org.orekit.forces.gravity.NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT;

    /** Forces for both sides, always the same ones for the same seed, but new. */
    record Forces(List<ForceModel> java, List<Force> rust) {
        static Forces draw(long seed, Around around, ParametersParity.Kinds kinds) {
            SplittableRandom r = Seeds.random(seed);
            var drawn = new ForceParametersParity.Drawn(r, around, kinds);
            // a few are enough; AllParametersParity looks for more
            drawn.left = 8;
            List<ForceParametersParity.Model<Force, ForceModel>> all = Stream.generate(drawn::force).limit(1 + r.nextInt(3)).toList();
            return new Forces(all.stream().map(ForceParametersParity.Model::java).toList(), all.stream().map(ForceParametersParity.Model::rust).toList());
        }
        Stream<ParameterDriver> selected() { return java.stream().flatMap(f -> f.getParametersDrivers().stream()).filter(ParameterDriver::isSelected); }
    }

    /** A delay at zenith that may change over time, for both sides; {@code parts} are the models in the order in which they were given. */
    record Delays(TroposphericModel java, List<EstimatedModel> parts, List<RustDelayModels.Troposphere> models, RustParameters.Delay first, List<Change<RustParameters.Delay>> changes) {
        static Delays draw(long seed, Around w, ParametersParity.Kinds kinds) {
            SplittableRandom r = Seeds.random(seed);
            TimeScale utc = TimeScalesFactory.getUTC();
            List<EstimatedModel> parts = new ArrayList<>();
            List<RustDelayModels.Troposphere> models = new ArrayList<>();
            List<Change<RustParameters.Delay>> changes = new ArrayList<>();
            RustParameters.Delay first = null;
            TimeSpanEstimatedModel spans = null;
            for (int k = 0, n = 1 + r.nextInt(5); k < n; k++) {
                double[] weather = {3000 * r.nextDouble(), 1e5 - 3e4 * r.nextDouble(), 260 + 40 * r.nextDouble(), 2000 * r.nextDouble()}, a = {1.1e-3 + 2e-4 * r.nextDouble(), 4e-4 + 3e-4 * r.nextDouble()};
                var mapping = RustTroposphere.Mapping.values()[r.nextInt(6)];
                double delay = uniform(r, 1.5, 3);
                var model = new EstimatedModel(new ModifiedSaastamoinenModel(DelayPartialsParity.weather(weather)), DelayPartialsParity.function(mapping, a, utc), delay);
                ParameterDriver d = model.getParametersDrivers().getFirst();
                boolean named = r.nextInt(5) == 0;
                if (named) { d.setName(List.of("\ud835\udefc", "a", "total zenith delay 2").get(r.nextInt(3))); kinds.count("another name of a delay"); }
                d.setSelected(r.nextInt(3) > 0);
                boolean limited = r.nextInt(3) == 0;
                if (limited) { d.setMinValue(delay - 0.05 * r.nextDouble()); d.setMaxValue(delay + 0.05 * r.nextDouble()); }
                // otherwise it has its own limits on both sides
                boolean changed = named || limited || d.isSelected();
                if (!changed) kinds.count("a delay as it was made");
                var rust = new RustParameters.Delay(delay, changed ? List.of(Adjusted.of(0, d)) : List.of());
                parts.add(model);
                models.add(new RustDelayModels.Troposphere(new RustDelayModels.Whole(RustTroposphere.Model.MODIFIED_SAASTAMOINEN, 0, new RustDelayModels.Constant(weather)), new RustDelayModels.Function(mapping, a, null)));
                if (k == 0) { first = rust; spans = new TimeSpanEstimatedModel(model, utc); continue; }
                boolean before = r.nextInt(3) == 0;
                AbsoluteDate date = w.dates(r, 1).getFirst();
                if (before) spans.addTroposphericModelValidBefore(model, date); else spans.addTroposphericModelValidAfter(model, date);
                changes.add(new Change<>(before, date, rust));
            }
            boolean alone = changes.isEmpty() && r.nextBoolean();
            kinds.count(changes.isEmpty() ? "one delay at zenith" : "delays by spans of time");
            return new Delays(alone ? parts.getFirst() : spans, parts, models, first, changes);
        }

        /** The model at a date and its delay as Orekit takes it from all parameters. */
        Map.Entry<Integer, Double> at(AbsoluteDate date) {
            if (!(java instanceof TimeSpanEstimatedModel spans)) return Map.entry(0, java.getParametersDrivers().getFirst().getValue());
            double[] all = spans.getParametersDrivers().stream().mapToDouble(ParameterDriver::getValue).toArray();
            return Map.entry(parts.indexOf(spans.getTroposphericModel(date)), spans.extractParameters(all, date)[0]);
        }
    }

    /** Moves all that is to be found away from the first guess, the same way for one name, whatever the limits are. */
    static void move(Stream<ParameterDriver> drivers, long seed) {
        Map<String, Double> values = new HashMap<>();
        drivers.filter(ParameterDriver::isSelected).forEach(d -> {
            double x = values.computeIfAbsent(d.getName(), name -> d.getValue() + 2 * d.getScale() * uniform(Seeds.random(seed + name.hashCode()), -1, 1) * (name.contains("zenith") ? 0.1 : 1));
            d.setMinValue(Double.NEGATIVE_INFINITY);
            d.setMaxValue(Double.POSITIVE_INFINITY);
            d.setValue(x);
        });
    }

    /** How a position, with or without velocity, or a range is measured, and when it is left out; Orekit decides that with all that was added before, so the delay comes first. */
    record Seen(EstimationParity.Plan plan, Outlier outlier) {
        ObservedMeasurement<?> java(EstimationParity.World w, AbsoluteDate reference, TroposphericModel air) {
            ObservedMeasurement<?> m = plan.whole(w, earth, name -> new Given(0, 0, 0), reference, false);
            if (m instanceof Range x) x.addModifier(new RangeTroposphericDelayModifier(air));
            if (outlier != null) EstimationParity.addFilter(m, outlier);
            return m;
        }

        Observation rust(EstimationParity.World w, AbsoluteDate reference, List<ZenithDelay> air) {
            Observation o = plan.rust(plan.whole(w, earth, name -> new Given(0, 0, 0), reference, false), w, earth, reference, List.of());
            Measurement s = o.station();
            if (s == null) return new Observation(o.date(), null, null, o.value(), o.sigma(), o.weight(), o.bias(), o.found(), outlier, o.covariance());
            Details d = s.details();
            var details = new Details(d.clocks(), d.offsets(), List.of(Effect.troposphere(air)), d.moves(), d.shifts(), d.chosen());
            return new Observation(o.date(), new Measurement(s.kind(), s.twoWay(), s.date(), s.stateDate(), s.state(), s.station(), s.near(), s.axes(), s.second(), s.signal(), details), null, o.value(), o.sigma(), o.weight(), o.bias(), o.found(), outlier, o.covariance());
        }
    }

    static NumericalPropagatorBuilder builder(CartesianOrbit guess, double scale, double tolerance, AttitudeProvider law, List<ForceModel> forces) {
        var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory(guess, scale), new ForceEstimationParity.Steady(tolerance));
        builder.setMass(500);
        builder.setAttitudeProvider(law);
        for (ForceModel f : forces) builder.addForceModel(f);
        return builder;
    }

    static List<ParameterDriver> selected(ParameterDriversList all) { return all.getDrivers().stream().filter(ParameterDriver::isSelected).<ParameterDriver>map(d -> d).toList(); }

    static boolean limited(List<ParameterDriver> all) { return all.stream().anyMatch(d -> d.getValue() == d.getMinValue() || d.getValue() == d.getMaxValue()); }

    static final class Counts {
        final long[] bad = new long[WAYS.length + 1], all = new long[WAYS.length + 1], none = new long[WAYS.length + 1], lost = new long[WAYS.length + 1];
        int cases, parameters;
    }

    static void run(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, int cases) {
        var kinds = new ParametersParity.Kinds("one delay at zenith", "delays by spans of time", "another name of a delay", "several delays to be found", "a delay that is known", "a force at one of its limits", "a delay at one of its limits",
            "drag by spans of time", "coefficients along time", "empirical by spans of time", "a name of several forces to be found", "parameters of forces that are known", "nothing of the forces to be found", "a first value outside the limits", "a delay as it was made",
            "with the change of the density by formulas", "with other values once joined", "backwards");
        Counts counts = new Counts();
        long[] seeds = Seeds.random(91).longs(cases).toArray();
        IntStream.range(0, cases).parallel().filter(i -> ONE < 0 || i == ONE).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            // what can be compared is drawn until there are measurements: an orbit that leaves the air of a model, or a date without a coefficient, has none
            while (!one(ctx, planets, field, i, r, kinds, counts)) { }
        });
        String[] names = Stream.concat(Stream.of(WAYS), Stream.of("parameters of the delays and their order")).toArray(String[]::new);
        for (int way = 0; way < names.length; way++) report(names[way] + String.format(", %d cases with %d parameters", counts.cases, counts.parameters), counts.bad[way], counts.all[way],
            way == WAYS.length ? "" : String.format(" (without a result %d, not to be compared %d)", counts.none[way], counts.lost[way]));
        boolean all = cases < 200 || ONE >= 0 || kinds.all();
        System.out.println((all ? "PASS" : "FAIL") + " kinds of cases: " + kinds);
        if (!all) failures++;
    }

    static boolean one(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, int i, SplittableRandom r, ParametersParity.Kinds kinds, Counts counts) {
        CartesianOrbit truth = PropagationParity.orbit(r, DATE.shiftedBy(r.nextDouble() * 1e6), field.getMu());
        AbsoluteDate start = truth.getDate();
        double length = (i % 3 == 0 ? -1 : 1) * uniform(r, 3000, 2e4);
        var around = new Around(truth, start, length);
        long seed = r.nextLong(), turned = r.nextLong(), other = r.nextLong(), moved = r.nextLong();
        var own = new ParametersParity.Kinds();
        Forces real = Forces.draw(seed, around, own);
        if (real.java.contains(null)) return false;
        move(real.selected(), moved);

        // measurements of the true orbit
        AttitudeProvider drawn = law(Seeds.random(turned));
        boolean[] still = {false};
        AttitudeProvider law = new ForceParametersParity.Calm(drawn, () -> still[0] = true);
        var p = PropagationParity.java(truth, ToleranceProvider.getDefaultToleranceProvider(1e-3).getTolerances(truth, OrbitParamsType.CARTESIAN), (Frame) null, null, real.java.toArray(ForceModel[]::new));
        p.setAttitudeProvider(law);
        p.setInitialState(new SpacecraftState(truth, law.getAttitude(truth, start, GCRF)).withMass(500));
        var generator = p.getEphemerisGenerator();
        try { p.propagate(start.shiftedBy(length * 1.01)); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return false; }
        var ephemeris = generator.getGeneratedEphemeris();
        AbsoluteDate middle = start.shiftedBy(length / 2);
        var below = earth.transform(ephemeris.propagate(middle).getPosition(), GCRF, middle);
        List<GeodeticPoint> points = Stream.generate(() -> new GeodeticPoint(0.9 * below.getLatitude() + uniform(r, -0.1, 0.1), below.getLongitude() + uniform(r, -0.3, 0.3), uniform(r, 0, 3000))).limit(3).toList();
        var there = new EstimationParity.World(earth, points, List.of());
        Delays truly = Delays.draw(other, around, own);
        move(truly.java.getParametersDrivers().stream(), moved);
        int n = 10 + r.nextInt(25);
        double noise = FastMath.pow(10, -3 * r.nextDouble());
        List<Seen> seen = new ArrayList<>();
        for (double x : r.doubles(n).sorted().toArray()) {
            AbsoluteDate date = start.shiftedBy(x * length);
            int size = List.of(1, 1, 3, 6).get(r.nextInt(4));
            double[] sigma = IntStream.range(0, size).mapToDouble(j -> j < 3 ? noise : noise / 1000).toArray(), weight = new double[size];
            Arrays.fill(weight, 1);
            var plan = new EstimationParity.Plan(size == 1 ? Kind.RANGE : null, r.nextBoolean(), null, date, r.nextInt(3), 0, List.of(), 0, new double[size], sigma, weight, null, null);
            var one = new Seen(plan, r.nextInt(6) == 0 ? new Outlier(3, 5, false) : null);
            double[] value = one.java(there, start, truly.java).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {ephemeris.propagate(date)}).getEstimatedValue();
            for (int j = 0; j < size; j++) plan.value()[j] = value[j] + sigma[j] * (r.nextDouble() - 0.5);
            seen.add(one);
        }

        // what the parameters are for Rust
        var settings = new RustPropagation.Settings(null, planets, Set.of(), false, rustWeather, 0, field.getMu(), Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 300, false, 1);
        Forces known = Forces.draw(seed, around, new ParametersParity.Kinds());
        Delays air = Delays.draw(other, around, new ParametersParity.Kinds());
        More more = More.of(RustManeuvers.Law.of(drawn), known.rust);
        var alone = RustForces.describe(ctx, settings, more);
        var described = RustForces.describe(ctx, settings, more.joined());
        boolean ranges = seen.stream().anyMatch(s -> s.plan.kind() != null);
        var sought = new ParameterDriversList();
        if (ranges) for (var d : air.java.getParametersDrivers()) if (d.isSelected()) sought.add(d);
        sought.sort();
        List<String> delays = sought.getDrivers().stream().map(ParameterDriver::getName).toList();
        var zenith = RustParameters.zenith(ctx, delays, air.first, air.changes);
        List<ParameterDriver> all = air.java.getParametersDrivers();
        long[] want = LongStream.concat(LongStream.of(all.size()), all.stream().flatMapToLong(d -> Arrays.stream(new ParametersParity.Out().add(d).take()))).toArray();
        long wrong = Arrays.equals(want, zenith.drivers()) ? 0 : 1;
        for (int k = 0; k < 20; k++) {
            AbsoluteDate date = k < air.changes.size() ? air.changes.get(k).date() : around.dates(r, 1).getFirst();
            var span = zenith.spans().stream().filter(s -> !s.since().isAfter(date)).reduce((a, b) -> b).orElseThrow();
            var expected = air.at(date);
            if (expected.getKey() != span.model() || !MathParity.same(expected.getValue(), span.delay())) wrong++;
        }
        List<ZenithDelay> spans = zenith.spans().stream().map(s -> new ZenithDelay(s.since().isInfinite() ? null : s.since(), s.delay(), air.models.get(s.model()), s.found())).toList();
        var here = new EstimationParity.World(earth, points, List.of());
        List<Observation> observations = seen.stream().map(s -> s.rust(here, start, spans)).toList();
        double[][] others = sought.getDrivers().stream().map(d -> new double[] {d.getValue(), d.getScale(), d.getMinValue(), d.getMaxValue()}).toArray(double[][]::new);

        PVCoordinates pv = truth.getPVCoordinates();
        double error = FastMath.pow(10, 3 * r.nextDouble()), scale = FastMath.pow(10, 2 * r.nextDouble()), tolerance = r.nextBoolean() ? 0.01 : 1;
        var guess = new CartesianOrbit(new PVCoordinates(new Vector3D(1, pv.getPosition(), error, ManeuverParity.vector(r)), new Vector3D(1, pv.getVelocity(), error / 1000, ManeuverParity.vector(r))), GCRF, start, field.getMu());
        List<String> names = described.names();
        List<ParameterDriver> first = selected(builder(guess, scale, tolerance, law, known.java).getPropagationParametersDrivers());
        if (!first.stream().map(ParameterDriver::getName).toList().equals(names)) wrong++;
        int size = 6 + names.size() + delays.size();
        double[] sigma = new double[size];
        for (int j = 0; j < size; j++) sigma[j] = j < 3 ? error : j < 6 ? error / 1000 : uniform(r, 0.1, 3) * (j < 6 + names.size() ? first.get(j - 6).getScale() : 0.1);
        double[][] covariance = new double[size][size], added = new double[size][size];
        for (int j = 0; j < size; j++) for (int k = 0; k <= j; k++) {
            covariance[j][k] = covariance[k][j] = sigma[j] * sigma[k] * (j == k ? 1 : 0.1 * (r.nextDouble() - 0.5));
            added[j][k] = added[k][j] = i % 5 == 0 ? 0 : 1e-8 * covariance[j][k];
        }
        Method method = r.nextBoolean() ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT;
        Spread spread = r.nextBoolean() ? new Spread(0, 0, r.nextInt(2)) : new Spread(uniform(r, 0.1, 1), 2, 0);

        double[][][] java = new double[WAYS.length][][], rust = new double[WAYS.length][][];
        int few = FastMath.min(12, n);
        for (int way = 0; way < 3; way++) {
            // that no estimator has touched
            Forces fresh = Forces.draw(seed, around, new ParametersParity.Kinds());
            Delays delay = Delays.draw(other, around, new ParametersParity.Kinds());
            var w = new EstimationParity.World(earth, points, List.of());
            var builder = builder(guess, scale, tolerance, new ForceParametersParity.Calm(law(Seeds.random(turned)), () -> still[0] = true), fresh.java);
            List<ObservedMeasurement<?>> measurements = seen.stream().<ObservedMeasurement<?>>map(s -> s.java(w, start, delay.java)).toList();
            if (way == 0) java[0] = new double[][] {EstimationParity.orekit(builder, measurements, method, 1e-3)};
            else {
                Smoothed s = EstimationParity.orekitFilter(builder, measurements, way == 1 ? n : few, covariance, EstimationParity.provider(covariance, added, null, 0), way == 1 ? null : spread);
                java[way] = EstimationParity.because(s.why(), s.after());
                java[way + 2] = s.smoothed();
            }
            own.count("a force at one of its limits", limited(selected(builder.getPropagationParametersDrivers())));
            own.count("a delay at one of its limits", ranges && limited(delay.java.getParametersDrivers().stream().filter(ParameterDriver::isSelected).toList()));
        }
        var set = settings.with(List.of(more.joined()));
        var job = new RustPropagation.Job(start, guess.getPVCoordinates(), 500, new double[2][7], start, 0, 1.3, 0, 2.2);
        var model = new RustEstimation.Model(described.columns(), List.of(), others, scale, tolerance);
        // a fit that Orekit gives up like this can go on for very long
        rust[0] = java[0][0] == EstimationParity.LOST ? java[0] : new double[][] {EstimationParity.numbers(RustEstimation.fit(ctx, set, job, model, observations, method, 1e-3, 30, 50))};
        for (int way = 1; way < 3; way++) {
            Smoothed s = RustEstimation.smooth(ctx, set, job, model, way == 1 ? observations : observations.subList(0, few), way == 1 ? null : spread, covariance, added);
            rust[way] = EstimationParity.because(s.why(), s.after());
            rust[way + 2] = s.smoothed();
        }

        own.count("several delays to be found", delays.size() > 1);
        own.count("a delay that is known", all.stream().anyMatch(d -> !d.isSelected()));
        List<String> taken = known.selected().map(ParameterDriver::getName).toList();
        own.count("a name of several forces to be found", known.java.stream().flatMap(f -> f.getParametersDrivers().stream()).filter(d -> names.contains(d.getName())).count() > names.size() && !taken.isEmpty());
        own.count("parameters of forces that are known", known.java.stream().flatMap(f -> f.getParametersDrivers().stream()).anyMatch(d -> !d.isSelected() && !d.getName().equals(CENTRAL)));
        own.count("nothing of the forces to be found", names.isEmpty());
        own.count("a first value outside the limits", Forces.draw(seed, around, new ParametersParity.Kinds()).selected().anyMatch(d -> !(d.getValue() >= d.getMinValue() && d.getValue() <= d.getMaxValue())));
        own.count("with the change of the density by formulas", ForcePartialsParity.Names.byFormulas(known.java, names, true));
        own.count("with other values once joined", !Arrays.equals(alone.drivers(), described.drivers()));
        own.count("backwards", length < 0);
        String what = "     case " + i + ", " + known.java.stream().map(f -> f.getClass().getSimpleName()).toList() + " " + names + " " + delays + ": ";
        synchronized (counts) {
            own.count("where Orekit finds no rate of the attitude (F75)", still[0]);
            kinds.add(own);
            counts.cases++;
            counts.parameters += names.size() + delays.size();
            counts.all[WAYS.length] += 22;
            counts.bad[WAYS.length] += wrong;
            if (wrong > 0) System.out.println(what + "other parameters: " + Arrays.toString(want) + " got " + Arrays.toString(zenith.drivers()) + " " + zenith.spans() + " " + first.stream().map(ParameterDriver::getName).toList());
            for (int way = 0; way < WAYS.length; way++) {
                String difference = compare(way, java, rust, counts);
                if (difference != null) System.out.println(what + WAYS[way] + ", " + difference);
            }
        }
        return true;
    }

    /** What is different between the reasons for which a fit, way 0, or a filter ends without a result. */
    static String reasons(int way, double[][] java, double[][] rust) { return way == 0 ? rust[0].length == 0 ? null : EstimationParity.reasons(java[0], rust[0]) : EstimationParity.reasons(java, rust); }

    /** What differs first, if something does, by the rules of {@link ForceEstimationParity}. */
    static String compare(int way, double[][][] java, double[][][] rust, Counts counts) {
        double[][] want = java[way], got = rust[way];
        if (Arrays.asList(java[way < 3 ? way : way - 2]).contains(EstimationParity.LOST)) counts.lost[way]++;
        if (way > 2 && Arrays.asList(java[way - 2]).contains(EstimationParity.LOST)) return null;
        if (want == null || want[0] == null || want[0].length > 0 && Double.isNaN(want[0][0])) counts.none[way]++;
        String first = way < 3 ? reasons(way, want, got) : null;
        if (first != null) counts.bad[way]++;
        for (int k = 0; k < got.length && (want == null || want[k] != EstimationParity.LOST); k++) for (int j = 0; j < got[k].length; j++) {
            // where Orekit throws, Rust gives no numbers, or zeros for what was smoothed
            double a = want == null ? 0 : want[k] == null || want[k].length <= j ? Double.NaN : want[k][j], b = got[k][j];
            // Orekit's estimates are not of the result if its last step was rejected
            if (way == 0 && want[0].length > 1 && j >= want[0].length) break;
            // a state that is not a number has numbers next to it in Orekit only
            if (way > 0 && way < 3 && j > 0 && want[k] != null && Double.isNaN(want[k][0])) break;
            counts.all[way]++;
            if (way == 0 && Double.isNaN(a) && Double.isNaN(b) && j == 0) break;
            if (!PartialsParity.differ(a, b)) continue;
            counts.bad[way]++;
            if (first == null) first = String.format("row %d value %d: want %s got %s", k, j, a, b);
        }
        return first;
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        ForceParity.compare((ctx, planets, field, gravity) -> run(ctx, planets, field, cases));
    }
}
