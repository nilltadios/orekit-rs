package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.AttitudeProvider;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.estimation.measurements.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel;
import org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.NRLMSISE00;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.propagation.events.DateDetector;
import org.orekit.rust.ForceParity.*;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustEvents.Limit;
import org.orekit.rust.RustForces.More;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static org.orekit.rust.ForceParity.*;

/** Compares orbits, dates and durations of burns, found from positions, velocities and ranges, with those of Orekit's batch least squares and extended Kalman filter, bit for bit. */
public final class BurnEstimationParity {
    private static int one = ONE;
    /** Whether measurements are made exactly where a burn starts or stops, or where there is an impulse, without which there are none here. */
    private static boolean edges = false;
    private static final String[] WAYS = {"fits", "extended filters", "smoothed after them"};
    /** Which of start, stop, median and duration to find for one burn. */
    private static final int[] SETS = {1, 2, 3, 4, 8, 12, 0};
    private static final String[] TIMINGS = {"_START", "_STOP", "_MEDIAN", "_DURATION"};

    /** One burn; {@code engine} if it is one of the less common forces in Rust. */
    private record Plan(String name, AbsoluteDate from, double duration, double thrust, double isp, Vector3D direction, boolean engine, AttitudeProvider own, int set) {
        Maneuver java() { return new Maneuver(own, new DateBasedManeuverTriggers(name, from, duration), new BasicConstantThrustPropulsionModel(thrust, isp, direction, Control3DVectorCostType.TWO_NORM, name)); }
        /** What really happened. */
        Plan moved(double start, double stop) { return new Plan(name, from.shiftedBy(start), duration + stop - start, thrust, isp, direction, engine, own, set); }
        RustManeuvers.Maneuver rust(AttitudeProvider law) {
            var burn = RustManeuvers.Maneuver.burn(from, duration, thrust, isp, direction, RustManeuvers.Law.of(own == null ? law : own), Control3DVectorCostType.TWO_NORM);
            return own == null ? burn.inOwnAttitude() : burn;
        }
        RustForces.Force force() {
            return RustForces.Force.engine(RustForces.Trigger.during(RustEvents.Driven.of(from, from.shiftedBy(duration)).now().detector()), RustForces.Thrust.basic(thrust, isp, direction, Control3DVectorCostType.TWO_NORM),
                own == null ? null : RustManeuvers.Law.of(own));
        }
    }

    /** A range or its rate from a station, there and back. */
    private record Seen(Kind kind, AbsoluteDate date, GeodeticPoint point, double[] value, double accuracy) {
        ObservedMeasurement<?> java() {
            var station = new GroundStation(new TopocentricFrame(earth, point, "station"));
            var satellite = new ObservableSatellite(0);
            for (var part : List.of(station, satellite)) for (var d : part.getParametersDrivers()) d.setReferenceDate(DATE);
            return MeasurementParity.measured(kind, true, station, null, satellite, date, value, new double[] {accuracy}, new double[] {1}, GCRF, EstimationParity.FREQUENCY, EstimationParity.WAVELENGTH, new org.orekit.estimation.measurements.gnss.AmbiguityCache());
        }
        Observation rust() {
            var station = new Measurement(kind, true, date, date, PVCoordinates.ZERO, point, 0, Rotation.IDENTITY, null, new double[] {EstimationParity.WAVELENGTH, 0}, null);
            return new Observation(date, station, null, value, new double[] {accuracy}, new double[] {1}, new int[] {-1}, null, null);
        }
    }

    /** The dates of the measurements, the earliest exactly where a burn starts or stops before the satellite's start, or 1 s later: a batch turns from backwards to forwards 1 s before the first measurement. */
    private static List<AbsoluteDate> turned(List<AbsoluteDate> dates, AbsoluteDate start, List<Plan> burns, double later) {
        var edge = burns.stream().filter(b -> b.set != 0).flatMap(b -> Stream.of(b.from, b.from.shiftedBy(b.duration))).filter(d -> d.durationFrom(start) < -100).findFirst();
        if (edge.isEmpty()) return dates;
        List<AbsoluteDate> all = new ArrayList<>();
        for (int k = 0; k < dates.size(); k++) all.add(dates.get(k).isAfter(edge.get()) ? dates.get(k) : edge.get().shiftedBy(2 * k));
        AbsoluteDate first = all.stream().min(Comparator.naturalOrder()).get();
        all.set(all.indexOf(first), edge.get().shiftedBy(later));
        // in the order of the time from the start of the arc
        return dates.get(0).isAfter(dates.get(dates.size() - 1)) ? all.stream().sorted(Comparator.reverseOrder()).toList() : all.stream().sorted().toList();
    }

    /** The same number of dates, where one is that of each of the others between the first and the last. */
    private static List<AbsoluteDate> met(List<AbsoluteDate> dates, List<AbsoluteDate> others) {
        List<AbsoluteDate> all = new ArrayList<>(dates);
        for (AbsoluteDate d : others) {
            int k = (int) all.stream().filter(x -> x.isBefore(d) == all.getFirst().isBefore(d)).count();
            if (k > 0 && k < all.size() && !all.contains(d) && all.getFirst().isBefore(d) != all.getLast().isBefore(d)) all.set(k - 1, d);
        }
        return all;
    }

    private static List<ForceModel> usual(boolean light, boolean air) {
        List<ForceModel> all = new ArrayList<>();
        if (light) all.add(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(12, 1.3)));
        if (air) all.add(new DragForce(new NRLMSISE00(weather, sun, earth), new IsotropicDragBuilder(10).addDragCoeff(2.2).build()));
        return all;
    }

    private static void compare(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, int cases, long series) {
        long[] seeds = Seeds.random(900 + series).longs(cases).toArray();
        long[] bad = new long[3], all = new long[3], none = new long[3], how = new long[6];
        // why Rust gives no fit: codes of RustEstimation
        Map<Integer, Integer> why = new TreeMap<>();
        IntStream.range(0, cases).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
            SplittableRandom r = new SplittableRandom(seeds[i]);
            CartesianOrbit truth = PropagationParity.orbit(r, DATE.shiftedBy(r.nextDouble() * 1e6), field.getMu());
            AbsoluteDate start = truth.getDate();
            double length = (i % 3 == 0 ? -1 : 1) * uniform(r, 3000, 2e4), before = r.nextInt(3) == 0 ? -0.4 : 0;
            boolean light = r.nextInt(3) == 0, air = r.nextInt(3) == 0;
            AttitudeProvider law = law(r);
            List<Plan> burns = new ArrayList<>(), real = new ArrayList<>();
            for (int k = 0, n = 1 + r.nextInt(3); k < n; k++) {
                // one in five goes on at the start, and a few start or end there
                double duration = r.nextInt(8) == 0 ? uniform(r, 1, 20) : uniform(r, 60, 900), offset = switch (r.nextInt(12)) {
                    case 0, 1 -> -duration * r.nextDouble();
                    case 2 -> 0;
                    case 3 -> -duration;
                    default -> length * uniform(r, before + 0.05, 0.9);
                };
                int set = k == 0 ? SETS[r.nextInt(6)] : SETS[r.nextInt(7)];
                // the start of a burn that goes on at the start changes nothing, so no fit can find it: ask for it only now and then
                if (offset <= 0 && offset > -duration && r.nextInt(4) > 0) set = r.nextBoolean() ? 2 : 8;
                if (offset == -duration && r.nextInt(4) > 0) set = 0;
                if (edges && i % 2 == 0) set = 0;
                var burn = new Plan("burn " + k, start.shiftedBy(offset), duration, Math.pow(10, uniform(r, 0, 2.5)), uniform(r, 200, 400), ManeuverParity.vector(r), r.nextInt(3) == 0, r.nextBoolean() ? null : law(r), set);
                burns.add(burn);
                // now and then a start after the stop or a duration below 0 is tried on the way
                double error = r.nextInt(6) == 0 ? duration : 0.2 * Math.min(duration, 60);
                real.add(burn.moved(set == 0 ? 0 : error * (r.nextDouble() - 0.5), set == 0 ? 0 : error * (r.nextDouble() - 0.5)));
                // a duration that grows a lot from the first guess
                if (i % 5 == 2 && set >= 8) real.set(k, burn.moved(-duration, duration));
            }
            Map<String, Parameter> ids = new TreeMap<>();
            List<Plan> engines = burns.stream().filter(Plan::engine).toList(), usual = burns.stream().filter(b -> !b.engine).toList();
            for (Plan b : burns) for (int k = 0; k < 4; k++) if ((b.set >> k & 1) != 0) {
                Limit limit = Limit.values()[k];
                ids.put(b.name + TIMINGS[k], b.engine ? Parameter.timingOf(engines.indexOf(b), limit) : Parameter.timing(usual.indexOf(b), limit));
            }
            for (Plan b : usual) if (r.nextInt(3) == 0) ids.put(b.java().getPropulsionModel().getParametersDrivers().get(0).getName(), Parameter.thrust(usual.indexOf(b)));
            if (light && r.nextBoolean()) ids.put(RadiationSensitive.REFLECTION_COEFFICIENT, Parameter.REFLECTION_COEFFICIENT);
            if (air && r.nextBoolean()) ids.put(DragSensitive.DRAG_COEFFICIENT, Parameter.DRAG_COEFFICIENT);
            List<String> chosen = List.copyOf(ids.keySet());

            // these have random numbers of their own, so that the other cases stay as they are
            SplittableRandom q = new SplittableRandom(~seeds[i]);
            AbsoluteDate kick = start.shiftedBy(length * uniform(q, before + 0.05, 0.9));
            Vector3D change = ManeuverParity.vector(q).scalarMultiply(Math.pow(10, uniform(q, -2, 1)));
            AttitudeProvider turned = q.nextBoolean() ? null : law(q);
            java.util.function.Supplier<ImpulseManeuver> impulse = () -> new ImpulseManeuver(new DateDetector(kick), turned, change, 300);
            var pushed = RustManeuvers.Maneuver.impulse(kick, RustImpulses.Aim.of(change), 300, RustManeuvers.Law.of(turned == null ? law : turned), Control3DVectorCostType.TWO_NORM);
            var maneuvers = new ArrayList<>(usual.stream().map(b -> b.rust(law)).toList());
            if (edges) maneuvers.add(turned == null ? pushed.inOwnAttitude() : pushed);

            int n = 8 + r.nextInt(16);
            double noise = Math.pow(10, -3 * r.nextDouble());
            List<Observation> seen = new ArrayList<>();
            List<Seen> plans = new ArrayList<>();
            // signals look at the satellite a little earlier, and Orekit has no rates of the derivatives by dates of burns
            boolean signals = r.nextBoolean();
            var point = new GeodeticPoint(r.nextDouble() - 0.5, 6 * r.nextDouble(), 1000 * r.nextDouble());
            try {
                var models = usual(light, air);
                for (Plan b : real) models.add(b.java());
                var p = PropagationParity.java(truth, ToleranceProvider.getDefaultToleranceProvider(1e-3).getTolerances(truth, OrbitParamsType.CARTESIAN), (Frame) null, null, models.toArray(ForceModel[]::new));
                p.setAttitudeProvider(law);
                p.setInitialState(new SpacecraftState(truth, law.getAttitude(truth, start, GCRF)).withMass(500));
                if (edges) p.addEventDetector(impulse.get());
                if (before < 0) p.propagate(start.shiftedBy(before * length));
                var generator = p.getEphemerisGenerator();
                p.propagate(start.shiftedBy(length * 1.01));
                var ephemeris = generator.getGeneratedEphemeris();
                for (AbsoluteDate date : met(turned(r.doubles(n).map(x -> before + x * (1 - before)).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList(), start, before < 0 && i % 2 == 0 ? burns : List.of(), i % 4 / 2), edges ? Stream.concat(burns.stream().flatMap(b -> Stream.of(b.from, b.from.shiftedBy(b.duration))), Stream.of(kick)).toList() : List.of())) {
                    if (signals && r.nextBoolean()) {
                        Kind kind = r.nextBoolean() ? Kind.RANGE : Kind.RANGE_RATE;
                        double accuracy = kind == Kind.RANGE ? noise : noise / 1000;
                        var plan = new Seen(kind, date, point, new double[1], accuracy);
                        var state = ephemeris.propagate(date);
                        double value = plan.java().estimateWithoutDerivatives(new SpacecraftState[] {state}).getEstimatedValue()[0] + accuracy * (r.nextDouble() - 0.5);
                        plan.value[0] = value;
                        plans.add(plan);
                        seen.add(plan.rust());
                        continue;
                    }
                    plans.add(null);
                    double[] value = Arrays.copyOf(PropagationParity.values(ephemeris.propagate(date).getPVCoordinates()), r.nextBoolean() ? 3 : 6), sigma = new double[value.length], weight = new double[value.length];
                    for (int j = 0; j < value.length; j++) {
                        sigma[j] = j < 3 ? noise : noise / 1000;
                        value[j] += sigma[j] * (r.nextDouble() - 0.5);
                    }
                    Arrays.fill(weight, 1);
                    int[] bias = new int[value.length];
                    Arrays.fill(bias, -1);
                    seen.add(new Observation(date, null, null, value, sigma, weight, bias, null, r.nextInt(6) == 0 ? new Outlier(3, 5, false) : null));
                }
            } catch (OrekitException | MathRuntimeException e) { synchronized (bad) { how[0]++; if (one >= 0 || how[0] < 4) System.out.println("     case " + i + " has no measurements: " + e); } return; }

            PVCoordinates pv = truth.getPVCoordinates();
            double error = Math.pow(10, 2 * r.nextDouble()), scale = Math.pow(10, 2 * r.nextDouble()), tolerance = r.nextBoolean() ? 0.01 : 1;
            var guess = new CartesianOrbit(new PVCoordinates(new Vector3D(1, pv.getPosition(), error, ManeuverParity.vector(r)), new Vector3D(1, pv.getVelocity(), error / 1000, ManeuverParity.vector(r))), GCRF, start, field.getMu());
            int size = 6 + chosen.size();
            double[][] covariance = new double[size][size], added = new double[size][size];
            double[] sigma = IntStream.range(0, size).mapToDouble(j -> j < 3 ? error : j < 6 ? error / 1000 : uniform(r, 0.1, 10)).toArray();
            for (int j = 0; j < size; j++) for (int k = 0; k <= j; k++) {
                covariance[j][k] = covariance[k][j] = sigma[j] * sigma[k] * (j == k ? 1 : 0.1 * (r.nextDouble() - 0.5));
                added[j][k] = added[k][j] = i % 5 == 0 ? 0 : 1e-8 * covariance[j][k];
            }
            Method method = r.nextBoolean() ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT;

            double[][][] want = new double[3][][], got = new double[3][][];
            for (int way = 0; way < 2; way++) {
                var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory(guess, scale), new DormandPrince853IntegratorBuilder(0.001, 300, tolerance));
                builder.setMass(500);
                builder.setAttitudeProvider(law);
                for (ForceModel f : usual(light, air)) builder.addForceModel(f);
                // Rust adds engines first
                for (Plan b : engines) builder.addForceModel(b.java());
                for (Plan b : usual) builder.addForceModel(b.java());
                if (edges) builder.addImpulseManeuver(impulse.get());
                for (var d : builder.getPropagationParametersDrivers().getDrivers()) d.setSelected(chosen.contains(d.getName()));
                List<ObservedMeasurement<?>> measurements = IntStream.range(0, n).<ObservedMeasurement<?>>mapToObj(k -> plans.get(k) != null ? plans.get(k).java() : ForceEstimationParity.observed(seen.get(k))).toList();
                if (way == 0) want[0] = new double[][] {EstimationParity.orekit(builder, measurements, method, 1e-3)};
                else {
                    Smoothed s = EstimationParity.orekitFilter(builder, measurements, n, covariance, EstimationParity.provider(covariance, added, null, 0), null);
                    want[1] = EstimationParity.because(s.why(), s.after());
                    want[2] = s.smoothed();
                }
            }
            var settings = new RustPropagation.Settings(null, planets, Set.of(), false, rustWeather, 0, field.getMu(), RADIUS, FLATTENING, 0.001, 300, false, 1)
                .with(List.of(More.of(RustManeuvers.Law.of(law), engines.stream().map(Plan::force).toList())));
            var job = new RustPropagation.Job(start, guess.getPVCoordinates(), 500, new double[2][7], start, light ? 12 : 0, 1.3, air ? 10 : 0, 2.2);
            var model = new Model(chosen.stream().map(ids::get).toList(), maneuvers, new double[0][], scale, tolerance);
            Fit fit = RustEstimation.fit(ctx, settings, job, model, seen, method, 1e-3, 30, 50);
            got[0] = new double[][] {EstimationParity.numbers(fit)};
            Smoothed s = RustEstimation.smooth(ctx, settings, job, model, seen, null, covariance, added);
            got[1] = EstimationParity.because(s.why(), s.after());
            got[2] = s.smoothed();
            // a filter without derivatives refuses dates and durations
            if (i % 10 == 0 && ids.keySet().stream().anyMatch(x -> x.contains("_")) && Arrays.stream(RustEstimation.smooth(ctx, settings, job, model, seen, new Spread(0.5, 2, 0), covariance, added).after()).anyMatch(x -> !Double.isNaN(x[0]))) throw new IllegalStateException("an unscented filter takes dates of burns");
            synchronized (bad) {
                how[1] += ids.keySet().stream().filter(x -> x.startsWith("burn") && x.contains("_")).count();
                if (fit.iterations() > 2) how[2]++;
                if (fit.iterations() < 0) why.merge(fit.iterations(), 1, Integer::sum);
                if (!engines.isEmpty()) how[3]++;
                if (before < 0) how[4]++;
                if (signals) how[5]++;
                String first = "";
                for (int way = 0; way < 3; way++) {
                    // as in the other comparisons, nothing is smoothed where Orekit cannot say how fast the satellite turns
                    if (way == 2 && Arrays.asList(want[1]).contains(EstimationParity.LOST)) continue;
                    if (want[way] == null || want[way][0] == null || want[way][0].length > 0 && Double.isNaN(want[way][0][0])) none[way]++;
                    String reasons = way < 2 && got[way].length > 0 ? ParametersEstimationParity.reasons(way, want[way], got[way]) : null;
                    if (reasons != null) { bad[way]++; if (first.isEmpty()) first = reasons; }
                    for (int k = 0; k < got[way].length && (want[way] == null || want[way][k] != EstimationParity.LOST); k++) for (int j = 0; j < got[way][k].length; j++) {
                        // as in ForceEstimationParity: where Orekit throws, Rust gives no numbers, or zeros for what was smoothed
                        double a = want[way] == null ? 0 : want[way][k] == null || want[way][k].length <= j ? Double.NaN : want[way][k][j], b = got[way][k][j];
                        if (way == 0 && want[0][0].length > 1 && j >= want[0][0].length) break;
                        if (way == 1 && j > 0 && want[1][k] != null && Double.isNaN(want[1][k][0])) break;
                        all[way]++;
                        if (way == 0 && Double.isNaN(a) && Double.isNaN(b) && j == 0) break;
                        if (!PartialsParity.differ(a, b)) continue;
                        if (one >= 0) System.out.printf("%s, row %d value %d: want %s got %s%n", WAYS[way], k, j, a, b);
                        bad[way]++;
                        if (first.isEmpty()) first = String.format("%s, row %d value %d: want %s got %s", WAYS[way], k, j, a, b);
                    }
                }
                if (!first.isEmpty() && Arrays.stream(bad).sum() < 100000) System.out.printf("     case %d, %.0f s%s%s%s, parameters %s, burns %s, engines %s, %s: %s%n", i, length, before < 0 ? " both ways" : "", light ? ", sunlight" : "", air ? ", drag" : "", chosen,
                    usual.stream().map(b -> String.format("%.3f for %.3f s", b.from.durationFrom(start), b.duration)).toList(), engines.stream().map(b -> String.format("%.3f for %.3f s", b.from.durationFrom(start), b.duration)).toList(), method, first);
            }
        });
        for (int way = 0; way < 3; way++) report(String.format((edges ? "measured where something happens, " : "") + "%s, %d cases with %d dates and durations of burns", WAYS[way], cases - how[0], how[1]), bad[way], all[way],
            String.format(" (%d without a result%s, %d fits take more than two steps, %d with engines by detectors, %d start between the measurements, %d with ranges, %d without measurements)", none[way], way == 0 ? " " + why : "", how[2], how[3], how[4], how[5], how[0]));
    }

    public static void main(String[] args) throws Exception {
        // arguments: number of cases, number of the random series, and only this case, of those with measurements where something happens if one more argument follows
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 40;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        if (args.length > 2) one = Integer.parseInt(args[2]);
        ForceParity.compare((ctx, planets, field, gravity) -> {
            // as in BurnPartialsParity
            ground = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false, true), "exact ITRF"));
            edges = args.length > 3;
            compare(ctx, planets, field, cases, series);
            if (args.length > 2) return;
            edges = true;
            compare(ctx, planets, field, cases, series);
        });
    }
}
