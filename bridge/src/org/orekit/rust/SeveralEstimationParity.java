package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.UnivariateFunction;
import org.hipparchus.analysis.polynomials.PolynomialFunction;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.MatrixUtils;
import org.hipparchus.optim.nonlinear.vector.leastsquares.*;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.estimation.leastsquares.BatchLSEstimator;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.estimation.sequential.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.rust.EstimationParity.*;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustEstimation.Model;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

/**
 * Compares the orbits of up to four satellites, and now and then nine, that are found together, also from what they measure of each other and from measurements that count as one, with those that Orekit's BatchLSEstimator, KalmanEstimator,
 * UnscentedKalmanEstimator and RtsSmoother find, bit for bit.
 */
public final class SeveralEstimationParity {
    static final Frame GCRF = EstimationParity.GCRF;
    static final String[] WAYS = {"extended filter", "unscented filter", "both smoothed", "fit"};

    /** What Orekit and Rust have in common for one kind of forces. */
    record Scene(String name, OneAxisEllipsoid earth, NormalizedSphericalHarmonicsProvider field, double mu, RustPropagation.Settings settings) {
        boolean light() { return name.contains("sunlight"); }
        boolean drag() { return name.contains("drag"); }
        double usual() { return light() ? 1.3 : drag() ? 2.2 : 0; }
        List<ForceModel> forces(double area, double coefficient) { return EstimationParity.forces(name, earth, field, mu, area, coefficient); }
    }

    /**
     * One of the satellites.
     * @param coefficient of drag or sunlight, 0 for none, with its {@code name} and whether to find it
     * @param burns with the names of their thrusts and whether to find them
     * @param timings which of start, stop, median and duration of each burn to find, a bit for each
     */
    record Craft(Scene scene, double area, double coefficient, String name, boolean wanted, CartesianOrbit guess, double mass, double scale, double tolerance, int[] fixed, List<Maneuver> burns, List<String> thrusts, List<Boolean> found, int[] timings) {
        private static final String[] TIMINGS = {"_START", "_STOP", "_MEDIAN", "_DURATION"};
        private String timing(int burn, int k) { return thrusts.get(burn).replace("thrust", "") + TIMINGS[k]; }

        /** The parameters to be found, by their names. */
        SortedMap<String, Parameter> parameters() {
            var all = new TreeMap<String, Parameter>();
            if (wanted) all.put(name, scene.light() ? Parameter.REFLECTION_COEFFICIENT : Parameter.DRAG_COEFFICIENT);
            for (int k = 0; k < burns.size(); k++) {
                if (found.get(k)) all.put(thrusts.get(k), Parameter.thrust(k));
                for (int j = 0; j < 4; j++) if ((timings[k] >> j & 1) != 0) all.put(timing(k, j), Parameter.timing(k, RustEvents.Limit.values()[j]));
            }
            return all;
        }

        /** The same where also parameters are looked for that others look for under the same name, as Orekit's fit does (F318 in docs/UPSTREAM-FINDINGS.md). */
        Craft with(Set<String> all) {
            return new Craft(scene, area, coefficient, name, wanted || scene.usual() > 0 && all.contains(name), guess, mass, scale, tolerance, fixed, burns, thrusts, IntStream.range(0, found.size()).mapToObj(k -> found.get(k) || all.contains(thrusts.get(k))).toList(),
                IntStream.range(0, found.size()).map(k -> IntStream.range(0, 4).filter(j -> all.contains(timing(k, j))).map(j -> 1 << j).sum()).toArray());
        }

        /** The same with a first guess of the burns that is some seconds off, and dates and durations of them to be found: for a burn that others have too, the same as they. */
        Craft timed(SplittableRandom r, int common) {
            int[] sets = {1, 2, 3, 4, 8, 12, 0};
            boolean lost = own() == 0;
            List<Maneuver> moved = burns.stream().map(m -> Maneuver.burn(m.date().shiftedBy(4 * (r.nextDouble() - 0.5)), m.duration() + 4 * (r.nextDouble() - 0.5), m.thrust(), m.isp(), m.vector(), m.law(), m.cost())).toList();
            return new Craft(scene, area, coefficient, name, wanted, guess, mass, scale, tolerance, fixed, moved, thrusts, found, thrusts.stream().mapToInt(x -> lost ? 0 : x.startsWith("m ") ? sets[common] : sets[r.nextInt(7)]).toArray());
        }

        int own() { return 6 - fixed.length + parameters().size(); }

        /** @param known what comes before the names of parameters that are not looked for */
        List<ForceModel> forces(double coefficient, List<Maneuver> burns, String known) {
            List<ForceModel> all = scene.forces(area, coefficient);
            for (ForceModel f : all) for (ParameterDriver d : f.getParametersDrivers()) if (d.getName().matches("(drag|reflection) coefficient")) d.setName(wanted ? name : known + name);
            for (int k = 0; k < burns.size(); k++) {
                var m = burns.get(k);
                all.add(new ConstantThrustManeuver(m.date(), m.duration(), m.thrust(), m.isp(), new org.orekit.attitudes.LofOffset(GCRF, LOFType.TNW), m.vector(), (found.get(k) || timings[k] != 0 ? "" : known) + thrusts.get(k).replace("thrust", "")));
            }
            return all;
        }

        NumericalPropagatorBuilder builder(String known) {
            var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory(guess, scale), new DormandPrince853IntegratorBuilder(0.001, 300, tolerance));
            builder.setMass(mass);
            for (ForceModel f : forces(coefficient, burns, known)) builder.addForceModel(f);
            var wanted = parameters().keySet();
            for (var d : builder.getPropagationParametersDrivers().getDrivers()) d.setSelected(wanted.contains(d.getName()));
            var orbit = builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers();
            for (int f : fixed) orbit.get(f).setSelected(false);
            return builder;
        }

        RustEstimation.Satellite rust(double[][] others) {
            var job = new RustPropagation.Job(guess.getDate(), guess.getPVCoordinates(), mass, new double[2][7], guess.getDate(), scene.light() ? area : 0, coefficient, scene.drag() ? area : 0, coefficient);
            return new RustEstimation.Satellite(scene.settings, job, new Model(List.copyOf(parameters().values()), burns, others, scale, tolerance), List.copyOf(parameters().keySet()), fixed);
        }
    }

    /** All that take part in measurements: the world of each satellite, which have all but the satellites in common. */
    static List<World> worlds(int n, OneAxisEllipsoid earth, List<GeodeticPoint> points, List<List<Moving>> moves, List<CartesianOrbit> orbits) {
        var one = new World(earth, points, moves, orbits);
        return IntStream.range(0, n).mapToObj(k -> k == 0 ? one : new World(new ObservableSatellite(k), one.stations(), one.moves(), one.others(), one.ambiguities(), null)).toList();
    }

    /** A measurement between two satellites that are looked for. */
    record Pair(Link link, boolean twoWay, AbsoluteDate date, int second, List<CorrectionParity.Sort> sorts, long seed, double[] value, double[] sigma, double[] weight, String[] biases) {
        ObservedMeasurement<?> made(ObservableSatellite local, ObservableSatellite remote, AmbiguityCache ambiguities) {
            return switch (link) {
                case RANGE -> new InterSatellitesRange(local, remote, twoWay, date, value[0], sigma[0], weight[0]);
                case RANGE_RATE -> new InterSatellitesOneWayRangeRate(local, remote, date, value[0], sigma[0], weight[0]);
                case PHASE -> new InterSatellitesPhase(local, remote, date, value[0], EstimationParity.WAVELENGTH, sigma[0], weight[0], ambiguities);
            };
        }

        List<Effect> correct(ObservedMeasurement<?> m, OneAxisEllipsoid earth) {
            var r = Seeds.random(seed);
            Supplier<Antenna> antenna = () -> new Antenna(new Vector3D(r.nextDouble(), r.nextDouble(), r.nextDouble()), null, Rotation.IDENTITY);
            List<Effect> effects = sorts.isEmpty() ? null : CorrectionParity.correct(r, m, sorts, earth, antenna.get(), antenna.get(), CorrectionParity.known(r));
            return effects == null ? List.of() : effects;
        }
    }

    /** One observation of satellite {@code of}: with others by a plan, or of another one that is looked for. */
    record Part(int of, Plan plan, Pair pair, Outlier outlier) {
        AbsoluteDate date() { return pair == null ? plan.date() : pair.date; }
        double[] value() { return pair == null ? plan.value() : pair.value; }
        double[] sigma() { return pair == null ? plan.sigma() : pair.sigma; }
        double[] weight() { return pair == null ? plan.weight() : pair.weight; }
        int[] satellites() { return pair == null ? new int[] {of} : new int[] {of, pair.second}; }

        ObservedMeasurement<?> whole(List<World> w, OneAxisEllipsoid earth) {
            ObservedMeasurement<?> m = pair == null ? plan.made(w.get(of)) : pair.made(w.get(of).satellite(), w.get(pair.second).satellite(), w.get(of).ambiguities());
            if (pair == null) plan.correct(m, earth); else pair.correct(m, earth);
            String[] biases = pair == null ? plan.biases() : pair.biases;
            if (biases != null) EstimationParity.addBias(m, biases);
            return m;
        }

        Observation rust(ObservedMeasurement<?> m, List<World> w, OneAxisEllipsoid earth, AbsoluteDate reference, List<String> names) {
            if (pair == null) {
                Observation o = plan.rust(m, w.get(of), earth, reference, names);
                return new Observation(o.date(), o.station(), o.link(), o.value(), o.sigma(), o.weight(), o.bias(), o.found(), outlier, o.covariance(), of, of);
            }
            int[] found = new int[RustMeasurements.PARAMETERS], bias = {pair.biases == null ? -1 : names.indexOf(pair.biases[0])};
            Arrays.fill(found, -1);
            List<RustMeasurements.Clock> clocks = new ArrayList<>();
            for (int k = 0; k < 2; k++) {
                List<ParameterDriver> d = w.get(satellites()[k]).satellite().getParametersDrivers();
                for (int j = 0; j < 3; j++) if (d.get(j).isSelected()) found[3 * k + j] = names.indexOf(d.get(j).getName());
                clocks.add(new RustMeasurements.Clock(reference, d.get(0).getValue(), d.get(1).getValue(), d.get(2).getValue()));
            }
            double ambiguity = 0;
            for (ParameterDriver d : m.getParametersDrivers()) if (d instanceof AmbiguityDriver) {
                ambiguity = d.getValue();
                if (d.isSelected()) found[15] = names.indexOf(d.getName());
            }
            var nowhere = new TimeStampedPVCoordinates(pair.date, PVCoordinates.ZERO);
            var details = new Details(clocks, List.of(), pair.correct(pair.made(w.get(of).satellite(), w.get(pair.second).satellite(), w.get(of).ambiguities()), earth));
            return new Observation(pair.date, null, new Between(pair.link, pair.twoWay ? Way.TWO : Way.ONE, pair.date, List.of(nowhere, nowhere), EstimationParity.WAVELENGTH, ambiguity, details),
                pair.value, pair.sigma, pair.weight, bias, found, outlier, of, pair.second);
        }
    }

    /** Some parts that are measured at once, or a single one if {@code together} is false. */
    record Group(List<Part> parts, boolean together, Outlier outlier) {
        /** Each satellite once, as Orekit has them. */
        List<Integer> satellites() { return parts.stream().flatMapToInt(p -> Arrays.stream(p.satellites())).distinct().boxed().toList(); }
        /** The unscented filter picks the states of these satellites out twice. */
        boolean fails() { return satellites().stream().anyMatch(k -> k >= satellites().size()); }
    }

    /**
     * What Orekit's unscented filter needs to work with some of several satellites: the same measurement, but of all satellites.
     * It would otherwise look for the second satellite of one, as the first filter does not.
     */
    static final class Whole extends AbstractMeasurement<Whole> {
        private final ObservedMeasurement<?> m;
        Whole(ObservedMeasurement<?> m, List<World> w) {
            super(m.getDate(), m.getObservedValue(), m.getMeasurementQuality(), w.stream().map(World::satellite).toList());
            this.m = m;
            for (ParameterDriver d : m.getParametersDrivers()) addParameterDriver(d);
        }

        @Override protected EstimatedMeasurementBase<Whole> theoreticalEvaluationWithoutDerivatives(int iteration, int evaluation, SpacecraftState[] states, boolean fill) {
            var picked = m.getSatellites().stream().map(s -> states[s.getPropagatorIndex()]).toArray(SpacecraftState[]::new);
            var e = new EstimatedMeasurementBase<>(this, iteration, evaluation, states, new TimeStampedPVCoordinates[0]);
            e.setEstimatedValue(m.estimateWithoutDerivatives(iteration, evaluation, picked).getEstimatedValue());
            return e;
        }

        @Override protected EstimatedMeasurement<Whole> theoreticalEvaluation(int iteration, int evaluation, SpacecraftState[] states) { throw new IllegalStateException(); }
        /** Without those of satellites that have no part in it, which would get reference dates too early. */
        @Override public List<ParameterDriver> getParametersDrivers() { return m.getParametersDrivers(); }
        @Override public String getMeasurementType() { return "whole"; }
    }

    /** Several measurements as one. Orekit has the clocks of the satellites twice in there, and knows no derivatives for one of the two (F314). */
    static final class Several extends MultiplexedMeasurement {
        Several(List<ObservedMeasurement<?>> all) { super(all); }
        @Override public List<ParameterDriver> getParametersDrivers() { return super.getParametersDrivers().stream().filter(d -> d instanceof ParameterDriversList.DelegatingDriver).toList(); }
    }

    /** Drivers as given. */
    static void set(ObservedMeasurement<?> m, Function<String, Given> numbers, AbsoluteDate reference, boolean truth) {
        for (ParameterDriver d : m.getParametersDrivers()) {
            if (d.getName().startsWith(CorrectionParity.KNOWN)) continue;
            Given x = numbers.apply(d.getName());
            d.setReferenceDate(EstimationParity.since(d.getName(), reference));
            d.setReferenceValue(x.guess());
            d.setValue(truth ? x.truth() : x.guess());
            if (x.scale() > 0) d.setScale(x.scale());
            d.setSelected(x.scale() > 0);
        }
    }

    /** @param others errors of the numbers of the observations on their own, or null if those of the satellites are also about them */
    record Case(List<Craft> crafts, List<Group> groups, Function<Boolean, List<ObservedMeasurement<?>>> java, List<Observation> rust, double[][] others, List<Errors> errors, Errors separate, Method method, double threshold, Spread spread) {
        List<RustEstimation.Satellite> satellites() { return crafts.stream().map(c -> c.rust(others)).toList(); }
        /** With what Orekit's fit looks for. */
        List<RustEstimation.Satellite> fitted() {
            Set<String> all = crafts.stream().flatMap(c -> c.parameters().keySet().stream()).collect(Collectors.toSet());
            return crafts.stream().map(c -> c.with(all).rust(others)).toList();
        }
        List<Together> together(int count) {
            List<Together> all = new ArrayList<>();
            int first = 0;
            for (Group g : groups.subList(0, count)) {
                if (g.together) all.add(new Together(first, g.parts.size(), g.outlier));
                first += g.parts.size();
            }
            return all;
        }
        int observations(int count) { return groups.subList(0, count).stream().mapToInt(g -> g.parts.size()).sum(); }
        void show() {
            for (Craft x : crafts) {
                System.out.printf("  %s from %s: %s, looked for %s, not %s%n", x.scene.name, x.guess.getDate(), x.name, x.parameters().keySet(), Arrays.toString(x.fixed));
                for (Maneuver m : x.burns) System.out.printf("    a burn from %s for %s s with %s N%n", m.date(), m.duration(), m.thrust());
            }
            for (Group g : groups) System.out.printf("  %s %s %s %s%n", g.parts.getFirst().date(), g.together, g.outlier, g.parts.stream().map(p -> Arrays.toString(p.satellites()) + (p.pair == null ? p.plan.kind() : p.pair.link)).toList());
            System.out.printf("  errors: %s, %s, %s%n", errors.stream().map(e -> e.growing() == null ? "same" : "growing").toList(), separate == null ? "no others" : "others", method);
        }

        boolean dated() { return crafts.stream().anyMatch(x -> Arrays.stream(x.timings).anyMatch(k -> k != 0)); }
        boolean large() { return RustEstimation.names(satellites()).size() + others.length > 64; }

        /** The same with dates and durations of burns to be found, or null if there are no burns. */
        Case timed(int i) {
            var r = Seeds.random(7000 + i);
            int common = r.nextInt(6);
            List<Craft> all = crafts.stream().map(c -> c.timed(r, common)).toList();
            if (!all.stream().allMatch(c -> c.own() > 0) || all.stream().allMatch(c -> Arrays.stream(c.timings).allMatch(x -> x == 0))) return null;
            double[] last = separate != null ? new double[0] : Arrays.stream(others).mapToDouble(x -> 3 * x[1]).toArray();
            return new Case(all, groups, java, rust, others, all.stream().map(c -> SeveralEstimationParity.errors(r, SeveralEstimationParity.sigma(c, 100, last), r.nextInt(3) == 0 && (c.fixed.length == 0 || c.fixed.length == 6), c.fixed.length == 0)).toList(),
                separate, method, threshold, spread);
        }

        int filtered(boolean unscented) { return Math.min(unscented ? 6 : 15, groups.size()); }
    }

    /** Kinds of cases that are rare, by which {@code tools/check-small-errors.sh} chooses some, whatever their numbers are. */
    enum Kind {
        /** Of the last satellite nothing is looked for, but its errors are also about the numbers of the observations. */
        IDLE { @Override boolean has(Case c) { return c.others.length > 0 && c.separate == null && c.crafts.getLast().own() == 0; } },
        /** The first satellite starts nearer to one end of the measurements, the last one nearer to the other. */
        LATER { @Override boolean has(Case c) {
            List<AbsoluteDate> dates = c.groups.stream().map(g -> g.parts.getFirst().date()).sorted().toList();
            var forward = c.crafts.stream().map(x -> Math.abs(x.guess.getDate().durationFrom(dates.getFirst())) <= Math.abs(x.guess.getDate().durationFrom(dates.getLast()))).toList();
            return forward.getFirst() != forward.getLast();
        } },
        /** Two satellites of a measurement look for the same parameter, one part is about both and another one about the first only. */
        SHARED { @Override boolean has(Case c) {
            boolean both = false, first = false;
            for (Group g : c.groups.subList(0, c.filtered(false))) {
                var all = g.satellites();
                for (int a = 0; a < all.size(); a++) for (int b = a + 1; b < all.size(); b++) {
                    int one = all.get(a), other = all.get(b);
                    if (Collections.disjoint(c.crafts.get(one).parameters().keySet(), c.crafts.get(other).parameters().keySet())) continue;
                    for (Part p : g.parts) if (Arrays.stream(p.satellites()).anyMatch(k -> k == one)) if (Arrays.stream(p.satellites()).anyMatch(k -> k == other)) both = true; else first = true;
                }
            }
            return both && first;
        } },
        /** So many unknowns that Hipparchus sums them up in two pieces. */
        MANY { @Override boolean has(Case c) { return RustEstimation.names(c.satellites()).size() + c.others.length > 52 && c.crafts.size() < 9; } },
        /** A later part of a measurement of several has errors that go together. */
        CORRELATED { @Override boolean has(Case c) {
            return c.groups.subList(0, c.filtered(true)).stream().anyMatch(g -> g.parts.stream().skip(1).anyMatch(p -> p.plan != null && p.plan.covariance() != null));
        } },
        NINE { @Override boolean has(Case c) { return c.crafts.size() == 9; } };

        abstract boolean has(Case c);
    }

    static Vector3D box(SplittableRandom r) { return new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5); }

    static Outlier outlier(SplittableRandom r, int i) { return r.nextInt(i % 5 == 0 ? 3 : 15) > 0 ? null : new Outlier(r.nextInt(6), 0.5 + 3 * r.nextDouble(), r.nextBoolean()); }

    static Case make(SplittableRandom r, int i, AbsoluteDate start, OneAxisEllipsoid earth, List<Scene> scenes) {
        // Hipparchus sums up the coordinates of a ninth one in two pieces
        boolean nine = i % 100 == 48;
        int n = nine ? 9 : i % 12 == 11 ? 1 : 2 + r.nextInt(3);
        double mu = scenes.getFirst().mu, span = 3600 * (1 + 2 * r.nextDouble()), side = i % 3 == 0 ? 0 : i % 3 == 1 ? -1 : -r.nextDouble();
        AbsoluteDate middle = start.shiftedBy(1e6 * r.nextDouble());
        // what several satellites have in common
        var truths = Map.of(true, 1.3 + r.nextDouble() - 0.5, false, 2.2 + r.nextDouble() - 0.5);
        double thrust = 1 + 10 * r.nextDouble();
        // sometimes one of them has no measurement, and then its orbit is not always looked for
        int lonely = n > 1 && i % 7 == 3 ? r.nextInt(n) : -1;
        List<Craft> crafts = new ArrayList<>();
        List<BoundedPropagator> ephemerides = new ArrayList<>();
        List<CartesianOrbit> orbits = new ArrayList<>();
        double error = Math.pow(10, 2.5 * r.nextDouble());
        for (int k = 0; k < n; k++) {
            // some fly together, others far apart, and only some start at the same date
            CartesianOrbit truth = PropagationParity.orbit(r, middle, mu);
            if (k > 0 && i % 2 == 0) {
                double apart = Math.pow(10, 2 + 3 * r.nextDouble());
                PVCoordinates pv = orbits.getFirst().getPVCoordinates();
                truth = new CartesianOrbit(new PVCoordinates(new Vector3D(1, pv.getPosition(), apart, box(r)), new Vector3D(1, pv.getVelocity(), apart / 1000, box(r))), GCRF, middle, mu);
            }
            orbits.add(truth);
            if (i % 4 > 1) truth = (CartesianOrbit) truth.shiftedBy(1000 * r.nextDouble());
            Scene scene = scenes.get(i % 5 == 0 ? (i / 5) % scenes.size() : r.nextInt(scenes.size()));
            // names that others may have too, or that come before or after those of others
            boolean shared = r.nextBoolean(), lost = k == lonely && i % 4 == 2, wanted = scene.usual() > 0 && !lost && (shared || r.nextBoolean());
            // where there is no air, there is no drag to be found
            if (scene.drag() && truth.getPosition().getNorm() > 7.2e6 && r.nextInt(5) > 0) wanted = false;
            String what = scene.light() ? "reflection coefficient" : "drag coefficient", own = (char) ('a' + r.nextInt(26)) + " " + k + " ";
            double coefficient = scene.usual() == 0 ? 0 : shared ? truths.get(scene.light()) : scene.usual() + r.nextDouble() - 0.5;
            List<Maneuver> burns = new ArrayList<>(), planned = new ArrayList<>();
            List<String> thrusts = new ArrayList<>();
            List<Boolean> found = new ArrayList<>();
            for (int b = 0; b < (r.nextInt(3) > 0 ? 0 : 1 + r.nextInt(2)); b++) {
                boolean common = b == 0 && r.nextBoolean(), find = !lost && (common || r.nextBoolean());
                double real = common ? thrust : 1 + 10 * r.nextDouble();
                var m = Maneuver.burn(middle.shiftedBy(span * (side + 0.2 + 0.6 * r.nextDouble())), 60 + 300 * r.nextDouble(), real, 300, ManeuverParity.vector(r), Law.of(new org.orekit.attitudes.LofOffset(GCRF, LOFType.TNW)), Control3DVectorCostType.TWO_NORM);
                burns.add(m);
                planned.add(Maneuver.burn(m.date(), m.duration(), real * (find ? 0.9 + 0.2 * r.nextDouble() : 1), 300, m.vector(), m.law(), m.cost()));
                thrusts.add((common ? "m engine " : own + "engine " + b + " ") + "thrust");
                found.add(find);
            }
            int[] fixed = !lost && r.nextInt(6) > 0 ? new int[0] : lost || r.nextBoolean() ? IntStream.range(0, 6).toArray() : IntStream.range(0, 6).filter(c -> r.nextInt(3) == 0).toArray();
            PVCoordinates pv = truth.getPVCoordinates();
            double[] p = pv.getPosition().toArray(), v = pv.getVelocity().toArray();
            for (int c = 0; c < 6; c++) {
                double x = r.nextDouble() - 0.5;
                int at = c;
                if (Arrays.stream(fixed).noneMatch(f -> f == at)) if (c < 3) p[c] += error * x; else v[c - 3] += error / 1000 * x;
            }
            var guess = new CartesianOrbit(new PVCoordinates(new Vector3D(p), new Vector3D(v)), GCRF, truth.getDate(), mu);
            var craft = new Craft(scene, scene.light() ? 15 : scene.drag() ? 4 : 0, wanted ? coefficient + 0.2 * (r.nextDouble() - 0.5) : coefficient, shared ? what : own + what, wanted, guess, 100 + 1000 * r.nextDouble(),
                Math.pow(10, 2 * r.nextDouble()), r.nextBoolean() ? 0.01 : 1, fixed, planned, thrusts, found, new int[found.size()]);
            crafts.add(craft);
            var flown = PropagationParity.java(truth, ToleranceProvider.getDefaultToleranceProvider(1e-3).getTolerances(truth, OrbitParamsType.CARTESIAN), null, null, craft.forces(coefficient, burns, "").toArray(ForceModel[]::new));
            flown.setInitialState(new SpacecraftState(truth).withMass(craft.mass));
            var generator = flown.getEphemerisGenerator();
            flown.propagate(middle.shiftedBy(span * side - 100), middle.shiftedBy(span * (side + 1) + 100));
            ephemerides.add(generator.getGeneratedEphemeris());
        }
        if (crafts.stream().allMatch(c -> c.own() == 0)) return null;
        // all coordinates, but not more unknowns than the port is made for
        if (nine && (crafts.stream().anyMatch(c -> c.fixed.length > 0) || crafts.stream().mapToInt(Craft::own).sum() > 64)) return null;

        List<GeodeticPoint> points = Stream.generate(() -> new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble())).limit(4).toList();
        List<List<Moving>> moves = new ArrayList<>();
        for (GeodeticPoint x : points) moves.add(Moving.some(r, x, middle));
        AbsoluteDate reference = middle.shiftedBy(1000 * r.nextDouble());
        List<CartesianOrbit> others = Stream.generate(() -> new CartesianOrbit(PropagationParity.orbit(r, reference, mu))).limit(3).toList();
        Map<String, Given> numbers = new TreeMap<>();
        // half of the cases have numbers to be found
        Function<String, Given> number = name -> numbers.computeIfAbsent(name, x -> EstimationParity.given(r, EstimationParity.ofEarth(x) ? i : i % 4, x));
        List<World> real = worlds(n, earth, points, moves, others), guessed = worlds(n, earth, points, moves, others);

        boolean seeksEarth = EstimationParity.seeksEarth(number);
        // sometimes there are too few of them
        int count = i % 10 == 9 ? 3 : 15 * n + r.nextInt(20 * n);
        List<Group> groups = new ArrayList<>();
        double[] when = r.doubles(count).toArray();
        if (i % 5 != 1) Arrays.sort(when);
        AbsoluteDate before = null;
        for (int g = 0; g < count; g++) {
            // enough positions for some of the fits
            boolean sure = i % 2 == 0 && g < 4 * n && g % n != lonely && real.get(g % n).satellite().getParametersDrivers().stream().noneMatch(d -> number.apply(d.getName()).scale() > 0);
            // now and then so many that Hipparchus cuts the rows of its matrices into pieces
            boolean many = i % 10 == 7 && g == 2, together = many || !sure && i % 3 > 0 && r.nextInt(3) == 0;
            AbsoluteDate first = before != null && r.nextInt(5) == 0 ? before : middle.shiftedBy(span * (side + when[g]));
            before = first;
            List<Part> parts = new ArrayList<>();
            for (int size = many ? 10 : together ? 1 + r.nextInt(4) : 1; parts.size() < size; ) {
                int of = sure ? g % n : r.nextInt(n), second = r.nextInt(n);
                AbsoluteDate date = parts.isEmpty() || r.nextBoolean() ? first : first.shiftedBy(20 * (r.nextDouble() - 0.5));
                if (of == lonely) continue;
                Part part;
                if (!many && !sure && of != second && second != lonely && r.nextInt(3) > 0) {
                    Link link = Link.values()[r.nextInt(3)];
                    double noise = Math.pow(10, -2 * r.nextDouble()), sigma = link == Link.RANGE ? 20 * noise : link == Link.RANGE_RATE ? 0.02 * noise : 20 * noise / EstimationParity.WAVELENGTH;
                    List<CorrectionParity.Sort> sorts = new ArrayList<>(List.of(CorrectionParity.Sort.values()));
                    Collections.shuffle(sorts, new Random(r.nextLong()));
                    part = new Part(of, null, new Pair(link, link == Link.RANGE && r.nextBoolean(), date, second, sorts.subList(0, r.nextInt(5)), r.nextLong(), new double[1], new double[] {sigma}, new double[] {0.1 + 3 * r.nextDouble()},
                        i % 2 == 1 && link == Link.RANGE && r.nextBoolean() ? new String[] {"bias 03"} : null), outlier(r, i));
                } else {
                    boolean positions = real.get(of).satellite().getParametersDrivers().stream().noneMatch(d -> number.apply(d.getName()).scale() > 0);
                    Plan plan = EstimationParity.plan(r, i % 2, 1, date, positions);
                    while ((many || sure) && positions && plan.sigma().length < 6) plan = EstimationParity.plan(r, i % 2, 1, date, true);
                    // Orekit fails if two stations of a measurement look for the same one, except for this kind (F278 in docs/UPSTREAM-FINDINGS.md)
                    // and as a part of several, what it takes for this kind changes from run to run (F319)
                    if (seeksEarth && (together || plan.kind() != RustMeasurements.Kind.TURN_AROUND_RANGE) && plan.turned(moves)) continue;
                    part = new Part(of, plan, null, outlier(r, i));
                }
                var m = part.whole(real, earth);
                set(m, number, reference, true);
                double[] value;
                try {
                    value = m.estimateWithoutDerivatives(0, 0, Arrays.stream(part.satellites()).mapToObj(k -> ephemerides.get(k).propagate(part.date())).toArray(SpacecraftState[]::new)).getEstimatedValue();
                } catch (OrekitException | MathRuntimeException e) { continue; }
                for (int j = 0; j < value.length; j++) part.value()[j] = value[j] + part.sigma()[j] * (r.nextDouble() + r.nextDouble() - 1);
                parts.add(part);
            }
            groups.add(new Group(parts, together, together ? outlier(r, i) : parts.getFirst().outlier));
        }

        // building a measurement of several changes the values of what they share, so these are set in the end
        Function<List<World>, List<List<ObservedMeasurement<?>>>> single = w -> {
            // Orekit loses the number of a measurement of several if another one of the same name turns up later, as that of the next station, so all are brought together before (F315 in docs/UPSTREAM-FINDINGS.md)
            var together = new ParameterDriversList();
            return groups.stream().<List<ObservedMeasurement<?>>>map(g -> {
                List<ObservedMeasurement<?>> all = new ArrayList<>();
                for (Part p : g.parts) all.add(p.whole(w, earth));
                for (var m : all) for (var d : m.getParametersDrivers()) together.add(d);
                return all;
            }).toList();
        };
        Function<Boolean, List<ObservedMeasurement<?>>> java = whole -> {
            var w = worlds(n, earth, points, moves, others);
            var all = single.apply(w);
            List<ObservedMeasurement<?>> result = new ArrayList<>();
            for (int g = 0; g < groups.size(); g++) {
                Group group = groups.get(g);
                if (group.together) for (int k = 0; k < group.parts.size(); k++) if (group.parts.get(k).outlier != null) EstimationParity.addFilter(all.get(g).get(k), group.parts.get(k).outlier);
                ObservedMeasurement<?> m = group.together ? new Several(all.get(g)) : all.get(g).getFirst();
                if (whole && group.fails()) m = new Whole(m, w);
                if (group.outlier != null) EstimationParity.addFilter(m, group.outlier);
                result.add(m);
            }
            for (int k = 0; k < 2; k++) for (var parts : all) for (var m : parts) set(m, numbers::get, reference, false);
            return result;
        };
        var first = single.apply(guessed);
        for (var parts : first) for (var m : parts) set(m, numbers::get, reference, false);
        List<String> names = first.stream().flatMap(List::stream).flatMap(m -> m.getParametersDrivers().stream()).filter(ParameterDriver::isSelected).map(ParameterDriver::getName).distinct().sorted().toList();
        double[][] shown = names.stream().map(name -> EstimationParity.shown(name, numbers.get(name))).toArray(double[][]::new);
        List<Observation> seen = new ArrayList<>();
        for (int g = 0; g < groups.size(); g++) for (int k = 0; k < groups.get(g).parts.size(); k++) seen.add(groups.get(g).parts.get(k).rust(first.get(g).get(k), guessed, earth, reference, names));

        // the errors of the numbers of the observations come with those of each satellite, or on their own
        // without any number Orekit's filters need something to find of each satellite
        if (names.isEmpty() && crafts.stream().anyMatch(c -> c.own() == 0)) return null;
        boolean separate = !names.isEmpty() && (i % 4 == 1 || i % 8 == 2);
        List<Errors> errors = new ArrayList<>();
        for (Craft c : crafts) {
            errors.add(errors(r, sigma(c, error, separate ? new double[0] : Arrays.stream(shown).mapToDouble(x -> 3 * x[1]).toArray()), r.nextInt(3) == 0 && (c.fixed.length == 0 || c.fixed.length == 6), c.fixed.length == 0));
        }
        return new Case(crafts, groups, java, seen, shown, errors, separate ? errors(r, Arrays.stream(shown).mapToDouble(x -> 3 * x[1]).toArray(), r.nextInt(3) == 0, false) : null,
            r.nextInt(names.isEmpty() ? 2 : 6) == 0 ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT, i % 4 == 0 ? 1e-3 : 0.1,
            r.nextBoolean() ? new Spread(0, 0, 2 * r.nextInt(2) * r.nextDouble()) : new Spread(r.nextBoolean() ? 0.5 : 0.1 + 0.9 * r.nextDouble(), 2, r.nextInt(2) * r.nextDouble()));
    }

    /** Of the coordinates and parameters of a satellite and of other numbers. */
    static double[] sigma(Craft c, double error, double[] others) {
        return EstimationParity.join(IntStream.range(0, 6 - c.fixed.length).mapToDouble(j -> (error + 1) * (j < 3 ? 1 : 1e-3)).toArray(), c.parameters().keySet().stream().mapToDouble(p -> p.contains("coefficient") ? 0.5 : 0.3).toArray(), others);
    }

    /** With some correlation, and noise that is the same each time or grows. */
    static Errors errors(SplittableRandom r, double[] sigma, boolean grows, boolean orbit) {
        double[][] covariance = new double[sigma.length][sigma.length], noise = new double[sigma.length][sigma.length];
        for (int j = 0; j < sigma.length; j++) for (int k = 0; k <= j; k++) {
            covariance[j][k] = covariance[k][j] = sigma[j] * sigma[k] * (j == k ? 1 : 0.1 * (r.nextDouble() - 0.5));
            noise[j][k] = noise[k][j] = 1e-8 * covariance[j][k];
        }
        if (!grows || sigma.length == 0) return new Errors(covariance, noise, null);
        Growing g = EstimationParity.growing(r, sigma);
        return new Errors(covariance, null, orbit ? g : new Growing(null, g.coefficients()));
    }

    static CovarianceMatrixProvider provider(Errors e, int propagation) {
        // Orekit does not ask for the errors of a satellite of which nothing is looked for
        if (e.covariance().length == 0) return null;
        var first = MatrixUtils.createRealMatrix(e.covariance().length, e.covariance().length);
        first.setSubMatrix(e.covariance(), 0, 0);
        if (e.growing() == null) {
            var noise = first.copy();
            noise.setSubMatrix(e.noise(), 0, 0);
            return new ConstantProcessNoise(first, noise);
        }
        UnivariateFunction[] f = Arrays.stream(e.growing().coefficients()).map(PolynomialFunction::new).toArray(UnivariateFunction[]::new);
        int orbit = e.growing().frame() == null ? 0 : 6;
        return new UnivariateProcessNoise(first, orbit == 0 ? LOFType.TNW : e.growing().frame(), PositionAngleType.MEAN, Arrays.copyOf(f, orbit), Arrays.copyOfRange(f, orbit, propagation), Arrays.copyOfRange(f, propagation, f.length));
    }

    static double[] states(Propagator[] all) {
        return Arrays.stream(all).map(Propagator::getInitialState).flatMapToDouble(s -> DoubleStream.concat(Arrays.stream(PropagationParity.values(s.getPVCoordinates())), DoubleStream.of(s.getMass()))).toArray();
    }

    /** Splits what belongs to a group into six numbers for each part. */
    static double[] parts(Group g, double[] x) {
        double[] out = new double[6 * g.parts.size()];
        Arrays.fill(out, Double.NaN);
        int next = 0;
        for (int k = 0; k < g.parts.size(); k++) for (int j = 0; j < g.parts.get(k).sigma().length; j++) out[6 * k + j] = x[next++];
        return out;
    }

    /** Iterations, states, root mean square, parameters, covariance, then for each observation the estimate and residuals; not a number if there is no result. */
    static double[] orekit(Case c, List<String> names) {
        List<ObservedMeasurement<?>> all = c.java.apply(false);
        var estimator = new BatchLSEstimator(c.method == Method.GAUSS_NEWTON ? new GaussNewtonOptimizer() : new LevenbergMarquardtOptimizer(), c.crafts.stream().map(x -> x.builder("")).toArray(PropagatorBuilder[]::new));
        estimator.setParametersConvergenceThreshold(c.threshold);
        estimator.setMaxIterations(30);
        estimator.setMaxEvaluations(50);
        for (var m : all) estimator.addMeasurement(m);
        // Orekit keeps the estimates of the last orbits it tried only, which a method may have rejected; the same orbits may be tried twice, with a cost that differs since signals start from what was found before
        List<Map.Entry<double[], Map<ObservedMeasurement<?>, EstimatedMeasurement<?>>>> tried = new ArrayList<>();
        estimator.setObserver((iterations, evaluations, orbits, orbital, propagation, measurement, provider, evaluation) -> tried.add(Map.entry(EstimationParity.join(evaluation.getPoint().toArray(), new double[] {evaluation.getCost()}), new IdentityHashMap<>(estimator.getLastEstimations()))));
        try {
            double[] states = states(estimator.estimate());
            var drivers = List.of(estimator.getOrbitalParametersDrivers(true), estimator.getPropagationParametersDrivers(true), estimator.getMeasurementsParametersDrivers(true));
            drivers.subList(0, 2).forEach(l -> l.getDrivers().forEach(d -> names.add(d.getName())));
            // the drivers of the measurements hold what was tried last, so the point says what was found (F95)
            double[] point = estimator.getOptimum().getPoint().toArray();
            List<Double> parameters = new ArrayList<>();
            int k = drivers.getFirst().getNbParams();
            for (var list : drivers.subList(1, 3)) for (var d : list.getDrivers()) parameters.add(Math.max(Math.min(d.getReferenceValue() + d.getScale() * point[k++], d.getMaxValue()), d.getMinValue()));
            double[] covariance = new double[k * k];
            Arrays.fill(covariance, Double.NaN);
            try { covariance = EstimationParity.join(estimator.getPhysicalCovariances(1e-11).getData()); } catch (OrekitException e) { }
            double[] out = EstimationParity.join(new double[] {estimator.getIterationsCount()}, states, new double[] {estimator.getOptimum().getRMS()}, parameters.stream().mapToDouble(x -> x).toArray(), covariance);

            var estimated = tried.stream().filter(x -> Arrays.equals(x.getKey(), EstimationParity.join(point, new double[] {estimator.getOptimum().getCost()}))).findFirst().orElseThrow().getValue();
            List<double[]> rows = new ArrayList<>();
            for (int g = 0; g < all.size(); g++) {
                var m = all.get(g);
                boolean out0 = estimated.get(m).getStatus() == EstimatedMeasurementBase.Status.REJECTED;
                double[] value = estimated.get(m).getEstimatedValue(), rest = new double[value.length];
                for (int j = 0; j < value.length; j++) rest[j] = out0 ? Double.NaN : m.getBaseWeight()[j] * (value[j] - m.getObservedValue()[j]) / m.getTheoreticalStandardDeviation()[j];
                double[] a = parts(c.groups.get(g), value), b = parts(c.groups.get(g), rest);
                for (int p = 0; p < a.length; p += 6) { rows.add(Arrays.copyOfRange(a, p, p + 6)); rows.add(Arrays.copyOfRange(b, p, p + 6)); }
            }
            return EstimationParity.join(out, EstimationParity.join(rows.toArray(double[][]::new)));
        } catch (OrekitException | MathRuntimeException e) { return new double[] {Double.NaN}; }
    }

    /** What a filter ends with that cannot say what the measurement is after the correction. */
    static final double[] UNSEEN = { };

    /** For each measurement: states, parameters, covariance, and then the values as predicted and as corrected by the parts; null where Orekit throws. */
    static Smoothed orekitFilter(Case c, boolean unscented) {
        List<ObservedMeasurement<?>> given = c.java.apply(unscented), all = given.subList(0, c.filtered(unscented));
        var parameters = new ParameterDriversList();
        for (var m : given) for (var d : m.getParametersDrivers()) if (d.isSelected()) parameters.add(d);
        parameters.sort();
        int n = RustEstimation.names(c.satellites()).size() + c.others.length;
        AbstractKalmanEstimator estimator;
        Function<ObservedMeasurement<?>, Propagator[]> step;
        var separate = c.separate == null ? null : provider(c.separate, 0);
        // Orekit's filters cannot be made if one satellite knows a parameter of the same name that another one looks for, so it has another name there (F318 in docs/UPSTREAM-FINDINGS.md)
        if (unscented) {
            var builder = new UnscentedKalmanEstimatorBuilder().estimatedMeasurementsParameters(parameters, separate);
            for (int k = 0; k < c.crafts.size(); k++) builder.addPropagationConfiguration(c.crafts.get(k).builder("known " + k + " "), provider(c.errors.get(k), c.crafts.get(k).own()));
            var filter = builder.unscentedTransformProvider(c.spread.alpha() == 0 ? new JulierUnscentedTransform(n, c.spread.kappa()) : new MerweUnscentedTransform(n, c.spread.alpha(), c.spread.beta(), c.spread.kappa())).build();
            estimator = filter;
            step = filter::estimationStep;
        } else {
            var builder = new KalmanEstimatorBuilder().estimatedMeasurementsParameters(parameters, separate);
            for (int k = 0; k < c.crafts.size(); k++) builder.addPropagationConfiguration(c.crafts.get(k).builder("known " + k + " "), provider(c.errors.get(k), c.crafts.get(k).own()));
            var filter = builder.build();
            estimator = filter;
            step = filter::estimationStep;
        }
        KalmanEstimation[] last = new KalmanEstimation[1];
        var smoother = new RtsSmoother(estimator);
        estimator.setObserver(new KalmanObserver() {
            public void init(KalmanEstimation e) { smoother.init(e); }
            public void evaluationPerformed(KalmanEstimation e) {
                smoother.evaluationPerformed(e);
                last[0] = e;
            }
        });
        double[][] out = new double[all.size()][], matrices = new double[out.length][];
        try {
            for (int i = 0; i < out.length; i++) {
                double[] states = states(step.apply(all.get(i))), found = estimator.getPhysicalEstimatedState().toArray();
                out[i] = EstimationParity.join(states, Arrays.copyOfRange(found, c.satellites().stream().mapToInt(RustEstimation.Satellite::coordinates).sum(), found.length), EstimationParity.join(estimator.getPhysicalEstimatedCovarianceMatrix().getData()),
                    parts(c.groups.get(i), last[0].getPredictedMeasurement().getEstimatedValue()), parts(c.groups.get(i), last[0].getCorrectedMeasurement().getEstimatedValue()));
                matrices[i] = EstimationParity.matrices(last[0]);
            }
            return new Smoothed(out, smoother.backwardsSmooth().stream().map(x -> EstimationParity.join(x.getState().toArray(), EstimationParity.join(x.getCovarianceMatrix().getData()))).toArray(double[][]::new), matrices);
        } catch (OrekitException | MathRuntimeException e) {
            Set<String> where = Arrays.stream(e.getStackTrace()).map(StackTraceElement::getMethodName).collect(Collectors.toSet());
            if (where.contains("finalizeEstimation") && where.stream().anyMatch(x -> x.startsWith("estimate") && !x.equals("estimationStep"))) out[(int) Arrays.stream(out).filter(Objects::nonNull).count()] = UNSEEN;
            if (Arrays.stream((e.getCause() == null ? e : e.getCause()).getStackTrace()).anyMatch(s -> s.getMethodName().equals("inverseCrossProducts"))) for (int i = 0; i < out.length; i++) if (out[i] == null) out[i] = EstimationParity.LOST;
            return new Smoothed(out, null, matrices);
        }
    }

    record Result(long[][] counts, int iterations, String text) { }

    static Result compared(RustContext ctx, Case c, int i) { return compared(ctx, c, c, i); }

    /** Where the filters start from other reference dates than the {@code fitted} one. */
    static Result compared(RustContext ctx, Case c, Case fitted, int i) {
        long[][] counts = new long[4][4];
        var text = new StringBuilder();
        var satellites = c.satellites();
        // Orekit moves the burns with each orbit that its unscented filter spreads, and the port refuses that; and the dates can make more unknowns than a filter of the port sums up as Orekit does
        for (int way = 0; way < (!c.dated() ? 2 : c.large() ? 0 : 1); way++) {
            int f = way, size = c.filtered(way == 1);
            Smoothed java = orekitFilter(c, way == 1);
            Filtered rust = RustEstimation.filter(ctx, satellites, c.rust.subList(0, c.observations(size)), c.together(size), way == 1 ? c.spread : null, c.errors, c.separate, true);
            double[][] steps = java.after(), smooth = java.smoothed();
            boolean unseen = false;
            for (int k = 0, first = 0; k < size && steps[k] != EstimationParity.LOST; first += c.groups.get(k++).parts.size()) {
                double[][] parts = Arrays.copyOfRange(rust.estimates(), first, first + c.groups.get(k).parts.size());
                double[] same = EstimationParity.join(rust.after()[k], EstimationParity.join(Arrays.stream(parts).map(p -> Arrays.copyOf(p, 6)).toArray(double[][]::new)), EstimationParity.join(Arrays.stream(parts).map(p -> Arrays.copyOfRange(p, 6, 12)).toArray(double[][]::new)));
                int m = k;
                // the port goes on then, but without these values
                if (steps[k] == UNSEEN) {
                    EstimationParity.check(counts, way, Double.NaN, Arrays.stream(parts).mapToDouble(p -> p[6]).max().getAsDouble(), text, () -> WAYS[f] + " %d, measurement %d after the correction".formatted(i, m));
                    unseen = true;
                    break;
                }
                if (steps[k] != null && steps[k].length != same.length) throw new IllegalStateException("case " + i + ": " + steps[k].length + " values, but " + same.length);
                for (int j = 0; j < same.length; j++) {
                    int value = j;
                    EstimationParity.check(counts, way, steps[k] == null ? Double.NaN : steps[k][j], same[j], text, () -> WAYS[f] + " %d, measurement %d, value %d of %d".formatted(i, m, value, same.length));
                }
            }
            for (int k = 0; k < size && java.matrices()[k] != null; k++) for (int j = 0; j < rust.matrices()[k].length; j++) {
                int m = k, value = j;
                EstimationParity.check(counts, way, java.matrices()[k][j], rust.matrices()[k][j], text, () -> WAYS[f] + " %d, measurement %d, value %d of the matrices".formatted(i, m, value));
            }
            if (steps[size - 1] == null) counts[way][3]++;
            if (smooth == null) counts[2][3]++;
            if (steps[size - 1] != EstimationParity.LOST && !unseen) for (int k = 0; k < rust.smoothed().length; k++) for (int j = 0; j < rust.smoothed()[k].length; j++) {
                int m = k, value = j;
                EstimationParity.check(counts, 2, smooth == null ? 0 : smooth[k][j], rust.smoothed()[k][j], text, () -> WAYS[f] + " %d, smoothed %d, value %d".formatted(i, m, value));
            }
        }
        List<String> names = new ArrayList<>();
        double[] x = orekit(fitted, names);
        satellites = fitted.fitted();
        Fits fits = RustEstimation.fit(ctx, satellites, fitted.rust, fitted.together(fitted.groups.size()), fitted.method, fitted.threshold, 30, 50);
        double[] y = fits.iterations() < 0 ? new double[] {Double.NaN} : EstimationParity.join(new double[] {fits.iterations()}, EstimationParity.join(fits.states()), new double[] {fits.rms()}, fits.parameters(), fits.covariance(), EstimationParity.join(fits.estimates()));
        if (!Double.isNaN(x[0]) && !names.equals(RustEstimation.names(satellites))) { counts[3][1]++; text.append("  fit %d: Orekit names %s, Rust %s%n".formatted(i, names, RustEstimation.names(satellites))); }
        for (int j = 0; j < (Double.isNaN(x[0]) == Double.isNaN(y[0]) ? x.length : 1); j++) {
            int value = j;
            EstimationParity.check(counts, 3, x[j], y[j], text, () -> "fit %d, value %d".formatted(i, value));
        }
        if (Double.isNaN(x[0])) counts[3][3]++;
        return new Result(counts, fits.iterations(), text.toString());
    }

    public static void main(String[] args) throws Throwable {
        // how many cases, and perhaps which one of them, or that only the first three of some kind are wanted, or only those with dates of burns that are to be found, a third as many, and perhaps which one of them
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 24, only = args.length > 1 && args[1].matches("\\d+") ? Integer.parseInt(args[1]) : -1;
        boolean timed = args.length > 1 && args[1].equals("dates");
        Kind kind = args.length > 1 && only < 0 && !timed ? Kind.valueOf(args[1].toUpperCase(Locale.ROOT)) : null;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        long failures;
        try (RustContext ctx = new RustContext(data)) {
            CorrectionParity.open(ctx, earth, start);
            Moving.open(data, earth, start.shiftedBy(-10 * 86400), start.shiftedBy(30 * 86400));
            var planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), start.shiftedBy(-90 * 86400), start.shiftedBy(90 * 86400));
            double mu = GravityFieldFactory.getConstantNormalizedProvider(2, 0, start).getMu();
            List<Scene> scenes = new ArrayList<>();
            for (String name : List.of("two-body", "gravity 8x8", "gravity 6x6, Moon, Sun, relativity, sunlight", "gravity 4x4, Harris-Priester drag")) {
                int degree = name.equals("two-body") ? 0 : Integer.parseInt(name.replaceAll("gravity (\\d+)x.*", "$1"));
                boolean light = name.contains("sunlight");
                var field = degree == 0 ? null : GravityFieldFactory.getConstantNormalizedProvider(degree, degree, start);
                scenes.add(new Scene(name, earth, field, mu, new RustPropagation.Settings(degree == 0 ? null : new RustGravity(field, start), planets, light ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), light, null, 4, mu,
                    Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 300, false, 1)));
            }
            IntFunction<Case> made = i -> {
                // some orbits come too close to the Earth to be followed
                for (int seed = 0; ; seed++) {
                    try {
                        Case c = make(Seeds.random(1000L * i + seed), i, start, earth, scenes);
                        if (c != null) return c;
                    } catch (OrekitException e) { }
                }
            };
            int[] numbers = only < 0 ? IntStream.range(0, n).toArray() : new int[] {only};
            if (kind != null) numbers = IntStream.range(0, n).parallel().filter(i -> kind.has(made.apply(i))).limit(3).toArray();
            if (numbers.length == 0) throw new IllegalArgumentException("no such case");
            var results = new ArrayList<Result>();
            if (!timed) results.addAll(Arrays.stream(numbers).parallel().mapToObj(i -> {
                Case c = made.apply(i);
                if (only >= 0) c.show();
                return compared(ctx, c, i);
            }).toList());
            if (only < 0 && kind == null) {
                var dated = (args.length > 2 ? IntStream.of(Integer.parseInt(args[2])) : IntStream.range(0, 2 * n)).boxed().parallel().map(i -> Optional.ofNullable(made.apply(i).timed(i)).map(c -> Map.entry(i, c))).flatMap(Optional::stream).limit((n + 2) / 3).map(e -> {
                    if (e.getValue().large()) System.out.println("  case " + e.getKey() + " with dates of burns has more than 64 unknowns: only the fit is compared");
                    var x = compared(ctx, e.getValue(), e.getKey());
                    if (!x.text.isEmpty()) synchronized (results) { System.out.println("  case " + e.getKey() + " with dates of burns"); e.getValue().show(); }
                    return x;
                }).toList();
                System.out.printf("%d cases with dates and durations of burns%n", dated.size());
                results.addAll(dated);
            }
            long[][] sum = new long[4][4];
            int iterations = 0;
            Map<Integer, Integer> why = new TreeMap<>();
            for (Result x : results) {
                System.out.print(x.text);
                if (x.iterations < 0) why.merge(x.iterations, 1, Integer::sum); else iterations += x.iterations;
                for (int k = 0; k < 4; k++) for (int j = 0; j < 4; j++) sum[k][j] += x.counts[k][j];
            }
            for (int k = 0; k < 4; k++) System.out.printf("%-4s %s: %d cases, %,d values, %,d differ (Orekit throws in %d, %,d values are missing)%n", sum[k][1] == 0 ? "PASS" : "FAIL", WAYS[k], results.size(), sum[k][0], sum[k][1], sum[k][3], sum[k][2]);
            System.out.printf("%d iterations of the fits, no result in %s%n", iterations, why);
            failures = Arrays.stream(sum).mapToLong(s -> s[1]).sum();
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
