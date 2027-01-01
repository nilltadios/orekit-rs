package org.orekit.rust;

import java.util.*;
import java.util.concurrent.atomic.LongAdder;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.attitudes.*;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.errors.OrekitException;
import org.orekit.estimation.measurements.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.NRLMSISE00;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.propagation.conversion.*;
import org.orekit.propagation.events.EventDetectionSettings;
import org.orekit.propagation.sampling.OrekitStepInterpolator;
import org.orekit.rust.ForceParity.*;
import org.orekit.rust.ForcePartialsParity.Names;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustForces.More;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ForceParity.*;

/** Compares orbits and parameters of the less common forces, found from positions and velocities, with those of Orekit's estimators, bit for bit. */
public final class ForceEstimationParity {
    static final String[] WAYS = {"fits", "extended filters", "unscented filters", "smoothed after the extended", "smoothed after the unscented"};

    /** Forces with the parameters of one name bound to each other, as always in orbit determination; those that would change are left out. */
    record World(List<Both> forces, Names names, List<ForceModel> all) {
        static World draw(List<String> kinds, long seed, Around around, boolean light, boolean air, RustManeuvers.Maneuver burn, Edge edge) {
            SplittableRandom r = Seeds.random(seed);
            var names = new Names();
            List<ForceModel> all = new ArrayList<>();
            if (light) all.add(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(12, 1.3)));
            if (air) all.add(new DragForce(new NRLMSISE00(ForceParity.weather, sun, earth), new IsotropicDragBuilder(10).addDragCoeff(2.2).build()));
            for (ForceModel f : all) names.add(-1, f);
            List<Both> forces = new ArrayList<>();
            for (String kind : kinds) {
                Both b = kind.equals(IDLE) ? idle(r, around) : kind.equals(MET) ? Met.draw(r, around).engine() : kind.equals(DARK) ? ForcePartialsParity.eclipsed(r, around.orbit(), around.length()) : edge == null ? ForceParity.draw(kind, r, around) : kind.startsWith("engine") ? edge.engine(r) : edge.light(r);
                if (!names.fits(b.java())) continue;
                // Rust counts these from their values, which were set after the model was made
                for (var d : b.java().getParametersDrivers()) if (d.getName().startsWith("spherical")) d.setReferenceValue(d.getValue());
                names.add(forces.size(), b.java());
                forces.add(b);
                all.add(b.java());
            }
            if (burn != null) all.add(EstimationParity.burn(burn, 0));
            return new World(forces, names, all);
        }
    }

    static final String IDLE = "engine without thrust", MET = "engine by events that happen", DARK = "behind the Moon";

    /** Burns most of the time, but without thrust, whose size then has no derivative. */
    static Both idle(SplittableRandom r, Around w) {
        List<TimeInterval> on = List.of(TimeInterval.of(w.start().shiftedBy(-3e4), w.start().shiftedBy(3e4)));
        double isp = uniform(r, 200, 400), alpha = uniform(r, -4, 4), delta = uniform(r, -1.5, 1.5);
        var java = new org.orekit.forces.maneuvers.propulsion.SphericalConstantThrustPropulsionModel(isp, 1, Vector3D.PLUS_I, "spherical");
        double[] x = {0, alpha, delta};
        for (int i = 0; i < 3; i++) java.getParametersDrivers().get(i).setValue(x[i]);
        return new Both(RustForces.Force.engine(RustForces.Trigger.during(on), RustForces.Thrust.spherical(isp, 0, alpha, delta), null),
            new Maneuver(null, org.orekit.forces.maneuvers.trigger.TimeIntervalsManeuverTrigger.of(on), java));
    }

    /**
     * A shadow whose edges are found to some seconds only, and a burn that starts or ends about when the satellite meets one of them. Derivatives change at an
     * edge by what is different some seconds before and after it, here also the flow of propellant.
     */
    record Edge(double threshold, List<TimeInterval> burn) {
        static ForceModel shadow(double threshold, RadiationSensitive craft) {
            return new RadiationPressureModel(new ConicallyShadowedLightFluxModel(REFERENCE, Constants.SUN_RADIUS, sun, RADIUS, new EventDetectionSettings(60, threshold, 100)), craft);
        }

        /** Null if the orbit meets no shadow. */
        static Edge draw(SplittableRandom r, CartesianOrbit o, double length) {
            double threshold = uniform(r, 1, 5);
            var shadow = shadow(threshold, new IsotropicRadiationSingleCoefficient(1, 1));
            shadow.init(new SpacecraftState(o), o.getDate().shiftedBy(length));
            var g = shadow.getEventDetectors().toList().get(r.nextInt(2));
            var p = new KeplerianPropagator(o);
            for (double t = 0, before = g.g(new SpacecraftState(o)); Math.abs(t) < 0.9 * Math.abs(length); t += length / 2000) {
                double now = g.g(p.propagate(o.getDate().shiftedBy(t)));
                if (Math.abs(t) > 100 && now * before < 0) {
                    double at = t + uniform(r, -1, 1) * threshold, other = at + (r.nextBoolean() ? 1 : -1) * uniform(r, 20, 90);
                    return new Edge(threshold, List.of(TimeInterval.of(o.getDate().shiftedBy(Math.min(at, other)), o.getDate().shiftedBy(Math.max(at, other)))));
                }
                before = now;
            }
            return null;
        }

        Both light(SplittableRandom r) {
            Crafts craft = craft(r);
            return new Both(RustForces.Force.light(REFERENCE, RustForces.Shadow.cone(Constants.SUN_RADIUS, RADIUS), new RustForces.Search(60, threshold), craft.rust()), shadow(threshold, craft.java()));
        }

        Both engine(SplittableRandom r) { return engine(r, r.nextInt(3) == 0); }

        /** Aimed by the attitude of the satellite or by its own law. */
        Both engine(SplittableRandom r, boolean aimed) {
            double thrust = uniform(r, 1, 10), isp = uniform(r, 200, 400);
            Vector3D u = direction(r);
            AttitudeProvider own = aimed ? null : law(r);
            return new Both(RustForces.Force.engine(RustForces.Trigger.during(burn), RustForces.Thrust.basic(thrust, isp, u, Control3DVectorCostType.TWO_NORM), own == null ? null : RustManeuvers.Law.of(own)),
                new Maneuver(own, org.orekit.forces.maneuvers.trigger.TimeIntervalsManeuverTrigger.of(burn), new org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel(thrust, isp, u, Control3DVectorCostType.TWO_NORM, "basic")));
        }
    }

    /**
     * Orekit's integrator, which goes on after a step that is much too long. Hipparchus also multiplies the stages that only interpolation needs by their weights of 0, so that
     * an infinite force there ends the propagation with "NaN appears during integration", although the step would be rejected and tried again with a shorter one (F290).
     */
    static final class Steady extends DormandPrince853IntegratorBuilder {
        static final LongAdder saved = new LongAdder();
        Steady(double tolerance) { super(0.001, 300, tolerance); }
        @Override protected DormandPrince853Integrator buildIntegrator(double[][] tolerances) {
            return integrator(getMinStep(), getMaxStep(), tolerances);
        }
        static DormandPrince853Integrator integrator(double min, double max, double[][] tolerances) {
            return new DormandPrince853Integrator(min, max, tolerances[0], tolerances[1]) {
                @Override protected double estimateError(double[][] slopes, double[] from, double[] to, double h) {
                    double error = super.estimateError(slopes, from, to, h);
                    if (!Double.isNaN(error)) return error;
                    double[] b = getB(), end = from.clone();
                    for (int j = 0; j < end.length; j++) {
                        double sum = slopes[0][j] * b[0];
                        for (int k = 1; k < 12; k++) sum += slopes[k][j] * b[k];
                        end[j] += h * sum;
                    }
                    double real = super.estimateError(slopes, from, end, h);
                    if (!(real >= 1)) return error;
                    saved.increment();
                    return real;
                }
            };
        }
    }

    static void compare(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, int cases) {
        // one more for every 20 meets a shadow while an engine starts or stops
        int edges = cases + (cases + 19) / 20;
        // and the next has an engine without thrust; for every 10, two more have an engine whose detectors the satellite meets, and one more enters the shadow of the Moon
        int more = (cases + 9) / 10, met = edges + 1 + 2 * more, total = met + more;
        long[] seeds = Seeds.random(77).longs(total).toArray();
        long[] bad = new long[WAYS.length], all = new long[WAYS.length], none = new long[WAYS.length], lost = new long[WAYS.length], refused = new long[WAYS.length], parameters = new long[3];
        List<String> known = ForcePartialsParity.KNOWN;
        IntStream.range(0, total).parallel().filter(i -> ONE < 0 || i == ONE).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            boolean edged = i >= cases && i < edges, idle = i == edges, switched = i > edges && i < met, dark = i >= met, special = i >= edges;
            CartesianOrbit drawnOrbit;
            double span;
            Edge found;
            long seed;
            do {
                drawnOrbit = PropagationParity.orbit(r, DATE.shiftedBy(dark ? uniform(r, 0, 15) * 86400 : r.nextDouble() * 1e6), field.getMu());
                span = (i % 3 == 0 ? -1 : 1) * uniform(r, 3000, 2e4);
                found = edged ? Edge.draw(r, drawnOrbit, span) : null;
                seed = r.nextLong();
            } while (edged && found == null || dark && ForcePartialsParity.eclipsed(Seeds.random(seed), drawnOrbit, span) == null);
            final CartesianOrbit truth = drawnOrbit;
            final double length = span;
            final Edge edge = found;
            final long series = seed;
            AbsoluteDate start = truth.getDate();
            List<String> kinds = new ArrayList<>(List.of(known.get(i % known.size())));
            if (r.nextBoolean()) kinds.add(known.get(r.nextInt(known.size())));
            // drag and light also depend on the mass, which the propellant of an engine changes
            boolean burns = edged || !special && i % 4 == 3;
            if (burns) kinds = List.of(List.of("drag on a sphere", "drag on panels", "sunlight with other bodies").get(i / 4 % 3), "engine by dates");
            // two forces that share parameters, of which only one has a drag coefficient: Orekit differentiates the formulas of the air for that one only
            boolean drags = !edged && !special && i % 12 == 5;
            if (drags) kinds = List.of("drag on a sphere", "drag on panels");
            if (idle) kinds = List.of("sunlight with other bodies", IDLE);
            if (switched) kinds = r.nextBoolean() ? List.of(MET) : List.of(MET, known.get(r.nextInt(known.size())));
            if (dark) kinds = List.of(DARK);
            boolean light = r.nextInt(3) == 0, air = r.nextInt(3) == 0 && !drags;
            var burn = r.nextInt(3) > 0 ? null : RustManeuvers.Maneuver.burn(start.shiftedBy(length * uniform(r, 0.1, 0.8)), uniform(r, 60, 600), uniform(r, 1, 10), 300, ManeuverParity.vector(r),
                RustManeuvers.Law.of(new LofOffset(GCRF, LOFType.TNW)), Control3DVectorCostType.TWO_NORM);
            long turned = r.nextLong();
            var around = new Around(truth, start, length);
            final List<String> drawn = kinds;
            World w = World.draw(drawn, series, around, light, air, burn, edge);
            // Rust does not look for the attraction, nor for factors of the usual sunlight and drag, which their coefficients replace
            List<String> chosen = w.names.choose(r, 6).stream().filter(n -> !n.endsWith("attraction coefficient") && !(light && n.equals(RadiationSensitive.GLOBAL_RADIATION_FACTOR)) && !(air && n.equals(DragSensitive.GLOBAL_DRAG_FACTOR))).limit(1 + r.nextInt(5)).sorted().collect(Collectors.toCollection(ArrayList::new));
            if (burns) w.names.ids.keySet().stream().filter(n -> n.endsWith("flow rate") && !chosen.contains(n)).findFirst().ifPresent(chosen::add);
            if (drags) Stream.of(DragSensitive.DRAG_COEFFICIENT, DragSensitive.GLOBAL_DRAG_FACTOR).filter(n -> w.names.ids.containsKey(n) && !chosen.contains(n)).forEach(chosen::add);
            if (idle) {
                chosen.removeIf(n -> n.startsWith("spherical"));
                if (chosen.isEmpty()) chosen.add(w.names.ids.containsKey(RadiationSensitive.REFLECTION_COEFFICIENT) ? RadiationSensitive.REFLECTION_COEFFICIENT : RadiationSensitive.GLOBAL_RADIATION_FACTOR);
            }
            chosen.sort(null);
            if (chosen.isEmpty()) { synchronized (bad) { parameters[1]++; } return; }

            // positions along the true orbit
            var p = PropagationParity.java(truth, ToleranceProvider.getDefaultToleranceProvider(1e-3).getTolerances(truth, OrbitParamsType.CARTESIAN), (Frame) null, null, w.all.toArray(ForceModel[]::new));
            AttitudeProvider law = law(Seeds.random(turned));
            p.setAttitudeProvider(law);
            p.setInitialState(new SpacecraftState(truth, law.getAttitude(truth, start, GCRF)).withMass(500));
            var generator = p.getEphemerisGenerator();
            // an orbit that meets the ground or leaves the air of a model has no measurements
            try { p.propagate(start.shiftedBy(length * 1.01)); } catch (OrekitException | MathRuntimeException e) { synchronized (bad) { parameters[1]++; } return; }
            var ephemeris = generator.getGeneratedEphemeris();
            int n = 8 + r.nextInt(20);
            double noise = Math.pow(10, -3 * r.nextDouble());
            List<Observation> seen = new ArrayList<>();
            for (double x : r.doubles(n).sorted().toArray()) {
                AbsoluteDate date = start.shiftedBy(x * length);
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
            PVCoordinates pv = truth.getPVCoordinates();
            double error = Math.pow(10, 3 * r.nextDouble()), scale = Math.pow(10, 2 * r.nextDouble()), tolerance = r.nextBoolean() ? 0.01 : 1;
            var guess = new CartesianOrbit(new PVCoordinates(new Vector3D(1, pv.getPosition(), error, ManeuverParity.vector(r)), new Vector3D(1, pv.getVelocity(), error / 1000, ManeuverParity.vector(r))), GCRF, start, field.getMu());
            int size = 6 + chosen.size();
            double[] sigma = new double[size];
            for (int j = 0; j < size; j++) sigma[j] = j < 3 ? error : j < 6 ? error / 1000 : 4 * uniform(r, 0.1, 1) * scale(w.all, chosen.get(j - 6));
            double[][] covariance = new double[size][size], added = new double[size][size];
            for (int j = 0; j < size; j++) for (int k = 0; k <= j; k++) {
                covariance[j][k] = covariance[k][j] = sigma[j] * sigma[k] * (j == k ? 1 : 0.1 * (r.nextDouble() - 0.5));
                added[j][k] = added[k][j] = i % 5 == 0 ? 0 : 1e-8 * covariance[j][k];
            }
            Method method = r.nextBoolean() ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT;
            Spread spread = r.nextBoolean() ? new Spread(0, 0, r.nextInt(2)) : new Spread(uniform(r, 0.1, 1), 2, 0);

            double[][][] want = new double[WAYS.length][][], got = new double[WAYS.length][][];
            for (int way = 0; way < 3; way++) {
                // forces that no estimator has touched
                World fresh = World.draw(drawn, series, around, light, air, burn, edge);
                var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory(guess, scale), new Steady(tolerance));
                builder.setMass(500);
                builder.setAttitudeProvider(law(Seeds.random(turned)));
                for (ForceModel f : fresh.all) builder.addForceModel(f);
                for (var d : builder.getPropagationParametersDrivers().getDrivers()) d.setSelected(chosen.contains(d.getName()));
                List<ObservedMeasurement<?>> measurements = seen.stream().<ObservedMeasurement<?>>map(ForceEstimationParity::observed).toList();
                if (way == 0) want[0] = new double[][] {EstimationParity.orekit(builder, measurements, method, 1e-3)};
                else {
                    Smoothed s = EstimationParity.orekitFilter(builder, measurements, way == 1 ? n : 8, covariance, EstimationParity.provider(covariance, added, null, 0), way == 1 ? null : spread);
                    want[way] = EstimationParity.because(s.why(), s.after());
                    // where the last state is not a number, nothing that was smoothed is one; Rust then says that the filter failed
                    boolean nothing = s.smoothed() != null && Double.isNaN(s.after()[s.after().length - 1][0]) && Arrays.stream(s.smoothed()).allMatch(x -> Double.isNaN(x[0]));
                    want[way + 2] = nothing ? null : s.smoothed();
                }
            }
            var settings = new RustPropagation.Settings(null, planets, Set.of(), false, ForceParity.rustWeather, 0, field.getMu(), Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING,
                0.001, 300, false, 1).with(List.of(More.of(RustManeuvers.Law.of(law), w.forces.stream().map(Both::rust).toList())));
            var job = new RustPropagation.Job(start, guess.getPVCoordinates(), 500, new double[2][7], start, light ? 12 : 0, 1.3, air ? 10 : 0, 2.2);
            var model = new Model(chosen.stream().map(w.names.ids::get).toList(), burn == null ? List.of() : List.of(burn), new double[0][], scale, tolerance);
            // a fit that Orekit gives up like this can go on for very long
            try { got[0] = want[0][0] == EstimationParity.LOST ? want[0] : new double[][] {EstimationParity.numbers(RustEstimation.fit(ctx, settings, job, model, seen, method, 1e-3, 30, 50))}; }
            catch (IllegalArgumentException e) { refuse(e, 0, i, want, got, refused); }
            for (int way = 1; way < 3; way++) try {
                Smoothed s = RustEstimation.smooth(ctx, settings, job, model, way == 1 ? seen : seen.subList(0, 8), way == 1 ? null : spread, covariance, added);
                got[way] = EstimationParity.because(s.why(), s.after());
                got[way + 2] = s.smoothed();
            } catch (IllegalArgumentException e) { refuse(e, way, i, want, got, refused); }
            synchronized (bad) {
                parameters[0] += chosen.size();
                if (Names.byFormulas(w.all, chosen, true)) parameters[2]++;
                String first = "";
                for (int way = 0; way < WAYS.length; way++) {
                    if (Arrays.asList(want[way < 3 ? way : way - 2]).contains(EstimationParity.LOST)) lost[way]++;
                    if (way > 2 && Arrays.asList(want[way - 2]).contains(EstimationParity.LOST)) continue;
                    if (want[way] == null || want[way][0] == null || want[way][0].length > 0 && Double.isNaN(want[way][0][0])) none[way]++;
                    String reasons = way < 3 && got[way].length > 0 ? ParametersEstimationParity.reasons(way, want[way], got[way]) : null;
                    if (reasons != null) { bad[way]++; if (first.isEmpty()) first = reasons; }
                    for (int k = 0; k < got[way].length && (want[way] == null || want[way][k] != EstimationParity.LOST); k++) for (int j = 0; j < got[way][k].length; j++) {
                        // where Orekit throws, Rust gives no numbers, or zeros for what was smoothed
                        double a = want[way] == null ? 0 : want[way][k] == null || want[way][k].length <= j ? Double.NaN : want[way][k][j], b = got[way][k][j];
                        // Orekit's estimates are not of the result if its last step was rejected
                        if (way == 0 && want[0][0].length > 1 && j >= want[0][0].length) break;
                        // a state that is not a number has numbers next to it in Orekit only
                        if (way > 0 && way < 3 && j > 0 && want[way][k] != null && Double.isNaN(want[way][k][0])) break;
                        all[way]++;
                        if (way == 0 && Double.isNaN(a) && Double.isNaN(b) && j == 0) break;
                        if (!PartialsParity.differ(a, b)) continue;
                        if (ONE >= 0) System.out.printf("%s, row %d value %d: want %s got %s%n", WAYS[way], k, j, a, b);
                        bad[way]++;
                        if (first.isEmpty()) first = String.format("%s, row %d value %d: want %s got %s", WAYS[way], k, j, a, b);
                    }
                }
                if (!first.isEmpty() && Arrays.stream(bad).sum() < 100000) System.out.printf("     case %d, %s %s, parameters %s: %s%n", i, w.forces.stream().map(Both::name).toList(), (light ? "and usual sunlight" : "") + (air ? " and usual drag" : "") + (burn == null ? "" : " and a usual burn"), chosen, first);
            }
        });
        System.out.println("steps with an infinite force that Orekit alone would not get over: " + Steady.saved.sum());
        for (int way = 0; way < WAYS.length; way++) report(WAYS[way] + " with " + parameters[0] + " parameters in " + (total - parameters[1]) + " cases, " + parameters[2] + " with the change of the density by formulas", bad[way], all[way], String.format(" (Orekit throws in %d, and stops for the turning of the satellite in %d; %d refused since it loses the derivatives)", none[way], lost[way], refused[way]));
    }

    /** Rust may refuse an estimation only where Orekit gets no result either, or states that are not numbers. */
    private static void refuse(IllegalArgumentException e, int way, int number, double[][][] want, double[][][] got, long[] refused) {
        if (!e.getMessage().equals(RustPropagation.NO_DERIVATIVES)) throw e;
        boolean none = Arrays.stream(want[way]).anyMatch(x -> x == null || x == EstimationParity.LOST || Double.isNaN(x[0]));
        // one value that is missing counts as a difference
        got[way] = new double[none ? 0 : 1][1];
        if (!none) System.out.printf("     case %d, %s: refused, but Orekit has a result%n", number, WAYS[way]);
        if (way > 0) got[way + 2] = new double[0][];
        synchronized (refused) { refused[way]++; }
    }

    /** Whether Orekit's matrices are no longer numbers after some time, while it goes on with the orbit. */
    private static boolean loses(CartesianOrbit o, double length, AttitudeProvider law, ForceModel force) {
        var p = PropagationParity.java(o, ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(o, OrbitParamsType.CARTESIAN), (Frame) null, null, force);
        p.setAttitudeProvider(law);
        p.setInitialState(new SpacecraftState(o, law.getAttitude(o, o.getDate(), GCRF)).withMass(500));
        // an engine can go on and off every microsecond, see ForceParity; a minute has far fewer steps else
        int[] steps = {0};
        p.getMultiplexer().add((OrekitStepInterpolator step) -> { if (++steps[0] > 10_000) throw new ManeuverParity.Endless(); });
        var harvester = p.setupMatricesComputation("stm", null, null);
        return Double.isNaN(harvester.getStateTransitionMatrix(p.propagate(o.getDate().shiftedBy(length))).getEntry(0, 0));
    }

    /** Whether Orekit has no result of a fit, or of an extended filter that starts with a covariance. */
    private static boolean fails(CartesianOrbit o, AttitudeProvider law, ForceModel force, List<String> chosen, List<Observation> seen, double[][] covariance) {
        double[] given = force.getParametersDrivers().stream().mapToDouble(ParameterDriver::getValue).toArray();
        var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory(o, 10), new Steady(1));
        builder.setMass(500);
        builder.setAttitudeProvider(law);
        builder.addForceModel(force);
        for (var d : builder.getPropagationParametersDrivers().getDrivers()) d.setSelected(chosen.contains(d.getName()));
        List<ObservedMeasurement<?>> all = seen.stream().<ObservedMeasurement<?>>map(ForceEstimationParity::observed).toList();
        try {
            if (covariance == null) { double[] x = EstimationParity.orekit(builder, all, Method.GAUSS_NEWTON, 1e-3); return x == EstimationParity.LOST || Double.isNaN(x[0]); }
            double[][] after = EstimationParity.orekitFilter(builder, all, all.size(), covariance, EstimationParity.provider(covariance, new double[covariance.length][covariance.length], null, 0), null).after();
            double[] last = after[after.length - 1];
            return last == null || Double.isNaN(last[0]);
        } finally {
            for (int k = 0; k < given.length; k++) force.getParametersDrivers().get(k).setValue(given[k]);
        }
    }

    /** Rust says so where Orekit loses the derivatives, and in no other case. */
    static void refusals(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, int cases) {
        String[] ways = {"matrices", "matrices with a detector", "derivatives of one force", "fit", "extended filter", "unscented filter"};
        long[] seeds = Seeds.random(78).longs(cases).toArray();
        long[][] counts = new long[ways.length][3];
        LongAdder endless = new LongAdder();
        IntStream.range(0, cases).parallel().filter(i -> ONE < 0 || i == ONE).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            CartesianOrbit drawn = PropagationParity.orbit(r, DATE.shiftedBy(r.nextDouble() * 1e6), field.getMu());
            String kind = ForceParity.KINDS.get(i % ForceParity.KINDS.size());
            // engines are met on the way
            Met met = kind.endsWith("events") ? Met.draw(r, new Around(drawn, drawn.getDate(), 6000)) : null;
            CartesianOrbit o = met == null ? drawn : drawn.shiftedBy(met.at().durationFrom(drawn.getDate()) - uniform(r, 0, 60));
            AbsoluteDate start = o.getDate(), end = start.shiftedBy(60);
            Both b = met == null ? draw(kind, r, new Around(o, start, 6000)) : met.engine();
            Names names = new Names();
            names.add(0, b.java());
            List<String> chosen = names.choose(r, 6).stream().filter(n -> !n.endsWith("attraction coefficient")).sorted().toList();
            List<Parameter> parameters = chosen.stream().map(names.ids::get).toList();
            AttitudeProvider turning = law(r);
            var law = RustManeuvers.Law.of(turning);
            // over the whole time, and until the last observation
            boolean[] lost = new boolean[2];
            boolean fails = false;
            if (met != null) try { lost = new boolean[] {loses(o, 60, turning, b.java()), loses(o, 48, turning, b.java())}; } catch (ManeuverParity.Endless e) { endless.increment(); return; }
            // Orekit cannot propagate with a detector of the magnetic field here, since there are no files for UTC, so it does not say whether anything is lost
            catch (OrekitException e) { fails = true; }
            var more = More.of(law, List.of(b.rust()));
            var settings = new RustPropagation.Settings(null, planets, Set.of(), false, ForceParity.rustWeather, 0, field.getMu(), Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 300, false, 1);
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(o, OrbitParamsType.CARTESIAN), end, 0, 1.3, 0, 0);
            var model = new Model(parameters, List.of(), new double[0][], 10, 1);
            List<Observation> seen = IntStream.rangeClosed(1, 4).mapToObj(k -> new Observation(start.shiftedBy(12 * k), null, null, PropagationParity.values(o.shiftedBy(12.0 * k).getPVCoordinates()),
                new double[] {1, 1, 1, 1, 1, 1}, new double[] {1, 1, 1, 1, 1, 1}, new int[] {-1, -1, -1, -1, -1, -1}, null, null)).toList();
            int n = 6 + chosen.size();
            double[][] covariance = new double[n][n];
            for (int k = 0; k < n; k++) covariance[k][k] = 1e-4;
            var all = settings.with(List.of(more));
            var date = new RustEvents.Detector(RustEvents.Measure.date(end));
            for (int way = 0; way < ways.length; way++) {
                boolean expected = way < 2 && lost[0] || (way == 3 || way == 4) && lost[1], refused = false, some = false;
                String reason = "";
                try {
                    switch (way) {
                        case 0 -> RustPartials.run(ctx, all, List.of(job), List.of(), parameters);
                        case 1 -> RustEvents.propagate(new RustEvents.Scene(ctx, EventParity.earth, planets).with(law), all, List.of(job), null, List.of(date), List.of(), parameters);
                        case 2 -> RustForces.derivatives(ctx, settings, more, List.of(start), new double[][] {values(o, 500)}, parameters);
                        case 3 -> {
                            var fit = RustEstimation.fit(ctx, all, job, model, seen, Method.GAUSS_NEWTON, 1e-3, 3, 3);
                            // three iterations can be too few
                            some = fit.iterations() >= 0 || fit.why() != null && fit.why().name().equals("MAX_COUNT_EXCEEDED");
                        }
                        default -> {
                            double[][] after = RustEstimation.filter(ctx, all, job, model, seen, way == 4 ? null : new Spread(1, 2, 0), covariance, new double[n][n]);
                            some = !Double.isNaN(after[after.length - 1][0]);
                        }
                    }
                } catch (IllegalArgumentException e) {
                    refused = e.getMessage().equals(RustPropagation.NO_DERIVATIVES);
                    if (!refused) reason = e.getMessage();
                }
                if (fails) expected = refused;
                // a fit takes other steps, and its corrections of the orbit and of the thrust move what starts and stops the engine, so that Orekit's own fit tells whether anything is lost
                if (met != null && refused != expected && way > 2 && way < 5 && some != fails(o, turning, b.java(), chosen, seen, way == 4 ? covariance : null)) expected = refused;
                synchronized (counts) {
                    counts[way][0]++;
                    if (expected) counts[way][1]++;
                    if ((refused != expected || !reason.isEmpty()) && counts[way][2]++ < 3) System.out.printf("     case %d, %s %s, %s, %s: refused %b, expected %b %s%n", i, kind, b.name(), chosen, ways[way], refused, expected, reason);
                }
            }
        });
        for (int way = 0; way < ways.length; way++) report("refused, " + ways[way], counts[way][2], counts[way][0], String.format(" (%d of the cases to be refused, %s with over 10,000 steps left out)", counts[way][1], endless));
    }

    /** A position, or position and velocity, for Orekit. */
    static ObservedMeasurement<?> observed(Observation o) {
        double[] v = o.value();
        var satellite = new ObservableSatellite(0);
        ObservedMeasurement<?> m = v.length == 3 ? new PositionMeasurement(o.date(), new Vector3D(v), o.sigma(), o.weight()[0], satellite)
            : new PVMeasurement(o.date(), new Vector3D(v[0], v[1], v[2]), new Vector3D(v[3], v[4], v[5]), o.sigma(), o.weight()[0], satellite);
        if (o.outlier() != null) EstimationParity.addFilter(m, o.outlier());
        return m;
    }

    static double scale(List<ForceModel> forces, String name) {
        return forces.stream().flatMap(f -> f.getParametersDrivers().stream()).filter(d -> d.getName().equals(name)).findFirst().orElseThrow().getScale();
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        ForceParity.compare((ctx, planets, field, gravity) -> {
            // attitudes with their rates take the Earth from dates with derivatives as Orekit's own frames give it, as in BurnEstimationParity
            ground = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false, true), "exact ITRF"));
            refusals(ctx, planets, field, 50 * ForceParity.KINDS.size());
            if (cases > 0) compare(ctx, planets, field, cases);
        });
    }
}
