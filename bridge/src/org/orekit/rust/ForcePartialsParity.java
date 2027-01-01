package org.orekit.rust;

import java.util.*;
import java.util.function.Function;
import java.util.stream.*;
import org.hipparchus.analysis.differentiation.Gradient;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.RealMatrix;
import org.hipparchus.util.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.errors.*;
import org.orekit.forces.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.empirical.*;
import org.orekit.forces.gravity.NewtonianAttraction;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.forces.maneuvers.Maneuver;
import org.orekit.forces.radiation.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.EventDetectionSettings;
import org.orekit.propagation.numerical.*;
import org.orekit.propagation.sampling.OrekitStepInterpolator;
import org.orekit.rust.ForceParity.*;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustForces.More;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.Constants;
import org.orekit.utils.drivers.ParameterDriver;

import static org.orekit.rust.ForceParity.*;

/**
 * Compares the derivatives of the less common forces with Orekit, bit for bit: those of each force alone for states anywhere, and state transition
 * matrices with one to three of them, for random parameters, with and without the usual forces and detectors.
 */
public final class ForcePartialsParity {
    private static final int SAMPLES = 6;

    /** Zeros that have the other sign in Orekit, since the last report. */
    static final java.util.concurrent.atomic.LongAdder SIGNS = new java.util.concurrent.atomic.LongAdder();

    /** Not the sign of zeros, which are counted: where the derivatives of a force are zero, those of Orekit are often negative zeros. */
    static boolean differ(double x, double y) {
        Counted.values(1);
        if (x == 0 && y == 0 && 1 / x != 1 / y) SIGNS.increment();
        return x != y && !(Double.isNaN(x) && Double.isNaN(y));
    }

    /** Whether Orekit lost the derivatives where an engine started or stopped, which it then divides by zero, though it goes on with the orbit. Rust refuses such a propagation. */
    static boolean lost(double[] row) { return !Double.isNaN(row[0]) && Double.isNaN(row[7]); }

    /** Whether only the date decides when an engine burns. */
    static boolean byDates(Maneuver m) { return m.getManeuverTriggers().getEventDetectors().allMatch(d -> d.getEventFunction().dependsOnTimeOnly()); }

    static final List<String> KNOWN = KINDS;
    private static final String MET = "engine by events that happen";

    /** Sunlight on a satellite that enters or leaves the shadow of a Moon of the right size, which turns and is not round, or null if the Moon is not near enough to the Sun. */
    static Both eclipsed(SplittableRandom r, CartesianOrbit o, double length) {
        SpacecraftState at = new SpacecraftState(o.shiftedBy(uniform(r, 0.1, 0.9) * length));
        Vector3D s = sun.getPosition(at.getDate(), GCRF).subtract(at.getPosition()), m = moon.getPosition(at.getDate(), GCRF).subtract(at.getPosition());
        double angle = Vector3D.angle(s, m) + uniform(r, -1, 1) * Constants.SUN_RADIUS / s.getNorm(), flattening = r.nextInt(4) == 0 ? 0 : uniform(r, 0, 0.3);
        if (angle > 1.2) return null;
        Crafts craft = craft(r);
        double size = m.getNorm() * FastMath.sin(angle);
        var settings = r.nextBoolean() ? null : new EventDetectionSettings(uniform(r, 20, 90), FastMath.pow(10, uniform(r, -9, 0)), 100);
        var java = settings == null ? new SolarRadiationPressure(sun, earth, craft.java()) : new SolarRadiationPressure(149597870000.0, 4.56e-6, sun, earth, craft.java(), settings);
        java.addOccultingBody(new OneAxisEllipsoid(size, flattening, moon.getBodyOrientedFrame()));
        return new Both("behind the Moon", RustForces.Force.light(REFERENCE, RustForces.Shadow.limbs(List.of(RustForces.Hiding.earth(RADIUS, FLATTENING), RustForces.Hiding.moon(size, flattening))),
            search(settings, RustForces.Search.LIMBS), craft.rust()), java);
    }

    /** Parameters by their names in Orekit. */
    static final class Names {
        final Map<String, Parameter> ids = new TreeMap<>();
        final Map<String, Double> values = new HashMap<>();
        /** Orekit gives forces with parameters of the same name one value and one column; Rust does so for a few names only. */
        final Set<String> unlike = new HashSet<>();

        /** Asking for matrices binds all parameters of one name, selected or not, so that one of these forces would change (F73). */
        boolean fits(ForceModel f) {
            return f.getParametersDrivers().stream().allMatch(d -> values.getOrDefault(d.getName(), d.getValue()) == d.getValue());
        }

        void add(ParameterDriver d, Parameter id) {
            Parameter old = ids.putIfAbsent(d.getName(), id);
            Double value = values.putIfAbsent(d.getName(), d.getValue());
            if (old != null && (!old.equals(id) || value != d.getValue())) unlike.add(d.getName());
        }

        void add(int force, ForceModel f) {
            int own = 0;
            // what changes over time has the same parameters as an earlier force if the names are the same
            boolean named = f instanceof AbstractDragForceModel || f instanceof ParametricAcceleration || f instanceof TimeSpanParametricAcceleration;
            for (ParameterDriver d : f instanceof Maneuver m ? m.getPropulsionModel().getParametersDrivers() : f.getParametersDrivers()) {
                Parameter id = shared(d.getName());
                if (id == null && named) id = ids.get(d.getName());
                add(d, id != null ? id : Parameter.of(force, own));
                own++;
            }
        }

        static Parameter shared(String name) {
            return switch (name) {
                case NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT -> Parameter.CENTRAL_ATTRACTION;
                case DragSensitive.GLOBAL_DRAG_FACTOR -> Parameter.DRAG_FACTOR;
                case DragSensitive.DRAG_COEFFICIENT -> Parameter.DRAG_COEFFICIENT;
                case RadiationSensitive.GLOBAL_RADIATION_FACTOR -> Parameter.LIGHT_FACTOR;
                case RadiationSensitive.ABSORPTION_COEFFICIENT -> Parameter.ABSORPTION;
                case RadiationSensitive.REFLECTION_COEFFICIENT -> Parameter.REFLECTION_COEFFICIENT;
                case "Sun attraction coefficient" -> Parameter.attraction(RustEphemeris.Body.SUN);
                case "Moon attraction coefficient" -> Parameter.attraction(RustEphemeris.Body.MOON);
                default -> null;
            };
        }

        /** Some of the names in any order. */
        List<String> choose(SplittableRandom r, int most) {
            List<String> all = new ArrayList<>(ids.keySet().stream().filter(n -> !unlike.contains(n)).toList()), chosen = new ArrayList<>();
            while (!all.isEmpty() && chosen.size() < most) chosen.add(all.remove(r.nextInt(all.size())));
            return chosen;
        }

        /** Whether Orekit takes the change of the density with the position from formulas instead of differences for one of the forces: with more than 8 derivatives (F226). */
        static boolean byFormulas(Collection<? extends ForceModel> forces, List<String> chosen, boolean mass) {
            return forces.stream().anyMatch(f -> f instanceof AbstractDragForceModel && 6 + (mass ? 1 : 0) + f.getParametersDrivers().stream().filter(d -> chosen.contains(d.getName())).count() > 8);
        }
    }

    static void select(Collection<ForceModel> forces, List<String> chosen) {
        for (ForceModel f : forces) for (ParameterDriver d : f.getParametersDrivers()) d.setSelected(chosen.contains(d.getName()));
    }

    /** A force on a satellite that turns by some law, and places for it. */
    record Posed(Both both, AttitudeProvider law, List<CartesianOrbit> orbits) { }

    /** At the first of the places, the axis of a panel points at the body that it follows, so that its normal is any direction across. */
    static final String ALONG_AXIS = "a panel whose axis points at the Sun or the Moon";

    static Posed posed(String kind, SplittableRandom r, int n) {
        if (!kind.equals(ALONG_AXIS)) {
            Both both = draw(kind, r, new Around(null, DATE.shiftedBy(-80 * 86400), 160 * 86400));
            AttitudeProvider law = law(r);
            return new Posed(both, law, null);
        }
        List<CartesianOrbit> orbits = IntStream.range(0, n).mapToObj(i -> state(r, i)).toList();
        boolean near = r.nextInt(4) > 0;
        Vector3D there = (near ? moon : sun).getPosition(orbits.getFirst().getDate(), GCRF).subtract(orbits.getFirst().getPosition()).normalize(), axis;
        Rotation turned;
        double d;
        // only a cosine of 1 to the last bit counts
        do {
            axis = direction(r).normalize();
            turned = new Rotation(there, axis);
            d = Vector3D.dotProduct(turned.applyTo(there), axis);
        } while (1 - d * d >= Precision.EPSILON);
        double area = uniform(r, 1, 20), cd = uniform(r, 1.5, 3), lift = r.nextDouble(), a = r.nextDouble(), s = r.nextDouble() * (1 - a);
        var rust = RustForces.Panels.of(1, List.of(RustForces.Panel.pointing(axis, near ? RustEphemeris.Body.MOON : RustEphemeris.Body.SUN, area, cd, lift, a, s)));
        var java = new BoxAndSolarArraySpacecraft(List.of(new PointingPanel(axis, near ? moon : sun, area, cd, lift, a, s)));
        return new Posed(r.nextBoolean() ? drag("Harris-Priester", RustForces.Hull.panels(rust), java, r)
            : new Both(RustForces.Force.light(REFERENCE, RustForces.Shadow.cylinder(RADIUS), RustForces.Search.CYLINDER, RustForces.Craft.panels(rust)), new RadiationPressureModel(new CylindricallyShadowedLightFluxModel(sun, RADIUS), java)),
            new FrameAlignedProvider(turned, GCRF), orbits);
    }

    /** The variables that Orekit's harvester gives to a force. */
    static final class Converter extends AbstractGradientConverter {
        Converter(SpacecraftState s, AttitudeProvider law) { super(6); initStates(buildBasicGradientSpacecraftState(s, 6, law)); }
    }

    static void derivatives(RustContext ctx, RustPropagation.Settings settings, int forces, int states) {
        for (String kind : Stream.concat(KNOWN.stream(), Stream.of(ALONG_AXIS)).toList()) {
            if (kind.startsWith("engine")) continue;
            int n = kind.equals("light from the Earth") ? states / 10 : states;
            long[] bad = new long[4];
            Seeds.random(kind.hashCode()).longs(forces).parallel().forEach(seed -> {
                SplittableRandom r = Seeds.random(seed);
                Posed posed = posed(kind, r, n);
                Both both = posed.both;
                AttitudeProvider law = posed.law;
                Names names = new Names();
                names.add(0, both.java());
                List<String> chosen = names.choose(r, r.nextInt(9));
                select(List.of(both.java()), chosen);
                // the attitude is computed in another way for derivatives by the date of the start
                boolean epoch = r.nextInt(3) == 0;
                if (epoch) chosen.add("epoch");
                names.ids.put("epoch", Parameter.EPOCH);
                // Orekit has them in the order of the force
                List<String> order = both.java().getParametersDrivers().stream().filter(ParameterDriver::isSelected).map(ParameterDriver::getName).toList();
                List<CartesianOrbit> orbits = posed.orbits != null ? posed.orbits : IntStream.range(0, n).mapToObj(i -> state(r, i)).toList();
                double mass = uniform(r, 1, 5000);
                double[][][] got = RustForces.derivatives(ctx, settings, More.of(RustManeuvers.Law.of(law), List.of(both.rust())), orbits.stream().map(Orbit::getDate).toList(),
                    orbits.stream().map(o -> values(o, mass)).toArray(double[][]::new), chosen.stream().map(names.ids::get).toList());
                long wrong = 0, none = 0, total = 0, zero = 0;
                for (int i = 0; i < n; i++) {
                    CartesianOrbit o = orbits.get(i);
                    Gradient[] want;
                    try {
                        var converter = new Converter(new SpacecraftState(o, law.getAttitude(o, o.getDate(), GCRF)).withMass(mass), epoch ? law : AttitudeProviderModifier.getFrozenAttitudeProvider(law));
                        FieldSpacecraftState<Gradient> s = converter.getState(both.java());
                        want = both.java().acceleration(s, converter.getParametersAtStateDate(s, both.java())).toArray();
                    } catch (OrekitException | MathRuntimeException e) { none++; continue; }
                    if (Double.isNaN(want[0].getValue())) { none++; continue; }
                    for (int k = 0; k < 6 + chosen.size(); k++) for (int c = 0; c < 3; c++) {
                        double a = k >= 6 && chosen.get(k - 6).equals("epoch") ? 0 : want[c].getPartialDerivative(k < 6 ? k : 6 + order.indexOf(chosen.get(k - 6))), b = got[i][0][k < 6 ? 6 * c + k : 18 + 3 * (k - 6) + c];
                        total++;
                        if (a == 0) zero++;
                        if (!differ(a, b)) continue;
                        if (wrong++ == 0) synchronized (bad) { if (bad[0] < 9000) {
                            System.out.printf("     %s %s, %s, state %d, component %d by %s: want %s got %s%n", kind, both.name(), law instanceof LofOffset ? "local " + RustManeuvers.Law.of(law) : law.getClass().getSimpleName(), i, c, k < 6 ? "coordinate " + k : chosen.get(k - 6), a, b); } }
                    }
                }
                synchronized (bad) { bad[0] += wrong; bad[1] += total; bad[2] += zero; bad[3] += none; }
            });
            report("derivatives, " + kind, bad[0], bad[1], String.format(" (%,d are zero, %,d states without)", bad[2], bad[3]));
        }
    }

    /** Selects the parameters and gives what turns a state into its derivatives: 36 of the matrix by rows, and 6 for each parameter, of which "epoch" may be one. */
    static Function<SpacecraftState, double[]> columns(NumericalPropagator p, List<String> chosen) {
        select(p.getAllForceModels(), chosen);
        if (!chosen.contains("epoch")) {
            MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
            return s -> {
                double[] v = new double[36 + 6 * chosen.size()];
                RealMatrix m = h.getStateTransitionMatrix(s), by = h.getParametersJacobian(s);
                for (int i = 0; i < 6; i++) {
                    for (int j = 0; j < 6; j++) v[6 * i + j] = m.getEntry(i, j);
                    for (int k = 0; k < chosen.size(); k++) v[36 + 6 * k + i] = by.getEntry(i, h.getJacobiansColumnsNames().indexOf(chosen.get(k)));
                }
                return v;
            };
        }
        var equations = new EpochDerivativesEquations("epoch", p);
        p.setInitialState(equations.setInitialJacobians(p.getInitialState()));
        List<String> names = new ArrayList<>(chosen.stream().filter(n -> !n.equals("epoch")).sorted().toList());
        names.add("epoch");
        return s -> {
            double[] all = s.getAdditionalState("epoch"), v = Arrays.copyOf(all, 36 + 6 * chosen.size());
            for (int i = 0; i < 6; i++) for (int k = 0; k < chosen.size(); k++) v[36 + 6 * k + i] = all[36 + i * names.size() + names.indexOf(chosen.get(k))];
            return v;
        };
    }

    static void propagation(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, OrbitParamsType set, PositionAngleType angle, int cases, boolean engines) {
        // one more for every 10 meets a shadow while an engine starts or stops that is aimed by an attitude towards the Earth, whose last bits count then
        // and another one for every 10 enters the shadow of the Moon
        // and four more have an engine whose detectors the satellite meets; or all of them have one
        int more = engines ? 0 : (cases + 9) / 10, total = cases + 6 * more, others = total - (engines ? total : 4 * more);
        long[] seeds = Seeds.random(20 + set.ordinal()).longs(total).toArray();
        long[] bad = new long[3], all = new long[3], how = new long[8];
        IntStream.range(0, total).parallel().filter(i -> ONE < 0 || i == ONE).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            AbsoluteDate given = DATE.shiftedBy(r.nextDouble() * 1e6);
            boolean edged = i >= cases && i < cases + more, switched = i >= others;
            CartesianOrbit found = PropagationParity.orbit(r, given, field.getMu());
            ForceEstimationParity.Edge met = null;
            while (edged && (met = ForceEstimationParity.Edge.draw(r, found, i % 3 == 0 ? -1000 : 1000)) == null) found = PropagationParity.orbit(r, given, field.getMu());
            final ForceEstimationParity.Edge edge = met;
            double span = (i % 3 == 0 ? -1 : 1) * uniform(r, 1000, 4e4);
            Both dark = null;
            while (i >= cases + more && !switched && (dark = eclipsed(r, found, span)) == null) found = PropagationParity.orbit(r, DATE.shiftedBy(uniform(r, 0, 15) * 86400), field.getMu());
            final Both eclipse = dark;
            final CartesianOrbit o = found;
            final Met engine = switched ? Met.draw(r, new Around(o, o.getDate(), span)) : null;
            // sometimes the end is close to the event
            final double length = switched && r.nextInt(4) == 0 ? engine.at().durationFrom(o.getDate()) + (r.nextBoolean() ? 1 : -1) * moment(r) : span;
            AbsoluteDate start = o.getDate(), end = start.shiftedBy(length);
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            Around around = new Around(o, start, length);
            List<String> kinds = new ArrayList<>(List.of(KNOWN.get(i % KNOWN.size())));
            for (int n = r.nextInt(3); n > 0; n--) kinds.add(r.nextInt(kinds.size() + 1), KNOWN.get(r.nextInt(KNOWN.size())));
            if (edged) kinds = r.nextBoolean() ? List.of("light with an edge", "engine at the edge") : List.of("engine at the edge", "light with an edge");
            if (eclipse != null) kinds = List.of("behind the Moon");
            if (switched) kinds = r.nextBoolean() ? List.of(MET) : List.of(MET, KNOWN.get(r.nextInt(KNOWN.size())));
            List<Both> drawn = kinds.stream().map(k -> k.equals(MET) ? engine.engine() : eclipse != null ? eclipse : !edged ? draw(k, r, around) : k.startsWith("engine") ? edge.engine(r, true) : edge.light(r)).toList(), forces = new ArrayList<>();
            boolean usual = !edged && r.nextBoolean() && !kinds.get(0).startsWith("sunlight"), watched = !edged && r.nextInt(3) == 0, epoch = r.nextInt(8) == 0, matrices = !watched || r.nextInt(4) > 0;
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, usual ? 1 + 20 * r.nextDouble() : 0, 1.3, 0, 0);
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(end);
            AttitudeProvider law = !edged ? law(r) : r.nextBoolean() ? new NadirPointing(GCRF, earth) : new BodyCenterPointing(GCRF, earth);

            var p = PropagationParity.java(o, tol, usual ? earth.getBodyFrame() : null, field);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            p.setAttitudeProvider(law);
            p.setInitialState(new SpacecraftState(o, law.getAttitude(o, start, GCRF)).withMass(500));
            if (usual) p.addForceModel(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
            Names names = new Names();
            for (ForceModel f : p.getAllForceModels()) names.add(-1, f);
            for (int k = 0; k < drawn.size(); k++) if (names.fits(drawn.get(k).java())) {
                names.add(forces.size(), drawn.get(k).java());
                p.addForceModel(drawn.get(k).java());
                forces.add(drawn.get(k));
            }
            List<String> chosen = names.choose(r, r.nextInt(7));
            // rarely drawn otherwise: more parameters of one drag than Orekit has finite differences for
            if (i % 4 == 0) p.getAllForceModels().stream().filter(AbstractDragForceModel.class::isInstance).flatMap(f -> f.getParametersDrivers().stream()).map(ParameterDriver::getName)
                .filter(n -> names.ids.containsKey(n) && !names.unlike.contains(n) && !chosen.contains(n)).limit(4).forEach(chosen::add);
            if (epoch) { names.ids.put("epoch", Parameter.EPOCH); chosen.add(r.nextInt(chosen.size() + 1), "epoch"); }
            List<EventParity.Asked> asked = new ArrayList<>();
            if (watched) for (int n = 1 + r.nextInt(3); n > 0; n--) asked.add(detector(r, around));
            List<Event> log = new ArrayList<>();
            boolean[] stopped = {false};
            // an engine can go on and off every microsecond, see ForceParity
            int[] steps = {0};
            p.getMultiplexer().add((OrekitStepInterpolator step) -> { if (++steps[0] > 20_000) throw new ManeuverParity.Endless(); });

            int size = matrices ? 36 + 6 * chosen.size() : 0;
            double[][] want = new double[SAMPLES + 1][];
            String reason = "";
            try {
                var columns = matrices ? columns(p, chosen) : (Function<SpacecraftState, double[]>) s -> new double[0];
                Function<SpacecraftState, double[]> values = s -> DoubleStream.concat(DoubleStream.of(ManeuverParity.result(s)), DoubleStream.of(columns.apply(s))).toArray();
                for (int k = 0; k < asked.size(); k++) p.addEventDetector(EventParity.recording(asked.get(k), k, log, stopped));
                EphemerisGenerator generator = p.getEphemerisGenerator();
                SpacecraftState last = p.propagate(end);
                want[0] = values.apply(last);
                if (stopped[0]) log.add(new Event(0, log.getLast().detector(), last.getDate(), Change.STOPPED));
                var ephemeris = generator.getGeneratedEphemeris();
                for (int k = 0; k < SAMPLES; k++) want[k + 1] = beyond(dates.get(k), last.getDate(), length) ? ElementsParity.nan(7 + size) : values.apply(ephemeris.propagate(dates.get(k)));
            } catch (ManeuverParity.Endless e) { synchronized (how) { how[7]++; } return;
            } catch (OrekitException | OrekitIllegalArgumentException | OrekitInternalError | MathRuntimeException e) {
                if (ONE >= 0) e.printStackTrace(System.out);
                if (watched && EventParity.refused(law, e.getMessage())) return;
                reason = " (" + e.getMessage() + ")";
                for (int k = 0; k <= SAMPLES; k++) want[k] = ElementsParity.nan(7 + size);
                log = List.of(new Event(0, 0, start, Change.FAILED));
            }
            var settings = settings(planets, usual ? gravity : null, field.getMu()).integrating(set, angle, false)
                .with(List.of(More.of(RustManeuvers.Law.of(law), forces.stream().map(Both::rust).toList())));
            List<Parameter> parameters = chosen.stream().map(names.ids::get).toList();
            RustPropagation.Result states = null;
            RustPartials.Result by = null;
            List<Event> events = null;
            boolean lost = Arrays.stream(want).anyMatch(row -> matrices && lost(row)), refused = false;
            try { if (watched) {
                var got = RustEvents.propagate(new Scene(ctx, EventParity.earth, planets).with(RustManeuvers.Law.of(law)), settings, List.of(job), null, asked.stream().map(EventParity.Asked::rust).toList(), dates,
                    matrices ? parameters : null);
                states = got.result();
                by = got.derivatives();
                events = got.events();
            } else {
                by = RustPartials.run(ctx, settings, List.of(job), dates, parameters);
                states = by.states();
            } } catch (IllegalArgumentException e) {
                if (!e.getMessage().equals(RustPropagation.NO_DERIVATIVES)) throw e;
                refused = true;
            }
            if (refused && (lost || Double.isNaN(want[0][0]))) { synchronized (bad) { how[lost ? 6 : 0]++; } return; }
            if (refused || lost) { synchronized (bad) { bad[1]++; if (how[4]++ < 3) System.out.printf("     case %d, %s %s: %s%n", i, kinds, forces.stream().map(Both::name).toList(), refused ? "refused" : "not refused"); } return; }
            long[] wrong = new long[3], count = new long[3];
            int first = -1;
            for (int k = 0; k <= SAMPLES; k++) for (int j = 0; j < 7 + size; j++) {
                double got = j >= 7 ? by.tangents()[0][size * k + j - 7] : k == 0 ? states.last()[0][j] : states.sampled()[0][k - 1][j];
                int part = j < 7 ? 0 : j < 43 ? 1 : 2;
                count[part]++;
                if (differ(want[k][j], got)) { wrong[part]++; if (first < 0) first = j; if (ONE >= 0) System.out.printf("row %d column %d: want %s got %s%n", k, j, want[k][j], got); }
            }
            boolean differ = watched && !EventParity.settle(log).equals(EventParity.settle(events));
            synchronized (bad) {
                for (int k = 0; k < 3; k++) { bad[k] += wrong[k]; all[k] += count[k]; }
                if (differ) bad[0]++;
                if (Double.isNaN(want[0][0])) how[0]++;
                if (watched) how[1]++;
                if (stopped[0]) how[2]++;
                if (matrices) how[3]++;
                if (matrices && Names.byFormulas(p.getAllForceModels(), chosen, false)) how[5]++;
                if ((first >= 0 || differ) && how[4]++ < 3) System.out.printf("     case %d, %s %s: %.3f s%s%s, parameters %s, %s, %s differ, first %d%s%n", i, forces.size() == kinds.size() ? kinds : "part of " + kinds, forces.stream().map(Both::name).toList(), length, usual ? ", usual forces" : "",
                    matrices ? "" : ", no matrices", chosen, asked.stream().map(EventParity.Asked::kind).toList(), Arrays.toString(wrong) + " got " + Arrays.toString(Arrays.copyOf(states.last()[0], 2)) + " " + Arrays.toString(Arrays.copyOf(states.sampled()[0][0], 2)) + " want " + Arrays.toString(Arrays.copyOf(want[0], 2)), first, reason + (differ ? EventParity.describe(EventParity.settle(log), EventParity.settle(events)) : ""));
            }
        });
        String[] what = {"states", "matrices", "parameters"};
        for (int k = 0; k < 3; k++) report(String.format("%s in %s with %s angle, %d satellites", what[k], set, angle, total), bad[k], all[k],
            k > 0 ? "" : String.format(" (%d fail in Orekit, %d with detectors, of which %d stop, %d with matrices, %d with the change of the density by formulas, %d refused since Orekit loses the derivatives, %d with over 20,000 steps left out)", how[0], how[1], how[2], how[3], how[5], how[6], how[7]));
    }

    /** After the end of a propagation that a detector stopped. */
    static boolean beyond(AbsoluteDate d, AbsoluteDate last, double length) { return length > 0 ? d.isAfter(last) : d.isBefore(last); }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        // with this name only propagations with engines whose detectors the satellite meets
        boolean engines = args.length > 1 && args[1].equals("engines");
        compare((ctx, planets, field, gravity) -> {
            if (ONE < 0 && !engines) derivatives(ctx, settings(planets, null, field.getMu()), cases / 5, 100);
            propagation(ctx, planets, field, gravity, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, cases, engines);
            propagation(ctx, planets, field, gravity, OrbitParamsType.EQUINOCTIAL, PositionAngleType.ECCENTRIC, cases, engines);
            propagation(ctx, planets, field, gravity, OrbitParamsType.CIRCULAR, PositionAngleType.MEAN, cases / 2, engines);
            propagation(ctx, planets, field, gravity, OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE, cases / 2, engines);
        });
    }
}
