package org.orekit.rust;

import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.util.FastMath;
import org.hipparchus.exception.MathRuntimeException;
import org.orekit.errors.*;
import org.orekit.attitudes.AttitudeProvider;
import org.orekit.bodies.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.*;
import org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers;
import org.orekit.forces.radiation.*;
import org.orekit.frames.Frame;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.data.DataContext;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.estimation.measurements.ObservedMeasurement;
import org.orekit.propagation.conversion.NumericalPropagatorBuilder;
import org.orekit.rust.RustEstimation.*;
import org.orekit.utils.PVCoordinates;
import org.orekit.rust.ForcePartialsParity.Names;
import org.orekit.rust.RustForces.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ForceParity.*;

/**
 * Compares the parameters of all forces of a propagation with Orekit, by their names: what they are before and after Orekit joins those of one name, which have columns in matrices and in which order, and propagations
 * and state transition matrices with random values and selections, bit for bit. The central attractions and those of the bodies differ from force to force before they are joined.
 */
public final class AllParametersParity {
    private static final int SAMPLES = 6;
    /** The least step (s): with a smaller one, a satellite that falls into dense air would keep both sides busy for hours. */
    private static final double LEAST = 0.1;

    /** The usual forces, in Orekit and as settings, a job and own values. */
    static final class World {
        final RustContext ctx;
        final RustEphemeris planets;
        final NormalizedSphericalHarmonicsProvider field, solid, ocean;
        final RustGravity gravity;
        final Map<String, RustTides> tides = new HashMap<>();

        World(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, RustGravity gravity) throws Exception {
            this.ctx = ctx;
            this.planets = planets;
            this.field = field;
            this.gravity = gravity;
            var exact = new TidesParity.Exact(false);
            var s = new RustTides.Solid(true, true);
            byte[] file = Files.readAllBytes(Setup.orekitData().resolve("fes2004_Cnm-Snm.dat"));
            var o = new RustTides.Ocean(file, 4, 4, true);
            solid = exact.solid(field.getAe(), field.getMu(), s);
            ocean = exact.ocean(field.getAe(), field.getMu(), 4, 4, true, DataContext.getDefault().getGravityFields());
            tides.put("solid", new RustTides(field.getAe(), field.getMu(), s, null));
            tides.put("ocean", new RustTides(field.getAe(), field.getMu(), null, o));
            tides.put("solid and ocean", new RustTides(field.getAe(), field.getMu(), s, o));
        }
    }

    /** What one random propagation has. {@code late} are parameters that get their value after the force is made. */
    static final class Drawn {
        final List<ForceModel> java = new ArrayList<>();
        final List<Force> less = new ArrayList<>();
        final List<RustManeuvers.Maneuver> burns = new ArrayList<>();
        final double[] central = {Double.NaN, Double.NaN, Double.NaN, Double.NaN, Double.NaN};
        final Map<RustEphemeris.Body, Double> bodies = new EnumMap<>(RustEphemeris.Body.class);
        final double mu;
        double drag = Double.NaN, light = Double.NaN, area = 0, reflection = 0, dragArea = 0, dragCoefficient = 0;
        boolean relativity, usualGravity;
        String tides;
        Set<RustEphemeris.Body> pulling = EnumSet.noneOf(RustEphemeris.Body.class);

        /** A value near the usual one, sometimes. */
        static double near(SplittableRandom r, double usual) { return r.nextBoolean() ? usual : usual * (1 + uniform(r, -1e-4, 1e-4)); }

        private double set(ForceModel f, int slot, SplittableRandom r, double usual) {
            double value = near(r, usual);
            if (value == usual) return Double.NaN;
            driver(f, NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT).setValue(value);
            return central[slot] = value;
        }

        Drawn(SplittableRandom r, World w, double mu, ParametersParity.Kinds kinds, boolean few) {
            this.mu = mu;
            usualGravity = !few && r.nextInt(3) == 0;
            if (usualGravity) {
                java.add(new HolmesFeatherstoneAttractionModel(earth.getBodyFrame(), w.field));
                kinds.count("gravity with its own attraction", !Double.isNaN(set(java.getLast(), Values.GRAVITY, r, w.field.getMu())));
            }
            for (RustEphemeris.Body b : RustEphemeris.Body.values()) if (r.nextInt(b == RustEphemeris.Body.MOON || b == RustEphemeris.Body.SUN ? 2 : 12) == 0) {
                CelestialBody body = CelestialBodyFactory.getBody(NAMES.get(b));
                double gm = near(r, body.getGM());
                pulling.add(b);
                if (gm != body.getGM()) { bodies.put(b, gm); kinds.count("a body with its own attraction"); }
                java.add(gm == body.getGM() ? new ThirdBodyAttraction(body) : new ThirdBodyAttraction(new Heavier(body, gm).body()));
            }
            if (r.nextInt(3) == 0) {
                relativity = true;
                central[Values.RELATIVITY] = near(r, mu);
                java.add(new org.orekit.forces.gravity.Relativity(central[Values.RELATIVITY]));
                kinds.count("relativity with its own attraction", central[Values.RELATIVITY] != mu);
                // that of the orbit need not be said
                if (central[Values.RELATIVITY] == mu) central[Values.RELATIVITY] = Double.NaN;
            }
            if (r.nextInt(3) == 0) {
                area = uniform(r, 1, 30);
                reflection = uniform(r, 1, 2);
                java.add(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(area, reflection)));
                if (r.nextBoolean()) driver(java.getLast(), RadiationSensitive.GLOBAL_RADIATION_FACTOR).setValue(light = uniform(r, 0.1, 3));
                kinds.count("the usual light with a factor", !Double.isNaN(light));
            }
            if (r.nextInt(3) == 0) {
                dragArea = uniform(r, 1, 30);
                dragCoefficient = uniform(r, 1, 3);
                java.add(new DragForce(sky("NRLMSISE-00", r).java(), new IsotropicDragBuilder(dragArea).addDragCoeff(dragCoefficient).build()));
                if (r.nextBoolean()) driver(java.getLast(), DragSensitive.GLOBAL_DRAG_FACTOR).setValue(drag = uniform(r, 0.1, 3));
                kinds.count("the usual drag with a factor", !Double.isNaN(drag));
            }
            if (!few && r.nextInt(8) == 0) {
                tides = List.of("solid", "ocean", "solid and ocean").get(r.nextInt(3));
                for (var t : List.of(new AbstractMap.SimpleEntry<>("solid", w.solid), new AbstractMap.SimpleEntry<>("ocean", w.ocean))) if (tides.contains(t.getKey())) {
                    java.add(new HolmesFeatherstoneAttractionModel(earth.getBodyFrame(), t.getValue()));
                    set(java.getLast(), t.getKey().equals("solid") ? Values.SOLID_TIDES : Values.OCEAN_TIDES, r, w.field.getMu());
                }
                kinds.count(tides + " tides");
            }
        }

        /** Adds less common forces, and sometimes a Newtonian attraction. */
        void others(SplittableRandom r, double mu, Around around, AttitudeProvider law, ParametersParity.Kinds kinds) {
            var changing = new ForceParametersParity.Drawn(r, around, new ParametersParity.Kinds());
            changing.left = 0;
            for (int n = r.nextInt(4); n > 0; n--) switch (r.nextInt(9)) {
                case 0 -> {
                    double gm = Drawn.near(r, mu);
                    less.add(Force.lenseThirring(gm));
                    java.add(new LenseThirringRelativity(gm, earth.getBodyFrame()));
                    kinds.count("Lense-Thirring");
                }
                case 1 -> {
                    double gm = Drawn.near(r, sun.getGM());
                    less.add(Force.deSitter(gm));
                    java.add(new DeSitterRelativity(CelestialBodyFactory.getEarth(), new Heavier(sun, gm).body()));
                    kinds.count("de Sitter");
                }
                case 2, 3 -> {
                    var f = changing.force();
                    if (f.java() != null) { less.add(f.rust()); java.add(f.java()); }
                }
                case 6 -> {
                    int nD = r.nextInt(4), nB = r.nextInt(4);
                    double first = r.nextBoolean() ? 0 : uniform(r, -1e-7, 1e-7);
                    double[] c = r.doubles(2 * (nD + nB) + 3, -1e-7, 1e-7).toArray();
                    var f = new ECOM2(nD, nB, first, sun, RADIUS);
                    for (int i = 0; i < c.length; i++) if (r.nextInt(3) == 0) c[i] = first; else f.getParametersDrivers().get(i).setValue(c[i]);
                    less.add(Force.ecom2(nD, nB, first, c, RADIUS));
                    java.add(f);
                    kinds.count("ECOM2");
                }
                case 7, 8 -> {
                    // as in Orekit's ConstantThrustManeuver both names can be the same
                    String name = PREFIXES.get(r.nextInt(PREFIXES.size())), burn = r.nextBoolean() ? name : PREFIXES.get(r.nextInt(PREFIXES.size()));
                    Pushing push = push(r, name);
                    AttitudeProvider own = r.nextBoolean() ? null : law(r);
                    boolean dated = r.nextInt(4) > 0;
                    Span s = Span.of(r, around);
                    Triggered t = dated ? new Triggered("", Trigger.during(RustEvents.Driven.of(s.from, s.from.shiftedBy(s.duration)).now().detector()), new DateBasedManeuverTriggers(burn, s.from, s.duration)) : trigger("engine by dates", r, around);
                    less.add(Force.engine(t.rust(), push.rust(), own == null ? null : RustManeuvers.Law.of(own), name, dated ? burn : null));
                    java.add(new Maneuver(own, t.java(), push.java()));
                    kinds.count(dated ? "an engine between two dates" : "an engine in intervals");
                    // another one of the same name and kind, which is rare by chance, and whose flow then has a column with that of the first
                    var q = new SplittableRandom(Double.doubleToLongBits(s.duration));
                    if (q.nextBoolean()) {
                        Pushing twin = push(q, name);
                        while (twin.java().getClass() != push.java().getClass()) twin = push(q, name);
                        Span when = Span.of(q, around);
                        String called = PREFIXES.get(q.nextInt(PREFIXES.size()));
                        less.add(Force.engine(Trigger.during(RustEvents.Driven.of(when.from, when.from.shiftedBy(when.duration)).now().detector()), twin.rust(), null, name, called));
                        java.add(new Maneuver(null, new DateBasedManeuverTriggers(called, when.from, when.duration), twin.java()));
                        kinds.count("two engines of the same name and kind");
                    }
                }
                default -> {
                    Both f = ForcePartialsParity.known(KINDS.get(r.nextInt(KINDS.size())), r, around);
                    less.add(f.rust());
                    java.add(f.java());
                }
            }
            for (int n = r.nextInt(3) == 0 ? 1 + r.nextInt(3) : 0; n > 0; n--) {
                String name = PREFIXES.get(r.nextInt(PREFIXES.size()));
                Span s = Span.of(r, around);
                double thrust = FastMath.pow(10, uniform(r, -2, 1.5)), isp = uniform(r, 200, 3000);
                Vector3D u = ManeuverParity.vector(r);
                var cost = Control3DVectorCostType.values()[r.nextInt(4)];
                AttitudeProvider own = r.nextBoolean() ? null : law(r);
                var burn = RustManeuvers.Maneuver.burn(s.from, s.duration, thrust, isp, u, RustManeuvers.Law.of(own == null ? law : own), cost).named(name);
                burns.add(own == null ? burn.inOwnAttitude() : burn);
                java.add(new Maneuver(own, new DateBasedManeuverTriggers(name, s.from, s.duration), new BasicConstantThrustPropulsionModel(thrust, isp, u, cost, name)));
                kinds.count("a burn");
            }
            if (r.nextInt(3) == 0) {
                java.add(new NewtonianAttraction(central[Values.NEWTONIAN] = Drawn.near(r, mu)));
                kinds.count("a Newtonian attraction with its own value", central[Values.NEWTONIAN] != mu);
            }
        }

        RustPropagation.Settings settings(World w, double least, double most) {
            return new RustPropagation.Settings(usualGravity ? w.gravity : null, w.planets, pulling, relativity, rustWeather, 4, mu, RADIUS, FLATTENING, least, most, false, 1, tides == null ? null : w.tides.get(tides));
        }
        Values values() { return new Values(central, bodies, drag, light, false, List.of()); }
    }

    /** What engines and burns are called; few names, so that some have the same. */
    private static final List<String> PREFIXES = List.of("", "main ", "side ", "burn");

    /** When something burns. */
    record Span(AbsoluteDate from, double duration) {
        static Span of(SplittableRandom r, Around around) {
            double duration = uniform(r, 10, 1500);
            return new Span(around.start().shiftedBy(around.length() * uniform(r, -0.1, 1) - (around.length() < 0 ? duration : 0)), duration);
        }
    }

    /** An engine as it is made, with nothing changed later but the scale factors. */
    private static Pushing push(SplittableRandom r, String name) {
        double thrust = FastMath.pow(10, uniform(r, -2, 1.5)), isp = uniform(r, 200, 3000);
        Vector3D u = ManeuverParity.vector(r).normalize();
        return switch (r.nextInt(3)) {
            case 0 -> {
                var cost = Control3DVectorCostType.values()[r.nextInt(4)];
                yield new Pushing(Thrust.basic(thrust, isp, u, cost), new BasicConstantThrustPropulsionModel(thrust, isp, u, cost, name));
            }
            case 1 -> {
                Vector3D f = new Vector3D(uniform(r, 0.5, 1.5), uniform(r, 0.5, 1.5), 1);
                var java = new ScaledConstantThrustPropulsionModel(thrust, isp, u, name);
                for (int i = 0; i < 3; i++) java.getParametersDrivers().get(i).setValue(f.toArray()[i]);
                yield new Pushing(Thrust.scaled(thrust, isp, u, f), java);
            }
            default -> new Pushing(Thrust.spherical(isp, thrust, u.getAlpha(), u.getDelta()), new SphericalConstantThrustPropulsionModel(isp, thrust, u, name));
        };
    }

    /** Whether a parameter is a date or the duration of a burn, and the name of the burn with the side of Orekit's choice between two dates and the middle with the duration. */
    static boolean dated(String name) { return SIDES.keySet().stream().anyMatch(name::endsWith); }
    private static final Map<String, Boolean> SIDES = Map.of("_START", true, "_STOP", true, "_MEDIAN", false, "_DURATION", false);
    private static String burn(String name) { return name.substring(0, name.lastIndexOf('_')); }
    private static boolean side(String name) { return SIDES.get(name.substring(name.lastIndexOf('_'))); }

    /** Whether Orekit lets this be selected with the others. */
    static boolean fits(Collection<String> others, String name) { return !dated(name) || others.stream().noneMatch(o -> dated(o) && burn(o).equals(burn(name)) && side(o) != side(name)); }

    private static final Map<RustEphemeris.Body, String> NAMES = Arrays.stream(RustEphemeris.Body.values()).collect(Collectors.toMap(b -> b, b -> switch (b.name()) {
        case "EARTH_MOON" -> CelestialBodyFactory.EARTH_MOON;
        default -> b.name().charAt(0) + b.name().substring(1).toLowerCase(Locale.ROOT);
    }));

    /** A body with another attraction. */
    record Heavier(CelestialBody of, double gm) {
        CelestialBody body() {
            return (CelestialBody) java.lang.reflect.Proxy.newProxyInstance(CelestialBody.class.getClassLoader(), new Class<?>[] {CelestialBody.class}, (self, method, arguments) -> {
                if (method.getName().equals("getGM")) return gm;
                try { return method.invoke(of, arguments); } catch (java.lang.reflect.InvocationTargetException e) { throw e.getCause(); }
            });
        }
    }

    static ParameterDriver driver(ForceModel f, String name) { return f.getParametersDrivers().stream().filter(d -> d.getName().equals(name)).findFirst().orElseThrow(); }

    static long[] code(ParameterDriver d) {
        return RustEvents.code(d.getName(), d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue(), d.getValue(), d.getNormalizedValue(), d.isSelected(), d.getValidity().getStartDate(), d.getValidity().getEndDate(), d.getReferenceDate() != null);
    }

    static boolean same(List<? extends ParameterDriver> want, List<Known> got) {
        return want.size() == got.size() && IntStream.range(0, want.size()).allMatch(k -> Arrays.equals(code(want.get(k)), got.get(k).driver()));
    }

    /** Those that differ, as text. */
    static String unlike(List<? extends ParameterDriver> want, List<Known> got) {
        if (want.size() != got.size()) return " " + want.size() + " but got " + got.size();
        return IntStream.range(0, want.size()).filter(k -> !Arrays.equals(code(want.get(k)), got.get(k).driver())).mapToObj(k -> "\n         " + k + ": " + text(code(want.get(k))) + "\n        got " + text(got.get(k).driver())).collect(Collectors.joining());
    }

    static NumericalPropagator propagator(CartesianOrbit o, double[][] tol, AttitudeProvider law, List<ForceModel> forces, OrbitParamsType set, PositionAngleType angle) {
        var p = new NumericalPropagator(new DormandPrince853Integrator(LEAST, 1000, tol[0], tol[1]));
        p.setOrbitParamsType(set);
        p.setPositionAngleType(angle);
        p.setAttitudeProvider(law);
        p.setInitialState(new SpacecraftState(o, law.getAttitude(o, o.getDate(), GCRF)).withMass(500));
        for (ForceModel f : forces) p.addForceModel(f);
        return p;
    }

    static List<ParameterDriver> drivers(NumericalPropagator p) { return p.getAllForceModels().stream().flatMap(f -> f.getParametersDrivers().stream()).toList(); }

    /** The matrix with the mass by rows and then the columns, at the end, by the forces that another propagator joined. */
    private static double[] whole(NumericalPropagator p, NumericalPropagator joined, AbsoluteDate end, List<String> names) {
        ParameterDriver to = drivers(p).getLast(), from = drivers(joined).getLast();
        to.setValue(from.getValue());
        to.setSelected(from.isSelected());
        // the triggers still change the matrix of the propagator before at the dates of burns, which there is none of here
        for (ForceModel f : p.getAllForceModels()) if (f instanceof Maneuver m && m.getManeuverTriggers() instanceof org.orekit.forces.maneuvers.trigger.AbstractManeuverTriggers triggers) try {
            var resetters = org.orekit.forces.maneuvers.trigger.AbstractManeuverTriggers.class.getDeclaredField("resetters");
            resetters.setAccessible(true);
            ((Collection<?>) resetters.get(triggers)).clear();
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
        double[] all = new double[7 * (7 + names.size())];
        try {
            MatricesHarvester h = p.setupMatricesComputation("whole", org.hipparchus.linear.MatrixUtils.createRealIdentityMatrix(7), null);
            SpacecraftState last = p.propagate(end);
            var m = h.getStateTransitionMatrix(last);
            var by = names.isEmpty() ? null : h.getParametersJacobian(last);
            for (int a = 0; a < 7; a++) {
                for (int b = 0; b < 7; b++) all[7 * a + b] = m.getEntry(a, b);
                for (int k = 0; k < names.size(); k++) all[7 * (7 + k) + a] = by.getEntry(a, h.getJacobiansColumnsNames().indexOf(names.get(k)));
            }
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { Arrays.fill(all, Double.NaN); }
        return all;
    }

    /** The only case to run, or -1. */
    private static int one = ForceParity.ONE;

    static void run(World w, int cases) {
        var kinds = new ParametersParity.Kinds("gravity with its own attraction", "a body with its own attraction", "relativity with its own attraction", "the usual light with a factor", "the usual drag with a factor", "solid tides", "ocean tides",
            "solid and ocean tides", "a Newtonian attraction with its own value", "Lense-Thirring", "de Sitter", "other values once joined", "values set once joined", "beyond a limit", "a selected duration below zero", "a flow that changes the mass", "no column", "the central attraction with a column", "a body with a column",
            "more than 8 columns", "more than 16 columns", "ECOM2", "ECOM2 selected from the start", "an engine between two dates", "an engine in intervals", "two engines of the same name and kind", "a burn", "engines or burns with a name in common", "a date or a duration with a column", "a flow with a column",
            "a selected date or duration set", "the change of the density by formulas", "propagations that fail in both", "backwards", "two bodies or more");
        long[] bad = new long[6], all = new long[6];
        long[] seeds = Seeds.random(115).longs(cases).toArray();
        IntStream.range(0, cases).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
            var own = new ParametersParity.Kinds();
            SplittableRandom r = Seeds.random(seeds[i]);
            AbsoluteDate start = DATE.shiftedBy(r.nextDouble() * 1e6);
            double mu = Drawn.near(r, w.field.getMu());
            CartesianOrbit o = PropagationParity.orbit(r, start, mu);
            double length = (i % 2 == 0 ? -1 : 1) * uniform(r, 1000, 2e4);
            AbsoluteDate end = start.shiftedBy(length);
            Drawn drawn = new Drawn(r, w, mu, own, false);
            var around = new Around(o, start, length);
            AttitudeProvider drawnLaw = law(r);
            drawn.others(r, mu, around, drawnLaw, own);
            boolean[] still = {false};
            AttitudeProvider law = new ForceParametersParity.Calm(drawnLaw, () -> still[0] = true);
            var set = List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.EQUINOCTIAL, OrbitParamsType.CIRCULAR, OrbitParamsType.KEPLERIAN).get(r.nextInt(4));
            var angle = PositionAngleType.values()[r.nextInt(3)];
            More more = More.of(RustManeuvers.Law.of(drawnLaw), drawn.less);
            var settings = drawn.settings(w, LEAST, 1000).integrating(set, angle, false);
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : 10).getTolerances(o, set, angle);
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, drawn.area, drawn.reflection, drawn.dragArea, drawn.dragCoefficient);
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(end);
            String what = "     case " + i + ", " + drawn.java.stream().map(f -> f.getClass().getSimpleName()).toList() + " in " + set;
            long[] wrong = new long[6], count = new long[6];

            // each force with its own values
            var p = propagator(o, tol, law, drawn.java, set, angle);
            var before = RustForces.describe(w.ctx, settings.with(List.of(more.with(drawn.values()))), job, drawn.burns);
            count[0] = drivers(p).size();
            if (!same(drivers(p), before.all())) { wrong[0]++; if (bad[0] < 5) System.out.println(what + ": parameters" + unlike(drivers(p), before.all())); }
            List<Double> values = drivers(p).stream().map(ParameterDriver::getValue).toList();
            double[][] alone = ForceParametersParity.java(p, end, dates, null, null);
            var states = RustManeuvers.run(w.ctx, settings.with(List.of(more.with(drawn.values()))), List.of(job), List.of(drawn.burns), dates);
            count[1] = 7 * (SAMPLES + 1);
            for (int k = 0; k <= SAMPLES; k++) for (int j = 0; j < 7; j++) if (!MathParity.same(alone[k][j], k == 0 ? states.last()[0][j] : states.sampled()[0][k - 1][j])) wrong[1]++;

            // the same joined, with other selections and values
            p = propagator(o, tol, law, drawn.java, set, angle);
            var list = new ParameterDriversList();
            for (ParameterDriver d : drivers(p)) list.add(d);
            own.count("other values once joined", !values.equals(drivers(p).stream().map(ParameterDriver::getValue).toList()));
            int columns = switch (r.nextInt(5)) { case 0 -> 0; case 1, 2 -> r.nextInt(5); case 3 -> r.nextInt(13); default -> 64; };
            List<RustForces.Named> changes = new ArrayList<>();
            List<ParameterDriver> order = new ArrayList<>(list.getDrivers());
            Collections.shuffle(order, new Random(r.nextLong()));
            Set<String> taken = new HashSet<>();
            for (int k = 0; k < order.size(); k++) {
                ParameterDriver d = order.get(k);
                boolean already = d.isSelected(), left = already && columns < 40 && r.nextBoolean(), selected = left || k < columns && fits(taken, d.getName()), first = r.nextBoolean();
                own.count("ECOM2 selected from the start", left && d.getName().startsWith("ECOM"));
                if (selected) taken.add(d.getName());
                if (first && !left) { d.setSelected(selected); changes.add(new RustForces.Named(d.getName(), selected, Double.NaN)); }
                double value = Double.NaN;
                if (r.nextInt(4) == 0) {
                    value = dated(d.getName()) ? d.getName().endsWith("_DURATION") ? d.getValue() * uniform(r, -0.6, 1.5) : d.getValue() + uniform(r, -100, 100) : d.getScale() > 1e9 ? r.nextInt(8) == 0 ? -1 : d.getValue() * (1 + uniform(r, -1e-4, 1e-4)) : r.nextInt(8) == 0 ? -4 * d.getScale() : d.getValue() + d.getScale() * uniform(r, -0.5, 0.5);
                    // without an attraction there is no orbit
                    if (value == -1 && d.getName().equals(NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT)) value = mu;
                    // what a selected date moves depends on the order
                    own.count("a selected date or duration set", d.isSelected() && dated(d.getName()));
                    d.setValue(value);
                    changes.add(new RustForces.Named(d.getName(), d.isSelected(), value));
                    own.count("values set once joined");
                    own.count("beyond a limit", d.getValue() != value);
                    own.count("a selected duration below zero", d.isSelected() && d.getName().endsWith("_DURATION") && value < 0);
                }
                if (first || left) continue;
                d.setSelected(selected);
                if (already || selected || r.nextBoolean()) changes.add(new RustForces.Named(d.getName(), selected, Double.NaN));
            }
            MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
            List<String> names = h.getJacobiansColumnsNames();
            double[][] full = ForceParametersParity.java(p, end, dates, h, names);
            More joined = more.with(drawn.values().join(changes));
            var after = RustForces.describe(w.ctx, settings.with(List.of(joined)), job, drawn.burns);
            List<ParameterDriver> wanted = names.stream().map(n -> (ParameterDriver) list.getDrivers().stream().filter(d -> d.getName().equals(n)).findFirst().orElseThrow()).toList();
            count[2] = drivers(p).size() + names.size();
            boolean agree = same(drivers(p), after.all()) && same(wanted, after.columns());
            if (!agree) { wrong[2]++; if (bad[2] < 5) System.out.println(what + ": joined parameters " + names + unlike(drivers(p), after.all()) + unlike(wanted, after.columns())); }
            if (agree) {
                List<Parameter> parameters = after.columns().stream().map(Known::parameter).toList();
                var by = RustPartials.run(w.ctx, settings.with(List.of(joined)), List.of(job), List.of(drawn.burns), dates, parameters);
                int size = 36 + 6 * names.size(), first = -1;
                count[3] = 7 * (SAMPLES + 1);
                // Orekit's ephemerides have wrong derivatives by dates of burns (F344); BurnPartialsParity compares them on the way
                long late = names.stream().filter(AllParametersParity::dated).count();
                count[4] = size * (SAMPLES + 1) - 6 * late * SAMPLES;
                for (int k = 0; k <= SAMPLES; k++) for (int j = 0; j < 7 + size; j++) {
                    if (k > 0 && j >= 43 && dated(names.get((j - 43) / 6))) continue;
                    double x = j >= 7 ? by.tangents()[0][size * k + j - 7] : k == 0 ? by.states().last()[0][j] : by.states().sampled()[0][k - 1][j];
                    if (j < 7 ? !MathParity.same(full[k][j], x) : ForcePartialsParity.differ(full[k][j], x)) { wrong[j < 7 ? 3 : 4]++; if (first < 0) first = j; if (one >= 0) System.out.printf("row %d column %d%s: want %s got %s%n", k, j, j < 43 ? "" : " " + names.get((j - 43) / 6), full[k][j], x); }
                }
                if (first >= 0) synchronized (bad) { if (bad[3] + bad[4] < 2000) System.out.printf("%s: matrices over %.0f s by %s, first %d%s: want %s got %s%n", what, length, names, first, first < 43 ? "" : " of " + names.get((first - 43) / 6), Arrays.toString(Arrays.copyOf(full[0], 7)), Arrays.toString(by.states().last()[0])); }
                // a flow changes the motion through the mass alone, so only these show its column
                if (i % 2 == 0) {
                    double[] whole = whole(propagator(o, tol, law, drawn.java, set, angle), p, end, names);
                    var got = RustPartials.runFrom(w.ctx, settings.with(List.of(joined)), List.of(job), List.of(drawn.burns), List.of(), parameters, new RustPartials.Start(true, null, null));
                    count[5] = whole.length;
                    int other = -1;
                    for (int j = 0; j < whole.length; j++) if (ForcePartialsParity.differ(whole[j], got.tangents()[0][0][j])) { wrong[5]++; if (other < 0) other = j; }
                    if (other >= 0) synchronized (bad) { if (bad[5] < 2000) System.out.printf("%s: matrices with the mass over %.0f s by %s, first %d: want %s got %s%n", what, length, names, other, whole[other], got.tangents()[0][0][other]); }
                    for (int k = 0; k < names.size(); k++) if (names.get(k).endsWith("flow rate") && whole[7 * (7 + k) + 6] != 0) own.count("a flow that changes the mass");
                }
                own.count("propagations that fail in both", Double.isNaN(alone[0][0]) && Double.isNaN(full[0][0]) && Double.isNaN(states.last()[0][0]) && Double.isNaN(by.states().last()[0][0]));
            }
            if (wrong[1] > 0 && bad[1] < 200) System.out.println(what + ": propagation over " + length + " s, want " + Arrays.toString(alone[0]) + " got " + Arrays.toString(states.last()[0]));
            own.count("no column", names.isEmpty());
            own.count("the central attraction with a column", names.contains(NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT));
            own.count("a body with a column", names.stream().anyMatch(n -> n.endsWith(" attraction coefficient") && !n.startsWith("central")));
            own.count("more than 8 columns", names.size() > 8);
            own.count("a date or a duration with a column", names.stream().anyMatch(AllParametersParity::dated));
            own.count("a flow with a column", names.stream().anyMatch(n -> n.endsWith("flow rate")));
            own.count("engines or burns with a name in common", drawn.java.stream().filter(Maneuver.class::isInstance).flatMap(f -> f.getParametersDrivers().stream()).collect(Collectors.groupingBy(ParameterDriver::getName, Collectors.counting())).values().stream().anyMatch(n -> n > 1));
            own.count("more than 16 columns", names.size() > 16);
            own.count("the change of the density by formulas", Names.byFormulas(drawn.java, names, false));
            own.count("backwards", length < 0);
            own.count("where Orekit finds no rate of the attitude (F75)", still[0]);
            own.count("two bodies or more", drawn.pulling.size() > 1);
            synchronized (bad) {
                for (int k = 0; k < 6; k++) { bad[k] += wrong[k]; all[k] += count[k]; }
                kinds.add(own);
            }
        });
        String[] parts = {"parameters", "propagations", "joined parameters and columns", "propagations with matrices", "matrices and columns", "matrices with the mass and columns"};
        for (int k = 0; k < parts.length; k++) report(parts[k] + String.format(", %d satellites", cases), bad[k], all[k], "");
        boolean every = cases < 400 || one >= 0 || kinds.all();
        System.out.println((every ? "PASS" : "FAIL") + " kinds of cases: " + kinds);
        if (!every) failures++;
    }

    /** Finds orbits and some of the parameters. */
    static void find(World w, int cases) {
        var kinds = new ParametersParity.Kinds("the central attraction to be found", "the attraction of a body to be found", "a factor of drag or light to be found", "a coefficient to be found", "more than 8 parameters", "nothing of the forces to be found", "a parameter of an engine or a burn to be found", "a date or a duration to be found", "a coefficient of ECOM2 to be found",
            "a Newtonian attraction that was given", "a Newtonian attraction that was given, and the central attraction to be found", "gravity", "relativity with its own attraction", "other values once joined", "backwards");
        var counts = new ParametersEstimationParity.Counts();
        long[] seeds = Seeds.random(116).longs(cases).toArray();
        IntStream.range(0, cases).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            // an orbit that leaves the air of a model has no measurements
            while (!one(w, i, r, kinds, counts)) { }
        });
        for (int way = 0; way < ForceEstimationParity.WAYS.length; way++) report(ForceEstimationParity.WAYS[way] + String.format(", %d cases with %d parameters", counts.cases, counts.parameters), counts.bad[way], counts.all[way],
            String.format(" (without a result %d, not to be compared %d)", counts.none[way], counts.lost[way]));
        report("names of the parameters", counts.bad[counts.bad.length - 1], counts.all[counts.all.length - 1], "");
        boolean every = cases < 200 || one >= 0 || kinds.all();
        System.out.println((every ? "PASS" : "FAIL") + " kinds of cases: " + kinds);
        if (!every) failures++;
    }

    private static boolean one(World w, int i, SplittableRandom r, ParametersParity.Kinds kinds, ParametersEstimationParity.Counts counts) {
        double mu = Drawn.near(r, w.field.getMu());
        CartesianOrbit truth = PropagationParity.orbit(r, DATE.shiftedBy(r.nextDouble() * 1e6), mu);
        AbsoluteDate start = truth.getDate();
        double length = (i % 3 == 0 ? -1 : 1) * uniform(r, 3000, 2e4);
        var around = new Around(truth, start, length);
        long seed = r.nextLong(), turned = r.nextLong();
        var own = new ParametersParity.Kinds();
        java.util.function.Supplier<Drawn> draw = () -> {
            SplittableRandom same = Seeds.random(seed);
            var d = new Drawn(same, w, mu, new ParametersParity.Kinds(), false);
            d.others(same, mu, around, law(Seeds.random(turned)), new ParametersParity.Kinds());
            // what sequences in time have selected is as good as anything else
            for (ForceModel f : d.java) for (ParameterDriver p : f.getParametersDrivers()) p.setSelected(false);
            return d;
        };
        Drawn known = draw.get(), real = draw.get();
        // the names that Orekit has for the builder, and some of them
        List<String> all = builder(truth, 1, 1, law(Seeds.random(turned)), draw.get().java, Set.of()).getPropagationParametersDrivers().getDrivers().stream().map(ParameterDriver::getName).toList();
        List<String> some = new ArrayList<>(all);
        Collections.shuffle(some, new Random(r.nextLong()));
        int count = switch (r.nextInt(6)) { case 0 -> 0; case 5 -> 12; default -> 1 + r.nextInt(4); };
        Set<String> chosen = new HashSet<>();
        for (String name : some.subList(0, Math.min(count, some.size()))) if (fits(chosen, name)) chosen.add(name);
        boolean timed = chosen.stream().anyMatch(AllParametersParity::dated);
        if (count > 0 && r.nextInt(3) == 0) chosen.add(NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT);

        // positions and velocities of an orbit with other values
        for (ForceModel f : real.java) for (ParameterDriver d : f.getParametersDrivers()) if (chosen.contains(d.getName())) d.setValue(d.getValue() + d.getScale() * uniform(Seeds.random(seed + d.getName().hashCode()), -1, 1));
        AttitudeProvider drawnLaw = law(Seeds.random(turned));
        Runnable nothing = () -> { };
        var p = propagator(truth, ToleranceProvider.getDefaultToleranceProvider(1e-3).getTolerances(truth, OrbitParamsType.CARTESIAN), new ForceParametersParity.Calm(drawnLaw, nothing), real.java, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
        var generator = p.getEphemerisGenerator();
        try { p.propagate(start.shiftedBy(length * 1.01)); } catch (org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalArgumentException | org.hipparchus.exception.MathRuntimeException e) { return false; }
        var ephemeris = generator.getGeneratedEphemeris();
        int n = 10 + r.nextInt(20), few = Math.min(10, n);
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
        var guess = new CartesianOrbit(new PVCoordinates(new Vector3D(1, pv.getPosition(), error, ManeuverParity.vector(r)), new Vector3D(1, pv.getVelocity(), error / 1000, ManeuverParity.vector(r))), GCRF, start, mu);
        List<ParameterDriver> first = ParametersEstimationParity.selected(builder(guess, scale, tolerance, drawnLaw, draw.get().java, chosen).getPropagationParametersDrivers());
        List<String> names = first.stream().map(ParameterDriver::getName).sorted().toList();
        int size = 6 + names.size();
        double[] sigma = new double[size];
        for (int j = 0; j < size; j++) {
            int k = j - 6;
            sigma[j] = j < 3 ? error : j < 6 ? error / 1000 : uniform(r, 0.1, 2) * first.stream().filter(d -> d.getName().equals(names.get(k))).findFirst().orElseThrow().getScale();
        }
        double[][] covariance = new double[size][size], added = new double[size][size];
        for (int j = 0; j < size; j++) for (int k = 0; k <= j; k++) {
            covariance[j][k] = covariance[k][j] = sigma[j] * sigma[k] * (j == k ? 1 : 0.1 * (r.nextDouble() - 0.5));
            added[j][k] = added[k][j] = i % 5 == 0 ? 0 : 1e-8 * covariance[j][k];
        }
        Method method = r.nextBoolean() ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT;
        Spread spread = r.nextBoolean() ? new Spread(0, 0, r.nextInt(2)) : new Spread(uniform(r, 0.1, 1), 2, 0);
        double[][][] java = new double[5][][], rust = new double[5][][];
        // the port finds no dates of burns without derivatives
        for (int way = 0; way < (timed ? 2 : 3); way++) {
            // forces that no estimator has touched
            var builder = builder(guess, scale, tolerance, new ForceParametersParity.Calm(law(Seeds.random(turned)), nothing), draw.get().java, chosen);
            List<ObservedMeasurement<?>> measurements = seen.stream().<ObservedMeasurement<?>>map(ForceEstimationParity::observed).toList();
            if (way == 0) java[0] = new double[][] {EstimationParity.orekit(builder, measurements, method, 1e-3)};
            else {
                Smoothed s = EstimationParity.orekitFilter(builder, measurements, way == 1 ? n : few, covariance, EstimationParity.provider(covariance, added, null, 0), way == 1 ? null : spread);
                java[way] = s.after();
                java[way + 2] = s.smoothed();
            }
        }
        var job = new RustPropagation.Job(start, guess.getPVCoordinates(), 500, new double[2][7], start, known.area, known.reflection, known.dragArea, known.dragCoefficient);
        var set = known.settings(w, 0.001, 300);
        More more = More.of(RustManeuvers.Law.of(drawnLaw), known.less);
        Map<String, Parameter> by = new HashMap<>(Map.of(NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT, Parameter.CENTRAL_ATTRACTION));
        for (Known k : RustForces.describe(w.ctx, set.with(List.of(more.with(known.values()))), job, known.burns).all()) by.putIfAbsent(name(k.driver()), k.parameter());
        long wrong = by.keySet().equals(new HashSet<>(all)) ? 0 : 1;
        var satellite = set.with(List.of(more.with(known.values())));
        var model = new Model(names.stream().map(by::get).toList(), known.burns, new double[0][], scale, tolerance);
        // a fit that Orekit gives up like this can go on for very long
        rust[0] = java[0][0] == EstimationParity.LOST ? java[0] : new double[][] {EstimationParity.numbers(RustEstimation.fit(w.ctx, satellite, job, model, seen, method, 1e-3, 30, 50))};
        for (int way = 1; way < 3; way++) {
            Smoothed s = RustEstimation.smooth(w.ctx, satellite, job, model, way == 1 ? seen : seen.subList(0, few), way == 1 ? null : spread, covariance, added);
            rust[way] = s.after();
            rust[way + 2] = s.smoothed();
        }
        if (timed) {
            if (Arrays.stream(rust[2]).anyMatch(x -> !Double.isNaN(x[0]))) throw new IllegalStateException("an unscented filter for dates");
            for (int way : new int[] {2, 4}) java[way] = rust[way];
        }
        boolean central = names.contains(NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT), given = !Double.isNaN(known.central[Values.NEWTONIAN]);
        own.count("the central attraction to be found", central);
        own.count("the attraction of a body to be found", names.stream().anyMatch(x -> x.endsWith(" attraction coefficient") && !x.startsWith("central")));
        own.count("a factor of drag or light to be found", names.stream().anyMatch(x -> x.startsWith("global")));
        own.count("a coefficient to be found", names.contains(DragSensitive.DRAG_COEFFICIENT) || names.contains(RadiationSensitive.REFLECTION_COEFFICIENT));
        own.count("more than 8 parameters", names.size() > 8);
        own.count("a parameter of an engine or a burn to be found", names.stream().anyMatch(x -> x.contains("thrust") || x.contains("flow rate") || x.contains("scale factor")));
        own.count("a date or a duration to be found", timed);
        own.count("a coefficient of ECOM2 to be found", names.stream().anyMatch(x -> x.startsWith("ECOM")));
        own.count("nothing of the forces to be found", names.isEmpty());
        own.count("a Newtonian attraction that was given", given);
        own.count("a Newtonian attraction that was given, and the central attraction to be found", given && central);
        own.count("gravity", known.usualGravity);
        own.count("relativity with its own attraction", known.relativity && !Double.isNaN(known.central[Values.RELATIVITY]));
        own.count("other values once joined", known.java.stream().flatMap(f -> f.getParametersDrivers().stream()).collect(Collectors.groupingBy(ParameterDriver::getName, Collectors.mapping(ParameterDriver::getValue, Collectors.toSet()))).values().stream().anyMatch(v -> v.size() > 1));
        own.count("backwards", length < 0);
        String what = "     case " + i + ", " + known.java.stream().map(f -> f.getClass().getSimpleName()).toList() + " " + names + ": ";
        synchronized (counts) {
            kinds.add(own);
            counts.cases++;
            counts.parameters += names.size();
            counts.all[counts.all.length - 1]++;
            counts.bad[counts.bad.length - 1] += wrong;
            if (wrong > 0) System.out.println(what + "names " + all + " got " + by.keySet());
            for (int way = 0; way < 5; way++) {
                String difference = ParametersEstimationParity.compare(way, java, rust, counts);
                if (difference != null) System.out.println(what + ForceEstimationParity.WAYS[way] + ", " + difference);
            }
        }
        return true;
    }

    private static NumericalPropagatorBuilder builder(CartesianOrbit guess, double scale, double tolerance, AttitudeProvider law, List<ForceModel> forces, Set<String> chosen) {
        var builder = ParametersEstimationParity.builder(guess, scale, tolerance, law, forces);
        for (var d : builder.getPropagationParametersDrivers().getDrivers()) d.setSelected(chosen.contains(d.getName()));
        return builder;
    }

    static final List<String> KINDS = List.of("sunlight with other bodies", "sunlight with a cone", "sunlight with a cylinder", "light from the Earth", "drag on a sphere", "drag on panels", "drag that changes", "empirical acceleration");

    private static String name(long[] d) {
        int n = (int) d[0], at = 1 + (n + 7) / 8;
        var bytes = java.nio.ByteBuffer.allocate(8 * (at - 1)).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        for (int k = 1; k < at; k++) bytes.putLong(d[k]);
        return new String(bytes.array(), 0, n, java.nio.charset.StandardCharsets.UTF_8);
    }

    /** A driver as text. */
    private static String text(long[] d) {
        int at = 1 + (int) (d[0] + 7) / 8;
        return name(d) + Arrays.stream(d, at, at + 6).mapToObj(Double::longBitsToDouble).toList() + Arrays.stream(d, at + 6, d.length).boxed().toList();
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 600;
        if (args.length > 2) one = Integer.parseInt(args[2]);
        compare((ctx, planets, field, gravity) -> {
            // attitudes with their rates take the Earth from dates with derivatives, as in FreeManeuverParity
            ground = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false, true), "exact ITRF"));
            World w = new World(ctx, planets, field, gravity);
            // one of the two parts, or both
            String part = args.length > 1 ? args[1] : "";
            if (!part.equals("orbits")) run(w, cases);
            if (!part.equals("motions")) find(w, cases / 3);
        });
    }
}
