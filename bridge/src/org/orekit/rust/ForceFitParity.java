package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.attitudes.AttitudeProvider;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.NewtonianAttraction;
import org.orekit.frames.Frame;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.rust.AllParametersParity.Drawn;
import org.orekit.rust.ParametersParity.Kinds;
import org.orekit.rust.RustConversion.*;
import org.orekit.rust.RustForces.More;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.drivers.ParameterDriver;

import static org.orekit.rust.ForceParity.*;

/**
 * Compares orbits with random forces, engines and burns that are fitted to states, together with parameters by their names, with Orekit, bit for bit: the elements, all parameters, the residuals, the number of
 * evaluations, and why there is no fit.
 */
public final class ForceFitParity {
    /** The least step (s): with a smaller one, a satellite that falls into dense air would keep both sides busy for hours. */
    private static final double LEAST = 0.1, MOST = 1000, MASS = 500;
    private static final String CENTRAL = NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT;

    /** What to fit and how: osculating elements by differences or with integrated derivatives, or those of a semi-analytical propagation, for which Orekit only has differences. */
    enum Way { DIFFERENCES, DERIVATIVES, MEAN_ELEMENTS;
        final String title = name().toLowerCase(Locale.ROOT).replace('_', ' ');
    }

    /** What a fit gave: why there is none, the elements, the residuals and the evaluations, and all parameters. */
    record Result(Failure failure, String message, double[] numbers, List<long[]> parameters) {
        static Result of(Fit f) {
            String message = f.failure() == Failure.INCONSISTENT ? inconsistent(f.names().getFirst()) : f.failure() != Failure.NO_SUCH_NAME ? null
                : new OrekitException(OrekitMessages.UNSUPPORTED_PARAMETER_NAME, f.names().getFirst(), String.join(", ", f.names().subList(1, f.names().size()))).getMessage();
            return new Result(f.failure(), message, f.values() == null ? new double[0] : DoubleStream.concat(Arrays.stream(f.values()), DoubleStream.of(f.rms(), f.evaluations())).toArray(), f.parameters());
        }

        private static String inconsistent(String name) {
            String burn = name.substring(0, name.lastIndexOf('_'));
            return new OrekitException(OrekitMessages.INCONSISTENT_SELECTION, burn + "_START", burn + "_STOP", burn + "_MEDIAN", burn + "_DURATION").getMessage();
        }

        /** Where two of them differ, or null. */
        String unlike(Result got) {
            if (failure != got.failure || !Objects.equals(message, got.message)) return failure + " " + message + " but got " + got.failure + " " + got.message;
            if (numbers.length != got.numbers.length) return numbers.length + " numbers but got " + got.numbers.length;
            for (int i = 0; i < numbers.length; i++) if (!MathParity.same(numbers[i], got.numbers[i])) return "number " + i + " of " + Arrays.toString(numbers) + "\n        got " + Arrays.toString(got.numbers);
            if (parameters.size() != got.parameters.size()) return parameters.size() + " parameters but got " + got.parameters.size();
            for (int i = 0; i < parameters.size(); i++) if (!Arrays.equals(parameters.get(i), got.parameters.get(i))) return AllParametersParity.text(parameters.get(i)) + "\n        got " + AllParametersParity.text(got.parameters.get(i));
            return null;
        }
        int size() { return 1 + numbers.length + 10 * parameters.size(); }
    }

    /** What Orekit's converter finds. */
    static Result orekit(PropagatorBuilder builder, Way way, List<SpacecraftState> states, Request q, List<String> free) {
        try {
            AbstractPropagatorConverter c = way == Way.DERIVATIVES ? new JacobianPropagatorConverter(builder, q.threshold(), q.iterations()) : new FiniteDifferencePropagatorConverter(builder, q.threshold(), q.iterations());
            if (free.size() % 2 == 0) c.convert(states, q.onlyPositions(), free); else c.convert(states, q.onlyPositions(), free.toArray(String[]::new));
            var drivers = builder.getPropagationParametersDrivers().getDrivers();
            return new Result(Failure.NONE, null, Stream.of(builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().stream().mapToDouble(ParameterDriver::getValue),
                drivers.stream().filter(ParameterDriver::isSelected).mapToDouble(ParameterDriver::getValue), DoubleStream.of(c.getRMS(), c.getEvaluations())).flatMapToDouble(s -> s).toArray(),
                drivers.stream().map(AllParametersParity::code).toList());
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) {
            Localizable why = e instanceof org.hipparchus.exception.LocalizedException h ? h.getSpecifier() : ((org.orekit.errors.LocalizedException) e).getSpecifier();
            Object first = e instanceof MathRuntimeException h && h.getParts().length > 0 ? h.getParts()[0] : null;
            Failure failure = why == OrekitMessages.UNSUPPORTED_PARAMETER_NAME ? Failure.NO_SUCH_NAME : why == OrekitMessages.ORBIT_TYPE_NOT_ALLOWED ? Failure.NOT_CARTESIAN : why == OrekitMessages.INCONSISTENT_SELECTION ? Failure.INCONSISTENT
                : why == LocalizedCoreFormats.MAX_COUNT_EXCEEDED && first.equals(q.iterations()) ? Failure.TOO_MANY_ITERATIONS
                : LEAST_SQUARES.contains(why) ? Failure.SEARCH : Failure.NO_ORBIT;
            return new Result(failure, failure == Failure.NO_SUCH_NAME || failure == Failure.INCONSISTENT ? e.getMessage() : null, new double[0], List.of());
        }
    }
    private static final Set<Localizable> LEAST_SQUARES = Set.of(org.hipparchus.optim.LocalizedOptimFormats.UNABLE_TO_PERFORM_QR_DECOMPOSITION_ON_JACOBIAN, org.hipparchus.optim.LocalizedOptimFormats.TOO_SMALL_COST_RELATIVE_TOLERANCE,
        org.hipparchus.optim.LocalizedOptimFormats.TOO_SMALL_PARAMETERS_RELATIVE_TOLERANCE, org.hipparchus.optim.LocalizedOptimFormats.TOO_SMALL_ORTHOGONALITY_TOLERANCE);

    static NumericalPropagatorBuilder builder(Orbit guess, PositionAngleType angle, double scale, double tolerance, AttitudeProvider law, List<ForceModel> forces) {
        var builder = new NumericalPropagatorBuilder(ConversionParity.factory(guess, scale, angle), new DormandPrince853IntegratorBuilder(LEAST, MOST, tolerance));
        builder.setMass(MASS);
        builder.setAttitudeProvider(law);
        forces.forEach(builder::addForceModel);
        return builder;
    }

    static Row row(Orbit o, PositionAngleType angle) {
        double[] y = new double[6];
        o.getType().mapOrbitToArray(o, angle, y, null);
        return new Row(o.getType(), angle, false, false, o.getMu(), y, null, null);
    }

    /** The orbit that a factory makes from the elements of another one. */
    static Orbit made(Orbit o, OrbitParamsType type, PositionAngleType angle) {
        double[] y = new double[6];
        type.mapOrbitToArray(type.convertType(o), angle, y, null);
        return type.mapArrayToOrbit(y, null, angle, o.getDate(), o.getMu(), o.getFrame());
    }

    /** Some of the names, or all or none, seldom the start or the stop of a burn with its middle or its duration, which Orekit refuses. */
    static List<String> names(SplittableRandom r, List<String> all, Kinds kinds) {
        boolean mixed = r.nextInt(12) == 0;
        List<String> some = new ArrayList<>(all);
        Collections.shuffle(some, new Random(r.nextLong()));
        int count = switch (r.nextInt(8)) { case 0 -> 0; case 1 -> all.size(); case 2 -> 6; default -> 1 + r.nextInt(3); };
        List<String> chosen = new ArrayList<>();
        for (String name : some.subList(0, Math.min(count, some.size()))) if (mixed || AllParametersParity.fits(chosen, name)) chosen.add(name);
        kinds.count("no names", count == 0);
        kinds.count("all names", count == all.size());
        if (r.nextInt(4) == 0 && !chosen.contains(CENTRAL)) chosen.add(CENTRAL);
        if (!chosen.isEmpty() && r.nextInt(16) == 0) { chosen.add(chosen.getFirst()); kinds.count("a name twice"); }
        if (r.nextInt(25) == 0) { chosen.add(r.nextInt(chosen.size() + 1), "no such thing"); kinds.count("an unknown name"); }
        return chosen;
    }

    private static int one = ForceParity.ONE;

    static void run(AllParametersParity.World w, Way way, int cases) {
        var kinds = new Kinds("no names", "all names", "a name twice", "an unknown name", "the central attraction", "the attraction of a body", "a factor", "a coefficient", "a part of an engine or a burn", "a date or a duration", "an engine or a burn", "a Newtonian attraction that was given",
            "other values once joined", "a value at its limit", "backwards", "places on both sides", "elements that stay", "positions only", "nearly circular", "eccentric", "fitted", "no orbit", "too many iterations", "dates that do not go together", "more than 8 parameters");
        if (way == Way.DERIVATIVES) kinds.add(new Kinds("other than Cartesian", "places that are never reached"));
        long[] seeds = Seeds.random(140 + way.ordinal()).longs(cases).toArray(), sums = new long[2];
        IntStream.range(0, cases).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            // an orbit that leaves the air of a model has no states
            while (!one(w, way, i, r, kinds, sums)) { }
        });
        finish(way, cases, kinds, sums);
    }

    private static void finish(Way way, int cases, Kinds kinds, long[] sums) {
        report("fits, " + way.title + String.format(", %d cases", cases), sums[0], sums[1], "");
        boolean every = cases < 200 || one >= 0 || kinds.all();
        System.out.println((every ? "PASS" : "FAIL") + " kinds of cases, " + way.title + ": " + kinds);
        if (!every) failures++;
    }

    private static boolean one(AllParametersParity.World w, Way way, int i, SplittableRandom r, Kinds kinds, long[] sums) {
        var own = new Kinds();
        double mu = Drawn.near(r, w.field.getMu());
        CartesianOrbit truth = PropagationParity.orbit(r, DATE.shiftedBy(r.nextDouble() * 1e6), mu);
        AbsoluteDate start = truth.getDate();
        boolean back = way == Way.DIFFERENCES ? i % 3 == 0 : i % 25 == 0;
        double length = (back ? -1 : 1) * uniform(r, 300, r.nextInt(10) == 0 ? 2e4 : 3000);
        var around = new Around(truth, start, length);
        long seed = r.nextLong(), turned = r.nextLong();
        java.util.function.Supplier<Drawn> draw = () -> {
            SplittableRandom same = Seeds.random(seed);
            var d = new Drawn(same, w, mu, new Kinds(), false);
            d.others(same, mu, around, law(Seeds.random(turned)), new Kinds());
            return d;
        };
        Drawn known = draw.get(), real = draw.get();
        AttitudeProvider drawnLaw = law(Seeds.random(turned)), law = new ForceParametersParity.Calm(drawnLaw, () -> { });
        OrbitParamsType type = way == Way.DERIVATIVES && r.nextInt(20) > 0 ? OrbitParamsType.CARTESIAN : InterpolationParity.TYPES[r.nextInt(4)];
        PositionAngleType angle = InterpolationParity.ANGLES[r.nextInt(3)];
        if (truth.getI() > 3.05 && type != OrbitParamsType.CARTESIAN && type != OrbitParamsType.KEPLERIAN) type = OrbitParamsType.KEPLERIAN;
        double scale = Math.pow(10, 2 * r.nextDouble() - 1), tolerance = Math.pow(10, 1 - 3 * r.nextDouble());
        List<String> all = builder(truth, angle, 1, 1, law, draw.get().java).getPropagationParametersDrivers().getDrivers().stream().map(ParameterDriver::getName).toList();
        List<String> free = names(r, all, own);

        // states with other values of the parameters, some of them moved
        for (ForceModel f : real.java) for (ParameterDriver d : f.getParametersDrivers()) if (free.contains(d.getName())) d.setValue(d.getValue() + d.getScale() * uniform(Seeds.random(seed + d.getName().hashCode()), -1, 1));
        boolean both = r.nextInt(6) == 0;
        int n = r.nextInt(20) == 0 ? 1 : 2 + r.nextInt(r.nextInt(6) == 0 ? 25 : 5);
        double[] at = r.doubles(n, both ? -0.2 : 0, 1).sorted().toArray();
        if (r.nextBoolean()) at[0] = 0;
        double error = r.nextInt(3) == 0 ? 0 : Math.pow(10, 3 * r.nextDouble() - 1);
        List<SpacecraftState> states = new ArrayList<>();
        try {
            var p = builder(truth, angle, 1, 0.1, law, real.java).buildPropagator();
            for (double x : at) states.add(ConversionParity.moved(r, p.propagate(start.shiftedBy(x * length)).getOrbit(), error));
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return false; }
        if (r.nextInt(8) == 0) Collections.shuffle(states, new Random(r.nextLong()));
        Orbit guess;
        try { guess = made(ConversionParity.moved(r, truth, Math.pow(10, 4 * r.nextDouble())).getOrbit(), type, angle); } catch (OrekitIllegalArgumentException e) { return false; }
        // many places, each on a way of its own for every unknown, take Orekit a minute until a fit is good
        boolean costly = way == Way.DIFFERENCES && (6 + free.size()) * n > 60;
        Request request = new Request(Math.pow(10, 3 - 6 * r.nextDouble()), costly || free.size() > 8 ? 2 + r.nextInt(2) : r.nextInt(6) == 0 ? 1 + r.nextInt(4) : r.nextInt(10) == 0 ? 30 : 10, r.nextInt(3) == 0);
        Set<Integer> fixed = new TreeSet<>();
        if (r.nextInt(6) == 0) for (int k = 0; k < 6; k++) if (r.nextInt(3) == 0) fixed.add(k);

        var builder = builder(guess, angle, scale, tolerance, law, draw.get().java);
        for (int k : fixed) builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().get(k).setSelected(false);
        Result want = orekit(builder, way, states, request, free);
        var job = new RustPropagation.Job(start, guess.getPVCoordinates(), MASS, new double[2][7], start, known.area, known.reflection, known.dragArea, known.dragCoefficient);
        var set = known.settings(w, LEAST, MOST).with(List.of(More.of(RustManeuvers.Law.of(drawnLaw), known.less).with(known.values())));
        Result got = Result.of(RustConversion.numerical(w.ctx, set, job, known.burns, way == Way.DERIVATIVES, new Guess(start, row(guess, angle), MASS, scale, 0, fixed, free, tolerance),
            places(states), request));

        String what = "     case " + i + ", " + known.java.stream().map(f -> f.getClass().getSimpleName()).toList() + " " + free + ", " + type + " " + angle + ", " + states.size() + " states in " + length + " s, stay " + fixed + ", " + request;
        // Orekit compares places that it never reaches with zeros, or with a step that is far away
        AbsoluteDate end = states.getLast().getDate().shiftedBy(10);
        boolean unreached = way == Way.DERIVATIVES && type == OrbitParamsType.CARTESIAN && want.failure != Failure.NO_SUCH_NAME && want.failure != Failure.INCONSISTENT
            && (end.compareTo(start) <= 0 || states.stream().anyMatch(s -> s.getDate().compareTo(end) > 0));
        own.count("places that are never reached", unreached);
        if (unreached) want = new Result(Failure.UNREACHED, null, new double[0], List.of());
        String unlike = want.unlike(got);
        if (unlike != null) System.out.println(what + ": " + unlike);
        parameters(own, free, builder.getPropagationParametersDrivers().getDrivers(), request, fixed, length, both);
        java.util.function.Predicate<java.util.function.Predicate<String>> any = p -> free.stream().anyMatch(p);
        own.count("a part of an engine or a burn", any.test(x -> x.contains("thrust") || x.contains("flow rate") || x.contains("scale factor")));
        own.count("a date or a duration", any.test(AllParametersParity::dated));
        own.count("an engine or a burn", known.java.stream().anyMatch(org.orekit.forces.maneuvers.Maneuver.class::isInstance));
        own.count("a Newtonian attraction that was given", !Double.isNaN(known.central[RustForces.Values.NEWTONIAN]));
        own.count("other values once joined", known.java.stream().flatMap(f -> f.getParametersDrivers().stream()).collect(Collectors.groupingBy(ParameterDriver::getName, Collectors.mapping(ParameterDriver::getValue, Collectors.toSet()))).values().stream().anyMatch(v -> v.size() > 1));
        own.count(truth.getE() < 0.01 ? "nearly circular" : "eccentric");
        own.count("other than Cartesian", way == Way.DERIVATIVES && type != OrbitParamsType.CARTESIAN);
        ended(own, want);
        synchronized (sums) {
            kinds.add(own);
            sums[1] += want.size();
            if (unlike != null) sums[0]++;
        }
        return true;
    }

    private static void parameters(Kinds own, List<String> free, List<? extends ParameterDriver> all, Request request, Set<Integer> fixed, double length, boolean both) {
        java.util.function.Predicate<java.util.function.Predicate<String>> any = p -> free.stream().anyMatch(p);
        own.count("the central attraction", free.contains(CENTRAL));
        own.count("the attraction of a body", any.test(x -> x.endsWith(" attraction coefficient") && !x.equals(CENTRAL)));
        own.count("a factor", any.test(x -> x.startsWith("global")));
        own.count("a coefficient", any.test(x -> x.equals("drag coefficient") || x.equals("reflection coefficient")));
        own.count("a value at its limit", all.stream().anyMatch(d -> d.isSelected() && (d.getValue() == d.getMinValue() || d.getValue() == d.getMaxValue())));
        own.count("backwards", length < 0);
        own.count("places on both sides", both);
        own.count("elements that stay", !fixed.isEmpty());
        own.count("positions only", request.onlyPositions());
    }

    private static void ended(Kinds own, Result want) {
        own.count(switch (want.failure) { case NONE -> "fitted"; case NO_ORBIT -> "no orbit"; case TOO_MANY_ITERATIONS -> "too many iterations"; case SEARCH -> "a search without a result"; case NO_SUCH_NAME -> "a name refused"; case INCONSISTENT -> "dates that do not go together"; default -> "refused for another reason"; });
    }

    /** Sets of forces for mean elements, some of which have parameters with other values. */
    private static final List<String> MEAN = List.of("two bodies with own values", "zonal 6 with own values", "tesseral 4x4 with own values", "J2 squared", "Moon with own values", "sunlight with own values", "Harris-Priester drag with own values",
        "all 4x4 with own values", "all 2x2 with planets with own values", "all 4x4 of other attraction with own values", "all 4x4");

    private static void mean(RustContext ctx, MeanElementsParity.World world, int cases) {
        var kinds = new Kinds("no names", "all names", "a name twice", "an unknown name", "the central attraction", "the attraction of a body", "a factor", "a coefficient", "backwards", "places on both sides", "elements that stay", "positions only",
            "fitted", "no orbit", "too many iterations", "MEAN to MEAN", "MEAN to OSCULATING", "OSCULATING to MEAN", "OSCULATING to OSCULATING", "ECCENTRIC", "TRUE", "a place at the start");
        long[] seeds = Seeds.random(142).longs(cases).toArray(), sums = new long[2];
        IntStream.range(0, cases).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            while (!mean(ctx, world, i, r, kinds, sums)) { }
        });
        finish(Way.MEAN_ELEMENTS, cases, kinds, sums);
    }

    private static boolean mean(RustContext ctx, MeanElementsParity.World world, int i, SplittableRandom r, Kinds kinds, long[] sums) {
        var own = new Kinds();
        String name = MEAN.get(r.nextInt(MEAN.size()));
        var m = MeanElementsParity.random(r, DATE.shiftedBy(1e6 * r.nextDouble()));
        AbsoluteDate start = m.date();
        double days = (r.nextInt(3) == 0 ? -1 : 1) * 10 * r.nextDouble(), length = 86400 * days, tolerance = Math.pow(10, 2 * r.nextDouble() - 1), scale = Math.pow(10, 2 * r.nextDouble() - 1);
        var job = MeanElementsParity.job(r, m, 0, new double[2][7], name);
        PropagationType given = PropagationType.values()[r.nextInt(2)], wanted = PropagationType.values()[r.nextInt(2)];
        var set = world.settings(name).elements(given, wanted);
        PositionAngleType angle = InterpolationParity.ANGLES[r.nextInt(3)];
        Orbit truth = made(MeanElementsParity.orbit(m), OrbitParamsType.EQUINOCTIAL, angle);
        java.util.function.Function<Orbit, DSSTPropagatorBuilder> make = o -> {
            var b = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory((EquinoctialOrbit) o, scale, angle), new DormandPrince853IntegratorBuilder(set.minStep(), set.maxStep(), tolerance), wanted, given);
            b.setMass(m.mass());
            return b;
        };
        var real = make.apply(truth);
        world.models(name, job).forEach(real::addForceModel);
        List<String> free = names(r, real.getPropagationParametersDrivers().getDrivers().stream().map(ParameterDriver::getName).toList(), own);
        for (ParameterDriver d : real.getPropagationParametersDrivers().getDrivers()) if (free.contains(d.getName()) && !d.getName().equals(CENTRAL)) d.setValue(d.getValue() + d.getScale() * uniform(r, -1, 1));
        boolean both = r.nextInt(6) == 0;
        double[] at = r.doubles(2 + r.nextInt(r.nextInt(6) == 0 ? 20 : 5), both ? -0.2 : 0, 1).sorted().toArray();
        if (r.nextBoolean()) at[0] = 0;
        own.count("a place at the start", at[0] == 0);
        double error = r.nextInt(3) == 0 ? 0 : Math.pow(10, 3 * r.nextDouble() - 1);
        List<SpacecraftState> states = new ArrayList<>();
        Orbit guess;
        try {
            var p = real.buildPropagator();
            for (double x : at) states.add(ConversionParity.moved(r, p.propagate(start.shiftedBy(x * length)).getOrbit(), error));
            guess = made(ConversionParity.moved(r, truth, Math.pow(10, 4 * r.nextDouble())).getOrbit(), OrbitParamsType.EQUINOCTIAL, angle);
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return false; }
        // with air and sunlight, many places take Orekit a minute until a fit is good
        boolean costly = (6 + free.size()) * at.length > 25;
        Request request = new Request(Math.pow(10, 3 - 6 * r.nextDouble()), costly ? 2 + r.nextInt(2) : r.nextInt(6) == 0 ? 1 + r.nextInt(3) : 12, r.nextInt(3) == 0);
        Set<Integer> fixed = new TreeSet<>();
        if (r.nextInt(6) == 0) for (int k = 0; k < 6; k++) if (r.nextInt(3) == 0) fixed.add(k);

        var builder = make.apply(guess);
        world.models(name, job).forEach(builder::addForceModel);
        for (int k : fixed) builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().get(k).setSelected(false);
        Result want = orekit(builder, Way.MEAN_ELEMENTS, states, request, free);
        Result got = Result.of(RustConversion.mean(ctx, set, job, new Guess(start, row(guess, angle), m.mass(), scale, 0, fixed, free, tolerance), places(states), request));
        String unlike = want.unlike(got);
        if (unlike != null) System.out.println("     case " + i + ", " + name + " " + free + ", " + angle + ", " + given + " to " + wanted + ", " + states.size() + " states in " + days + " days, stay " + fixed + ", " + request + ": " + unlike);
        parameters(own, free, builder.getPropagationParametersDrivers().getDrivers(), request, fixed, length, both);
        own.count(given + " to " + wanted);
        own.count(angle.name());
        ended(own, want);
        synchronized (sums) {
            kinds.add(own);
            sums[1] += want.size();
            if (unlike != null) sums[0]++;
        }
        return true;
    }

    private static List<Place> places(List<SpacecraftState> states) { return states.stream().map(s -> new Place(s.getDate(), s.getPVCoordinates(), s.getOrbit().getMu())).toList(); }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 600;
        if (args.length > 2) one = Integer.parseInt(args[2]);
        String part = args.length > 1 ? args[1] : "";
        compare((ctx, planets, field, gravity) -> {
            // attitudes with their rates take the Earth from dates with derivatives, as in FreeManeuverParity
            ground = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false, true), "exact ITRF"));
            var w = new AllParametersParity.World(ctx, planets, field, gravity);
            for (Way way : Way.values()) if (way != Way.MEAN_ELEMENTS && (part.isEmpty() || part.equals(way.name()))) run(w, way, cases);
            if (!part.isEmpty() && !part.equals(Way.MEAN_ELEMENTS.name())) return;
            // these tables of Hipparchus break if several threads fill them, see F93
            for (int v = 0; v <= 100; v++) for (int u = 0; u <= 100; u++) org.hipparchus.analysis.polynomials.PolynomialsUtils.createJacobiPolynomial(1, v, u);
            mean(ctx, MeanElementsParity.World.of(DATE, earth, planets, rustWeather), cases);
        });
    }
}
