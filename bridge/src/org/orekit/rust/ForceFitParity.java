package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.attitudes.AttitudeProvider;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.gravity.NewtonianAttraction;
import org.orekit.frames.Frame;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.*;
import org.orekit.rust.AllParametersParity.Drawn;
import org.orekit.rust.ParametersParity.Kinds;
import org.orekit.rust.RustConversion.*;
import org.orekit.rust.RustForces.More;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.time.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ForceParity.*;

/**
 * Compares orbits with random forces, engines and burns that are fitted to states, together with parameters by their names, with Orekit, bit for bit: the elements, all parameters, the residuals, the number of
 * evaluations, and why there is no fit.
 */
public final class ForceFitParity {
    /** The least step (s): with a smaller one, a satellite that falls into dense air would keep both sides busy for hours. */
    private static final double LEAST = 0.1, MOST = 1000, MASS = 500;
    private static final String CENTRAL = NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT;

    /** What to fit and how: osculating elements by differences or with integrated derivatives, or by differences those of a semi-analytical propagation and of formulas, these with impulses. */
    enum Way { DIFFERENCES, DERIVATIVES, MEAN_ELEMENTS, FORMULAS;
        final String title = name().toLowerCase(Locale.ROOT).replace('_', ' ');
    }

    /** An impulse on both sides; formulas have it as a detector with what it does, and so has numerical propagation if it is {@code prompted} by one that it does not know itself. */
    record Kick(RustManeuvers.Maneuver rust, RustFlights.Watch watch, boolean prompted, java.util.function.Supplier<ImpulseManeuver> java) { }

    private static List<RustEvents.Detector> prompting(List<Kick> kicks) { return kicks.stream().filter(Kick::prompted).map(k -> k.watch.detector()).toList(); }

    /** Nodes. An orbit exactly in the equator has none and the function stays 0, which Orekit follows half a threshold at a time (as in F272). */
    private static NodeDetector nodes(EventDetectionSettings settings, EventHandler handler) {
        return new NodeDetector(settings, handler, GCRF) {
            private int zeros;
            @Override public org.orekit.propagation.events.functions.EventFunction getEventFunction() {
                var usual = super.getEventFunction();
                return new org.orekit.propagation.events.functions.EventFunction() {
                    @Override public double value(SpacecraftState s) {
                        double g = usual.value(s);
                        zeros = g == 0 ? zeros + 1 : 0;
                        if (zeros > 1000) throw new ManeuverParity.Endless();
                        return g;
                    }
                    @Override public <T extends org.hipparchus.CalculusFieldElement<T>> T value(org.orekit.propagation.FieldSpacecraftState<T> s) { return usual.value(s); }
                    @Override public boolean dependsOnTimeOnly() { return usual.dependsOnTimeOnly(); }
                    @Override public boolean dependsOnMainVariablesOnly() { return usual.dependsOnMainVariablesOnly(); }
                };
            }
        };
    }

    /** Up to three impulses at dates, some of them those of places, at nodes or apsides, or, if there may be detectors, at an altitude. {@code common} is how the satellite is turned. */
    static List<Kick> kicks(SplittableRandom r, AttitudeProvider common, List<AbsoluteDate> dates, AbsoluteDate start, double length, double period, boolean detectors, Kinds kinds) {
        List<Kick> all = new ArrayList<>();
        for (int n = r.nextInt(3) > 0 ? 0 : 1 + r.nextInt(3); n > 0; n--) {
            Vector3D change = ManeuverParity.vector(r).scalarMultiply(Math.pow(10, 3 * r.nextDouble() - 2));
            double isp = uniform(r, 200, 400), threshold = 1e-13 * period;
            AttitudeProvider override = ManeuverParity.override(r, earth, GCRF);
            var law = ManeuverParity.law(override, common, GCRF);
            var cost = Control3DVectorCostType.values()[r.nextInt(4)];
            var crossing = RustManeuvers.Crossing.values()[r.nextInt(3)];
            int kind = detectors && r.nextInt(6) == 0 ? 3 : Math.max(0, r.nextInt(5) - 2);
            double altitude = uniform(r, 3e5, 1.5e6);
            // where a place is, or so little beside it that the seconds are the same but not the dates
            AbsoluteDate at = r.nextInt(3) == 0 ? dates.get(r.nextInt(dates.size())).shiftedBy(new TimeOffset(0L, 40L * ((dates.size() + n) % 3 - 1))) : r.nextInt(12) == 0 ? start : start.shiftedBy(r.nextDouble() * length);
            var aim = RustImpulses.Aim.of(change);
            RustManeuvers.Maneuver rust = switch (kind) {
                case 0 -> RustManeuvers.Maneuver.impulse(at, aim, isp, law, cost);
                case 1 -> RustManeuvers.Maneuver.atNodes(crossing, period / 5, threshold, aim, isp, law, cost);
                case 3 -> RustManeuvers.Maneuver.atEvents(prompting(all).size(), aim, isp, law, cost);
                default -> RustManeuvers.Maneuver.atApsides(crossing, period / 5, threshold, aim, isp, law, cost);
            };
            var response = switch (crossing) { case ALL -> RustEvents.Response.STOP; case INCREASING -> RustEvents.Response.STOP_ON_INCREASING; case DECREASING -> RustEvents.Response.STOP_ON_DECREASING; };
            var detector = kind == 0 ? new RustEvents.Detector(RustEvents.Measure.date(at), DateDetector.DEFAULT_MAX_CHECK, DateDetector.DEFAULT_THRESHOLD, 100).with(RustEvents.Response.STOP)
                : new RustEvents.Detector(kind == 1 ? RustEvents.Measure.node(RustEvents.Frame.OWN) : kind == 3 ? RustEvents.Measure.altitude(altitude) : RustEvents.Measure.apside(), period / 5, threshold, 100).with(response);
            all.add(new Kick(override == null ? rust.inOwnAttitude() : rust, new RustFlights.Watch(detector, RustFlights.Effect.impulse(aim, isp, cost, override == null ? null : law)), kind == 3, () -> {
                EventHandler handler = switch (crossing) { case ALL -> new StopOnEvent(); case INCREASING -> new StopOnIncreasing(); case DECREASING -> new StopOnDecreasing(); };
                var settings = new EventDetectionSettings(period / 5, threshold, 100);
                EventDetector trigger = kind == 0 ? new DateDetector(at) : kind == 1 ? nodes(settings, handler)
                    : kind == 3 ? new AltitudeDetector(altitude, earth).withDetectionSettings(settings).withHandler(handler) : new ApsideDetector(settings, handler);
                return new ImpulseManeuver(trigger, override, ManeuverParity.limited(change, ManeuverParity.MOST), isp, cost);
            }));
            kinds.count("an impulse " + List.of("at a date", "at nodes", "at apsides", "at an altitude").get(kind));
            kinds.count("an impulse where a place is", kind == 0 && dates.contains(at));
            kinds.count("an impulse just beside a place", kind == 0 && !dates.contains(at) && dates.stream().anyMatch(d -> Math.abs(d.durationFrom(at)) < 1e-15));
        }
        return all;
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
        return orekit(builder, way, q, c -> { if (free.size() % 2 == 0) c.convert(states, q.onlyPositions(), free); else c.convert(states, q.onlyPositions(), free.toArray(String[]::new)); });
    }

    /** The same for any form of the call. If impulses set each other off without end there is nothing to compare: {@link ManeuverParity.Endless}. */
    static Result orekit(PropagatorBuilder builder, Way way, Request q, java.util.function.Consumer<AbstractPropagatorConverter> convert) {
        try {
            AbstractPropagatorConverter c = way == Way.DERIVATIVES ? new JacobianPropagatorConverter(builder, q.threshold(), q.iterations()) : new FiniteDifferencePropagatorConverter(builder, q.threshold(), q.iterations());
            convert.accept(c);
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
        } catch (NullPointerException e) {
            // sunlight on a satellite that is lost, F354
            EstimationParity.rethrowUnlessLimb(e);
            return new Result(Failure.NO_ORBIT, null, new double[0], List.of());
        } catch (IndexOutOfBoundsException e) {
            // there are no states
            return new Result(Failure.NO_ORBIT, null, new double[0], List.of());
        }
    }
    private static final Set<Localizable> LEAST_SQUARES = Set.of(org.hipparchus.optim.LocalizedOptimFormats.UNABLE_TO_PERFORM_QR_DECOMPOSITION_ON_JACOBIAN, org.hipparchus.optim.LocalizedOptimFormats.TOO_SMALL_COST_RELATIVE_TOLERANCE,
        org.hipparchus.optim.LocalizedOptimFormats.TOO_SMALL_PARAMETERS_RELATIVE_TOLERANCE, org.hipparchus.optim.LocalizedOptimFormats.TOO_SMALL_ORTHOGONALITY_TOLERANCE);

    static NumericalPropagatorBuilder builder(Orbit guess, PositionAngleType angle, double scale, double tolerance, AttitudeProvider law, List<ForceModel> forces, List<Kick> kicks) {
        var builder = new NumericalPropagatorBuilder(ConversionParity.factory(guess, scale, angle), new DormandPrince853IntegratorBuilder(LEAST, MOST, tolerance));
        builder.setMass(MASS);
        builder.setAttitudeProvider(law);
        forces.forEach(builder::addForceModel);
        kicks.forEach(k -> builder.addImpulseManeuver(k.java.get()));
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

    /** Whether a case has nothing that could be fitted: all elements stay and there are no names. */
    private static boolean nothing(int i) { return i % 40 == 17; }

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
            "other values once joined", "a value at its limit", "backwards", "places on both sides", "elements that stay", "nothing that is free", "positions only", "nearly circular", "eccentric", "fitted", "no orbit", "too many iterations", "dates that do not go together", "more than 8 parameters",
            "an impulse at a date", "an impulse at nodes", "an impulse at apsides", "an impulse at an altitude", "an impulse where a place is");
        if (way == Way.DERIVATIVES) kinds.add(new Kinds("other than Cartesian", "places that are never reached"));
        long[] seeds = Seeds.random(140 + way.ordinal()).longs(cases).toArray(), sums = new long[2];
        IntStream.range(0, cases).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            // an orbit that leaves the air of a model has no states
            while (!ends(kinds, () -> one(w, way, i, r, kinds, sums))) { }
        });
        finish(way, cases, kinds, sums);
    }

    /** Whether a case was compared. It is drawn anew if impulses set each other off without end in Orekit. */
    private static boolean ends(Kinds kinds, java.util.function.BooleanSupplier compared) {
        try { return compared.getAsBoolean(); } catch (ManeuverParity.Endless e) {
            synchronized (kinds) { kinds.count("impulses without end"); }
            return false;
        }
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
        List<String> all = builder(truth, angle, 1, 1, law, draw.get().java, List.of()).getPropagationParametersDrivers().getDrivers().stream().map(ParameterDriver::getName).toList();
        List<String> free = nothing(i) ? List.of() : names(r, all, own);

        // states with other values of the parameters, some of them moved
        for (ForceModel f : real.java) for (ParameterDriver d : f.getParametersDrivers()) if (free.contains(d.getName())) d.setValue(d.getValue() + d.getScale() * uniform(Seeds.random(seed + d.getName().hashCode()), -1, 1));
        boolean both = r.nextInt(6) == 0;
        int n = r.nextInt(20) == 0 ? 1 : 2 + r.nextInt(r.nextInt(6) == 0 ? 25 : 5);
        double[] at = r.doubles(n, both ? -0.2 : 0, 1).sorted().toArray();
        if (r.nextBoolean()) at[0] = 0;
        double error = r.nextInt(3) == 0 ? 0 : Math.pow(10, 3 * r.nextDouble() - 1);
        List<SpacecraftState> states = new ArrayList<>();
        // some dates are not a double number of seconds away from the start
        List<AbsoluteDate> dates = IntStream.range(0, n).mapToObj(k -> start.shiftedBy(at[k] * length).shiftedBy(at[k] == 0 ? TimeOffset.ZERO : new TimeOffset(0L, 40L * (k % 3 - 1)))).toList();
        var kicks = kicks(r, drawnLaw, dates, start, length, truth.getKeplerianPeriod(), way == Way.DIFFERENCES || free.stream().noneMatch(AllParametersParity::dated), own);
        try {
            var p = builder(truth, angle, 1, 0.1, law, real.java, kicks).buildPropagator();
            for (AbsoluteDate date : dates) states.add(ConversionParity.moved(r, p.propagate(date).getOrbit(), error));
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return false; }
        if (r.nextInt(8) == 0) Collections.shuffle(states, new Random(r.nextLong()));
        Orbit guess;
        try { guess = made(ConversionParity.moved(r, truth, Math.pow(10, 4 * r.nextDouble())).getOrbit(), type, angle); } catch (OrekitIllegalArgumentException e) { return false; }
        // many places, each on a way of its own for every unknown, take Orekit a minute until a fit is good
        boolean costly = way == Way.DIFFERENCES && (6 + free.size()) * n > (kicks.isEmpty() ? 60 : 25);
        Request request = new Request(Math.pow(10, 3 - 6 * r.nextDouble()), costly || free.size() > 8 ? 2 + r.nextInt(2) : r.nextInt(6) == 0 ? 1 + r.nextInt(4) : r.nextInt(10) == 0 ? 30 : 10, r.nextInt(3) == 0);
        Set<Integer> fixed = new TreeSet<>();
        if (r.nextInt(6) == 0) for (int k = 0; k < 6; k++) if (r.nextInt(3) == 0) fixed.add(k);
        if (nothing(i)) fixed.addAll(List.of(0, 1, 2, 3, 4, 5));

        var builder = builder(guess, angle, scale, tolerance, law, draw.get().java, kicks);
        for (int k : fixed) builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().get(k).setSelected(false);
        Result want = orekit(builder, way, states, request, free);
        var job = new RustPropagation.Job(start, guess.getPVCoordinates(), MASS, new double[2][7], start, known.area, known.reflection, known.dragArea, known.dragCoefficient);
        var set = known.settings(w, LEAST, MOST).with(List.of(More.of(RustManeuvers.Law.of(drawnLaw), known.less).with(known.values())));
        Result got = Result.of(RustConversion.numerical(w.ctx, set, job, Stream.concat(known.burns.stream(), kicks.stream().map(Kick::rust)).toList(), new RustEvents.Scene(w.ctx, earth, null).with(RustManeuvers.Law.of(drawnLaw)), prompting(kicks), way == Way.DERIVATIVES, new Guess(start, row(guess, angle), MASS, scale, 0, fixed, free, tolerance),
            places(states), request));

        String what = "     case " + i + ", " + known.java.stream().map(f -> f.getClass().getSimpleName()).toList() + " " + free + ", " + type + " " + angle + ", " + states.size() + " states in " + length + " s, stay " + fixed + ", " + kicks.size() + " impulses, " + request;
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
            synchronized (kinds) { kinds.add(own); }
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
        own.count("nothing that is free", free.isEmpty() && fixed.size() == 6);
        own.count("more than 8 parameters", all.stream().filter(ParameterDriver::isSelected).count() > 8);
    }

    static void ended(Kinds own, Result want) {
        own.count(switch (want.failure) { case NONE -> "fitted"; case NO_ORBIT -> "no orbit"; case TOO_MANY_ITERATIONS -> "too many iterations"; case SEARCH -> "a search without a result"; case NO_SUCH_NAME -> "a name refused"; case INCONSISTENT -> "dates that do not go together"; default -> "refused for another reason"; });
    }

    /** Sets of forces for mean elements, some of which have parameters with other values. */
    private static final List<String> MEAN = List.of("two bodies with own values", "zonal 6 with own values", "tesseral 4x4 with own values", "J2 squared", "Moon with own values", "sunlight with own values", "Harris-Priester drag with own values",
        "all 4x4 with own values", "all 2x2 with planets with own values", "all 4x4 of other attraction with own values", "all 4x4");

    /**
     * A builder that lets go of the propagators it has built. In Orekit they observe the attraction for ever, so that a builder keeps them all with their short-period terms (NEW-4), and one long fit needs more than 1 GB.
     */
    static final class Forgetful extends DSSTPropagatorBuilder {
        private final Map<ParameterDriver, List<ParameterObserver>> own = new IdentityHashMap<>();

        Forgetful(EquinoctialOrbitFactory orbits, DormandPrince853IntegratorBuilder steps, PropagationType wanted, PropagationType given) { super(orbits, steps, wanted, given); }

        @Override public org.orekit.propagation.semianalytical.dsst.DSSTPropagator buildPropagator(double[] x) {
            for (var joined : getPropagationParametersDrivers().getDrivers()) for (ParameterDriver d : joined.getRawDrivers()) {
                List<ParameterObserver> mine = own.computeIfAbsent(d, k -> List.copyOf(k.getObservers()));
                List.copyOf(d.getObservers()).stream().filter(o -> !mine.contains(o)).forEach(d::removeObserver);
            }
            return super.buildPropagator(x);
        }
    }

    private static void mean(RustContext ctx, MeanElementsParity.World world, int cases) {
        var kinds = new Kinds("no names", "all names", "a name twice", "an unknown name", "the central attraction", "the attraction of a body", "a factor", "a coefficient", "backwards", "places on both sides", "elements that stay", "nothing that is free", "positions only",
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
            var b = new Forgetful(new EquinoctialOrbitFactory((EquinoctialOrbit) o, scale, angle), new DormandPrince853IntegratorBuilder(set.minStep(), set.maxStep(), tolerance), wanted, given);
            b.setMass(m.mass());
            return b;
        };
        var real = make.apply(truth);
        world.models(name, job).forEach(real::addForceModel);
        List<String> free = nothing(i) ? List.of() : names(r, real.getPropagationParametersDrivers().getDrivers().stream().map(ParameterDriver::getName).toList(), own);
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
        if (nothing(i)) fixed.addAll(List.of(0, 1, 2, 3, 4, 5));

        var builder = make.apply(guess);
        world.models(name, job).forEach(builder::addForceModel);
        for (int k : fixed) builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().get(k).setSelected(false);
        // such a builder has equinoctial elements, which Orekit refuses with integrated derivatives, so that there is no such fit
        try { new JacobianPropagatorConverter(builder, request.threshold(), request.iterations()); throw new IllegalStateException("derivatives of mean elements"); }
        catch (OrekitException e) { if (e.getSpecifier() != OrekitMessages.ORBIT_TYPE_NOT_ALLOWED) throw e; }
        Result want = orekit(builder, Way.MEAN_ELEMENTS, states, request, free);
        Result got = Result.of(RustConversion.mean(ctx, set, job, new Guess(start, row(guess, angle), m.mass(), scale, 0, fixed, free, tolerance), places(states), request));
        String unlike = want.unlike(got);
        if (unlike != null) System.out.println("     case " + i + ", " + name + " " + free + ", " + angle + ", " + given + " to " + wanted + ", " + states.size() + " states in " + days + " days, stay " + fixed + ", " + request + ": " + unlike);
        parameters(own, free, builder.getPropagationParametersDrivers().getDrivers(), request, fixed, length, both);
        own.count(given + " to " + wanted);
        own.count(angle.name());
        ended(own, want);
        synchronized (sums) {
            synchronized (kinds) { kinds.add(own); }
            sums[1] += want.size();
            if (unlike != null) sums[0]++;
        }
        return true;
    }

    /** The formulas, with impulses in a third of the cases; {@link ConversionParity} has more of them without. */
    private static void formulas(ConversionParity.World w, int cases) {
        var kinds = new Kinds("no names", "all names", "a name twice", "an unknown name", "the central attraction", "M2", "backwards", "places on both sides", "elements that stay", "nothing that is free", "positions only", "fitted", "no orbit", "too many iterations",
            "KEPLERIAN", "BROUWER_LYDDANE", "ECKSTEIN_HECHLER", "an impulse at a date", "an impulse at nodes", "an impulse at apsides", "an impulse at an altitude", "an impulse where a place is");
        long[] seeds = Seeds.random(140 + Way.FORMULAS.ordinal()).longs(cases).toArray(), sums = new long[2];
        IntStream.range(0, cases).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            while (!ends(kinds, () -> formula(w, i, r, kinds, sums))) { }
        });
        finish(Way.FORMULAS, cases, kinds, sums);
    }

    private static boolean formula(ConversionParity.World w, int i, SplittableRandom r, Kinds kinds, long[] sums) {
        var own = new Kinds();
        var kind = ConversionParity.Kind.values()[r.nextInt(3)];
        AbsoluteDate start = DATE.shiftedBy(1e6 * r.nextDouble());
        var truth = new CartesianOrbit(AnalyticalParity.orbit(r, kind == ConversionParity.Kind.ECKSTEIN_HECHLER, start).getPVCoordinates(), GCRF, start, Drawn.near(r, w.field().getMu()));
        if (!(truth.getE() < 0.9 && truth.getA() * (1 - truth.getE()) > 6.45e6)) return false;
        OrbitParamsType type = truth.getI() > 3.05 ? OrbitParamsType.CARTESIAN : InterpolationParity.TYPES[r.nextInt(4)];
        PositionAngleType angle = InterpolationParity.ANGLES[r.nextInt(3)];
        double length = (r.nextInt(3) == 0 ? -1 : 1) * 86400 * Math.pow(10, -2 * r.nextDouble()), error = r.nextInt(3) == 0 ? 0 : Math.pow(10, 3 * r.nextDouble() - 1);
        boolean both = r.nextInt(6) == 0;
        double[] at = r.doubles(2 + r.nextInt(20), both ? -0.2 : 0, 1).sorted().toArray();
        if (r.nextBoolean()) at[0] = 0;
        List<AbsoluteDate> dates = Arrays.stream(at).mapToObj(x -> start.shiftedBy(x * length)).toList();
        AttitudeProvider drawn = law(r);
        List<Kick> kicks = kicks(r, drawn, dates, start, length, truth.getKeplerianPeriod(), true, own);
        // how the satellite is turned only counts for impulses, but Orekit asks for it at every question of a detector, which takes long if that needs the Earth
        AttitudeProvider law = kicks.isEmpty() ? new org.orekit.attitudes.FrameAlignedProvider(GCRF) : drawn;
        double m2 = r.nextBoolean() ? 0 : uniform(r, -1e-13, 1e-13), scale = Math.pow(10, 1 - 3 * r.nextDouble());
        java.util.function.Function<Orbit, AbstractAnalyticalPropagatorBuilder<?, ?, ?>> make = o -> {
            var b = (AbstractAnalyticalPropagatorBuilder<?, ?, ?>) w.builder(new ConversionParity.Setup(kind, scale, 1, m2, List.of(), null, null, false), o, angle);
            b.setMass(MASS);
            b.setAttitudeProvider(law);
            kicks.forEach(k -> b.addImpulseManeuver(k.java.get()));
            return b;
        };
        List<SpacecraftState> states = new ArrayList<>();
        AbstractAnalyticalPropagatorBuilder<?, ?, ?> builder;
        Orbit guess;
        try {
            var p = make.apply(made(truth, type, angle)).buildPropagator();
            for (AbsoluteDate d : dates) states.add(ConversionParity.moved(r, p.propagate(d).getOrbit(), error));
            guess = made(ConversionParity.moved(r, truth, Math.pow(10, 5 * r.nextDouble() - 1)).getOrbit(), type, angle);
            builder = make.apply(guess);
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return false; }
        List<String> free = nothing(i) ? List.of() : names(r, builder.getPropagationParametersDrivers().getDrivers().stream().map(ParameterDriver::getName).toList(), own);
        Request request = new Request(Math.pow(10, 1 - 5 * r.nextDouble()), !kicks.isEmpty() ? 2 + r.nextInt(r.nextInt(4) == 0 ? 20 : 3) : r.nextInt(8) == 0 ? 1 + r.nextInt(4) : 40, r.nextInt(3) == 0);
        Set<Integer> fixed = new TreeSet<>();
        if (r.nextInt(6) == 0) for (int k = 0; k < 6; k++) if (r.nextInt(3) == 0) fixed.add(k);
        if (nothing(i)) fixed.addAll(List.of(0, 1, 2, 3, 4, 5));
        for (int k : fixed) builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().get(k).setSelected(false);
        Result want = orekit(builder, Way.FORMULAS, states, request, free);
        var scene = new RustEvents.Scene(w.ctx(), earth, null).with(RustManeuvers.Law.of(law));
        Result got = Result.of(RustConversion.analytical(w.ctx(), Model.values()[kind.ordinal()], kind == ConversionParity.Kind.KEPLERIAN ? null : w.zonal(start), scene, kicks.stream().map(Kick::watch).toList(),
            new Guess(start, row(guess, angle), MASS, scale, m2, fixed, free, 1), places(states), request));
        String unlike = want.unlike(got);
        if (unlike != null) System.out.println("     case " + i + ", " + kind + " " + free + ", " + type + " " + angle + ", " + states.size() + " states in " + length + " s, stay " + fixed + ", " + kicks.size() + " impulses, " + request + ": " + unlike);
        parameters(own, free, builder.getPropagationParametersDrivers().getDrivers(), request, fixed, length, both);
        own.count("M2", free.contains(ConversionParity.M2));
        own.count(kind.name());
        ended(own, want);
        synchronized (sums) {
            synchronized (kinds) { kinds.add(own); }
            sums[1] += want.size();
            if (unlike != null) sums[0]++;
        }
        return true;
    }

    static List<Place> places(List<SpacecraftState> states) { return states.stream().map(s -> new Place(s.getDate(), s.getPVCoordinates(), s.getOrbit().getMu())).toList(); }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 240;
        if (args.length > 2) one = Integer.parseInt(args[2]);
        String part = args.length > 1 ? args[1] : "";
        compare((ctx, planets, field, gravity) -> {
            // attitudes with their rates take the Earth from dates with derivatives, as in FreeManeuverParity
            ground = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false, true), "exact ITRF"));
            var w = new AllParametersParity.World(ctx, planets, field, gravity);
            for (Way way : Way.values()) if (way.ordinal() < 2 && (part.isEmpty() || part.equals(way.name()))) run(w, way, cases);
            if (part.isEmpty() || part.equals(Way.FORMULAS.name()))
                formulas(new ConversionParity.World(ctx, earth.getBodyFrame(), field, org.orekit.forces.gravity.potential.GravityFieldFactory.getUnnormalizedProvider(field), gravity), 2 * cases);
            if (!part.isEmpty() && !part.equals(Way.MEAN_ELEMENTS.name())) return;
            // these tables of Hipparchus break if several threads fill them, see F93
            for (int v = 0; v <= 100; v++) for (int u = 0; u <= 100; u++) org.hipparchus.analysis.polynomials.PolynomialsUtils.createJacobiPolynomial(1, v, u);
            mean(ctx, MeanElementsParity.World.of(DATE, earth, planets, rustWeather), cases);
        });
    }
}
