package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.GravityFieldFactory;
import org.orekit.forces.maneuvers.*;
import org.orekit.frames.Frame;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.propagation.conversion.*;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.rust.ForceFitParity.Result;
import org.orekit.rust.ForceFitParity.Way;
import org.orekit.rust.OtherFramesParity.*;
import org.orekit.rust.ParametersParity.Kinds;
import org.orekit.rust.RustBodyFrames.Center;
import org.orekit.rust.RustConversion.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.drivers.ParameterDriver;

import static org.orekit.rust.ForceParity.uniform;

/**
 * Compares fits in the frames and around the bodies of {@link OtherFramesParity} with Orekit, bit for bit: the orbit that is found is in one inertial frame, and the states are in another one. Half of them are given one by one,
 * the others by another propagator, a time span and a number of points. Arguments: number of cases of each way or 0 for the usual one, and only this way. With -Dcase=7 only that one.
 */
public final class FrameFitParity {
    private static final double LEAST = 0.1, MOST = 1000, MASS = 500;
    private static final String FROM_EARTH = "Earth" + ThirdBodyAttraction.ATTRACTION_COEFFICIENT_SUFFIX;
    private static long failures;

    /** What the fits of one way have in common. */
    private static final class Count {
        final Kinds kinds = new Kinds("a list of states", "a time span and a number of points", "one point", "no point", "a span to earlier dates", "states in the frame of the orbit", "states in another frame", "a frame of the user", "a central body other than the Earth", "backwards", "fitted");
        long bad, values;
    }

    /** One of the models with its forces on both sides: how to make Orekit's builder for an orbit, and the fit of the port. */
    record Fitted(java.util.function.Function<Orbit, PropagatorBuilder> make, Fitting rust, OrbitParamsType type, PositionAngleType angle, String what) { }
    interface Fitting { Fit fit(Orbit guess, List<String> free, List<Place> places, Request request); }

    private static void run(Setting s, Way way, int i, Count n) throws Exception {
        SplittableRandom r = Seeds.random(Seeds.random(150 + way.ordinal()).longs(i + 1).skip(i).findFirst().orElseThrow());
        AbsoluteDate start = s.date.shiftedBy(r.nextDouble() * 1e6);
        var own = new Kinds();
        try (RustFrameTree tree = new RustFrameTree(s.ctx)) {
            Around at = Around.draw(r, s, tree, start);
            var states = r.nextInt(4) == 0 ? at.frame() : OtherFramesParity.inertial(r, s, tree, start, "own for states");
            try (RustPlace place = at.place(s)) {
                while (!run(s, way, i, r, at, tree, place, states, start, own, n)) own = new Kinds();
            }
        }
    }

    private static boolean run(Setting s, Way way, int i, SplittableRandom r, Around at, RustFrameTree tree, RustPlace place, FrameTreeParity.Pair other, AbsoluteDate start, Kinds own, Count n) {
        Home h = s.home;
        Frame frame = at.frame().orekit();
        boolean mean = way == Way.MEAN_ELEMENTS, formulas = way == Way.FORMULAS;
        double length = (r.nextInt(way == Way.DERIVATIVES ? 8 : 3) == 0 ? -1 : 1) * (mean ? 86400 * uniform(r, 0.5, 5) : formulas ? uniform(r, 600, 86400) : uniform(r, 300, 4000));
        CartesianOrbit truth = mean || formulas ? OtherFramesParity.above(h.radius() * uniform(r, 1.1, 3), 0.08 * r.nextDouble(), r, frame, start, h.mu()) : OtherFramesParity.orbit(r, frame, start, h.mu(), h.radius());
        Fitted f = mean ? mean(s, r, at, place, truth) : formulas ? formulas(s, r, truth) : numerical(s, r, at, place, truth, length, way);
        boolean list = i % 2 == 0;
        // Orekit takes seconds for one trial with sunlight and osculating elements
        boolean costly = mean && f.what.contains("light") && f.what.contains("OSCULATING");
        int points = costly ? 2 + r.nextInt(2) : list ? 2 + r.nextInt(8) : r.nextInt(10) == 0 ? r.nextInt(2) : 2 + r.nextInt(12);
        double error = r.nextInt(3) == 0 ? 0 : Math.pow(10, 3 * r.nextDouble() - 1);
        Orbit guess;
        List<SpacecraftState> states = new ArrayList<>();
        java.util.function.Supplier<Propagator> source;
        List<String> all;
        try {
            Orbit first = ForceFitParity.made(truth, f.type, f.angle), seen = other.orekit() == frame ? truth : truth.inFrame(other.orekit());
            guess = ForceFitParity.made(ConversionParity.moved(r, truth, Math.pow(10, 4 * r.nextDouble())).getOrbit(), f.type, f.angle);
            // a source that has gone somewhere starts from there
            double before = r.nextBoolean() ? 0 : uniform(r, -100, 100);
            boolean same = r.nextBoolean();
            source = () -> { Propagator p = same ? f.make.apply(first).buildPropagator() : new KeplerianPropagator(seen); if (before != 0) p.propagate(start.shiftedBy(before)); return p; };
            all = f.make.apply(guess).getPropagationParametersDrivers().getDrivers().stream().map(ParameterDriver::getName).filter(x -> !x.equals(FROM_EARTH)).toList();
            if (list) {
                Propagator p = f.make.apply(first).buildPropagator();
                double[] when = r.doubles(points).sorted().toArray();
                for (double x : when) {
                    SpacecraftState moved = ConversionParity.moved(r, p.propagate(start.shiftedBy(x * length)).getOrbit(), error);
                    states.add(other.orekit() == frame ? moved : new SpacecraftState(moved.getOrbit().inFrame(other.orekit())));
                }
            }
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return false; }
        List<String> free = ForceFitParity.names(r, all, own);
        Request request = new Request(Math.pow(10, 2 - 5 * r.nextDouble()), costly ? 1 + r.nextInt(3) : (6 + free.size()) * points > 40 && way.ordinal() % 2 == 0 ? 2 + r.nextInt(2) : formulas ? 30 : 10, list && r.nextInt(3) == 0);
        var builder = f.make.apply(guess);
        Result want;
        if (list) want = ForceFitParity.orekit(builder, way, states, request, free);
        else {
            Propagator from, again;
            try {
                from = source.get();
                again = source.get();
                AbsoluteDate begin = again.getInitialState().getDate();
                List<AbsoluteDate> dates = RustConversion.sampleDates(begin, length, points);
                if ((dates == null) != (length > 0 && points < 1)) throw new IllegalStateException("wrong end of the dates");
                own.count("no point", points == 0 && length > 0);
                // Orekit fills its list until there is no memory left
                if (dates == null) { synchronized (n) { n.kinds.add(own); } return true; }
                for (AbsoluteDate d : dates) states.add(again.propagate(d));
            } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return false; }
            want = ForceFitParity.orekit(builder, way, request, c -> { if (free.size() % 2 == 0) c.convert(from, length, points, free); else c.convert(from, length, points, free.toArray(String[]::new)); });
        }
        want = new Result(want.failure(), want.why() == null ? null : new RustErrors.Error(want.why().name(), want.why().text().replace(FROM_EARTH + ", ", "").replace(", " + FROM_EARTH, "")), want.numbers(), without(want, builder));
        List<Place> places = ForceFitParity.places(states);
        // a source on the way of the model itself has states in its frame
        if (!states.isEmpty() && states.getFirst().getFrame() != frame) places = RustConversion.from(tree, other.rust(), at.frame().rust(), places);
        Result got = Result.of(f.rust.fit(guess, free, places, request));
        AbsoluteDate end = states.isEmpty() ? start : states.getLast().getDate().shiftedBy(10);
        if (way == Way.DERIVATIVES && !states.isEmpty() && want.failure() != Failure.NO_SUCH_NAME && want.failure() != Failure.INCONSISTENT
            && (end.compareTo(start) <= 0 || states.stream().anyMatch(x -> x.getDate().compareTo(end) > 0))) want = Result.failed(Failure.UNREACHED, null);
        String unlike = want.unlike(got);
        if (unlike != null) System.out.println("     case " + i + " in " + at + ", states in " + other.orekit() + ", " + f.what + " " + free + ", " + f.type + " " + f.angle + ", " + states.size() + (list ? " states in " : " from a source in ") + length + " s, " + request + ": " + unlike);
        own.count(list ? "a list of states" : "a time span and a number of points");
        own.count("one point", points == 1);
        own.count("a span to earlier dates", !list && length < 0);
        own.count(states.isEmpty() || states.getFirst().getFrame() == frame ? "states in the frame of the orbit" : "states in another frame");
        own.count("a frame of the user", frame.getName().startsWith("own"));
        own.count("a central body other than the Earth", h.body() != null);
        own.count("backwards", list && length < 0);
        ForceFitParity.ended(own, want);
        synchronized (n) {
            n.kinds.add(own);
            n.values += want.size();
            if (unlike != null) n.bad++;
        }
        return true;
    }

    /** Orekit has a parameter for the attraction of the Earth on satellites of other bodies, which the port does not. */
    private static List<long[]> without(Result want, PropagatorBuilder builder) {
        var names = builder.getPropagationParametersDrivers().getDrivers().stream().map(ParameterDriver::getName).toList();
        return IntStream.range(0, want.parameters().size()).filter(k -> !names.get(k).equals(FROM_EARTH)).mapToObj(want.parameters()::get).toList();
    }

    private static Fitted numerical(Setting s, SplittableRandom r, Around at, RustPlace place, CartesianOrbit truth, double length, Way way) {
        Home h = s.home;
        AbsoluteDate start = truth.getDate();
        boolean gravity = r.nextBoolean(), relativity = r.nextInt(3) == 0, drag = r.nextInt(3) == 0, msis = r.nextBoolean();
        Set<RustEphemeris.Body> bodies = EnumSet.noneOf(RustEphemeris.Body.class);
        for (var b : List.of(RustEphemeris.Body.SUN, RustEphemeris.Body.MOON, RustEphemeris.Body.JUPITER)) if ((h.body() == null || !b.name().equals(h.body().name())) && r.nextInt(3) == 0) bodies.add(b);
        double area = drag ? uniform(r, 1, 6) : 0, tolerance = Math.pow(10, 1 - 3 * r.nextDouble()), scale = Math.pow(10, 2 * r.nextDouble() - 1);
        AttitudeProvider law;
        do law = at.law(r); while (law instanceof NadirPointing || law instanceof BodyCenterPointing);
        AttitudeProvider turned = law;
        record Burn(AbsoluteDate from, double duration, double thrust, org.hipparchus.geometry.euclidean.threed.Vector3D direction, String name) { }
        List<Burn> burns = r.nextInt(3) > 0 ? List.of() : List.of(new Burn(start.shiftedBy(r.nextDouble() * length), 1000 * r.nextDouble(), 20 * r.nextDouble(), ManeuverParity.vector(r), "burn "));
        java.util.function.Supplier<List<ForceModel>> models = () -> {
            List<ForceModel> list = new ArrayList<>();
            if (gravity) list.add(new HolmesFeatherstoneAttractionModel(h.ground().orekit(), h.field()));
            for (var b : RustEphemeris.Body.values()) if (bodies.contains(b)) list.add(new ThirdBodyAttraction(BodyFramesParity.body(Center.valueOf(b.name()))));
            if (at.fromEarth() > 0) list.add(new ThirdBodyAttraction(org.orekit.bodies.CelestialBodyFactory.getEarth()));
            if (relativity) list.add(new Relativity(h.mu()));
            if (drag) list.add(new DragForce(msis ? new NRLMSISE00(s.cssi, org.orekit.bodies.CelestialBodyFactory.getSun(), EventParity.earth) : new HarrisPriester(org.orekit.bodies.CelestialBodyFactory.getSun(), EventParity.earth), new IsotropicDragBuilder(area).addDragCoeff(2.2).build()));
            for (Burn b : burns) list.add(new ConstantThrustManeuver(b.from, b.duration, b.thrust, 300, turned, b.direction, b.name));
            return list;
        };
        OrbitParamsType type = way == Way.DERIVATIVES ? OrbitParamsType.CARTESIAN : OtherFramesParity.any(r, OtherFramesParity.SETS);
        PositionAngleType angle = OtherFramesParity.any(r, List.of(PositionAngleType.values()));
        var settings = new RustPropagation.Settings(gravity ? h.gravity() : null, s.world.ephemeris, bodies, relativity, msis ? s.weather : null, 4, h.mu(), h.radius(), h.flattening(), LEAST, MOST, false, 1, null).in(place);
        var maneuvers = burns.stream().map(b -> RustManeuvers.Maneuver.burn(b.from, b.duration, b.thrust, 300, b.direction, RustManeuvers.Law.of(turned, at.laws().orekit()), Control3DVectorCostType.TWO_NORM).named(b.name)).toList();
        return new Fitted(guess -> {
            var b = new NumericalPropagatorBuilder(ConversionParity.factory(guess, scale, angle), new DormandPrince853IntegratorBuilder(LEAST, MOST, tolerance));
            b.setMass(MASS);
            models.get().forEach(b::addForceModel);
            return b;
        }, (guess, free, places, request) -> RustConversion.numerical(s.ctx, settings, new RustPropagation.Job(start, guess.getPVCoordinates(), MASS, new double[2][7], start, 0, 0, area, 2.2), maneuvers, way == Way.DERIVATIVES,
            new Guess(start, ForceFitParity.row(guess, angle), MASS, scale, 0, Set.of(), free, tolerance), places, request), type, angle, (gravity ? "gravity " : "") + (relativity ? "relativity " : "") + (drag ? "drag " : "") + bodies + " " + burns.size() + " burns");
    }

    private static Fitted mean(Setting s, SplittableRandom r, Around at, RustPlace place, CartesianOrbit truth) {
        Home h = s.home;
        AbsoluteDate start = truth.getDate();
        boolean zonal = r.nextBoolean(), tesseral = r.nextInt(3) == 0, light = r.nextInt(4) == 0;
        Set<RustEphemeris.Body> bodies = EnumSet.noneOf(RustEphemeris.Body.class);
        for (var b : List.of(RustEphemeris.Body.SUN, RustEphemeris.Body.MOON, RustEphemeris.Body.VENUS)) if ((h.body() == null || !b.name().equals(h.body().name())) && r.nextInt(4) == 0) bodies.add(b);
        var given = OtherFramesParity.any(r, List.of(PropagationType.values()));
        var wanted = OtherFramesParity.any(r, List.of(PropagationType.values()));
        var field = GravityFieldFactory.getUnnormalizedProvider(h.field());
        double area = light ? uniform(r, 1, 20) : 0, tolerance = Math.pow(10, 2 * r.nextDouble() - 1), scale = Math.pow(10, 2 * r.nextDouble() - 1);
        PositionAngleType angle = OtherFramesParity.any(r, List.of(PositionAngleType.values()));
        var settings = new RustMeanElements.Settings(h.mu(), zonal ? field : null, tesseral ? field : null, null, start, MeanElementsParity.RATE, s.world.ephemeris, bodies, null, 4, h.radius(), h.flattening(), 100, 86400 * 5, given, wanted).in(place);
        var job = new RustMeanElements.Job(new RustMeanElements.Mean(start, new double[6], MASS), start, new double[2][7], area, 1.3, 0, 2.2);
        return new Fitted(guess -> {
            var b = new ForceFitParity.Forgetful(new EquinoctialOrbitFactory((EquinoctialOrbit) guess, scale, angle), new DormandPrince853IntegratorBuilder(100, 86400 * 5, tolerance), wanted, given);
            b.setMass(MASS);
            if (zonal) b.addForceModel(new DSSTZonal(h.ground().orekit(), field));
            if (tesseral) b.addForceModel(new DSSTTesseral(h.ground().orekit(), MeanElementsParity.RATE, field));
            for (var x : RustEphemeris.Body.values()) if (bodies.contains(x)) b.addForceModel(new DSSTThirdBody(BodyFramesParity.body(Center.valueOf(x.name())), h.mu()));
            if (light) b.addForceModel(new DSSTSolarRadiationPressure(1.3, area, org.orekit.bodies.CelestialBodyFactory.getSun(), EventParity.earth, h.mu()));
            return b;
        }, (guess, free, places, request) -> RustConversion.mean(s.ctx, settings, job, new Guess(start, ForceFitParity.row(guess, angle), MASS, scale, 0, Set.of(), free, tolerance), places, request),
            OrbitParamsType.EQUINOCTIAL, angle, given + " to " + wanted + (zonal ? " zonal" : "") + (tesseral ? " tesseral" : "") + (light ? " light" : "") + " " + bodies);
    }

    private static Fitted formulas(Setting s, SplittableRandom r, CartesianOrbit truth) {
        Home h = s.home;
        AbsoluteDate start = truth.getDate();
        var kind = ConversionParity.Kind.values()[r.nextInt(3)];
        var world = new ConversionParity.World(s.ctx, h.ground().orekit(), h.field(), GravityFieldFactory.getUnnormalizedProvider(h.field()), h.gravity());
        double scale = Math.pow(10, 1 - 3 * r.nextDouble());
        PositionAngleType angle = OtherFramesParity.any(r, List.of(PositionAngleType.values()));
        return new Fitted(guess -> world.builder(new ConversionParity.Setup(kind, scale, 1, 0, List.of(), null, null, false), guess, angle),
            (guess, free, places, request) -> RustConversion.analytical(s.ctx, Model.values()[kind.ordinal()], kind == ConversionParity.Kind.KEPLERIAN ? null : world.zonal(start),
                new Guess(start, ForceFitParity.row(guess, angle), Propagator.DEFAULT_MASS, scale, 0, Set.of(), free, 1), places, request),
            OtherFramesParity.any(r, OtherFramesParity.SETS), angle, kind.name());
    }

    public static void main(String[] args) throws Exception {
        int asked = args.length > 0 ? Integer.parseInt(args[0]) : 0, one = Integer.getInteger("case", -1);
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int u = 0; u <= 100; u++) org.hipparchus.analysis.polynomials.PolynomialsUtils.createJacobiPolynomial(1, v, u);
        try (Setting s = new Setting(Setup.orekitData())) {
            for (Way way : Way.values()) {
                if (args.length > 1 && !args[1].equals(way.name())) continue;
                int cases = asked > 0 ? asked : way == Way.FORMULAS ? 1000 : 240, turns = s.places.size();
                Count n = new Count();
                for (int turn = 0; turn < turns; turn++) {
                    int now = turn;
                    s.at(s.places.get(turn));
                    IntStream.range(0, cases).parallel().filter(i -> i / 2 % turns == now && (one < 0 || i == one)).forEach(i -> { try { run(s, way, i, n); } catch (Exception e) { throw new IllegalStateException("case " + i, e); } });
                }
                failures += n.bad;
                boolean every = cases < 200 || one >= 0 || n.kinds.all();
                System.out.printf("%-4s fits in other frames, %s, %d cases: %,d of %,d values differ%n", n.bad == 0 ? "PASS" : "FAIL", way.title, cases, n.bad, n.values);
                System.out.println((every ? "PASS" : "FAIL") + " kinds of cases, " + way.title + ": " + n.kinds);
                System.out.println(RustErrors.compared());
                if (!every) failures++;
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
