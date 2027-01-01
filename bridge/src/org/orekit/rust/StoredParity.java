package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.SmoothStepFactory;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.RealMatrix;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.covariance.*;
import org.orekit.propagation.integration.IntegratedEphemeris;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.InterpolationParity.*;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.rust.RustInterpolation.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares tables of states, the steps kept by numerical propagations, chains of these and the drift by J2 after manoeuvres with Orekit, bit for bit. */
public final class StoredParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = InterpolationParity.MU, J2 = -Constants.EIGEN5C_EARTH_C20;
    static final OrbitParamsType[] TYPES = RustCovariance.SETS;
    static final PositionAngleType[] ANGLES = RustCovariance.ANGLES;

    /** The same stored orbit in both. Orekit's is made anew for each date, because what it finds where two steps meet may depend on earlier questions. */
    record Pair(Supplier<BoundedPropagator> orekit, RustStored rust, String what, List<SpacecraftState> states, SpacecraftStateInterpolator between, List<Row> rows, String why) {
        /** One that was just made by {@link #tried}. */
        Pair(Supplier<BoundedPropagator> orekit, RustStored rust, String what, List<SpacecraftState> states, SpacecraftStateInterpolator between, List<Row> rows) { this(orekit, rust, what, states, between, rows, StoredParity.why); }

        Pair(Supplier<BoundedPropagator> orekit, RustStored rust, String what) { this(orekit, rust, what, null, null, null); }
    }

    static double[] numbers(SpacecraftState s) {
        return InterpolationParity.join(InterpolationParity.numbers(s.getOrbit()), new double[] {s.getMass(), s.getMassRate()}, RustInterpolation.array(s.getAttitude().getOrientation()));
    }

    static double[] numbers(RustStored.State s) {
        return InterpolationParity.join(InterpolationParity.numbers(s.orbit()), new double[] {s.mass(), s.massRate()}, s.attitude());
    }

    /**
     * Whether {@code propagate} would never end: a generated ephemeris gives the state at another date where its last step is too short to
     * interpolate, and Orekit then goes on asking (F183).
     */
    static boolean endless(Propagator p, AbsoluteDate date) {
        try { return p instanceof IntegratedEphemeris e && !e.basicPropagate(date).getDate().equals(date); } catch (RuntimeException e) { return false; }
    }

    /** The state at a date alone: {@code propagate} may also fail because of the effects at the first date. */
    static SpacecraftState at(Propagator p, AbsoluteDate date) {
        return p instanceof AdapterPropagator a ? a.basicPropagate(date) : endless(p, date) ? ((IntegratedEphemeris) p).basicPropagate(date) : p.propagate(date);
    }

    /** Compares the states of a pair at dates; {@code null} for a side that refuses to make it, and why Rust does. */
    static void compare(Count count, String what, Supplier<? extends Propagator> orekit, RustStored rust, String why, List<AbsoluteDate> dates) {
        double[] nothing = InterpolationParity.tried(36, () -> { throw new IllegalStateException(); });
        RustStored.State[] got = rust == null ? null : rust.at(dates);
        for (int k = 0; k < dates.size(); k++) {
            AbsoluteDate date = dates.get(k);
            count.compare(what + ", date " + date.durationFrom(AbsoluteDate.J2000_EPOCH), count.tried(k, 36, () -> numbers(at(orekit.get(), date))), got == null ? nothing : numbers(got[k]));
        }
        count.reasons(what, rust == null ? why : null);
    }

    /** Why the last one could not be made. */
    private static String why;

    static RustStored tried(Supplier<RustStored> make) {
        why = null;
        try { return make.get(); } catch (IllegalArgumentException e) { why = RustErrors.lastLine(InterpolationParity.context); return null; }
    }

    /** Dates in a span and a little outside, sometimes at its ends. */
    static List<AbsoluteDate> dates(SplittableRandom r, AbsoluteDate from, AbsoluteDate to, int n) {
        double span = to.durationFrom(from);
        return r.doubles(n).mapToObj(x -> switch (r.nextInt(12)) {
            case 0 -> from;
            case 1 -> to;
            case 2 -> from.shiftedBy(-1.2 * x);
            case 3 -> to.shiftedBy(1.2 * x);
            case 4 -> to.shiftedBy(0.004 * x);
            default -> from.shiftedBy(x * span);
        }).toList();
    }

    /** States given in any order; now and then too few of them. */
    static Pair table(SplittableRandom r, AbsoluteDate start, OrbitParamsType type, boolean withAttitudes, Count covariances) {
        int size = 2 + r.nextInt(8);
        Track t = new Track(r, start, size, type, r.nextInt(4) > 0);
        int most = r.nextInt(30) == 0 ? size + 1 : size;
        double threshold = r.nextInt(3) == 0 ? 0 : 0.005;
        Use path = InterpolationParity.use(r, most), mass = r.nextInt(4) == 0 ? null : InterpolationParity.use(r, most), turn = withAttitudes ? new Use(2 + r.nextInt(size - 1), r.nextInt(3), 0.005) : null;
        AngularCoordinates motion = new AngularCoordinates(AttitudeParity.rotation(r), CollisionParity.vector(r, 1 / t.step), CollisionParity.vector(r, 0.1 / t.step / t.step));
        Representation from = InterpolationParity.about(r), to = InterpolationParity.about(r);
        List<Integer> order = new ArrayList<>(IntStream.range(0, size).boxed().toList());
        if (r.nextBoolean()) Collections.shuffle(order, new Random(r.nextInt()));
        List<AbsoluteDate> dates = order.stream().map(t.dates::get).toList();
        List<Orbit> orbits = order.stream().map(k -> t.orbits.get(k).orbit()).toList();
        List<Row> rows = order.stream().map(k -> t.orbits.get(k).row()).toList();
        List<AngularCoordinates> attitudes = dates.stream().map(d -> motion.shiftedBy(d.durationFrom(start))).toList();
        double[] masses = r.doubles(size, 500, 1000).toArray();
        RealMatrix[] m = IntStream.range(0, size).mapToObj(k -> InterpolationParity.matrix(r, from, type)).toArray(RealMatrix[]::new);
        List<SpacecraftState> states = IntStream.range(0, size).mapToObj(k -> new SpacecraftState(orbits.get(k), new Attitude(GCRF, new TimeStampedAngularCoordinates(dates.get(k), attitudes.get(k)))).withMass(masses[k])).toList();
        var orbit = new OrbitHermiteInterpolator(path.points(), path.threshold(), GCRF, InterpolationParity.FILTERS[path.derivatives()]);
        var interpolator = new SpacecraftStateInterpolator(path.points(), threshold, GCRF, orbit, null,
            mass == null ? null : new TimeStampedDoubleHermiteInterpolator(mass.points(), mass.threshold()),
            turn == null ? null : new AttitudeInterpolator(GCRF, new TimeStampedAngularCoordinatesHermiteInterpolator(turn.points(), turn.threshold(), InterpolationParity.TURNS[turn.derivatives()])), null);
        AttitudeProvider law = withAttitudes ? null : FrameAlignedProvider.of(GCRF);
        Samples samples = new Samples(dates, rows, null, masses, attitudes, null);
        Pair pair = new Pair(() -> new Ephemeris(states, interpolator, law), tried(() -> RustStored.table(samples, threshold, path, mass, turn, null)),
            "table " + type + ", " + path + " of " + size + ", mass " + mass + ", attitude " + turn + ", threshold " + threshold, states, interpolator, rows);
        if (covariances == null) return pair;

        boolean blend = r.nextBoolean();
        Use nodes = blend ? new Use(2, 0, 0) : InterpolationParity.use(r, path.points());
        int step = blend ? RustInterpolation.QUADRATIC : RustInterpolation.HERMITE;
        var filter = InterpolationParity.FILTERS[nodes.derivatives()];
        AbstractStateCovarianceInterpolator between = blend
            ? to.frame() != null ? new StateCovarianceBlender(SmoothStepFactory.getQuadratic(), orbit, to.frame()) : new StateCovarianceBlender(SmoothStepFactory.getQuadratic(), orbit, GCRF, to.type(), to.angle())
            : to.frame() != null ? new StateCovarianceKeplerianHermiteInterpolator(nodes.points(), nodes.threshold(), orbit, filter, to.frame())
                : new StateCovarianceKeplerianHermiteInterpolator(nodes.points(), nodes.threshold(), orbit, filter, GCRF, to.type(), to.angle());
        List<StateCovariance> given = IntStream.range(0, size).mapToObj(k -> InterpolationParity.covariance(m[k], dates.get(k), from)).toList();
        Supplier<Ephemeris> all = () -> new Ephemeris(states, interpolator, given, between, law);
        List<AbsoluteDate> wanted = dates(r, t.dates.getFirst(), t.dates.getLast(), 4);
        double[] nothing = InterpolationParity.tried(36, () -> { throw new IllegalStateException(); });
        try (RustStored rust = tried(() -> RustStored.table(samples, threshold, path, mass, turn, new RustStored.Covariances(m, from, to, step, nodes, path)))) {
            RealMatrix[] got = rust == null ? null : rust.covariances(wanted);
            for (int k = 0; k < 4; k++) {
                AbsoluteDate date = wanted.get(k);
                covariances.compare(pair.what + ", " + nodes + ", step " + step + ", " + from + " to " + to + ", date " + date.durationFrom(start),
                    covariances.tried(k, 36, () -> InterpolationParity.flat(all.get().getCovariance(date).orElseThrow().getMatrix())), got == null ? nothing : InterpolationParity.flat(got[k]));
            }
            covariances.reasons(pair.what, rust == null ? why : null);
        }
        return pair;
    }

    static void tables(int n, AbsoluteDate start) {
        Count states = new Count(), covariances = new Count();
        SplittableRandom r = Seeds.random(3);
        for (int i = 0; i < n; i++) {
            Pair p = table(r, start, TYPES[i % 4], r.nextBoolean(), covariances);
            try (RustStored rust = p.rust) {
                AbsoluteDate[] span = rust == null ? new AbsoluteDate[] {start, start.shiftedBy(100)} : rust.span();
                compare(states, i + " " + p.what, p.orekit, rust, p.why, dates(r, span[0], span[1], 6));
            }
        }
        states.report("tables of states");
        covariances.report("covariances of tables");
    }

    /** What propagations share. */
    record World(RustContext ctx, OneAxisEllipsoid earth, NormalizedSphericalHarmonicsProvider field, RustGravity gravity) { }

    /** A propagation with or without manoeuvres; {@code dates} gets those where something happens and where some steps end. */
    static Pair flight(World w, SplittableRandom r, int i, AbsoluteDate start, OrbitParamsType set, List<AbsoluteDate> dates) {
        double mu = w.field.getMu();
        PositionAngleType angle = ANGLES[r.nextInt(3)];
        CartesianOrbit o = PropagationParity.orbit(r, start, mu);
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
        boolean pulled = i % 3 == 0;
        double length = (r.nextInt(3) == 0 ? -1 : 1) * Math.pow(10, 1 + 3.7 * r.nextDouble());
        AttitudeProvider law = FrameAlignedProvider.of(GCRF);
        List<ManeuverParity.Both> maneuvers = i % 4 == 0 ? List.of() : ManeuverParity.draw(r, i, start, length, law, w.earth, o.getKeplerianPeriod(), 50);
        AbsoluteDate end = start.shiftedBy(length);
        NumericalPropagator p = PropagationParity.java(o, tol, pulled ? w.earth.getBodyFrame() : null, w.field);
        p.setOrbitParamsType(set);
        p.setPositionAngleType(angle);
        p.setAttitudeProvider(law);
        for (var m : maneuvers) if (m.burn() != null) p.addForceModel(m.burn()); else p.addEventDetector(m.impulse());
        for (var m : maneuvers) for (AbsoluteDate d : List.of(m.rust().date(), m.rust().date().shiftedBy(m.rust().duration())))
            if (m.rust().kind() < 2 && d.durationFrom(start) * length >= 0 && end.durationFrom(d) * length >= 0) dates.add(d);
        // where steps meet, either of them could answer
        int[] steps = new int[1];
        p.getMultiplexer().add(step -> { if (steps[0]++ < 2 || steps[0] % 20 == 0) dates.add(step.getCurrentState().getDate()); });
        EphemerisGenerator generator = p.getEphemerisGenerator();
        RuntimeException[] failure = new RuntimeException[1];
        try { p.propagate(end); } catch (RuntimeException e) { failure[0] = e; }
        if (failure[0] instanceof ManeuverParity.Endless) return null;
        var settings = new RustPropagation.Settings(pulled ? w.gravity : null, null, Set.of(), false, null, 4, mu, ManeuverParity.RADIUS, ManeuverParity.FLATTENING, 0.001, 1000, false, 1).integrating(set, angle, false);
        var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end);
        return new Pair(() -> { if (failure[0] != null) throw failure[0]; return generator.getGeneratedEphemeris(); },
            tried(() -> RustStored.flight(w.ctx, settings, job, maneuvers.stream().map(ManeuverParity.Both::rust).toList())),
            "flight for " + length + " s in " + set + " " + angle + " with " + maneuvers.stream().map(m -> m.rust().kind()).toList());
    }

    static void flights(World w, int n, AbsoluteDate start) {
        for (OrbitParamsType set : TYPES) {
            Count count = new Count(), spans = new Count();
            SplittableRandom r = Seeds.random(30 + set.ordinal());
            for (int i = 0; i < n; i++) {
                List<AbsoluteDate> dates = new ArrayList<>();
                Pair p = flight(w, r, i, start.shiftedBy(1e6 * r.nextDouble()), set, dates);
                if (p == null) continue;
                try (RustStored rust = p.rust) {
                    if (rust != null) {
                        AbsoluteDate[] span = rust.span();
                        BoundedPropagator orekit = p.orekit.get();
                        spans.compare("span of " + p.what, new double[] {0, 0}, new double[] {span[0].durationFrom(orekit.getMinDate()), span[1].durationFrom(orekit.getMaxDate())});
                        dates.addAll(dates(r, span[0], span[1], 12));
                    } else dates.add(start);
                    compare(count, i + " " + p.what, p.orekit, rust, p.why, dates);
                }
            }
            count.report("steps of propagations in " + set);
            if (spans.bad > 0) spans.report("spans of propagations in " + set);
        }
    }

    /** Tables and propagations that overlap or leave gaps, some of them with changes of the orbit. */
    static void chains(World w, int n, AbsoluteDate start) {
        Count chains = new Count(), spans = new Count(), adapted = new Count();
        SplittableRandom r = Seeds.random(8);
        for (int i = 0; i < n; i++) {
            List<Pair> parts = new ArrayList<>();
            List<AbsoluteDate> dates = new ArrayList<>();
            int size = 1 + r.nextInt(4);
            AbsoluteDate at = start;
            for (int k = 0; k < size; k++) {
                Pair p = r.nextBoolean() ? table(r, at, TYPES[r.nextInt(4)], false, null) : flight(w, r, r.nextInt(12), at, TYPES[r.nextInt(4)], new ArrayList<>());
                if (p == null || p.rust == null) continue;
                parts.add(p);
                AbsoluteDate[] span = p.rust.span();
                dates.addAll(dates(r, span[0], span[1], 3));
                // sometimes two parts start together
                if (r.nextInt(5) > 0) at = span[0].shiftedBy(span[1].durationFrom(span[0]) * (r.nextBoolean() ? 1 : 1.5 * r.nextDouble()));
            }
            if (parts.isEmpty()) continue;
            if (r.nextBoolean()) Collections.shuffle(parts, new Random(r.nextInt()));
            Supplier<BoundedPropagator> orekit = () -> new AggregateBoundedPropagator(parts.stream().map(p -> p.orekit.get()).toList());
            String what = i + " " + parts.stream().map(Pair::what).toList();
            RustStored rust = tried(() -> RustStored.chain(parts.stream().map(Pair::rust).toList()));
            String refused = why;
            parts.forEach(p -> p.rust.close());
            if (rust != null) {
                AbsoluteDate[] span = rust.span();
                BoundedPropagator chain = orekit.get();
                spans.compare("span of " + what, new double[] {0, 0}, new double[] {span[0].durationFrom(chain.getMinDate()), span[1].durationFrom(chain.getMaxDate())});
            }
            dates.removeIf(d -> parts.stream().anyMatch(p -> endless(p.orekit.get(), d)));
            if (dates.isEmpty()) continue;
            compare(chains, what, orekit, rust, refused, dates);

            List<RustStored.Change> changes = new ArrayList<>();
            List<AdapterPropagator.DifferentialEffect> effects = new ArrayList<>();
            for (int k = 1 + r.nextInt(3); k > 0; k--) {
                AbsoluteDate date = dates.get(r.nextInt(dates.size()));
                OrbitParamsType type = TYPES[r.nextInt(4)];
                Orbit without = type.convertType(PropagationParity.orbit(r, date, MU));
                Vector3D push = CollisionParity.vector(r, Math.pow(10, 3 * r.nextDouble() - 1));
                AdapterPropagator.DifferentialEffect direct = s -> {
                    var pv = s.getOrbit().getPVCoordinates();
                    return new SpacecraftState(s.getOrbit().getType().convertType(new CartesianOrbit(new PVCoordinates(pv.getPosition(), pv.getVelocity().add(push)), GCRF, s.getDate(), MU)));
                };
                boolean before = r.nextBoolean();
                double radius = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS;
                if (r.nextBoolean()) {
                    effects.add(new J2DifferentialEffect(new SpacecraftState(without), direct, before, radius, MU, J2));
                    changes.add(new RustStored.Change(date, Row.of(without), null, push, before, radius, MU, J2));
                } else {
                    Orbit with = TYPES[r.nextInt(4)].convertType(direct.apply(new SpacecraftState(without)).getOrbit());
                    effects.add(new J2DifferentialEffect(without, with, before, radius, MU, J2));
                    changes.add(new RustStored.Change(date, Row.of(without), Row.of(with), null, before, radius, MU, J2));
                }
            }
            if (rust == null) continue;
            try (rust; RustStored changed = rust.with(changes)) {
                compare(adapted, what + " with " + changes.size() + " changes", () -> { var a = new AdapterPropagator(orekit.get()); effects.forEach(a::addEffect); return a; }, changed, null, dates);
            }
        }
        chains.report("chains");
        if (spans.bad > 0) spans.report("spans of chains");
        adapted.report("drift by J2 after changes");
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(ManeuverParity.RADIUS, ManeuverParity.FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, start);
        try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(field, start)) {
            World world = new World(ctx, earth, field, gravity);
            InterpolationParity.context = ctx;
            tables(4 * n, start);
            flights(world, n, start);
            chains(world, n, start);
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(InterpolationParity.failures == 0 ? "ALL BIT-IDENTICAL" : InterpolationParity.failures + " VALUES DIFFER");
        System.exit(InterpolationParity.failures == 0 ? 0 : 1);
    }
}
