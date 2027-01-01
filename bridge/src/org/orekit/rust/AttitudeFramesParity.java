package org.orekit.rust;

import java.lang.reflect.InvocationTargetException;
import java.util.*;
import java.util.concurrent.Callable;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.attitudes.transitions.models.*;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.Orbit;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.ContinueOnEvent;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustFramedAttitudes.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares attitude laws with Orekit, bit for bit, where the law, the satellite and whoever asks each have a frame of their own, in random trees of frames. Dates and
 * errors are compared too.
 */
public final class AttitudeFramesParity {
    /** A law on both sides. Orekit's may refuse to be made. */
    record Both(String kind, Callable<AttitudeProvider> orekit, Law rust) { }

    /** A law that points at the ground, on both sides. */
    record BothGround(String kind, Callable<GroundPointing> orekit, Ground rust) { }

    /** Something at which a satellite can look, on both sides. */
    record BothMark(ExtendedPositionProvider orekit, Mark rust) { }

    /** What was compared of one kind. */
    static final class Count {
        long cases, values, bad, neither;
        String first = "";
        void add(double[] orekit, double[] rust, Object where) {
            cases++;
            if (orekit == null && rust == null) { neither++; return; }
            if (orekit == null || rust == null) { differ(where + " Orekit gives " + (orekit == null ? "an error" : "numbers") + ", Rust " + (rust == null ? "an error" : "numbers")); return; }
            for (int i = 0; i < orekit.length; i++) {
                values++;
                if (Double.doubleToLongBits(orekit[i]) != Double.doubleToLongBits(rust[i])) differ(where + " value " + i + ": Orekit " + orekit[i] + ", Rust " + rust[i]);
            }
        }
        private void differ(String how) { if (bad++ == 0) first = how; }
    }

    private static final Center[] BODIES = {Center.SUN, Center.MOON, Center.EARTH, Center.JUPITER, Center.EARTH_MOON, Center.SOLAR_SYSTEM_BARYCENTER};
    private static final Center[][] PAIRS = {{Center.SUN, Center.EARTH}, {Center.EARTH, Center.MOON}, {Center.SUN, Center.JUPITER}, {Center.EARTH_MOON, Center.MOON}};
    static int failures;

    private SplittableRandom r;
    private final Map<String, Count> counts = new TreeMap<>();
    private final Count dates = new Count(), refusals = new Count(), texts = new Count();
    private long refused, same, skipped;
    private World world;
    private RustFrameTree tree;
    private List<Known> known;
    /** All frames that may be asked for; those around the Earth; those that do not turn. */
    private List<Pair> frames, earth, still;
    /** Those that remember what they were asked for. */
    private List<Pair> remembering = new ArrayList<>();
    private AbsoluteDate near;
    /** Where some of the laws of the user fail. */
    AbsoluteDate failing;

    private AttitudeFramesParity() { r = Seeds.random(120); }

    /** Laws for one propagation around a date, in the frames of a tree: only of some that remember what they were asked for, laws or frames or both, or of none of these. */
    AttitudeFramesParity(World world, List<Known> known, RustFrameTree tree, SplittableRandom r, AbsoluteDate near, boolean remembering) {
        this.r = r;
        this.world = world;
        this.known = known;
        this.tree = tree;
        this.near = near;
        failing = near.shiftedBy(100);
        int which = remembering ? r.nextInt(3) : 0;
        remembers = remembering && which < 2;
        if (remembering && which != 1) { while (!grow(true)) { } } else grow(false);
    }

    /** One more frame for the laws. */
    void with(Pair frame) { frames.add(frame); }

    record Usable(String kind, RustFramedAttitudes.Law rust, AttitudeProvider orekit) { GuidanceParity.Both guided() { return new GuidanceParity.Both(kind, RustGuidance.Provider.of(rust), orekit); } }

    /** The only laws to use. */
    java.util.function.Predicate<Both> only = law -> true;

    /** A law that Orekit accepts. */
    Usable usable() {
        while (true) {
            Both law = remembers && r.nextInt(4) > 0 ? r.nextInt(3) > 0 ? counting() : navigation() : law(r.nextInt(3));
            if (!only.test(law)) continue;
            try { return new Usable(law.kind, law.rust, law.orekit.call()); }
            catch (Exception e) { if (!(e instanceof RuntimeException x && expected(x))) throw new IllegalStateException(e); }
        }
    }

    /** Whether laws are left out that Orekit or the test knows only without derivatives. */
    private boolean derivatives;
    /** Leaves those out. */
    void withDerivatives() { derivatives = true; }

    /** A law with a satellite; the first is null where Orekit fails. The orbits are made from coordinates. */
    record Flight(String kind, AttitudeProvider orekit, Law rust, PVCoordinatesProvider satellite, int source, List<AbsoluteDate> moments) { boolean ground() { return rust.code()[0] == 5; } }

    /** Laws for dates with derivatives in a new tree, which {@code each} takes with some frames to ask for. */
    static void flights(World world, SplittableRandom r, AbsoluteDate near, int n, java.util.function.BiConsumer<RustFrameTree, AttitudeFramesParity> each) throws Exception {
        List<Known> known = world.earth();
        known.addAll(world.bodies());
        try (RustFrameTree grown = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) { each.accept(grown, new AttitudeFramesParity(world, known, grown, r, near, false)); }
    }

    Flight flight() {
        derivatives = true;
        moments.clear();
        Moving satellite = satellite();
        if (satellite.orekit instanceof Orbit o) {
            var orbit = new org.orekit.orbits.CartesianOrbit(new PVCoordinates(o.getPosition(), o.getVelocity()), o.getFrame(), o.getDate(), o.getMu());
            satellite = new Moving(orbit, new Satellite(satellite.rust.source(), orbit, null), satellite.in);
        }
        Both law = r.nextInt(6) == 0 ? following(satellite) : law(2);
        AttitudeProvider made = null;
        try { made = law.orekit.call(); } catch (Exception e) { if (!(e instanceof RuntimeException x && expected(x))) throw new IllegalStateException(e); }
        return new Flight(law.kind, made, law.rust, satellite.orekit, satellite.rust.source(), List.copyOf(moments));
    }

    Pair frame() { return r.nextInt(3) == 0 ? any(still) : r.nextInt(3) == 0 ? any(earth) : any(frames); }

    private <T> T any(List<T> all) { return all.get(r.nextInt(all.size())); }
    @SafeVarargs private <T> T any(T... all) { return all[r.nextInt(all.length)]; }
    private double uniform(double a, double b) { return r.nextDouble(a, b); }
    private AbsoluteDate close(double span) { return r.nextInt(8) == 0 ? near : near.shiftedBy(uniform(-span, span)); }
    private Vector3D axis() { return AttitudeParity.vector(r); }
    private Rotation rotation() { return FrameTreeParity.rotation(r); }

    /** The frame in which a law works; one that must be inertial seldom is not. */
    private Pair own(boolean inertial) { if (!remembering.isEmpty() && r.nextBoolean()) { var all = inertial ? remembering.stream().filter(p -> p.orekit().isPseudoInertial()).toList() : remembering; if (!all.isEmpty()) return any(all); } return inertial && r.nextInt(60) != 0 ? any(still) : r.nextInt(3) != 0 ? any(earth) : any(frames); }

    /** Grows a tree. Some of the frames remember what they were asked for. */
    private boolean grow(boolean remembering) {
        frames = new ArrayList<>(List.of(known.get(0).in(tree)));
        for (int i = 0; i < 5; i++) frames.add(any(known).in(tree));
        earth = new ArrayList<>(frames.subList(0, 1));
        List<Known> around = known.stream().filter(k -> !k.orekit().getName().contains("/")).toList();
        while (earth.size() < 5) earth.add(any(around).in(tree));
        this.remembering.clear();
        for (int i = 0; i < 7; i++) {
            Pair parent = r.nextInt(3) == 0 ? any(earth) : any(frames), other = r.nextBoolean() ? any(earth) : any(frames);
            String name = "frame " + i;
            boolean inertial = r.nextBoolean();
            LOFType lof = LOFType.values()[r.nextInt(LOFType.values().length)];
            int what = r.nextInt(remembering ? 11 : 8);
            frames.add(switch (what) {
                case 0, 1 -> {
                    Pair source = other.orekit().isPseudoInertial() ? other : frames.getFirst();
                    Orbit orbit = FrameTreeParity.orbit(r, source.orekit(), close(3000));
                    var mover = new FieldFrameParity.Flying(orbit);
                    yield r.nextBoolean() ? new Pair(new ExtendedPositionProviderAdapter(parent.orekit(), mover, name), tree.atOrbit(parent.rust(), null, source.rust(), orbit, name))
                        : new Pair(new LocalOrbitalFrame(parent.orekit(), lof, mover, name), tree.atOrbit(parent.rust(), lof, source.rust(), orbit, name));
                }
                case 2, 3 -> {
                    GeodeticPoint point = new GeodeticPoint(uniform(-1.6, 1.6), uniform(-4, 4), uniform(-100, 5000));
                    yield new Pair(new TopocentricFrame(new OneAxisEllipsoid(6378137, 1 / 298.257, parent.orekit()), point, name), tree.station(parent.rust(), 6378137, 1 / 298.257, point, name));
                }
                case 4 -> new Pair(new ExtendedPositionProviderAdapter(parent.orekit(), new FrameAdapter(other.orekit()), name), tree.atOrigin(parent.rust(), null, other.rust(), name));
                case 5 -> {
                    // around the Earth, if the parent is
                    Pair turned = new Pair(new Frame(parent.orekit(), new AngularTransformProvider(parent.orekit(), other.orekit()), name, inertial), tree.turned(parent.rust(), other.rust(), name, inertial));
                    if (earth.contains(parent)) earth.add(turned);
                    yield turned;
                }
                case 6, 7 -> FrameTreeParity.hang(r, tree, parent, near, name);
                case 8 -> {
                    Center[] p = any(PAIRS);
                    CelestialBody one = BodyFramesParity.body(p[0]), two = BodyFramesParity.body(p[1]);
                    Pair moving = switch (r.nextInt(3)) {
                        case 0 -> new Pair(new L1Frame(one, two), tree.lagrange(world.ephemeris, new BodyFrame(p[0], Axes.L1, p[1])));
                        case 1 -> new Pair(new L2Frame(one, two), tree.lagrange(world.ephemeris, new BodyFrame(p[0], Axes.L2, p[1])));
                        default -> new Pair(new TwoBodiesBaryFrame(one, two), tree.barycenter(world.ephemeris, p[0], p[1]));
                    };
                    this.remembering.add(moving);
                    yield moving;
                }
                default -> {
                    Pair of = any(earth);
                    if (of.orekit().getParent() == null || of.orekit().getTransformProvider() instanceof FixedTransformProvider || of.orekit().getTransformProvider() instanceof AngularTransformProvider) yield of;
                    int points = r.nextInt(2, 7);
                    int[] conditions = {r.nextInt(1, 4), r.nextInt(1, points > 5 ? 3 : 4)};
                    double step = Math.pow(10, uniform(1, 4)), span = step * (points + r.nextInt(1, 21)), gap = step * r.nextInt(1, 101);
                    var c = CartesianDerivativesFilter.getFilter(conditions[0] - 1);
                    var a = AngularDerivativesFilter.getFilter(conditions[1] - 1);
                    boolean shifting = r.nextBoolean();
                    TransformProvider raw = of.orekit().getTransformProvider();
                    Pair made = new Pair(new Frame(any(earth).orekit(), shifting ? new ShiftingTransformProvider(raw, c, a, points, step, 1, span, gap) : new InterpolatingTransformProvider(raw, c, a, points, step, 1, span, gap), name, inertial), -1);
                    int below = earth.stream().filter(p -> p.orekit() == made.orekit().getParent()).findFirst().orElseThrow().rust();
                    Pair both = new Pair(made.orekit(), tree.interpolated(below, of.rust(), shifting, points, conditions, new double[] {step, 1, span, gap}, name, inertial));
                    earth.add(both);
                    this.remembering.add(both);
                    yield both;
                }
            });
        }
        still = new ArrayList<>(earth.stream().filter(p -> p.orekit().isPseudoInertial()).toList());
        still.addAll(frames.stream().filter(p -> p.orekit().isPseudoInertial()).toList());
        return !this.remembering.isEmpty();
    }

    private BothMark mark() {
        if (r.nextInt(4) != 0 || derivatives) { Center c = any(BODIES); return new BothMark(BodyFramesParity.body(c), Mark.of(c)); }
        return passing();
    }

    /** Something with constant acceleration. */
    private BothMark passing() {
        Pair in = r.nextBoolean() ? any(earth) : any(frames);
        var state = new TimeStampedPVCoordinates(close(3000), new Vector3D(uniform(1e6, 1e9), axis()), FrameTreeParity.vector(r, 1e4), FrameTreeParity.vector(r, 1));
        return new BothMark(FrameTreeParity.extended(new AbsolutePVCoordinates(in.orekit(), state)), Mark.of(in.rust(), state));
    }

    private double flattening() { return r.nextInt(4) == 0 ? 0 : 1 / 298.257; }

    private BothGround ground(int depth) {
        Pair own = own(true), body = r.nextInt(4) == 0 ? any(still) : r.nextInt(5) == 0 ? any(frames) : any(earth);
        double radius = r.nextInt(5) == 0 ? 1737400 : 6378137, f = flattening();
        var shape = new OneAxisEllipsoid(radius, f, body.orekit());
        switch (r.nextInt(depth > 0 ? 7 : 4)) {
            case 0: {
                Vector3D target = new Vector3D(uniform(0.9, 1.1) * radius, axis());
                return new BothGround("a point on the ground", () -> new TargetPointing(own.orekit(), body.orekit(), target), Ground.point(own.rust(), body.rust(), target));
            }
            case 1: return new BothGround("the center of a body", () -> new BodyCenterPointing(own.orekit(), shape), Ground.centre(own.rust(), body.rust(), radius, f));
            case 2: return new BothGround("straight down", () -> new NadirPointing(own.orekit(), shape), Ground.nadir(own.rust(), body.rust(), radius, f));
            case 3: {
                // looking nearly down, or anywhere
                boolean down = r.nextInt(5) != 0;
                Pair base = own(true);
                Both law = down ? local(base, LOFType.VVLH, new Rotation(axis(), uniform(-0.3, 0.3), RotationConvention.FRAME_TRANSFORM)) : law(depth - 1);
                Vector3D axis = down ? Vector3D.PLUS_K : axis();
                return new BothGround("where an axis of a law looks", () -> new LofOffsetPointing(own.orekit(), shape, law.orekit.call(), axis), Ground.sight(own.rust(), body.rust(), radius, f, law.rust, axis));
            }
            case 4, 5: {
                BothGround base = ground(depth - 1);
                return new BothGround("yaw compensation", () -> new YawCompensation(own.orekit(), base.orekit.call()), Ground.compensated(own.rust(), base.rust));
            }
            default: {
                BothGround base = ground(depth - 1);
                BothMark sun = mark();
                Vector3D phasing = axis();
                return new BothGround("yaw steering", () -> new YawSteering(own.orekit(), base.orekit.call(), sun.orekit, phasing), Ground.steered(own.rust(), base.rust, sun.rust, phasing));
            }
        }
    }

    private Both local(Pair own, LOFType axes, Rotation offset) {
        // Orekit takes angles only, so that the rotation is that which it makes from these
        double[] angles = offset.getAngles(RotationOrder.XYZ, RotationConvention.VECTOR_OPERATOR);
        Rotation made = new LofOffset(FramesFactory.getGCRF(), axes, RotationOrder.XYZ, angles[0], angles[1], angles[2]).getOffset();
        return new Both("local axes", () -> new LofOffset(own.orekit(), axes, RotationOrder.XYZ, angles[0], angles[1], angles[2]), Law.local(own.rust(), axes, made));
    }

    /** What follows an axis of the satellite, on both sides. */
    record Following(TargetProvider orekit, Look rust) { }

    private Following following() {
        if (r.nextInt(5) == 0) { Vector3D p = new Vector3D(6.4e6, axis()); return new Following(new GroundPointTarget(p), Look.at(p)); }
        PredefinedTarget t = any(PredefinedTarget.values());
        return new Following(t, Look.at(t));
    }

    /** A law of the user that shows how often it was asked, and sometimes fails at one of the questions or at a date. */
    private Both counting() {
        Pair own = any(still);
        Both base = r.nextInt(4) == 0 ? law(0) : new Both("the axes of a frame", () -> new FrameAlignedProvider(own.orekit()), Law.along(own.rust()));
        int number = r.nextInt(4) == 0 ? (int) Math.pow(10, uniform(1, 3.5)) : 0, last = number % 2 == 0 ? number : -1;
        Rotation axes = rotation();
        var rows = java.util.stream.Stream.of(-1e6, 1e6).map(dt -> new TimeStampedAngularCoordinates(near.shiftedBy(dt), axes, Vector3D.ZERO, Vector3D.ZERO)).toList();
        return new Both("a table with a builder that counts", () -> new TabulatedProvider(rows, 2, AngularDerivativesFilter.USE_R, rows.getFirst().getDate(), rows.getLast().getDate(), new Counting(new Added(base.orekit.call()), last, failing, new int[1])),
            Law.counting(base.rust, rows, 2, AngularDerivativesFilter.USE_R, last, failing));
    }

    /** A navigation satellite with its turns, which it remembers. */
    private Both navigation() {
        Pair own = own(true);
        BothMark sun = r.nextInt(5) == 0 ? mark() : new BothMark(CelestialBodyFactory.getSun(), Mark.of(Center.SUN));
        var kind = any(RustGnssAttitudes.Kind.values());
        double rate = GnssAttitudeParity.rate(r), bias = uniform(-0.017, 0.017);
        var model = new RustGnssAttitudes.Law(kind, rate, bias);
        return new Both("a navigation satellite", () -> close(GnssAttitudeParity.provider(model, sun.orekit, own.orekit())), Law.navigation(own.rust(), sun.rust, model));
    }

    /** The same law, which does not look too far away. */
    private AttitudeProvider close(AttitudeProvider law) {
        return new AttitudeProvider() {
            @Override public Attitude getAttitude(PVCoordinatesProvider satellite, AbsoluteDate d, Frame f) { return law.getAttitude(near(satellite), d, f); }
            @Override public Rotation getAttitudeRotation(PVCoordinatesProvider satellite, AbsoluteDate d, Frame f) { return law.getAttitudeRotation(near(satellite), d, f); }
            @Override public <T extends org.hipparchus.CalculusFieldElement<T>> FieldAttitude<T> getAttitude(FieldPVCoordinatesProvider<T> satellite, FieldAbsoluteDate<T> d, Frame f) { return law.getAttitude(satellite, d, f); }
        };
    }

    /** One close to noon or midnight, with the Sun mostly close to the plane of its orbit. */
    private Moving navigating() {
        Pair in = any(still);
        AbsoluteDate date = close(2000);
        PVCoordinates state = GnssAttitudeParity.orbit(r, date, GnssAttitudeParity.angle(r, 0.1, 1, 5, 16, 90), (r.nextInt(2) + 0.1 * (r.nextDouble() - 0.5)) * Math.PI).getPVCoordinates();
        if (in.orekit() != FramesFactory.getGCRF()) {
            PVCoordinates there = FramesFactory.getGCRF().getTransformTo(in.orekit(), date).transformPVCoordinates(state);
            state = new PVCoordinates(there.getPosition(), there.getVelocity(), r.nextInt(3) == 0 ? there.getAcceleration() : Vector3D.ZERO);
        }
        Orbit orbit = new org.orekit.orbits.CartesianOrbit(new TimeStampedPVCoordinates(date, state), in.orekit(), Constants.EIGEN5C_EARTH_MU);
        return new Moving(orbit, new Satellite(in.rust(), orbit, null), in);
    }

    private Both law(int depth) {
        if (r.nextInt(16) == 0 && !derivatives) return navigation();
        Pair own = own(false), inertial = own(true);
        switch (r.nextInt(depth > 0 ? 16 : 11)) {
            case 0: return new Both("the axes of a frame", () -> new FrameAlignedProvider(own.orekit()), Law.along(own.rust()));
            case 1: { Rotation q = rotation(); return new Both("a rotation from a frame", () -> new FrameAlignedProvider(q, own.orekit()), Law.along(q, own.rust())); }
            case 2: {
                AbsoluteDate start = close(1e4);
                var motion = new TimeStampedAngularCoordinates(start, rotation(), FrameTreeParity.vector(r, 1e-2), FrameTreeParity.vector(r, 1e-5));
                return new Both("a constant rate", () -> new FixedRate(new Attitude(own.orekit(), motion)), Law.turning(own.rust(), start, motion));
            }
            case 3, 4: return local(inertial, any(LOFType.values()), rotation());
            case 5: {
                BothMark body = mark();
                Vector3D sky = axis(), pointing = axis(), phasing = axis();
                return new Both("towards a body", () -> new CelestialBodyPointed(own.orekit(), body.orekit, sky, pointing, phasing), Law.celestial(own.rust(), body.rust, sky, pointing, phasing));
            }
            case 6: {
                Pair body = r.nextInt(5) == 0 ? any(still) : any(earth);
                double f = flattening();
                Vector3D a = axis(), b = axis();
                Following one = following(), two = following();
                BothMark sun = mark();
                return new Both("two axes along directions", () -> new AlignedAndConstrained(a, one.orekit, b, two.orekit, inertial.orekit(), sun.orekit, new OneAxisEllipsoid(6378137, f, body.orekit())),
                    Law.aligned(a, one.rust, b, two.rust, inertial.rust(), sun.rust, body.rust(), 6378137, f));
            }
            case 7, 8: {
                int samples = r.nextInt(1, 7);
                var filter = any(AngularDerivativesFilter.values());
                var rows = AttitudeParity.table(r, near.shiftedBy(uniform(-1500, -300)), samples + r.nextInt(30, 80));
                if (depth > 0 && r.nextInt(3) == 0 && !derivatives) {
                    Both base = law(depth - 1);
                    return new Both("a table with a builder", () -> { var builder = new Added(base.orekit.call()); return new TabulatedProvider(rows, samples, filter, rows.getFirst().getDate(), rows.getLast().getDate(), builder); },
                        Law.table(base.rust, rows, samples, filter));
                }
                if (r.nextBoolean()) return new Both("a table", () -> new TabulatedProvider(own.orekit(), rows, samples, filter), Law.table(own.rust(), rows, samples, filter));
                LOFType axes = any(LOFType.values());
                return new Both("a table for local axes", () -> new TabulatedLofOffset(inertial.orekit(), axes, rows, samples, filter), Law.table(inertial.rust(), axes, rows, samples, filter));
            }
            case 9: {
                Rotation axes = rotation();
                var inertia = new Inertia(new InertiaAxis(uniform(1, 10), axes.applyTo(Vector3D.PLUS_I)), new InertiaAxis(uniform(1, 10), axes.applyTo(Vector3D.PLUS_J)), new InertiaAxis(uniform(1, 10), axes.applyTo(Vector3D.PLUS_K)));
                AbsoluteDate start = close(1e3);
                // exactly about one axis Orekit never ends with derivatives (F488)
                Vector3D about = derivatives ? axis().add(new Vector3D(0.3, 0.2, 0.1)) : axis();
                var motion = new AngularCoordinates(rotation(), new Vector3D(uniform(0.001, 0.1), about), Vector3D.ZERO);
                return new Both("without torque", () -> new TorqueFree(new Attitude(start, own.orekit(), motion), inertia), Law.torqueFree(own.rust(), start, motion, inertia));
            }
            case 10, 11, 12: { BothGround g = ground(depth); return new Both(g.kind, g.orekit::call, Law.of(g.rust)); }
            case 13: {
                Both base = law(depth - 1);
                AbsoluteDate start = close(1e4);
                Vector3D any = axis();
                double rate = uniform(-0.1, 0.1);
                // about nothing, which fails
                Vector3D axis = rate > 0.09 ? Vector3D.ZERO : any;
                return new Both("spinning", () -> new SpinStabilized(base.orekit.call(), start, axis, rate), Law.spinning(base.rust, start, axis, rate));
            }
            case 14: {
                List<Both> laws = new ArrayList<>();
                List<AbsoluteDate> starts = new ArrayList<>();
                for (int i = r.nextInt(1, 5); i > 0; i--) { laws.add(law(depth - 1)); starts.add(!starts.isEmpty() && r.nextInt(4) == 0 ? any(starts) : close(1000)); }
                return new Both("one after the other", () -> {
                    List<BoundedAttitudeProvider> all = new ArrayList<>();
                    for (int i = 0; i < laws.size(); i++) all.add(BoundedAttitudeProvider.of(laws.get(i).orekit.call(), TimeInterval.of(starts.get(i), AbsoluteDate.FUTURE_INFINITY)));
                    return new AggregateBoundedAttitudeProvider(all);
                }, Law.joined(starts, laws.stream().map(Both::rust).toList()));
            }
            default: {
                Both base = law(depth - 1);
                if (r.nextBoolean()) return new Both("without rates", () -> AttitudeProviderModifier.getFrozenAttitudeProvider(base.orekit.call()), Law.frozen(base.rust));
                return new Both("a modifier", () -> { AttitudeProvider law = base.orekit.call(); return (AttitudeProviderModifier) () -> law; }, Law.modified(base.rust));
            }
        }
    }

    /** Adds a rotation to the attitude by another law. */
    record Added(AttitudeProvider base) implements AttitudeBuilder {
        @Override public Attitude build(Frame frame, PVCoordinatesProvider satellite, TimeStampedAngularCoordinates raw) {
            return new Attitude(raw.getDate(), frame, raw.addOffset(base.getAttitude(satellite, raw.getDate(), frame).getOrientation()));
        }
        @Override public <T extends org.hipparchus.CalculusFieldElement<T>> FieldAttitude<T> build(Frame frame, FieldPVCoordinatesProvider<T> satellite, TimeStampedFieldAngularCoordinates<T> raw) { throw new UnsupportedOperationException(); }
    }

    /** The same after a turn that grows with each question; it fails at the one with the number {@code last}, or for -1 at a date. */
    record Counting(Added next, int last, AbsoluteDate at, int[] asked) implements AttitudeBuilder {
        @Override public Attitude build(Frame frame, PVCoordinatesProvider satellite, TimeStampedAngularCoordinates raw) {
            if (++asked[0] == last || last < 0 && Math.abs(raw.getDate().durationFrom(at)) < 1e-9) throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.SIMPLE_MESSAGE, "asked too often");
            var turn = new AngularCoordinates(new Rotation(Vector3D.PLUS_K, 1e-8 * asked[0], RotationConvention.VECTOR_OPERATOR));
            return next.build(frame, satellite, raw.addOffset(turn));
        }
        @Override public <T extends org.hipparchus.CalculusFieldElement<T>> FieldAttitude<T> build(Frame frame, FieldPVCoordinatesProvider<T> satellite, TimeStampedFieldAngularCoordinates<T> raw) { throw new UnsupportedOperationException(); }
    }

    /** A transition of the user: it goes on with the first attitude. */
    static final class GoingOn extends AbstractFixedDurationTransitionModel<GoingOn> {
        GoingOn(double duration, PVCoordinatesProvider path) { super(duration, path); }
        @Override protected GoingOn create(double duration, PVCoordinatesProvider path) { return new GoingOn(duration, path); }
        @Override protected Attitude interpolate(Attitude start, Attitude end, PVCoordinatesProvider satellite, AbsoluteDate date, Frame frame) {
            return new Attitude(date, frame, start.withReferenceFrame(frame).getOrientation().shiftedBy(date.durationFrom(start.getDate())));
        }
        @Override protected <T extends org.hipparchus.CalculusFieldElement<T>> FieldAttitude<T> interpolate(FieldAttitude<T> start, FieldAttitude<T> end, FieldPVCoordinatesProvider<T> satellite, FieldAbsoluteDate<T> date, Frame frame) { throw new UnsupportedOperationException(); }
    }

    /** What happens at an event; the transition is null if one law replaces the other at once. */
    record Told(SpacecraftState state, Pair frame, int past, int future, double threshold, AttitudeTransitionModel model, Turning turning) { }

    /** Where the last transitions start and end. */
    private final List<AbsoluteDate> moments = new ArrayList<>();
    /** The dates that the attitudes have there, which can be rounded otherwise. */
    private final List<AbsoluteDate> turning = new ArrayList<>();

    /** Laws that follow each other, after some events that are not looked for, but told. */
    private Both following(Moving satellite) {
        List<Both> laws = new ArrayList<>();
        for (int i = r.nextInt(2, 5); i > 0; i--) laws.add(law(1));
        boolean forward = r.nextBoolean(), atOnce = r.nextInt(3) == 0;
        int first = r.nextInt(laws.size()), now = first;
        List<Told> told = new ArrayList<>();
        moments.clear();
        AbsoluteDate date = near.shiftedBy((forward ? -1 : 1) * uniform(500, 1000));
        for (int i = r.nextInt(1, 5); i > 0; i--) {
            Pair frame = satellite.in;
            SpacecraftState state;
            // the date is the one that the state has, which can be rounded
            try {
                state = switch (satellite.orekit) {
                    case Orbit o -> new SpacecraftState(o.shiftedBy(date.durationFrom(o.getDate())));
                    case AbsolutePVCoordinates s -> new SpacecraftState(s.shiftedBy(date.durationFrom(s.getDate())));
                    default -> new SpacecraftState(new AbsolutePVCoordinates(frame.orekit(), date, PVCoordinates.ZERO));
                };
            } catch (RuntimeException e) { if (!expected(e)) throw e; break; }
            int past = r.nextInt(8) == 0 ? r.nextInt(laws.size()) : now, future = r.nextInt(laws.size());
            double duration = Math.pow(10, uniform(0, 3)), threshold = r.nextInt(40) == 0 ? 100 : 1e-6;
            BothMark path = r.nextInt(4) == 0 ? passing() : null;
            var filter = r.nextInt(5) == 0 && !derivatives ? null : any(AngularDerivativesFilter.values());
            PVCoordinatesProvider seen = path == null ? null : path.orekit;
            AttitudeTransitionModel model = atOnce ? null : filter == null ? new GoingOn(duration, seen) : new TanyginTransitionModel(duration, filter).withPVCoordinatesProvider(seen);
            told.add(forward ? new Told(state, frame, past, future, threshold, model, atOnce ? null : new Turning(duration, filter, path == null ? null : path.rust))
                : new Told(state, frame, future, past, threshold, model, atOnce ? null : new Turning(duration, filter, path == null ? null : path.rust)));
            moments.add(state.getDate());
            if (!atOnce) moments.add(state.getDate().shiftedBy(forward ? duration : -duration));
            if (past == now) now = future;
            date = date.shiftedBy((forward ? 1 : -1) * (r.nextInt(4) == 0 ? 0.5 * duration : (atOnce ? 0 : duration) + uniform(0, 500)));
        }
        AbsoluteDate end = date;
        List<Happening> happenings = told.stream().map(t -> new Happening(t.state.getDate(), t.frame.rust(), t.past, t.future, t.threshold, t.turning)).toList();
        return new Both("laws that follow each other" + (atOnce ? " at once" : ""), () -> {
            List<AttitudeProvider> made = new ArrayList<>();
            for (Both law : laws) made.add(law.orekit.call());
            AbstractSwitching sequence = atOnce ? new AtOnce() : new Slowly();
            sequence.start(made.get(first));
            for (Told t : told) sequence.add(made.get(t.past), made.get(t.future), new DateDetector(t.state.getDate()).withThreshold(t.threshold).withHandler(new ContinueOnEvent()), t.model);
            List<EventDetector> switches = sequence.law().getEventDetectors().limit(told.size()).toList();
            try {
                for (int i = 0; i < told.size(); i++) {
                    SpacecraftState s = told.get(i).state;
                    if (i == 0) for (EventDetector d : switches) d.init(s, forward ? end.shiftedBy(1e4) : end.shiftedBy(-1e4));
                    // a change at once needs no attitude
                    if (!atOnce) s = s.withAttitude(sequence.law().getAttitude(near(satellite.orekit), s.getDate(), s.getFrame()));
                    if (!atOnce) turning.addAll(List.of(s.getDate(), s.getAttitude().getDate()));
                    switches.get(i).getHandler().eventOccurred(s, switches.get(i), true);
                }
            } catch (OrekitException | OrekitIllegalArgumentException e) { throw new org.hipparchus.exception.MathRuntimeException(e, org.hipparchus.exception.LocalizedCoreFormats.SIMPLE_MESSAGE, e.getMessage()); }
            return sequence.law();
        }, Law.following(laws.stream().map(Both::rust).toList(), first, forward, happenings));
    }

    /** The two kinds of sequences of Orekit. */
    interface AbstractSwitching { void start(AttitudeProvider law); void add(AttitudeProvider past, AttitudeProvider future, EventDetector event, AttitudeTransitionModel model); AttitudeProvider law(); }
    static final class Slowly implements AbstractSwitching {
        final AttitudesSequence law = new AttitudesSequence();
        public void start(AttitudeProvider first) { law.resetActiveProvider(first); }
        public void add(AttitudeProvider past, AttitudeProvider future, EventDetector event, AttitudeTransitionModel model) { law.addSwitchingCondition(past, future, event, true, false, model, null); }
        public AttitudeProvider law() { return law; }
    }
    static final class AtOnce implements AbstractSwitching {
        final AttitudesSwitcher law = new AttitudesSwitcher();
        public void start(AttitudeProvider first) { law.resetActiveProvider(first); }
        public void add(AttitudeProvider past, AttitudeProvider future, EventDetector event, AttitudeTransitionModel model) { law.addSwitchingCondition(past, future, event, true, false, null); }
        public AttitudeProvider law() { return law; }
    }

    /** A satellite on both sides. */
    record Moving(PVCoordinatesProvider orekit, Satellite rust, Pair in) { }

    /** Orekit is asked for a satellite at a date so far away that it would fill tables on the way there for hours. */
    static final class TooFar extends ManeuverParity.Endless { }

    /** The same satellite, unless a law looks for it at no date at all, where Orekit may not come back (F455), or too far away: one turn back can be millions of years for a satellite that hardly moves in a frame. */
    private PVCoordinatesProvider near(PVCoordinatesProvider satellite) {
        AbsoluteDate center = near;
        return new PVCoordinatesProvider() {
            void check(AbsoluteDate d) {
                double away = Math.abs(d.durationFrom(center));
                if (Double.isNaN(away)) throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.SIMPLE_MESSAGE, "a date that is not a number");
                if (away > 1e10) throw new TooFar();
            }
            @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate d, Frame f) { check(d); return satellite.getPVCoordinates(d, f); }
            @Override public Vector3D getPosition(AbsoluteDate d, Frame f) { check(d); return satellite.getPosition(d, f); }
            @Override public Vector3D getVelocity(AbsoluteDate d, Frame f) { check(d); return satellite.getVelocity(d, f); }
        };
    }

    private Moving satellite() {
        Pair in = r.nextInt(4) == 0 ? any(frames) : any(earth);
        switch (r.nextInt(12)) {
            case 0: return new Moving(new FrameAdapter(in.orekit()), new Satellite(in.rust(), null, null), in);
            case 1, 2, 3: {
                var state = new TimeStampedPVCoordinates(r.nextInt(3) == 0 ? near : close(3000), new Vector3D(uniform(6.5e6, 4e7), axis()), FrameTreeParity.vector(r, 1e4), r.nextInt(3) == 0 ? Vector3D.ZERO : FrameTreeParity.vector(r, 10));
                return new Moving(new AbsolutePVCoordinates(in.orekit(), state), new Satellite(in.rust(), null, state), in);
            }
            default:
                if (!in.orekit().isPseudoInertial()) in = any(still);
                Orbit orbit = FrameTreeParity.orbit(r, in.orekit(), close(3000));
                return new Moving(orbit, new Satellite(in.rust(), orbit, null), in);
        }
    }

    private static double[] target(GroundPointing law, String method, PVCoordinatesProvider satellite, AbsoluteDate date, Frame frame) {
        try {
            var asked = GroundPointing.class.getDeclaredMethod(method, PVCoordinatesProvider.class, AbsoluteDate.class, Frame.class);
            asked.setAccessible(true);
            Object got = asked.invoke(law, satellite, date, frame);
            return Arrays.copyOf(got instanceof PVCoordinates pv ? RustInterpolation.array(pv) : ((Vector3D) got).toArray(), 10);
        } catch (InvocationTargetException e) {
            if (e.getCause() instanceof RuntimeException cause) throw cause;
            throw new IllegalStateException(e);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    private static boolean expected(RuntimeException e) { return e instanceof OrekitException || e instanceof OrekitIllegalArgumentException || e instanceof org.hipparchus.exception.MathRuntimeException; }

    /** One law with a satellite and some questions; false after an error in Orekit. */
    private boolean compare(Both law, Moving satellite, int n) throws Exception {
        List<Question> questions = new ArrayList<>();
        List<Frame> asked = new ArrayList<>();
        boolean ground = law.rust.code()[0] == 5;
        if (!law.kind.startsWith("laws that follow") && !exact) moments.clear();
        for (int i = 0; i < n; i++) {
            Pair to = r.nextInt(3) == 0 ? any(still) : r.nextInt(3) == 0 ? any(earth) : any(frames);
            Wanted wanted = Wanted.values()[r.nextInt(ground && r.nextBoolean() ? 4 : 2)];
            if (ground && law.rust.code()[1] == 4 && i == n - 1) wanted = Wanted.YAW;
            boolean again = i > 0 && r.nextInt(4) == 0;
            // also exactly where a transition starts or ends
            questions.add(new Question(wanted, !moments.isEmpty() && r.nextInt(4) == 0 ? any(moments) : again ? questions.get(r.nextInt(i)).date() : close(r.nextInt(4) == 0 ? 1e5 : 1000), to.rust()));
            asked.add(to.orekit());
        }
        turning.clear();
        AttitudeProvider orekit = null;
        PVCoordinatesProvider seen = near(satellite.orekit);
        String error = "none", rustError = "none";
        List<Answer> answers = null;
        try { orekit = law.orekit.call(); } catch (OrekitException | OrekitIllegalArgumentException e) { error = e.getMessage(); }
        catch (org.hipparchus.exception.MathRuntimeException e) { error = e.getMessage(); }
        catch (TooFar e) { far++; return true; }
        // between both dates of a start
        if (!turning.isEmpty()) for (AbsoluteDate d : turning) for (Wanted w : List.of(Wanted.ROTATION, Wanted.ATTITUDE)) { questions.add(new Question(w, d, questions.getFirst().frame())); asked.add(asked.getFirst()); }
        n = questions.size();
        try { answers = RustFramedAttitudes.ask(tree, world.ephemeris, law.rust, satellite.rust, questions); } catch (IllegalArgumentException e) { rustError = e.getMessage(); }
        if (!error.equals("none")) refused++;
        refusals.add(new double[] {0}, new double[] {RustErrors.undated(error).equals(RustErrors.undated(rustError)) ? 0 : 1}, law.kind + ": Orekit says " + error + ", Rust " + rustError);
        if (orekit == null || answers == null) return true;
        Map<Integer, String> noted = RustErrors.noted(world.context(IERSConventions.IERS_2010, false));
        for (int i = 0; i < n; i++) {
            Question q = questions.get(i);
            Answer a = answers.get(i);
            Frame to = asked.get(i);
            if (satellite.orekit instanceof Orbit o && o.getFrame() == to) same++;
            double[] want = null;
            AbsoluteDate date = q.date();
            try {
                switch (q.wanted()) {
                    case ATTITUDE -> { Attitude it = orekit.getAttitude(seen, q.date(), to); want = AttitudeParity.values(it.getOrientation()); date = it.getDate(); }
                    case ROTATION -> { Rotation it = orekit.getAttitudeRotation(seen, q.date(), to); want = new double[] {it.getQ0(), it.getQ1(), it.getQ2(), it.getQ3(), 0, 0, 0, 0, 0, 0}; }
                    case TARGET -> want = target((GroundPointing) orekit, "getTargetPV", seen, q.date(), to);
                    case YAW -> want = new double[] {((YawCompensation) orekit).getYawAngle(seen, q.date(), to), 0, 0, 0, 0, 0, 0, 0, 0, 0};
                    case TARGET_POSITION -> want = target((GroundPointing) orekit, "getTargetPosition", seen, q.date(), to);
                }
            } catch (TooFar e) { far++; return !remembers; }
            catch (RuntimeException e) {
                if (!expected(e)) throw e;
                String other = a.values() == null ? RustErrors.difference(RustErrors.line(e), noted.get(i)) : null;
                texts.add(new double[] {0}, new double[] {other == null ? 0 : 1}, law.kind + ", " + q.wanted() + " at " + q.date() + " by " + satellite.orekit + ": " + other);
            }
            String what = q.wanted().name().toLowerCase().replace('_', ' ');
            counts.computeIfAbsent(what + " of " + law.kind, k -> new Count()).add(want, a.values(), q.date() + " in " + to + " by " + satellite.orekit.getClass().getSimpleName());
            if (want != null && q.wanted() == Wanted.ATTITUDE) dates.add(new double[] {date.getSeconds(), date.getAttoSeconds()}, new double[] {a.date().getSeconds(), a.date().getAttoSeconds()}, "date of " + law.kind);
            // frames that remember are then asked in Rust, but not in Orekit
            if (want == null && remembers) { skipped += n - 1 - i; return false; }
        }
        return true;
    }

    private boolean remembers;
    /** Whether a law is asked for the dates of {@link #moments} although no laws follow each other. */
    private boolean exact;
    boolean remembers() { return remembers; }
    /** Laws that were left when Orekit would have had to look too far away. */
    private int far;

    /** Frames of moving points as Orekit computes them itself, without the interpolation that remembers dates. */
    static List<Known> points(World world) throws Exception {
        List<Known> all = new ArrayList<>();
        for (Center[] c : PAIRS) for (Axes a : List.of(Axes.L1, Axes.L2, Axes.ROTATING)) {
            var p = FreeMotionParity.frame(c[0], a, c[1]);
            all.add(new Known(p.orekit(), tree -> tree.body(world.ephemeris, p.rust())));
        }
        return all;
    }

    private static void report(String name, Count c, String more) {
        failures += c.bad;
        System.out.printf("%-4s %-52s %,8d cases, %,9d values, %d differ, %,d with an error in both%s%s%n", c.bad == 0 ? "PASS" : "FAIL", name, c.cases, c.values, c.bad, c.neither, more, c.first.isEmpty() ? "" : "\n       first: " + c.first);
    }

    private void run(int n) throws Exception {
        java.nio.file.Path data = Setup.orekitData();
        GnssAttitudeParity.sun = CelestialBodyFactory.getSun();
        TimeScale tdb = TimeScalesFactory.getTDB();
        AbsoluteDate start = new AbsoluteDate(1995, 1, 1, tdb);
        // Orekit reads the ephemeris again for each new hundred days, so the dates come in clusters
        List<AbsoluteDate> centers = new ArrayList<>(List.of(AbsoluteDate.J2000_EPOCH, new AbsoluteDate(2016, 12, 31, 23, 59, 60.5, TimeScalesFactory.getUTC())));
        for (int i = 0; i < 4; i++) centers.add(start.shiftedBy(86400.0 * (400 + r.nextInt(12000))));
        // steering of navigation satellites looks one turn back, which takes decades if the frame moves away
        try (World made = new World(data, new AbsoluteDate(1990, 1, 1, tdb), new AbsoluteDate(2149, 12, 1, tdb))) {
            world = made;
            known = world.earth();
            List<Known> bodies = world.bodies();
            known.addAll(bodies);
            known.addAll(points(world));
            for (int k = 0; k < n; k++) try (RustFrameTree grown = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
                tree = grown;
                near = centers.get((int) ((long) k * centers.size() / n)).shiftedBy(r.nextInt(5) == 0 ? 0 : uniform(-1e6, 1e6));
                failing = near;
                remembers = grow(k % 4 == 0);
                // a law of its own for each satellite; frames that remember are asked for one law only, as Orekit keeps a memory for all laws, but Rust one for each
                for (int i = 0; i < (remembers ? 1 : 14); i++) {
                    Moving satellite = satellite();
                    if (!compare(r.nextInt(6) == 0 ? following(satellite) : law(2), satellite, 6)) break;
                }
                for (int i = 0; i < (remembers ? 0 : 6); i++) {
                    Both law = navigation();
                    compare(r.nextInt(5) != 0 ? law : new Both("a navigation satellite that spins", () -> new SpinStabilized(law.orekit.call(), near, Vector3D.PLUS_K, 0.01), Law.spinning(law.rust, near, Vector3D.PLUS_K, 0.01)), navigating(), 12);
                }
                // at the centre of the Earth there is no point below, which other laws seldom meet
                if (!remembers && k % 4 != 0) {
                    SplittableRandom usual = r;
                    r = Seeds.random(k);
                    Both law;
                    // one time in three two axes along directions in the frame of the ground itself, or any of the laws that look at the ground
                    long[] code;
                    do { law = law(1); code = law.rust.code(); } while (k % 4 == 1 ? !law.kind.equals("two axes along directions") || code[1] != code[2] : !law.kind.equals("two axes along directions") && code[0] != 5);
                    Pair in = any(still);
                    compare(law, new Moving(new FrameAdapter(FramesFactory.getGCRF()), new Satellite(RustFrameTree.GCRF, null, null), in), 4);
                    // exactly at noon or midnight a Galileo satellite that already turns has a yaw that is not a number, but Orekit gives an attitude
                    for (int i = 0; i < 4; i++) {
                        var model = new RustGnssAttitudes.Law(RustGnssAttitudes.Kind.GALILEO, GnssAttitudeParity.rate(r), 0);
                        AbsoluteDate noon = close(1000);
                        Orbit orbit = GnssAttitudeParity.orbit(r, noon, GnssAttitudeParity.angle(r, 0.01, 1), r.nextInt(2) * Math.PI);
                        moments.clear();
                        for (double t : new double[] {0, 0, 60, -60}) moments.add(noon.shiftedBy(t));
                        exact = true;
                        compare(new Both("a navigation satellite", () -> close(GnssAttitudeParity.provider(model, CelestialBodyFactory.getSun(), FramesFactory.getGCRF())), Law.navigation(RustFrameTree.GCRF, Mark.of(Center.SUN), model)),
                            new Moving(orbit, new Satellite(RustFrameTree.GCRF, orbit, null), in), 12);
                        exact = false;
                    }
                    r = usual;
                }
            }
        }
        counts.forEach((name, c) -> report(name, c, ""));
        report("dates of attitudes", dates, "");
        report("laws that cannot be made", refusals, ", " + refused + " are refused in Orekit");
        report("errors of attitudes", texts, ", " + RustErrors.compared());
        System.out.printf("INFO %,d questions in the frame of the satellite's orbit; %,d left out after an error, since frames that remember dates were not asked for them in Orekit; %d laws left where Orekit looks centuries away%n", same, skipped, far);
        for (String wanted : List.of("attitude", "rotation")) for (String kind : List.of("the axes of a frame", "a rotation from a frame", "a constant rate", "local axes", "towards a body", "two axes along directions", "a table", "a table for local axes",
            "without torque", "a point on the ground", "the center of a body", "straight down", "where an axis of a law looks", "yaw compensation", "yaw steering", "spinning", "one after the other", "a table with a builder", "a navigation satellite", "a navigation satellite that spins", "laws that follow each other", "laws that follow each other at once", "without rates", "a modifier")) {
            Count c = counts.get(wanted + " of " + kind);
            if (c == null || c.values == 0) { failures++; System.out.println("FAIL nothing compared: " + wanted + " of " + kind); }
        }
    }

    public static void main(String[] args) throws Throwable {
        new AttitudeFramesParity().run(args.length > 0 ? Integer.parseInt(args[0]) : 400);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
