package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.function.ToIntFunction;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.Attitude;
import org.orekit.bodies.*;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.rust.BodyFramesParity.Table;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustEarthFrames.Name;
import org.orekit.rust.RustFrameTree.Given;
import org.orekit.time.*;
import org.orekit.utils.*;

import static org.orekit.rust.BodyFramesParity.report;

/** Compares trees of frames with Orekit, bit for bit: known frames, random ones of the user below them, and the changes between any two. */
public final class FrameTreeParity {
    /** Counts yes and no answers and texts that differ. */
    static final class Answers {
        final String name;
        long cases, bad;
        String first = "";
        Answers(String name) { this.name = name; }
        void add(Object orekit, Object rust, Object where) {
            cases++;
            if (orekit.equals(rust)) return;
            String how = " " + where + " java=" + orekit + " rust=" + rust;
            if (bad++ == 0) first = how;
            if (System.getenv("SHOW") != null) System.out.println(how);
        }
        void report() { BodyFramesParity.report(name, cases, bad, first); }
    }

    /** One frame on both sides. */
    record Pair(Frame orekit, int rust) { }

    /** A frame that Orekit knows, and how to ask a tree for it. */
    record Known(Frame orekit, ToIntFunction<RustFrameTree> rust) {
        Pair in(RustFrameTree tree) { return new Pair(orekit, rust.applyAsInt(tree)); }
    }

    /** The data on the Rust side, and the frames of Orekit without interpolation. */
    static final class World implements AutoCloseable {
        final Map<String, RustContext> contexts = new HashMap<>();
        final Map<Frame, Frame> exact = new HashMap<>();
        final Map<Frame, EarthFramesParity.Exact> parts = new HashMap<>();
        final RustEphemeris ephemeris;
        final Path data;

        World(Path data, AbsoluteDate from, AbsoluteDate to) throws Exception {
            this.data = data;
            ephemeris = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), from, to);
            for (IERSConventions c : IERSConventions.values()) for (boolean tides : new boolean[] {false, true}) contexts.put(c + " " + tides, RustEarthFrames.context(data, c, tides));
        }

        RustContext context(IERSConventions c, boolean tides) { return contexts.get(c + " " + tides); }

        /** The same frame, with all those above it, without interpolation and without a memory of tides. */
        Frame exact(Frame f, EarthFramesParity.Exact parts) { return exact(f, parts, exact); }

        static Frame exact(Frame f, EarthFramesParity.Exact parts, Map<Frame, Frame> exact) {
            if (f.getParent() == null) return f;
            Frame done = exact.get(f);
            if (done == null) {
                Frame parent = exact(f.getParent(), parts, exact);
                TransformProvider p = parts.provider(f);
                exact.put(f, done = p == f.getTransformProvider() && parent == f.getParent() ? f : like(f, parent, p));
            }
            return done;
        }

        /** Of the same class, by which Orekit tells frames apart. */
        private static Frame like(Frame f, Frame parent, TransformProvider p) {
            if (f instanceof FactoryManagedFrame made) return new FactoryManagedFrame(parent, p, f.isPseudoInertial(), made.getFactoryKey());
            if (!(f instanceof VersionedITRF itrf)) return new Frame(parent, p, f.getName(), f.isPseudoInertial());
            try {
                Object[] parts = new Object[2];
                for (int i = 0; i < 2; i++) {
                    var field = p.getClass().getDeclaredField(i == 0 ? "rawProvider" : "tt");
                    field.setAccessible(true);
                    parts[i] = field.get(p);
                }
                var maker = VersionedITRF.class.getDeclaredConstructors()[0];
                maker.setAccessible(true);
                return (Frame) maker.newInstance(parent, itrf.getITRFVersion(), parts[0], f.getName(), parts[1]);
            } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
        }

        /** Every frame of the Earth that Orekit offers. */
        List<Known> earth() throws Exception {
            List<Known> all = new ArrayList<>(List.of(new Known(FramesFactory.getGCRF(), tree -> RustFrameTree.GCRF)));
            var bare = new EarthFramesParity.Exact(IERSConventions.IERS_1996, false, FramesFactory.getEOPHistory(IERSConventions.IERS_1996, true));
            // one for all conventions
            Frame veis = exact(FramesFactory.getVeis1950(), bare);
            for (IERSConventions c : IERSConventions.values()) for (boolean tides : new boolean[] {false, true}) {
                var parts = new EarthFramesParity.Exact(c, tides, FramesFactory.getEOPHistory(c, !tides));
                Map<Integer, Frame> frames = EarthFramesParity.corrected(c, !tides);
                for (ITRFVersion v : ITRFVersion.values()) frames.put(v.getYear(), FramesFactory.getITRF(v, c, !tides));
                // Orekit has one of these only, but the tree one for each
                frames.put(Name.PZ90_11.ordinal(), new Frame(frames.get(2008), frames.get(Name.PZ90_11.ordinal()).getTransformProvider(), "PZ90.11"));
                for (var f : frames.entrySet()) all.add(new Known(exact(f.getValue(), parts), tree -> tree.earth(context(c, tides), f.getKey())));
                all.add(new Known(veis, tree -> tree.earth(context(c, tides), Name.VEIS_1950.ordinal())));
            }
            for (var f : EarthFramesParity.uncorrected(IERSConventions.IERS_1996).entrySet()) all.add(new Known(exact(f.getValue(), bare), tree -> tree.uncorrected(IERSConventions.IERS_1996, f.getKey())));
            all.add(new Known(exact(FramesFactory.getTEME(), bare), RustFrameTree::teme));
            return all;
        }

        /** Every frame of the bodies. */
        List<Known> bodies() {
            List<Known> all = new ArrayList<>();
            for (Center c : Center.values()) for (Axes a : List.of(Axes.ICRF, Axes.EQUATOR, Axes.FIXED)) {
                BodyFrame f = new BodyFrame(c, a);
                all.add(new Known(BodyFramesParity.frame(f), tree -> tree.body(ephemeris, f)));
            }
            CelestialBody sun = BodyFramesParity.body(Center.SUN), earth = BodyFramesParity.body(Center.EARTH), moon = BodyFramesParity.body(Center.MOON);
            all.add(new Known(new CR3BPRotatingFrame(0.1, sun, earth), tree -> tree.body(ephemeris, new BodyFrame(Center.SUN, Axes.ROTATING, Center.EARTH, 0.1, new double[5]))));
            all.add(new Known(new CR3BPRotatingFrame(0.01, earth, moon), tree -> tree.body(ephemeris, new BodyFrame(Center.EARTH, Axes.ROTATING, Center.MOON, 0.01, new double[5]))));
            return all;
        }

        @Override public void close() { contexts.values().forEach(RustContext::close); ephemeris.close(); }
    }

    static Vector3D vector(SplittableRandom r, double size) {
        return switch (r.nextInt(8)) {
            case 0 -> Vector3D.ZERO;
            case 1 -> new Vector3D(0, size * r.nextDouble(), -0.0);
            default -> new Vector3D(size * (r.nextDouble() - 0.5), size * (r.nextDouble() - 0.5), size * (r.nextDouble() - 0.5));
        };
    }

    static Rotation rotation(SplittableRandom r) {
        return switch (r.nextInt(6)) {
            case 0 -> Rotation.IDENTITY;
            case 1 -> new Rotation(Vector3D.PLUS_K, 7 * r.nextDouble(), RotationConvention.FRAME_TRANSFORM);
            default -> new Rotation(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, true);
        };
    }

    static Transform change(SplittableRandom r) {
        double size = Math.pow(10, 9 * r.nextDouble());
        AbsoluteDate any = AbsoluteDate.ARBITRARY_EPOCH;
        Transform moved = new Transform(any, new PVCoordinates(vector(r, size), vector(r, size * 1e-3), vector(r, size * 1e-6)));
        Transform turned = new Transform(any, new AngularCoordinates(rotation(r), vector(r, 1e-2), vector(r, 1e-6)));
        return switch (r.nextInt(12)) { case 0 -> Transform.IDENTITY; case 1 -> moved; case 2 -> turned; default -> new Transform(any, moved, turned); };
    }

    /** The same with the date that a provider is asked for, by which Orekit interpolates. */
    static Transform dated(AbsoluteDate date, Transform t) { return new Transform(date, t.getCartesian(), t.getAngular()); }

    /** Goes on from a date with constant accelerations; the three kinds of changes may have nothing to do with each other. */
    static TransformProvider coasting(AbsoluteDate from, Transform... changes) {
        return new TransformProvider() {
            @Override public Transform getTransform(AbsoluteDate d) { return dated(d, changes[0].shiftedBy(d.durationFrom(from))); }
            @Override public KinematicTransform getKinematicTransform(AbsoluteDate d) { return changes.length < 3 ? TransformProvider.super.getKinematicTransform(d) : changes[1].shiftedBy(d.durationFrom(from)); }
            @Override public StaticTransform getStaticTransform(AbsoluteDate d) { return changes.length < 3 ? TransformProvider.super.getStaticTransform(d) : changes[2].shiftedBy(d.durationFrom(from)).toStaticTransform(); }
            private <T extends CalculusFieldElement<T>> FieldTransform<T> shifted(int detail, FieldAbsoluteDate<T> d) {
                FieldTransform<T> t = new FieldTransform<>(d.getField(), changes[detail]).shiftedBy(d.durationFrom(from));
                return FieldTransformParity.change(d, t.getCartesian(), t.getAngular());
            }
            @Override public <T extends CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> d) { return shifted(0, d); }
            @Override public <T extends CalculusFieldElement<T>> FieldKinematicTransform<T> getKinematicTransform(FieldAbsoluteDate<T> d) { return changes.length < 3 ? TransformProvider.super.getKinematicTransform(d) : shifted(1, d); }
            @Override public <T extends CalculusFieldElement<T>> FieldStaticTransform<T> getStaticTransform(FieldAbsoluteDate<T> d) { return changes.length < 3 ? TransformProvider.super.getStaticTransform(d) : shifted(2, d).toStaticTransform(); }
        };
    }

    /** How a frame is to hang: fixed if there is no date. */
    record Way(AbsoluteDate from, Transform... changes) {
        static Way random(SplittableRandom r, AbsoluteDate near) {
            Transform change = change(r);
            if (r.nextInt(2) == 0) return new Way(null, change);
            AbsoluteDate from = near.shiftedBy(1e5 * (r.nextDouble() - 0.5));
            return r.nextInt(3) == 0 ? new Way(from, change, change(r), change(r)) : new Way(from, change);
        }
        TransformProvider provider() { return from == null ? new FixedTransformProvider(changes[0]) : coasting(from, changes); }
    }

    /** Hangs a random frame below another one on both sides. */
    static Pair hang(SplittableRandom r, RustFrameTree tree, Pair parent, AbsoluteDate near, String name) {
        boolean inertial = r.nextBoolean();
        Way way = Way.random(r, near);
        if (way.from == null) return new Pair(new UpdatableFrame(parent.orekit, way.changes[0], name, inertial), tree.fixed(parent.rust, way.changes[0], name, inertial));
        return new Pair(new Frame(parent.orekit, way.provider(), name, inertial), tree.moving(parent.rust, way.from, name, inertial, way.changes));
    }

    /** Frames that hang nowhere yet, on both sides. */
    record Waiting(OrphanFrame orekit, int rust) { }

    /** Trees that change between the questions: other transforms, frozen frames, orphans, and frames with a memory of the changes to their peer. */
    static void changing(SplittableRandom r, World world, List<Known> known, List<AbsoluteDate> dates, Table[] tables, Answers answers) {
        List<Frame> peers = new ArrayList<>();
        try (RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            List<Pair> frames = new ArrayList<>(List.of(known.get(0).in(tree)));
            List<Waiting> orphans = new ArrayList<>();
            for (int i = 0; i < 40; i++) {
                Pair a = frames.get(r.nextInt(frames.size())), b = frames.get(r.nextInt(frames.size())), c = frames.get(r.nextInt(frames.size()));
                AbsoluteDate date = dates.get(r.nextInt(dates.size()));
                String name = "frame " + i;
                switch (r.nextInt(10)) {
                    case 0, 1, 2 -> frames.add(r.nextInt(4) == 0 ? known.get(r.nextInt(known.size())).in(tree) : hang(r, tree, r.nextBoolean() ? frames.get(frames.size() - 1) : a, date, name));
                    case 3 -> frames.add(new Pair(a.orekit.getFrozenFrame(b.orekit, date, name), tree.frozen(a.rust, b.rust, date, name)));
                    case 4, 5 -> {
                        for (Pair p : frames) if (p.orekit instanceof UpdatableFrame u && r.nextInt(3) == 0) {
                            Transform change = change(r);
                            answers.add(error(() -> u.updateTransform(b.orekit, c.orekit, change, date)), error(() -> tree.update(p.rust, b.rust, c.rust, change, date)), "update of " + u);
                        }
                    }
                    case 6 -> {
                        int size = r.nextInt(4);
                        boolean none = r.nextInt(5) == 0;
                        a.orekit.setPeerCaching(none ? null : b.orekit, size);
                        peers.add(a.orekit);
                        int peer = tree.peer(a.rust, none ? -1 : b.rust, size);
                        answers.add(a.orekit.getPeer() == null ? "none" : a.orekit.getPeer().getName(), peer < 0 ? "none" : tree.about(peer).name(), "peer");
                        for (int k = 0; k < 6; k++) compare(tables, tree, a, r.nextInt(4) == 0 ? c : b, some(r, dates, 1));
                    }
                    default -> {
                        if (orphans.size() < 2 || r.nextInt(3) == 0) orphans.add(new Waiting(new OrphanFrame(name), tree.orphan(name)));
                        Waiting child = orphans.get(r.nextInt(orphans.size())), parent = orphans.get(r.nextInt(orphans.size()));
                        Way way = Way.random(r, date);
                        boolean inertial = r.nextBoolean();
                        if (r.nextInt(3) == 0) answers.add(error(() -> child.orekit.attachTo(a.orekit, way.provider(), inertial)), error(() -> tree.adopt(a.rust, true, child.rust, way.from, inertial, way.changes)), "attach");
                        else answers.add(error(() -> parent.orekit.addChild(child.orekit, way.provider(), inertial)), error(() -> tree.adopt(parent.rust, false, child.rust, way.from, inertial, way.changes)), "add a child");
                        for (Waiting w : orphans) {
                            String error = error(w.orekit::getFrame);
                            answers.add(error, error(() -> tree.frameOf(w.rust)), "frame of an orphan");
                            if (!error.equals("none") || frames.stream().anyMatch(p -> p.orekit == w.orekit.getFrame())) continue;
                            frames.add(new Pair(w.orekit.getFrame(), tree.frameOf(w.rust)));
                        }
                    }
                }
                // often the same change again, because some are kept
                Pair from = frames.get(r.nextInt(frames.size())), to = frames.get(r.nextInt(frames.size()));
                compare(tables, tree, from, to, some(r, dates, 2));
                if (a.orekit.getPeer() == b.orekit) compare(tables, tree, a, b, some(r, dates, 3));
            }
            places(answers, r, tree, frames);
        } finally { for (Frame f : peers) f.setPeerCaching(null, 0); }
    }

    /** Something that Orekit may refuse; Rust then gives no numbers. */
    static double[] tried(Callable<double[]> orekit, double[] rust) {
        if (broken) { skipped++; return rust; }
        try { return orekit.call(); } catch (OrekitException | OrekitIllegalArgumentException | org.hipparchus.exception.MathRuntimeException e) {
            broken = remembers;
            double[] out = new double[rust.length];
            // any missing number is right
            for (double x : rust) if (Double.isNaN(x)) { refused++; return rust; }
            Arrays.fill(out, Double.NaN);
            return out;
        } catch (Exception e) { throw new IllegalStateException(e); }
    }
    static int refused, skipped, asides;
    /** Whether results depend on what was asked for before. An exception then ends the comparison of the tree: Orekit does not ask the frames beyond, but Rust does. */
    static boolean remembers, broken;

    static Orbit orbit(SplittableRandom r, Frame frame, AbsoluteDate date) {
        double mu = Constants.EIGEN5C_EARTH_MU, e = r.nextInt(6) == 0 ? 1.2 : 0.7 * r.nextDouble(), a = (e > 1 ? -1 : 1) * 7e6 * (1 + 5 * r.nextDouble());
        OrbitParamsType type = e > 1 ? r.nextBoolean() ? OrbitParamsType.CARTESIAN : OrbitParamsType.KEPLERIAN : OrbitParamsType.values()[r.nextInt(4)];
        PositionAngleType angle = PositionAngleType.values()[r.nextInt(3)];
        Orbit o = new KeplerianOrbit(a, e, 0.01 + 3 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), r.nextDouble() - 0.5, PositionAngleType.TRUE, frame, date, mu);
        PVCoordinates pv = o.getPVCoordinates();
        // now and then other forces act
        if (r.nextInt(2) == 0) pv = new PVCoordinates(pv.getPosition(), pv.getVelocity(), pv.getAcceleration().add(vector(r, 1e-2)));
        return switch (type) {
            case CARTESIAN -> new CartesianOrbit(pv, frame, date, mu);
            case KEPLERIAN -> new KeplerianOrbit(pv, frame, date, mu).withCachedPositionAngleType(angle);
            case CIRCULAR -> new CircularOrbit(pv, frame, date, mu).withCachedPositionAngleType(angle);
            case EQUINOCTIAL -> new EquinoctialOrbit(pv, frame, date, mu).withCachedPositionAngleType(angle);
        };
    }

    /** With no derivatives of its own, as the one that {@code LocalOrbitalFrame} makes. */
    static ExtendedPositionProvider extended(PVCoordinatesProvider p) {
        return new ExtendedPositionProvider() {
            @Override public Vector3D getPosition(AbsoluteDate date, Frame frame) { return p.getPosition(date, frame); }
            @Override public Vector3D getVelocity(AbsoluteDate date, Frame frame) { return p.getVelocity(date, frame); }
            @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate date, Frame frame) { return p.getPVCoordinates(date, frame); }
            @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getPosition(FieldAbsoluteDate<T> date, Frame frame) { throw new UnsupportedOperationException(); }
        };
    }

    /** What the trees with moving things are compared in. */
    record Moving(Table[] changes, Table[] given, Table looks, Table orbits, Answers answers, List<TLE> tles, RustTles[] rust) { }

    /** Trees with stations, satellites, pairs of bodies, and frames that are interpolated, each of which others can hang below. */
    static void moving(SplittableRandom r, World world, List<Known> known, boolean bodies, List<AbsoluteDate> dates, Moving out) {
        try (RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            List<Pair> frames = new ArrayList<>(List.of(known.get(0).in(tree)));
            List<Pair> stations = new ArrayList<>();
            remembers = broken = false;
            Pair teme = known.stream().filter(k -> k.orekit.getName().equals("TEME")).findFirst().orElseThrow().in(tree);
            List<Known> mods = known.stream().filter(k -> k.orekit.getName().startsWith("MOD")).toList();
            for (int i = 0; i < 12; i++) {
                Pair parent = r.nextInt(4) == 0 ? known.get(r.nextInt(known.size())).in(tree) : r.nextBoolean() ? frames.get(frames.size() - 1) : frames.get(r.nextInt(frames.size()));
                Pair other = r.nextBoolean() ? known.get(r.nextInt(known.size())).in(tree) : frames.get(r.nextInt(frames.size()));
                String name = "frame " + i;
                boolean inertial = r.nextBoolean();
                LOFType lof = LOFType.values()[r.nextInt(LOFType.values().length)];
                switch (r.nextInt(bodies ? 10 : 9)) {
                    case 0, 1 -> {
                        double radius = r.nextInt(3) == 0 ? 1737400 : 6378137, flattening = r.nextInt(3) == 0 ? 0 : 1 / 298.257;
                        GeodeticPoint point = new GeodeticPoint(3.1 * (r.nextDouble() - 0.5), 6.2 * (r.nextDouble() - 0.5), 1e4 * r.nextDouble());
                        frames.add(new Pair(new TopocentricFrame(new OneAxisEllipsoid(radius, flattening, parent.orekit), point, name), tree.station(parent.rust, radius, flattening, point, name)));
                        stations.add(frames.get(frames.size() - 1));
                    }
                    case 2, 3 -> {
                        if (!other.orekit.isPseudoInertial()) other = frames.get(0);
                        Orbit orbit = orbit(r, other.orekit, dates.get(0));
                        if (r.nextInt(2) == 0) frames.add(new Pair(new ExtendedPositionProviderAdapter(parent.orekit, extended(orbit), name), tree.atOrbit(parent.rust, null, other.rust, orbit, name)));
                        else frames.add(new Pair(new LocalOrbitalFrame(parent.orekit, lof, orbit, name), tree.atOrbit(parent.rust, lof, other.rust, orbit, name)));
                    }
                    case 4 -> {
                        int k = r.nextInt(out.tles.size());
                        PVCoordinatesProvider satellite = TLEPropagator.selectExtrapolator(out.tles.get(k), teme.orekit);
                        if (r.nextInt(3) == 0) frames.add(new Pair(new ExtendedPositionProviderAdapter(parent.orekit, extended(satellite), name), tree.atTle(parent.rust, null, teme.rust, out.rust[k], name)));
                        else frames.add(new Pair(new LocalOrbitalFrame(parent.orekit, lof, satellite, name), tree.atTle(parent.rust, lof, teme.rust, out.rust[k], name)));
                    }
                    case 5 -> {
                        var origin = new FrameAdapter(other.orekit);
                        if (other.orekit != parent.orekit && r.nextBoolean()) frames.add(new Pair(new LocalOrbitalFrame(parent.orekit, lof, origin, name), tree.atOrigin(parent.rust, lof, other.rust, name)));
                        else frames.add(new Pair(new ExtendedPositionProviderAdapter(parent.orekit, origin, name), tree.atOrigin(parent.rust, null, other.rust, name)));
                    }
                    case 6 -> frames.add(new Pair(new Frame(parent.orekit, new AngularTransformProvider(parent.orekit, other.orekit), name, inertial), tree.turned(parent.rust, other.rust, name, inertial)));
                    case 7 -> {
                        if (other.orekit.getParent() == null) break;
                        TransformProvider raw = other.orekit.getTransformProvider();
                        if (r.nextInt(3) == 0) {
                            // MOD is where the three kinds of changes differ, in the last bits
                            Pair of = r.nextBoolean() ? other : mods.get(r.nextInt(mods.size())).in(tree);
                            frames.add(new Pair(new Frame(parent.orekit, of.orekit.getTransformProvider(), name, inertial), tree.like(parent.rust, of.rust, name, inertial)));
                            break;
                        }
                        // transforms of these do not have the date that was asked for, so that Orekit cannot interpolate them, or only with rounded dates
                        if (raw instanceof FixedTransformProvider || raw instanceof ShiftingTransformProvider || other.orekit instanceof UpdatableFrame) { asides++; break; }
                        remembers = true;
                        // Orekit throws away one of several slots by the milliseconds in which they were made, see MovingFramesParity
                        int points = 2 + r.nextInt(5), slots = r.nextBoolean() ? 1 : 100;
                        int[] conditions = {1 + r.nextInt(3), 1 + r.nextInt(points > 5 ? 2 : 3)};
                        double step = Math.pow(10, 1 + 3 * r.nextDouble()), span = step * (points + 1 + r.nextInt(20)), gap = step * (1 + r.nextInt(100));
                        var c = CartesianDerivativesFilter.getFilter(conditions[0] - 1);
                        var a = AngularDerivativesFilter.getFilter(conditions[1] - 1);
                        boolean shifting = r.nextBoolean();
                        frames.add(new Pair(new Frame(parent.orekit, shifting ? new ShiftingTransformProvider(raw, c, a, points, step, slots, span, gap) : new InterpolatingTransformProvider(raw, c, a, points, step, slots, span, gap), name, inertial),
                            tree.interpolated(parent.rust, other.rust, shifting, points, conditions, new double[] {step, slots, span, gap}, name, inertial)));
                    }
                    case 8 -> frames.add(hang(r, tree, parent, dates.get(0), name));
                    default -> {
                        remembers = true;
                        Center[][] pairs = {{Center.SUN, Center.EARTH}, {Center.EARTH, Center.MOON}, {Center.SUN, Center.JUPITER}, {Center.EARTH_MOON, Center.MOON}};
                        Center[] p = pairs[r.nextInt(pairs.length)];
                        CelestialBody one = BodyFramesParity.body(p[0]), two = BodyFramesParity.body(p[1]);
                        frames.add(switch (r.nextInt(3)) {
                            case 0 -> new Pair(new L1Frame(one, two), tree.lagrange(world.ephemeris, new BodyFrame(p[0], Axes.L1, p[1], Double.NaN, new double[5])));
                            case 1 -> new Pair(new L2Frame(one, two), tree.lagrange(world.ephemeris, new BodyFrame(p[0], Axes.L2, p[1], Double.NaN, new double[5])));
                            default -> new Pair(new TwoBodiesBaryFrame(one, two), tree.barycenter(world.ephemeris, p[0], p[1]));
                        });
                    }
                }
            }
            for (int i = 0; i < 10; i++) {
                Pair from = i < 4 ? frames.get(frames.size() - 1 - i) : frames.get(r.nextInt(frames.size())), to = r.nextInt(3) == 0 ? known.get(r.nextInt(known.size())).in(tree) : frames.get(r.nextInt(frames.size()));
                compare(out.changes, tree, from, to, some(r, dates, 3));
                given(r, tree, from, to, some(r, dates, 2), out);
                if (stations.isEmpty()) continue;
                Pair station = stations.get(r.nextInt(stations.size()));
                TopocentricFrame seen = (TopocentricFrame) station.orekit;
                List<TimeStampedPVCoordinates> states = some(r, dates, 2).stream().map(d -> new TimeStampedPVCoordinates(d, vector(r, 1e8), vector(r, 1e4))).toList();
                double[][] looks = tree.looks(station.rust, from.rust, states);
                for (int k = 0; k < looks.length; k++) {
                    TimeStampedPVCoordinates s = states.get(k);
                    add(out.looks, s.getDate(), () -> {
                        TrackingCoordinates t = seen.getTrackingCoordinates(s.getPosition(), from.orekit, s.getDate());
                        return new double[] {t.getAzimuth(), t.getElevation(), t.getRange(), seen.getRangeRate(s, from.orekit, s.getDate())};
                    }, looks[k]);
                }
            }
            List<Pair> inertial = new ArrayList<>(frames.stream().filter(p -> p.orekit.isPseudoInertial()).toList());
            for (int i = 0; i < 12; i++) { Pair p = known.get(r.nextInt(known.size())).in(tree); if (p.orekit.isPseudoInertial()) inertial.add(p); }
            for (int i = 0; i < 8; i++) inFrame(r, tree, inertial.get(r.nextInt(inertial.size())), inertial.get(r.nextInt(inertial.size())), dates, out);
            places(out.answers, r, tree, frames);
        }
    }

    static void add(Table t, AbsoluteDate date, Callable<double[]> orekit, double[] rust) {
        t.dates().add(date);
        t.orekit().add(tried(orekit, rust));
        t.rust().add(rust);
    }

    static double[] numbers(double[] parts) { return Arrays.copyOf(parts, 10); }

    /** Positions, motions, attitudes and orbits that are given in one frame, in another. */
    static void given(SplittableRandom r, RustFrameTree tree, Pair from, Pair to, List<AbsoluteDate> dates, Moving out) {
        List<PVCoordinates> places = new ArrayList<>();
        List<AngularCoordinates> turns = new ArrayList<>();
        for (AbsoluteDate d : dates) {
            places.add(new PVCoordinates(vector(r, 1e8), vector(r, 1e4), vector(r, 10)));
            turns.add(new AngularCoordinates(rotation(r), vector(r, 1e-2), vector(r, 1e-4)));
        }
        for (Given what : Given.values()) {
            double[][] in = new double[dates.size()][];
            for (int i = 0; i < in.length; i++) in[i] = what == Given.ATTITUDE ? RustInterpolation.array(turns.get(i)) : RustInterpolation.array(places.get(i));
            double[][] rust = tree.states(what, from.rust, to.rust, dates, in);
            for (int i = 0; i < in.length; i++) {
                var state = new AbsolutePVCoordinates(from.orekit, dates.get(i), places.get(i));
                AngularCoordinates turn = turns.get(i);
                add(out.given[what.ordinal()], dates.get(i), () -> switch (what) {
                    case POSITION -> numbers(state.getPosition(to.orekit).toArray());
                    case VELOCITY -> {
                        PVCoordinates given = state.getPVCoordinates(), pv = from.orekit == to.orekit ? given : from.orekit.getKinematicTransformTo(to.orekit, state.getDate()).transformOnlyPV(given);
                        yield numbers(RustInterpolation.array(new PVCoordinates(pv.getPosition(), pv.getVelocity())));
                    }
                    case ACCELERATION -> numbers(RustInterpolation.array(state.getPVCoordinates(to.orekit)));
                    case ATTITUDE -> RustInterpolation.array(new Attitude(state.getDate(), from.orekit, turn).withReferenceFrame(to.orekit).getOrientation());
                }, rust[i]);
            }
        }
        if (from.orekit.isPseudoInertial()) inFrame(r, tree, from, to, dates, out);
    }

    static void inFrame(SplittableRandom r, RustFrameTree tree, Pair from, Pair to, List<AbsoluteDate> dates, Moving out) {
        Orbit orbit = orbit(r, from.orekit, dates.get(0));
        if (!to.orekit.isPseudoInertial()) {
            // where there is no transform either, Orekit complains about that first, and it computes the transform before it looks at the frame
            if (remembers) return;
            String rust = error(() -> tree.orbit(from.rust, to.rust, orbit));
            String orekit;
            try {
                orekit = error(() -> orbit.inFrame(to.orekit));
                if (!error(() -> from.orekit.getTransformTo(to.orekit, orbit.getDate())).equals("none")) orekit = null;
            } catch (org.hipparchus.exception.MathRuntimeException e) { orekit = null; }
            if (orekit == null) out.answers.add(false, rust.equals("none"), "orbit in " + to.orekit); else out.answers.add(orekit, rust, "orbit in " + to.orekit);
            return;
        }
        double[] rust;
        try { rust = numbers(tree.orbit(from.rust, to.rust, orbit)); } catch (IllegalArgumentException e) { rust = new double[21]; Arrays.fill(rust, Double.NaN); }
        add(out.orbits, orbit.getDate(), () -> numbers(RustInterpolation.Row.of(orbit.inFrame(to.orekit))), rust);
    }

    static double[] numbers(RustInterpolation.Row o) {
        double[] out = Arrays.copyOf(o.values(), 21);
        System.arraycopy(o.rates(), 0, out, 6, 6);
        System.arraycopy(RustInterpolation.array(o.place()), 0, out, 12, 9);
        return out;
    }

    /** The frames that Orekit offers, which are interpolated, made from the exact ones in a tree. */
    static void ready(SplittableRandom r, World world, List<AbsoluteDate> dates) {
        double day = Constants.JULIAN_DAY;
        Table[] tables = MovingFramesParity.tables();
        for (IERSConventions c : IERSConventions.values()) try (RustFrameTree tree = new RustFrameTree(world.context(c, false))) {
            // others than those of FramesFactory, which have been asked for something already
            Frames fresh = Frames.of(DataContext.getDefault().getTimeScales(), () -> null);
            RustContext data = world.context(c, false);
            List<Pair> all = new ArrayList<>(List.of(new Pair(fresh.getGCRF(), RustFrameTree.GCRF)));
            int[] conditions = {3, 1};
            double[] hourly = {day / 24, 100, Constants.JULIAN_YEAR, 30 * day}, rarely = {day / 8, 100, Constants.JULIAN_YEAR, 30 * day};
            int cirf = tree.interpolated(RustFrameTree.GCRF, tree.earth(data, Name.CIRF.ordinal()), true, 6, conditions, hourly, "CIRF", true);
            int tirf = tree.like(cirf, tree.earth(data, Name.TIRF.ordinal()), "TIRF", false);
            all.add(new Pair(fresh.getCIRF(c, true), cirf));
            all.add(new Pair(fresh.getTIRF(c, true), tirf));
            for (ITRFVersion v : List.of(ITRFVersion.ITRF_2020, ITRFVersion.ITRF_2008)) all.add(new Pair(fresh.getITRF(v, c, true), tree.like(tirf, tree.earth(data, v.getYear()), "ITRF", false)));
            int mod = tree.earth(data, Name.MOD.ordinal());
            int tod = tree.interpolated(mod, tree.earth(data, Name.TOD.ordinal()), true, 6, conditions, hourly, "TOD", true);
            int gtod = tree.interpolated(tod, tree.earth(data, Name.GTOD.ordinal()), true, 6, conditions, hourly, "GTOD", false);
            all.add(new Pair(fresh.getMOD(c), mod));
            all.add(new Pair(fresh.getTOD(c, true), tod));
            all.add(new Pair(fresh.getGTOD(c, true), gtod));
            if (c == IERSConventions.IERS_1996) {
                int above = tree.about(tree.about(tree.teme()).parent()).parent(), bare = tree.interpolated(above, tree.uncorrected(c, Name.TOD.ordinal()), true, 6, conditions, rarely, "TOD", true);
                all.add(new Pair(fresh.getTEME(), tree.interpolated(bare, tree.teme(), true, 6, conditions, rarely, "TEME", true)));
            }
            for (int i = 0; i < 40; i++) compare(tables, tree, all.get(r.nextInt(all.size())), all.get(r.nextInt(all.size())), some(r, dates, 4));
        }
        MovingFramesParity.compare(tables, "ready-made frames");
    }

    static void compare(Table[] tables, RustFrameTree tree, Pair from, Pair to, List<AbsoluteDate> dates) { compare(tables, d -> tree.transforms(d, from.rust, to.rust, dates), from, to, dates); }

    static void compare(Table[] tables, java.util.function.Function<Detail, double[][]> port, Pair from, Pair to, List<AbsoluteDate> dates) {
        for (Detail d : Detail.values()) {
            Table t = tables[d.ordinal()];
            t.dates().addAll(dates);
            double[][] rust = port.apply(d);
            for (int i = 0; i < rust.length; i++) { AbsoluteDate date = dates.get(i); t.orekit().add(tried(() -> BodyFramesParity.transform(d, from.orekit, to.orekit, date), rust[i])); }
            Collections.addAll(t.rust(), rust);
        }
    }

    static String error(Runnable action) { try { action.run(); return "none"; } catch (IllegalArgumentException | org.orekit.errors.OrekitException e) { return e.getMessage(); } }

    /** Names, places and ancestors. */
    static void places(Answers answers, SplittableRandom r, RustFrameTree tree, List<Pair> frames) {
        Map<Frame, Integer> numbers = new HashMap<>();
        for (Pair p : frames) numbers.put(p.orekit, p.rust);
        for (Pair p : frames) {
            Frame f = p.orekit;
            for (int i = p.rust; f != null; f = f.getParent()) {
                var about = tree.about(i);
                answers.add(f.getName() + " " + f.isPseudoInertial() + " " + f.getDepth(), about.name() + " " + about.inertial() + " " + about.depth(), p.orekit);
                i = about.parent();
                if (f.getParent() == null) answers.add(-1, i, "parent of the root");
            }
            int levels = r.nextInt(p.orekit.getDepth() + 3);
            answers.add(error(() -> p.orekit.getAncestor(levels)), error(() -> tree.ancestor(p.rust, levels)), p.orekit);
            Pair q = frames.get(r.nextInt(frames.size()));
            answers.add(p.orekit.isChildOf(q.orekit), tree.isChildOf(p.rust, q.rust), p.orekit + " below " + q.orekit);
            answers.add(p.orekit == q.orekit, p.rust == q.rust, p.orekit + " and " + q.orekit);
            Frame common = p.orekit;
            while (common != q.orekit && !q.orekit.isChildOf(common)) common = common.getParent();
            answers.add(common.getName() + common.getDepth(), tree.about(tree.common(p.rust, q.rust)).name() + tree.about(tree.common(p.rust, q.rust)).depth(), "above both " + p.orekit + " and " + q.orekit);
        }
    }

    static List<AbsoluteDate> some(SplittableRandom r, List<AbsoluteDate> dates, int n) {
        List<AbsoluteDate> out = new ArrayList<>();
        for (int i = 0; i < n; i++) out.add(dates.get(r.nextInt(dates.size())));
        return out;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 600;
        Path data = Setup.orekitData();
        SplittableRandom r = Seeds.random(41);
        TimeScale tdb = TimeScalesFactory.getTDB(), utc = TimeScalesFactory.getUTC();
        AbsoluteDate start = new AbsoluteDate(1995, 1, 1, tdb), end = new AbsoluteDate(2030, 1, 1, tdb);
        EOPHistory history = FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true);
        // leap seconds, the ends of the Earth orientation data, and any others from 1965 to 2040
        List<AbsoluteDate> wide = EarthFramesParity.dates(3000, 5, history), special = wide.subList(0, 300);
        // Orekit reads the ephemeris again for each new hundred days, so these come in clusters
        List<AbsoluteDate> centers = new ArrayList<>(List.of(AbsoluteDate.J2000_EPOCH, new AbsoluteDate(2016, 12, 31, 23, 59, 60.5, utc), history.getEndDate()));
        for (int i = 0; i < 4; i++) centers.add(start.shiftedBy(86400.0 * (400 + r.nextInt(12000))));

        List<AbsoluteDate> dated = new ArrayList<>(special.subList(0, 100));
        for (int i = 0; i < 200; i++) dated.add(centers.get(i % centers.size()).shiftedBy(2e5 * (r.nextDouble() - 0.5)));
        try (World world = new World(data, start, end)) {
            List<Known> earthOnly = world.earth(), everything = new ArrayList<>(earthOnly);
            everything.addAll(world.bodies());
            try (RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
                List<Pair> earth = earthOnly.stream().map(k -> k.in(tree)).toList(), all = everything.stream().map(k -> k.in(tree)).toList();
                Answers answers = new Answers("names and places of known frames");
                places(answers, r, tree, all);
                answers.report();
                var known = MovingFramesParity.tables();
                for (int i = 1; i < earth.size(); i++) compare(known, tree, earth.get(i), new Pair(earth.get(i).orekit.getParent(), tree.about(earth.get(i).rust).parent()), some(r, i % 2 == 0 ? special : wide, 1 + n / 60));
                MovingFramesParity.compare(known, "steps between frames of the Earth");
                known = MovingFramesParity.tables();
                for (int i = 0; i < 2 * n; i++) compare(known, tree, earth.get(r.nextInt(earth.size())), earth.get(r.nextInt(earth.size())), some(r, i % 2 == 0 ? special : wide, 2));
                MovingFramesParity.compare(known, "between any frames of the Earth");
            }
            Answers answers = new Answers("names and places in random trees");
            var random = MovingFramesParity.tables();
            for (int k = 0; k < n; k++) try (RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
                boolean bodies = k % 3 == 0;
                AbsoluteDate center = centers.get((int) ((long) k * centers.size() / n));
                List<AbsoluteDate> dates = new ArrayList<>();
                if (bodies) for (int i = 0; i < 4; i++) dates.add(center.shiftedBy(r.nextInt(4) == 0 ? 0 : 1e6 * (r.nextDouble() - 0.5)));
                else dates = some(r, k % 2 == 0 ? special : wide, 4);
                List<Known> known = bodies ? everything : earthOnly;
                List<Pair> frames = new ArrayList<>(List.of(known.get(0).in(tree)));
                for (int size = 3 + r.nextInt(12); frames.size() < size;) {
                    // chains as well as bushes, and some known frames in between
                    Pair parent = r.nextInt(4) == 0 ? known.get(r.nextInt(known.size())).in(tree) : r.nextBoolean() ? frames.get(frames.size() - 1) : frames.get(r.nextInt(frames.size()));
                    frames.add(r.nextInt(6) == 0 ? parent : hang(r, tree, parent, dates.get(0), "frame " + frames.size()));
                }
                for (int i = 0; i < 6; i++) compare(random, tree, frames.get(r.nextInt(frames.size())), r.nextInt(3) == 0 ? known.get(r.nextInt(known.size())).in(tree) : frames.get(r.nextInt(frames.size())), dates);
                places(answers, r, tree, frames);
            }
            MovingFramesParity.compare(random, "random trees");
            answers.report();
            answers = new Answers("names, places and errors in trees that change");
            var changing = MovingFramesParity.tables();
            for (int k = 0; k < n / 2; k++) {
                AbsoluteDate center = centers.get((int) ((long) k * 2 * centers.size() / n) % centers.size());
                List<AbsoluteDate> dates = k % 4 != 0 ? some(r, special, 5) : some(r, List.of(center, center.shiftedBy(3e5), center.shiftedBy(-7e5), center.shiftedBy(0.1)), 5);
                changing(r, world, k % 4 != 0 ? earthOnly : everything, dates, changing, answers);
            }
            MovingFramesParity.compare(changing, "trees that change");
            answers.report();
            Moving out = new Moving(MovingFramesParity.tables(), new Table[] {new Table(), new Table(), new Table(), new Table()}, new Table(), new Table(), new Answers("names and places of moving frames"), new ArrayList<>(), new RustTles[2 * centers.size()]);
            for (int i = 0; i < out.rust.length; i++) {
                boolean high = i % 2 == 0;
                TLE made = new TLE(1 + i, 'U', 2000, 1, "A", 0, 1, centers.get(i / 2), Math.sqrt(Constants.EIGEN5C_EARTH_MU / Math.pow(high ? 2.66e7 : 7.5e6, 3)), 0, 0, high ? 0.01 : 0.001, 0.9, 1, 2, 3, 1, 1e-5, utc);
                // as written, because the lines have fewer digits
                out.tles.add(new TLE(made.getLine1(), made.getLine2(), utc));
                out.rust[i] = new RustTles(world.context(IERSConventions.IERS_2010, false), List.of(out.tles.get(i)));
            }
            refused = 0;
            for (int k = 0; k < n / 2; k++) {
                AbsoluteDate center = centers.get((int) ((long) k * 2 * centers.size() / n) % centers.size());
                List<AbsoluteDate> dates = new ArrayList<>(List.of(center));
                for (int i = 0; i < 5; i++) dates.add(center.shiftedBy(Math.pow(10, 1 + 5 * r.nextDouble()) * (r.nextDouble() - 0.5)));
                boolean bodies = k % 3 == 0;
                moving(r, world, bodies ? everything : earthOnly, bodies, dates, out);
            }
            MovingFramesParity.compare(out.changes, "frames on moving things");
            out.answers.report();
            out.looks.compare("seen from stations");
            for (Given what : Given.values()) out.given[what.ordinal()].compare("given in another frame, " + what);
            out.orbits.compare("orbits in another frame");
            System.out.println("in " + refused + " of these cases Orekit stops with an exception and Rust gives no numbers; " + skipped + " after these were not compared, and " + asides + " frames not interpolated");
            for (RustTles t : out.rust) t.close();
            ready(r, world, dated);
        }
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(BodyFramesParity.failures == 0 ? 0 : 1);
    }
}
