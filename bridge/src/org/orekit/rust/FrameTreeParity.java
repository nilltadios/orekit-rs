package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.ToIntFunction;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.CelestialBody;
import org.orekit.frames.*;
import org.orekit.rust.BodyFramesParity.Table;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustEarthFrames.Name;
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
            if (!orekit.equals(rust) && bad++ == 0) first = " " + where + " java=" + orekit + " rust=" + rust;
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
        Frame exact(Frame f, EarthFramesParity.Exact parts) {
            if (f.getParent() == null) return f;
            Frame done = exact.get(f);
            if (done == null) {
                Frame parent = exact(f.getParent(), parts);
                TransformProvider p = parts.provider(f);
                exact.put(f, done = p == f.getTransformProvider() && parent == f.getParent() ? f : new Frame(parent, p, f.getName(), f.isPseudoInertial()));
            }
            return done;
        }

        /** Every frame of the Earth that Orekit offers. */
        List<Known> earth() throws Exception {
            List<Known> all = new ArrayList<>(List.of(new Known(FramesFactory.getGCRF(), tree -> RustFrameTree.GCRF)));
            for (IERSConventions c : IERSConventions.values()) for (boolean tides : new boolean[] {false, true}) {
                var parts = new EarthFramesParity.Exact(c, tides, FramesFactory.getEOPHistory(c, !tides));
                Map<Integer, Frame> frames = EarthFramesParity.corrected(c, !tides);
                for (ITRFVersion v : ITRFVersion.values()) frames.put(v.getYear(), FramesFactory.getITRF(v, c, !tides));
                // Orekit has one of these only, but the tree one for each
                frames.put(Name.PZ90_11.ordinal(), new Frame(frames.get(2008), frames.get(Name.PZ90_11.ordinal()).getTransformProvider(), "PZ90.11"));
                for (var f : frames.entrySet()) all.add(new Known(exact(f.getValue(), parts), tree -> tree.earth(context(c, tides), f.getKey())));
            }
            var bare = new EarthFramesParity.Exact(IERSConventions.IERS_1996, false, FramesFactory.getEOPHistory(IERSConventions.IERS_1996, true));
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

    /** Goes on from a date with constant accelerations; the three kinds of changes may have nothing to do with each other. */
    static TransformProvider coasting(AbsoluteDate from, Transform... changes) {
        return new TransformProvider() {
            @Override public Transform getTransform(AbsoluteDate d) { return changes[0].shiftedBy(d.durationFrom(from)); }
            @Override public KinematicTransform getKinematicTransform(AbsoluteDate d) { return changes.length < 3 ? TransformProvider.super.getKinematicTransform(d) : changes[1].shiftedBy(d.durationFrom(from)); }
            @Override public StaticTransform getStaticTransform(AbsoluteDate d) { return changes.length < 3 ? TransformProvider.super.getStaticTransform(d) : changes[2].shiftedBy(d.durationFrom(from)).toStaticTransform(); }
            @Override public <T extends CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> d) { throw new UnsupportedOperationException(); }
        };
    }

    /** Hangs a random frame below another one on both sides. */
    static Pair hang(SplittableRandom r, RustFrameTree tree, Pair parent, AbsoluteDate near, String name) {
        boolean inertial = r.nextBoolean();
        Transform change = change(r);
        if (r.nextInt(2) == 0) return new Pair(new Frame(parent.orekit, change, name, inertial), tree.fixed(parent.rust, change, name, inertial));
        AbsoluteDate from = near.shiftedBy(1e5 * (r.nextDouble() - 0.5));
        Transform[] changes = r.nextInt(3) == 0 ? new Transform[] {change, change(r), change(r)} : new Transform[] {change};
        return new Pair(new Frame(parent.orekit, coasting(from, changes), name, inertial), tree.moving(parent.rust, from, name, inertial, changes));
    }

    static void compare(Table[] tables, RustFrameTree tree, Pair from, Pair to, List<AbsoluteDate> dates) {
        for (Detail d : Detail.values()) {
            Table t = tables[d.ordinal()];
            t.dates().addAll(dates);
            for (AbsoluteDate date : dates) t.orekit().add(BodyFramesParity.transform(d, from.orekit, to.orekit, date));
            Collections.addAll(t.rust(), tree.transforms(d, from.rust, to.rust, dates));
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
        SplittableRandom r = new SplittableRandom(41);
        TimeScale tdb = TimeScalesFactory.getTDB(), utc = TimeScalesFactory.getUTC();
        AbsoluteDate start = new AbsoluteDate(1995, 1, 1, tdb), end = new AbsoluteDate(2030, 1, 1, tdb);
        EOPHistory history = FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true);
        // leap seconds, the ends of the Earth orientation data, and any others from 1965 to 2040
        List<AbsoluteDate> wide = EarthFramesParity.dates(3000, 5, history), special = wide.subList(0, 300);
        // Orekit reads the ephemeris again for each new hundred days, so these come in clusters
        List<AbsoluteDate> centers = new ArrayList<>(List.of(AbsoluteDate.J2000_EPOCH, new AbsoluteDate(2016, 12, 31, 23, 59, 60.5, utc), history.getEndDate()));
        for (int i = 0; i < 4; i++) centers.add(start.shiftedBy(86400.0 * (400 + r.nextInt(12000))));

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
        }
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(BodyFramesParity.failures == 0 ? 0 : 1);
    }
}
