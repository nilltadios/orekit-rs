package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.FieldVector3D;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.rust.FieldCoordinateCases.Results;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares changes between the frames of a tree at dates with derivatives with Orekit bit for bit: the value and every derivative, for all types of numbers. These are the
 * steps to the frames of the Earth with all conventions and data, any two of them, and random trees with frames of the user and interpolated ones. Then the speed.
 */
public final class FieldFrameParity {
    private static final int SIZE = RustFrameTree.SIZE;

    private final EnvironmentCheck c = new EnvironmentCheck(77);
    private final SplittableRandom r = c.random;

    /** One question: static, kinematic or full, as in {@link RustFrameTree#changes}, with the numbers that a date is shifted by. */
    record Asked(int what, Pair from, Pair to, AbsoluteDate date, double[] shift) { }

    /** The numbers of what Orekit gives, or none where it throws an exception. */
    static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Asked a) {
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, kind.read(a.shift, 0));
        Frame from = a.from.orekit(), to = a.to.orekit();
        TransformProvider step = to.getTransformProvider();
        FieldVector3D<T> none = FieldVector3D.getZero(kind.field);
        Results<T> r = new Results<>(kind);
        try {
            r.orNothing(SIZE, () -> {
                switch (a.what) {
                    case 0, 3 -> {
                        FieldStaticTransform<T> t = a.what == 0 ? from.getStaticTransformTo(to, date) : step.getStaticTransform(date);
                        for (FieldVector3D<T> v : List.of(t.getTranslation(), none, none)) r.vector(v);
                        r.rotation(t.getRotation()); r.vector(none); r.vector(none);
                    }
                    case 1, 4 -> {
                        FieldKinematicTransform<T> t = a.what == 1 ? from.getKinematicTransformTo(to, date) : step.getKinematicTransform(date);
                        for (FieldVector3D<T> v : List.of(t.getTranslation(), t.getVelocity(), none)) r.vector(v);
                        r.rotation(t.getRotation()); r.vector(t.getRotationRate()); r.vector(none);
                    }
                    default -> FieldTransformParity.put(r, a.what == 2 ? from.getTransformTo(to, date) : step.getTransform(date));
                }
            });
        } catch (OrekitInternalError e) {
            // no start is good for all samples of an interpolation
            for (int i = 0; i < SIZE; i++) r.put(Double.NaN);
        }
        return r.row(SIZE);
    }

    static double[][] rust(FieldKind<?> kind, RustFrameTree tree, List<Asked> asked) {
        return tree.changes(kind, asked.stream().map(a -> new int[] {a.what, a.from.rust(), a.to.rust()}).toArray(int[][]::new), asked.stream().map(Asked::date).toList(), asked.stream().map(Asked::shift).toArray(double[][]::new));
    }

    private void report(String name, double[][] rust, double[][] orekit) {
        // rows of the same length for the report
        c.compare(name, rust.length, c.rows(rust.length, i -> rust[i]), i -> orekit[i]);
    }

    /** What a date is shifted by: nothing, less than a second, or derivatives alone, some of them zero. */
    double[] shift(FieldKind<?> kind, int i) {
        double[] x = new double[kind.size];
        if (i % 5 == 0) return x;
        x[0] = i % 5 < 3 ? 0 : i % 5 == 3 ? r.nextDouble() - 0.5 : 1e4 * (r.nextDouble() - 0.5);
        for (int j = 1; j < x.length; j++) x[j] = r.nextInt(4) == 0 ? r.nextInt(2) : Math.pow(10, 4 * r.nextDouble() - 2) * (r.nextDouble() - 0.5);
        return x;
    }

    private void each(String name, FieldKind<?> kind, RustFrameTree tree, List<Asked> asked) {
        report(name + ", " + kind.name, rust(kind, tree, asked), IntStream.range(0, asked.size()).parallel().mapToObj(i -> orekit(kind, asked.get(i))).toArray(double[][]::new));
    }

    private AbsoluteDate any(List<AbsoluteDate> dates) { return dates.get(r.nextInt(dates.size())); }
    private Pair any(List<Pair> frames, int from) { return frames.get(r.nextInt(from, frames.size())); }

    /** Frames of the Earth with frames of the user below them. */
    private void trees(FieldKind<?> kind, World world, List<Known> known, List<AbsoluteDate> dates, int n) {
        List<double[]> want = new ArrayList<>(), got = new ArrayList<>();
        for (int k = 0; k < n; k++) try (RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            AbsoluteDate near = any(dates);
            List<Pair> frames = new ArrayList<>(List.of(known.get(0).in(tree)));
            for (int size = 3 + r.nextInt(10); frames.size() < size;) {
                Pair parent = r.nextInt(3) == 0 ? known.get(r.nextInt(known.size())).in(tree) : r.nextBoolean() ? frames.getLast() : any(frames, 0);
                frames.add(r.nextInt(6) == 0 ? parent : FrameTreeParity.hang(r, tree, parent, near, "frame " + frames.size()));
            }
            List<Asked> asked = new ArrayList<>();
            for (int i = 0; i < 8; i++) {
                Pair from = any(frames, 0), to = r.nextInt(3) == 0 ? known.get(r.nextInt(known.size())).in(tree) : any(frames, 0);
                asked.add(new Asked(r.nextInt(3), from, to, r.nextBoolean() ? near : any(dates), shift(kind, r.nextInt(5))));
            }
            Collections.addAll(got, rust(kind, tree, asked));
            for (Asked a : asked) want.add(orekit(kind, a));
        }
        report("random trees, " + kind.name, got.toArray(double[][]::new), want.toArray(double[][]::new));
    }

    /** Transforms that stay the same have a date of their own, not the one that was asked for, and so Orekit cannot interpolate them. */
    private static boolean stays(Pair frame) { return frame.orekit() instanceof UpdatableFrame || frame.orekit().getTransformProvider() instanceof FixedTransformProvider; }

    /** Frames that are interpolated between those of others, at dates in any order, close to the samples and at them, and far away. */
    private void tables(FieldKind<?> kind, World world, List<Known> known, List<AbsoluteDate> dates, int n) {
        record Work(RustFrameTree tree, List<Asked> asked) { }
        List<Work> work = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false));
            AbsoluteDate near = any(dates);
            Pair parent = known.get(r.nextInt(known.size())).in(tree), raw;
            if (k % 3 == 0) do raw = FrameTreeParity.hang(r, tree, parent, near, "raw"); while (stays(raw));
            else do raw = known.get(r.nextInt(1, known.size())).in(tree); while (stays(raw));
            TransformProvider provider = raw.orekit().getTransformProvider();
            // Orekit throws away one of several slots by the milliseconds in which they were made
            int points = 2 + r.nextInt(5), slots = r.nextBoolean() ? 1 : 100;
            int[] conditions = {1 + r.nextInt(3), 1 + r.nextInt(points > 5 ? 2 : 3)};
            double step = Math.pow(10, 1 + 3 * r.nextDouble()), span = step * (points + 1 + r.nextInt(20)), gap = step * (1 + r.nextInt(100));
            var c = CartesianDerivativesFilter.getFilter(conditions[0] - 1);
            var a = AngularDerivativesFilter.getFilter(conditions[1] - 1);
            boolean shifting = r.nextBoolean();
            Pair made = new Pair(new Frame(parent.orekit(), shifting ? new ShiftingTransformProvider(provider, c, a, points, step, slots, span, gap) : new InterpolatingTransformProvider(provider, c, a, points, step, slots, span, gap), "table", true),
                tree.interpolated(parent.rust(), raw.rust(), shifting, points, conditions, new double[] {step, slots, span, gap}, "table", true));
            Pair below = FrameTreeParity.hang(r, tree, made, near, "below");
            List<Asked> asked = new ArrayList<>();
            for (int i = 0; i < 8; i++) {
                AbsoluteDate date = switch (r.nextInt(5)) {
                    // samples lie at whole steps from the first date
                    case 0 -> near.shiftedBy(step * r.nextInt(-3, 4));
                    case 1 -> near.shiftedBy(step * (r.nextInt(-3, 4) + (r.nextBoolean() ? 0.5 : 1e-9 * (r.nextDouble() - 0.5))));
                    case 2 -> near.shiftedBy(gap * 3 * (r.nextDouble() - 0.5));
                    default -> near.shiftedBy(step * 8 * (r.nextDouble() - 0.5));
                };
                asked.add(new Asked(r.nextInt(6), r.nextBoolean() ? parent : below, made, date, i == 0 ? new double[kind.size] : shift(kind, r.nextInt(4))));
            }
            work.add(new Work(tree, asked));
        }
        // what is kept depends on the order within one tree only
        double[][][] orekit = work.stream().parallel().map(w -> w.asked.stream().map(a -> orekit(kind, a)).toArray(double[][]::new)).toArray(double[][][]::new);
        List<double[]> got = new ArrayList<>();
        for (Work w : work) { Collections.addAll(got, rust(kind, w.tree, w.asked)); w.tree.close(); }
        report("interpolated frames, " + kind.name, got.toArray(double[][]::new), Arrays.stream(orekit).flatMap(Arrays::stream).toArray(double[][]::new));
    }

    private void speed(FieldKind<?> kind, RustFrameTree tree, String name, Pair from, Pair to, AbsoluteDate start) {
        for (int what = 0; what < 3; what += 2) {
            List<Asked> asked = new ArrayList<>();
            for (int i = 0; i < 200; i++) { double[] x = shift(kind, 1); if (x.length > 1) x[1] = 1; asked.add(new Asked(what, from, to, start.shiftedBy(100.0 * i), x)); }
            EnvironmentCheck.speed(name + (what == 0 ? ", static, " : ", full, ") + kind.name, asked.size(), () -> { for (Asked a : asked) orekit(kind, a); }, () -> rust(kind, tree, asked));
        }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 100;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("steps", "earth", "trees", "tables");
        FieldFrameParity p = new FieldFrameParity();
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        List<AbsoluteDate> wide = EarthFramesParity.dates(3000, 5, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true)), special = wide.subList(0, 300);
        try (World world = new World(data, start, start.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            List<Known> known = world.earth();
            List<Pair> earth = known.stream().map(k -> k.in(tree)).toList();
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) {
                List<Asked> asked = new ArrayList<>();
                // all dates at which something changes, in turn
                if (parts.contains("steps")) for (int i = 1; i < earth.size(); i++) for (int k = 0; k < 1 + n / 10; k++) {
                    asked.add(new Asked(3 + (i + k) % 3, earth.get(i), earth.get(i), k % 2 == 0 ? special.get((i * 7 + k) % special.size()) : p.any(wide), p.shift(kind, k + i)));
                }
                if (parts.contains("steps")) p.each("steps between frames of the Earth", kind, tree, asked);
                if (parts.contains("earth")) {
                    List<Asked> pairs = new ArrayList<>();
                    for (int i = 0; i < 10 * n; i++) { Pair to = p.any(earth, 0); pairs.add(new Asked(i % 3, i % 20 == 0 ? to : p.any(earth, 0), to, i % 2 == 0 ? p.any(special) : p.any(wide), p.shift(kind, i))); }
                    p.each("between any frames of the Earth", kind, tree, pairs);
                }
                if (parts.contains("trees")) p.trees(kind, world, known, wide, n);
                if (parts.contains("tables")) p.tables(kind, world, known, wide, n);
            }
            if (args.length == 0) for (FieldKind<?> kind : FieldOrbitParity.kinds()) if (kind.size > 1) {
                Pair gcrf = earth.get(0);
                p.speed(kind, tree, "GCRF to ITRF", gcrf, new Known(world.exact.get(FramesFactory.getITRF(IERSConventions.IERS_2010, true)), t -> t.earth(world.context(IERSConventions.IERS_2010, false), RustEarthFrames.Name.ITRF.ordinal())).in(tree), start);
                p.speed(kind, tree, "GCRF to TEME", gcrf, earth.getLast(), start);
            }
        }
        p.c.finish();
    }
}
