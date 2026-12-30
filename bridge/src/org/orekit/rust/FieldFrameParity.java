package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.CalculusFieldUnivariateFunction;
import org.hipparchus.analysis.solvers.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares changes between the frames of a tree at dates with derivatives with Orekit bit for bit: the value and every derivative, for all types of numbers. These are the
 * steps to the frames of the Earth with all conventions and data, any two of them, random trees with frames of the user and interpolated ones, the bodies and their frames,
 * also with poles of the user, polynomials or any formula, frames on moving things, and frames with a memory of the changes to their peer. Then the speed.
 */
public final class FieldFrameParity {
    private static final int SIZE = RustFrameTree.SIZE;

    private final EnvironmentCheck c;
    private final SplittableRandom r;

    private FieldFrameParity(long seed) { c = new EnvironmentCheck(seed); r = c.random; }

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
        } catch (OrekitInternalError | OrekitIllegalStateException | OrekitIllegalArgumentException e) {
            // no start is good for all samples of an interpolation, or the first date that is asked for lies beyond the ephemeris
            for (int i = 0; i < SIZE; i++) r.put(Double.NaN);
        } catch (NullPointerException e) {
            // the search for a point of two bodies has no name for the end of its range in the exception that it wants to throw for numbers that are none
            if (!e.getStackTrace()[0].getClassName().endsWith(".UnivariateSolverUtils")) throw e;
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

    /**
     * Frames that are interpolated between those of others, at dates in any order, close to the samples and at them, and far away.
     * @param nested whether these others are shifted from samples themselves, whose dates are rounded then
     */
    private void tables(FieldKind<?> kind, World world, List<Known> known, List<AbsoluteDate> dates, int n, boolean nested) {
        record Work(RustFrameTree tree, List<Asked> asked) { }
        List<Work> work = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false));
            AbsoluteDate near = any(dates);
            Pair parent = known.get(r.nextInt(known.size())).in(tree), raw;
            if (k % 3 == 0) do raw = FrameTreeParity.hang(r, tree, parent, near, "raw"); while (stays(raw));
            else do raw = known.get(r.nextInt(1, known.size())).in(tree); while (stays(raw));
            if (nested) {
                double step = Math.pow(10, 1 + 3 * r.nextDouble());
                raw = new Pair(new Frame(parent.orekit(), new ShiftingTransformProvider(raw.orekit().getTransformProvider(), CartesianDerivativesFilter.USE_PV, AngularDerivativesFilter.USE_RR, 4, step, 1, 30 * step, 50 * step), "shifted", true),
                    tree.interpolated(parent.rust(), raw.rust(), true, 4, new int[] {2, 2}, new double[] {step, 1, 30 * step, 50 * step}, "shifted", true));
            }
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
        report((nested ? "frames interpolated between shifted ones, " : "interpolated frames, ") + kind.name, got.toArray(double[][]::new), Arrays.stream(orekit).flatMap(Arrays::stream).toArray(double[][]::new));
    }

    /** Pairs of which the first is the heavier one. */
    private static final Center[][] PAIRS = {{Center.SUN, Center.EARTH}, {Center.JUPITER, Center.SATURN}, {Center.EARTH, Center.MOON}, {Center.SUN, Center.JUPITER}, {Center.EARTH_MOON, Center.MOON}, {Center.SUN, Center.MERCURY}};

    /** The transforms to L1 and L2 as they are without interpolation. */
    private static List<Known> points(World world) throws ReflectiveOperationException {
        List<Known> all = new ArrayList<>();
        for (Center[] p : PAIRS) for (boolean beyond : new boolean[] {false, true}) {
            CelestialBody one = BodyFramesParity.body(p[0]), two = BodyFramesParity.body(p[1]);
            BodyFrame f = new BodyFrame(p[0], beyond ? Axes.L2 : Axes.L1, p[1]);
            all.add(new Known(point(one, two, beyond), tree -> tree.body(world.ephemeris, f)));
        }
        return all;
    }

    private static Frame point(CelestialBody one, CelestialBody two, boolean beyond) throws ReflectiveOperationException {
        Frame made = beyond ? new L2Frame(one, two) : new L1Frame(one, two);
        Object raw = made.getTransformProvider();
        for (String name : List.of("interpolatingProvider", "rawProvider")) {
            var field = raw.getClass().getDeclaredField(name);
            field.setAccessible(true);
            raw = field.get(raw);
        }
        return new Frame(made.getParent(), (TransformProvider) raw, "point", made.isPseudoInertial());
    }

    /** Where the ephemeris is read: not everywhere, because Orekit reads it anew for each hundred days. */
    private List<AbsoluteDate> centers() {
        TimeScale tdb = TimeScalesFactory.getTDB();
        List<AbsoluteDate> centers = new ArrayList<>(List.of(AbsoluteDate.J2000_EPOCH, new AbsoluteDate(2016, 12, 31, 23, 59, 60.5, TimeScalesFactory.getUTC())));
        for (int i = 0; i < 3; i++) centers.add(new AbsoluteDate(1996, 1, 1, tdb).shiftedBy(86400.0 * r.nextInt(12000)));
        return centers;
    }

    /** Close to a date; now and then where one polynomial of the ephemeris follows another. */
    private AbsoluteDate close(AbsoluteDate center) {
        if (r.nextInt(4) > 0) return center.shiftedBy(r.nextInt(8) == 0 ? 0 : 1e6 * (r.nextDouble() - 0.5));
        AbsoluteDate block = new AbsoluteDate(1999, 12, 24, TimeScalesFactory.getTDB());
        // the Moon has the shortest ones, the planets far away the longest
        double step = 86400.0 * (r.nextBoolean() ? 4 : 32);
        return block.shiftedBy(step * Math.rint(center.durationFrom(block) / step) + (r.nextInt(3) - 1) * 1e-3);
    }

    /** Frames of bodies among each other and with those of the Earth. */
    private void bodies(FieldKind<?> kind, World world, RustFrameTree tree, List<Pair> bodies, List<Pair> earth, List<AbsoluteDate> centers, int n) {
        List<Asked> asked = new ArrayList<>();
        for (int k = 0; k < 1 + n / 10; k++) for (Pair p : bodies) asked.add(new Asked(3 + (asked.size() + k) % 3, p, p, close(any(centers)), shift(kind, r.nextInt(5))));
        for (int i = 0; i < 5 * n; i++) { Pair to = any(bodies, 0); asked.add(new Asked(i % 3, i % 20 == 0 ? to : i % 4 == 0 ? any(earth, 0) : any(bodies, 0), to, close(any(centers)), shift(kind, i))); }
        // beyond the ephemeris
        for (int i = 0; i < 6; i++) asked.add(new Asked(i, earth.get(0), any(bodies, 0), new AbsoluteDate(i % 2 == 0 ? 1200 : 3500, 1, 1, TimeScalesFactory.getTDB()), shift(kind, i / 2)));
        each("frames of bodies", kind, tree, asked);
    }

    /** Positions, velocities and accelerations of the bodies in each other's frames. */
    private void places(FieldKind<?> kind, World world, List<AbsoluteDate> centers, int n) {
        List<Center> who = new ArrayList<>();
        List<BodyFrame> where = new ArrayList<>();
        List<AbsoluteDate> dates = new ArrayList<>();
        List<double[]> shifts = new ArrayList<>();
        for (int i = 0; i < 5 * n; i++) {
            Center c = Center.values()[i % 13];
            who.add(c);
            // the frames that the ephemeris gives them in, or any
            Center above = switch (c) { case EARTH, MOON, EARTH_MOON -> Center.EARTH; case SOLAR_SYSTEM_BARYCENTER -> Center.EARTH_MOON; default -> Center.SOLAR_SYSTEM_BARYCENTER; };
            where.add(r.nextInt(3) == 0 ? new BodyFrame(above, Axes.ICRF) : new BodyFrame(Center.values()[r.nextInt(13)], List.of(Axes.ICRF, Axes.EQUATOR, Axes.FIXED).get(r.nextInt(3))));
            dates.add(close(any(centers)));
            shifts.add(shift(kind, r.nextInt(5)));
        }
        report("places of bodies, " + kind.name, RustBodyFrames.places(world.ephemeris, kind, who, where, dates, shifts),
            IntStream.range(0, who.size()).parallel().mapToObj(i -> place(kind, BodyFramesParity.body(who.get(i)), BodyFramesParity.frame(where.get(i)), dates.get(i), shifts.get(i))).toArray(double[][]::new));
    }

    private static final MethodHandle SERIES = Native.bind("orekit_rs_field_short_series", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    /** The Sun and the Moon by short series: positions in any frame of the Earth, and velocities and accelerations in EME2000 and GCRF. */
    private void series(FieldKind<?> kind, World world, RustFrameTree tree, List<Pair> earth, List<AbsoluteDate> dates, int n) {
        ExtendedPositionProvider[] bodies = {new AnalyticalLunarPositionProvider(), new AnalyticalSolarPositionProvider()};
        Pair eme = earth.stream().filter(p -> p.orekit().getName().equals("EME2000")).findFirst().orElseThrow();
        for (int k = 0; k < 6; k++) {
            Pair to = k == 0 ? eme : any(earth, 0), other = k % 2 == 0 ? eme : earth.get(0);
            List<double[]> want = new ArrayList<>();
            double[][] got;
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment who = arena.allocate(JAVA_INT, n), ds = arena.allocate(JAVA_DOUBLE, 2L * n), xs = arena.allocate(JAVA_DOUBLE, (long) n * kind.size), out = arena.allocate(JAVA_DOUBLE, 12L * n * kind.size);
                for (int i = 0; i < n; i++) {
                    int sun = r.nextInt(2);
                    AbsoluteDate date = any(dates);
                    double[] shift = shift(kind, i);
                    who.setAtIndex(JAVA_INT, i, sun);
                    FieldCoordinateCases.write(ds, 2L * i, date);
                    MemorySegment.copy(shift, 0, xs, JAVA_DOUBLE, 8L * i * kind.size, kind.size);
                    want.add(series(kind, bodies[sun], to.orekit(), other.orekit(), date, shift));
                }
                SERIES.invokeExact(world.context(IERSConventions.IERS_2010, false).handle, tree.handle, kind.code, (long) n, who, arena.allocateFrom(JAVA_INT, eme.rust(), to.rust(), other.rust()), ds, xs, out);
                got = RustFrameTree.rows(out, n, 12 * kind.size);
            } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            report("short series in " + to.orekit() + ", " + kind.name, got, want.toArray(double[][]::new));
        }
    }

    private static <T extends CalculusFieldElement<T>> double[] series(FieldKind<T> kind, ExtendedPositionProvider body, Frame to, Frame other, AbsoluteDate from, double[] shift) {
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, from, kind.read(shift, 0));
        Results<T> r = new Results<>(kind);
        r.vector(body.getPosition(date, to));
        r.place(body.getPVCoordinates(date, other));
        return r.row(12);
    }

    private static <T extends CalculusFieldElement<T>> double[] place(FieldKind<T> kind, CelestialBody body, Frame frame, AbsoluteDate from, double[] shift) {
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, from, kind.read(shift, 0));
        Results<T> r = new Results<>(kind);
        r.vector(body.getPosition(date, frame));
        r.vector(body.getVelocity(date, frame));
        r.place(body.getPVCoordinates(date, frame));
        return r.row(RustBodyFrames.PLACE);
    }

    /** Bodies with poles of the user, some of which let the orbit of another body cross the equator at right angles. */
    private void poles(FieldKind<?> kind, World world, List<AbsoluteDate> centers, int n) throws Exception {
        List<double[]> got = new ArrayList<>(), want = new ArrayList<>();
        TimeScale tdb = TimeScalesFactory.getTDB();
        try (RustEphemeris ephemeris = new RustEphemeris(Setup.ephemeris(world.data), EnumSet.allOf(RustEphemeris.Body.class), new AbsoluteDate(1995, 1, 1, tdb), new AbsoluteDate(2030, 1, 1, tdb))) {
            for (int k = 0; k < n; k++) {
                // Orekit's barycenters may have poles too, but not those of the port
                Center c = Center.values()[r.nextInt(12)];
                if (c == Center.EARTH_MOON) continue;
                Center o = c == Center.SUN ? Center.JUPITER : c == Center.EARTH ? Center.MOON : Center.SUN;
                AbsoluteDate date = close(any(centers));
                CelestialBody body = BodyFramesParity.body(c), other = BodyFramesParity.body(o);
                boolean steep = k % 2 == 1;
                Pole pole;
                if (steep) {
                    Vector3D h = other.getPVCoordinates(date, body.getIcrfAlignedFrame()).getMomentum().normalize();
                    double off = switch (r.nextInt(4)) { case 0 -> 0; case 1 -> FastMath.pow(10, -16 * r.nextDouble()); case 2 -> 0.05 * r.nextDouble(); default -> 1e-15 * r.nextDouble(); };
                    Vector3D x = new Vector3D(r.nextBoolean() ? 1 : -1, new Vector3D(1, h, off, ShapesParity.unit(r)).normalize());
                    Vector3D z = new Rotation(x, 7 * r.nextDouble(), RotationConvention.VECTOR_OPERATOR).applyTo(x.orthogonal());
                    Series[] north = MovingFramesParity.towards(z);
                    pole = new Pole(north[0], north[1], MovingFramesParity.still(0), MovingFramesParity.towards(x));
                } else pole = new Pole(MovingFramesParity.series(r, 720, 1), MovingFramesParity.series(r, 180, 1), MovingFramesParity.series(r, 720, 1000),
                    r.nextBoolean() ? new Series[0] : new Series[] {MovingFramesParity.series(r, 720, 1), MovingFramesParity.series(r, 180, 1)});
                CelestialBody turned = MovingFramesParity.turned(body, new MovingFramesParity.UserPole(pole));
                RustBodyFrames.setPole(ephemeris, c, pole);
                try (RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
                    Pair equator = new Pair(turned.getInertiallyOrientedFrame(), tree.body(ephemeris, new BodyFrame(c, Axes.EQUATOR))), end = steep
                        ? new Pair(new CR3BPRotatingFrame(0.1, turned, other), tree.body(ephemeris, new BodyFrame(c, Axes.ROTATING, o, 0.1, new double[5])))
                        : new Pair(turned.getBodyOrientedFrame(), tree.body(ephemeris, new BodyFrame(c, Axes.FIXED)));
                    List<Asked> asked = new ArrayList<>();
                    for (int what = 0; what < 6; what++) asked.add(new Asked(what, equator, what > 2 && r.nextBoolean() ? equator : end, date, shift(kind, r.nextInt(3))));
                    Collections.addAll(got, rust(kind, tree, asked));
                    for (Asked a : asked) want.add(orekit(kind, a));
                }
            }
        }
        report("poles of the user, " + kind.name, got.toArray(double[][]::new), want.toArray(double[][]::new));
    }

    /**
     * Bodies that turn by any formula of the user, several at a time: their equators and prime meridians, the points and orbits of two bodies that are seen from them, stations and frames of the user on them, and
     * where bodies are in their frames.
     */
    private void formulas(FieldKind<?> kind, World world, List<AbsoluteDate> centers, int n, AlmanacFramesParity.Tally tally) throws Exception {
        List<double[]> got = new ArrayList<>(), want = new ArrayList<>(), gotPlaces = new ArrayList<>(), wantPlaces = new ArrayList<>();
        TimeScale tdb = TimeScalesFactory.getTDB();
        Map<Center, CelestialBody> turning = new EnumMap<>(Center.class);
        int refused = 0;
        try (RustEphemeris ephemeris = new RustEphemeris(Setup.ephemeris(world.data), EnumSet.allOf(RustEphemeris.Body.class), new AbsoluteDate(1995, 1, 1, tdb), new AbsoluteDate(2030, 1, 1, tdb))) {
            for (int k = 0; k < n; k++) {
                Center b = Center.values()[r.nextInt(12)];
                if (b == Center.EARTH_MOON) b = r.nextBoolean() ? Center.SUN : Center.EARTH;
                Center o = b == Center.SUN ? List.of(Center.JUPITER, Center.EARTH, Center.MARS).get(r.nextInt(3)) : b == Center.EARTH ? Center.MOON : Center.SUN;
                AbsoluteDate date = close(any(centers));
                FormulaPolesParity.Sample sample = FormulaPolesParity.Sample.random(r, date);
                // some that Orekit refuses for each kind of numbers
                if (k % 10 == 9) {
                    double[] p = sample.p().clone();
                    // the node is the pole itself, for others the rounding can leave an angle between them
                    p[10] = 1;
                    sample = new FormulaPolesParity.Sample(sample.pole(), 3, sample.meridian(), p);
                }
                sample.count(tally);
                CelestialBody turned = MovingFramesParity.turned(BodyFramesParity.body(b), sample), other = turning.getOrDefault(o, BodyFramesParity.body(o));
                sample.give(ephemeris, b);
                // bodies keep their formulas
                turning.put(b, turned);
                try (RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
                    Pair gcrf = new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF), fixed = new Pair(turned.getBodyOrientedFrame(), tree.body(ephemeris, new BodyFrame(b, Axes.FIXED)));
                    double ratio = r.nextDouble(0.01, 0.5);
                    List<Pair> frames = new ArrayList<>(List.of(gcrf, new Pair(other.getBodyOrientedFrame(), tree.body(ephemeris, new BodyFrame(o, Axes.FIXED))),
                        new Pair(turned.getInertiallyOrientedFrame(), tree.body(ephemeris, new BodyFrame(b, Axes.EQUATOR))), fixed,
                        new Pair(new CR3BPRotatingFrame(ratio, turned, other), tree.body(ephemeris, new BodyFrame(b, Axes.ROTATING, o, ratio, new double[5]))),
                        new Pair(new TwoBodiesBaryFrame(turned, other), tree.barycenter(ephemeris, b, o))));
                    // Orekit finds the points of two bodies only from the heavier one
                    if (b == Center.SUN || b == Center.EARTH) {
                        boolean beyond = r.nextBoolean();
                        Axes axes = beyond ? Axes.L2 : Axes.L1;
                        frames.add(new Pair(point(turned, other, beyond), tree.body(ephemeris, new BodyFrame(b, axes, o))));
                        // the same with its motion, by interpolation between samples with derivatives
                        if (r.nextInt(3) == 0) frames.add(new Pair(beyond ? new L2Frame(turned, other) : new L1Frame(turned, other), tree.lagrange(ephemeris, new BodyFrame(b, axes, o))));
                        tally.add("points of two bodies");
                    }
                    var place = new GeodeticPoint(r.nextDouble(-1.5, 1.5), r.nextDouble(-3, 3), r.nextDouble(0, 1e4));
                    frames.add(new Pair(new TopocentricFrame(new OneAxisEllipsoid(3e6, 0.01, fixed.orekit()), place, "station"), tree.station(fixed.rust(), 3e6, 0.01, place, "station")));
                    for (int i = 0; i < 2; i++) frames.add(FrameTreeParity.hang(r, tree, any(frames, 2), date, "frame " + i));
                    List<Asked> asked = new ArrayList<>();
                    // each step alone, then between any of them
                    for (Pair p : frames.subList(2, 6)) for (int what = 3; what < 6; what++) asked.add(new Asked(what, p, p, date.shiftedBy(1e5 * (r.nextDouble() - 0.5)), shift(kind, r.nextInt(5))));
                    for (int i = 0; i < 9; i++) asked.add(new Asked(i % 3, any(frames, 0), any(frames, 2), date.shiftedBy(1e5 * (r.nextDouble() - 0.5)), shift(kind, r.nextInt(5))));
                    Collections.addAll(got, rust(kind, tree, asked));
                    for (Asked a : asked) want.add(orekit(kind, a));
                }
                List<Center> who = new ArrayList<>();
                List<BodyFrame> where = new ArrayList<>();
                List<AbsoluteDate> dates = new ArrayList<>();
                List<double[]> shifts = new ArrayList<>();
                for (int i = 0; i < 4; i++) {
                    Center third = i < 2 ? o : Center.values()[r.nextInt(13)];
                    BodyFrame there = new BodyFrame(b, i % 2 == 0 ? Axes.EQUATOR : Axes.FIXED);
                    who.add(third); where.add(there); dates.add(date.shiftedBy(1e5 * (r.nextDouble() - 0.5))); shifts.add(shift(kind, r.nextInt(5)));
                    double[] row;
                    try { row = place(kind, turning.getOrDefault(third, BodyFramesParity.body(third)), i % 2 == 0 ? turned.getInertiallyOrientedFrame() : turned.getBodyOrientedFrame(), dates.get(i), shifts.get(i)); }
                    // no frame at all
                    catch (MathRuntimeException e) { row = new double[RustBodyFrames.PLACE * kind.size]; for (int j = 0; j < row.length; j += kind.size) row[j] = Double.NaN; }
                    wantPlaces.add(row);
                }
                Collections.addAll(gotPlaces, RustBodyFrames.places(ephemeris, kind, who, where, dates, shifts));
            }
        }
        for (double[] row : want) if (Double.isNaN(row[0])) refused++;
        report("formulas of the user, " + kind.name, got.toArray(double[][]::new), want.toArray(double[][]::new));
        report("bodies in the frames of those with formulas, " + kind.name, gotPlaces.toArray(double[][]::new), wantPlaces.toArray(double[][]::new));
        c.expect("     of these " + want.size() + " changes Orekit refuses " + refused, refused > 0 && refused < want.size() / 4);
    }

    /** Something on an orbit, also for dates with derivatives, for which the orbit has none. */
    record Flying(Orbit orbit) implements ExtendedPositionProvider {
        @Override public Vector3D getPosition(AbsoluteDate date, Frame frame) { return orbit.getPosition(date, frame); }
        @Override public Vector3D getVelocity(AbsoluteDate date, Frame frame) { return orbit.getVelocity(date, frame); }
        @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate date, Frame frame) { return orbit.getPVCoordinates(date, frame); }
        private <T extends CalculusFieldElement<T>> FieldOrbit<T> of(FieldAbsoluteDate<T> date) { return orbit.getType().convertToFieldOrbit(date.getField(), orbit); }
        @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getPosition(FieldAbsoluteDate<T> date, Frame frame) { return of(date).getPosition(date, frame); }
        @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getVelocity(FieldAbsoluteDate<T> date, Frame frame) { return of(date).getVelocity(date, frame); }
        @Override public <T extends CalculusFieldElement<T>> TimeStampedFieldPVCoordinates<T> getPVCoordinates(FieldAbsoluteDate<T> date, Frame frame) { return of(date).getPVCoordinates(date, frame); }
    }

    /** Frames on orbits and at stations, at the origin of others or turned as they are, on the points of two bodies, and any others below them. */
    private void moving(FieldKind<?> kind, World world, List<Known> known, List<AbsoluteDate> centers, int n) {
        record Work(RustFrameTree tree, List<Asked> asked) { }
        List<Work> work = new ArrayList<>();
        List<RustTles> satellites = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false));
            AbsoluteDate near = any(centers);
            List<Pair> frames = new ArrayList<>(List.of(known.get(0).in(tree)));
            for (int i = 0; i < 6; i++) {
                Pair parent = r.nextInt(3) == 0 ? known.get(r.nextInt(known.size())).in(tree) : any(frames, 0), other = r.nextBoolean() ? known.get(r.nextInt(known.size())).in(tree) : any(frames, 0);
                String name = "frame " + i;
                boolean inertial = r.nextBoolean();
                LOFType lof = LOFType.values()[r.nextInt(LOFType.values().length)];
                frames.add(switch (r.nextInt(10)) {
                    // on an orbit, which is also affected by other forces or not, and has no derivatives
                    case 6, 7 -> {
                        Pair source = other.orekit().isPseudoInertial() ? other : frames.getFirst();
                        Orbit orbit = FrameTreeParity.orbit(r, source.orekit(), near.shiftedBy(c.uniform(-3000, 3000)));
                        ExtendedPositionProvider mover = new Flying(orbit);
                        yield r.nextBoolean() ? new Pair(new ExtendedPositionProviderAdapter(parent.orekit(), mover, name), tree.atOrbit(parent.rust(), null, source.rust(), orbit, name))
                            : new Pair(new LocalOrbitalFrame(parent.orekit(), lof, mover, name), tree.atOrbit(parent.rust(), lof, source.rust(), orbit, name));
                    }
                    // by two-line elements
                    case 9 -> {
                        boolean high = r.nextBoolean();
                        TLE made = new TLE(1, 'U', 2000, 1, "A", 0, 1, near.shiftedBy(c.uniform(-3000, 3000)), Math.sqrt(Constants.EIGEN5C_EARTH_MU / Math.pow(high ? 2.66e7 : 7.5e6, 3)), 0, 0,
                            c.uniform(0.001, 0.05), c.uniform(0, 6), c.uniform(0.1, 3), c.uniform(0, 6), c.uniform(0, 6), 1, c.uniform(-1e-4, 1e-4), TimeScalesFactory.getUTC());
                        // as written, because the lines have fewer digits
                        TLE tle = new TLE(made.getLine1(), made.getLine2(), TimeScalesFactory.getUTC());
                        RustTles rust = new RustTles(world.context(IERSConventions.IERS_2010, false), List.of(tle));
                        satellites.add(rust);
                        Pair teme = known.stream().filter(f -> f.orekit().getName().equals("TEME")).findFirst().orElseThrow().in(tree);
                        // TEME of these trees, which has no table
                        var mover = new TleExtendedPositionProvider(tle, (Frames) java.lang.reflect.Proxy.newProxyInstance(Frames.class.getClassLoader(), new Class<?>[] {Frames.class}, (proxy, method, arguments) -> {
                            if (method.getName().equals("getTEME")) return teme.orekit();
                            throw new UnsupportedOperationException(method.getName());
                        }));
                        yield r.nextBoolean() ? new Pair(new ExtendedPositionProviderAdapter(parent.orekit(), mover, name), tree.atTle(parent.rust(), null, teme.rust(), rust, name))
                            : new Pair(new LocalOrbitalFrame(parent.orekit(), lof, mover, name), tree.atTle(parent.rust(), lof, teme.rust(), rust, name));
                    }
                    case 8 -> {
                        if (r.nextBoolean() && other.orekit() != parent.orekit()) yield new Pair(new LocalOrbitalFrame(parent.orekit(), lof, new FrameAdapter(other.orekit()), name), tree.atOrigin(parent.rust(), lof, other.rust(), name));
                        double radius = c.uniform(6e6, 7e6), flattening = r.nextInt(4) == 0 ? 0 : c.uniform(0, 0.01);
                        GeodeticPoint point = new GeodeticPoint(r.nextInt(6) == 0 ? Math.PI / 2 : c.uniform(-1.6, 1.6), r.nextInt(6) == 0 ? Math.PI : c.uniform(-4, 4), c.uniform(-100, 5000));
                        yield new Pair(new TopocentricFrame(new OneAxisEllipsoid(radius, flattening, parent.orekit()), point, name), tree.station(parent.rust(), radius, flattening, point, name));
                    }
                    case 0, 1 -> new Pair(new ExtendedPositionProviderAdapter(parent.orekit(), new FrameAdapter(other.orekit()), name), tree.atOrigin(parent.rust(), null, other.rust(), name));
                    case 2 -> new Pair(new Frame(parent.orekit(), new AngularTransformProvider(parent.orekit(), other.orekit()), name, inertial), tree.turned(parent.rust(), other.rust(), name, inertial));
                    case 3 -> {
                        Center[] p = PAIRS[r.nextInt(PAIRS.length)];
                        CelestialBody one = BodyFramesParity.body(p[0]), two = BodyFramesParity.body(p[1]);
                        yield switch (r.nextInt(3)) {
                            case 0 -> new Pair(new L1Frame(one, two), tree.lagrange(world.ephemeris, new BodyFrame(p[0], Axes.L1, p[1])));
                            case 1 -> new Pair(new L2Frame(one, two), tree.lagrange(world.ephemeris, new BodyFrame(p[0], Axes.L2, p[1])));
                            default -> new Pair(new TwoBodiesBaryFrame(one, two), tree.barycenter(world.ephemeris, p[0], p[1]));
                        };
                    }
                    case 4 -> other.orekit().getParent() == null ? other : new Pair(new Frame(parent.orekit(), other.orekit().getTransformProvider(), name, inertial), tree.like(parent.rust(), other.rust(), name, inertial));
                    default -> FrameTreeParity.hang(r, tree, parent, near, name);
                });
            }
            List<Asked> asked = new ArrayList<>();
            for (int i = 0; i < 12; i++) asked.add(new Asked(r.nextInt(6), any(frames, 0), any(frames, 1), close(near), shift(kind, r.nextInt(5))));
            work.add(new Work(tree, asked));
        }
        each("frames on moving things", kind, work.stream().map(Work::tree).toList(), work.stream().map(Work::asked).toList());
        satellites.forEach(RustTles::close);
    }

    /** Satellites that are nowhere at some date, on orbits around the center of mass of two bodies: the samples for that center must be those of the later questions alone. */
    private void missing(FieldKind<?> kind, World world, List<Known> known, List<AbsoluteDate> centers, int n) {
        SplittableRandom own = Seeds.random(79);
        List<RustFrameTree> trees = new ArrayList<>();
        List<List<Asked>> questions = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false));
            AbsoluteDate near = centers.get(own.nextInt(centers.size()));
            Center[] p = PAIRS[own.nextInt(PAIRS.length)];
            Pair gcrf = known.get(0).in(tree), center = new Pair(new TwoBodiesBaryFrame(BodyFramesParity.body(p[0]), BodyFramesParity.body(p[1])), tree.barycenter(world.ephemeris, p[0], p[1]));
            Orbit orbit = null;
            for (int i = 0; i < 10000 && orbit == null; i++) {
                // so close to a parabola that Kepler's equation is not solved for each date
                double e = 1 + Math.pow(10, own.nextDouble(-15.5, -13));
                Orbit some = new CartesianOrbit(new KeplerianOrbit(own.nextDouble(6e6, 4e7) / (1 - e), e, own.nextDouble(0, 3), own.nextDouble(0, 6), own.nextDouble(0, 6), own.nextDouble(-0.1, 0.1), PositionAngleType.TRUE,
                    center.orekit(), near.shiftedBy(own.nextDouble(-3000, 3000)), Constants.EIGEN5C_EARTH_MU));
                try { some.getPosition(near, center.orekit()); } catch (OrekitException none) { orbit = some; }
            }
            Pair satellite = new Pair(new ExtendedPositionProviderAdapter(gcrf.orekit(), new Flying(orbit), "satellite"), tree.atOrbit(gcrf.rust(), null, center.rust(), orbit, "satellite"));
            List<Asked> asked = new ArrayList<>();
            for (int i = 0; i < 6; i++) {
                double[] shift = new double[kind.size];
                if (k % 2 == 1) for (int j = 1; j < shift.length; j++) shift[j] = own.nextDouble(-1, 1);
                asked.add(new Asked((k / 2 + i / 2) % 3, gcrf, i % 2 == 0 ? satellite : center, i % 2 == 0 ? near : near.shiftedBy(own.nextDouble(-1e6, 1e6)), shift));
            }
            trees.add(tree);
            questions.add(asked);
        }
        each("satellites that are nowhere", kind, trees, questions);
    }

    /** Many questions to each of some trees. */
    private void each(String name, FieldKind<?> kind, List<RustFrameTree> trees, List<List<Asked>> asked) {
        // what is kept depends on the order within one tree only
        double[][][] orekit = asked.stream().parallel().map(w -> w.stream().map(a -> orekit(kind, a)).toArray(double[][]::new)).toArray(double[][][]::new);
        List<double[]> got = new ArrayList<>();
        for (int i = 0; i < trees.size(); i++) { Collections.addAll(got, rust(kind, trees.get(i), asked.get(i))); trees.get(i).close(); }
        report(name + ", " + kind.name, got.toArray(double[][]::new), Arrays.stream(orekit).flatMap(Arrays::stream).toArray(double[][]::new));
    }

    /** Frames that keep the changes to another one, for dates that come again with the same derivatives or with others. */
    private void peers(FieldKind<?> kind, World world, List<Known> known, List<AbsoluteDate> dates, int n) {
        List<RustFrameTree> trees = new ArrayList<>();
        List<List<Asked>> questions = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false));
            AbsoluteDate near = any(dates);
            List<Pair> frames = new ArrayList<>(List.of(known.get(0).in(tree)));
            for (int i = 0; i < 4; i++) frames.add(FrameTreeParity.hang(r, tree, r.nextBoolean() ? known.get(r.nextInt(known.size())).in(tree) : any(frames, 0), near, "frame " + i));
            // those of FramesFactory stay as they are
            Pair from = any(frames, 1), to = r.nextBoolean() ? any(frames, 0) : known.get(r.nextInt(known.size())).in(tree);
            int size = r.nextInt(4);
            from.orekit().setPeerCaching(to.orekit(), size);
            tree.peer(from.rust(), to.rust(), size);
            Pair below = new Pair(new ExtendedPositionProviderAdapter(frames.getFirst().orekit(), new FrameAdapter(from.orekit()), "below"), tree.atOrigin(frames.getFirst().rust(), null, from.rust(), "below"));
            List<Asked> asked = new ArrayList<>();
            for (int i = 0; i < 12; i++) {
                if (i > 0 && r.nextInt(3) == 0) { Asked a = asked.get(r.nextInt(i)); asked.add(new Asked(r.nextInt(3), a.from, a.to, a.date, a.shift)); continue; }
                double[] shift = shift(kind, r.nextInt(5));
                if (r.nextInt(3) == 0) for (int j = 1; j < shift.length; j++) if (shift[j] == 0) shift[j] = -0.0;
                boolean other = r.nextInt(4) == 0;
                asked.add(new Asked(r.nextInt(3), other ? to : from, other ? below : to, r.nextBoolean() ? near : any(dates), shift));
            }
            trees.add(tree);
            questions.add(asked);
        }
        each("changes to a peer", kind, trees, questions);
    }

    /** Dates at which the y coordinate of the pole of 1996 is zero, while x is positive. */
    private static List<AbsoluteDate> crossings() {
        TimeVectorFunction pole = IERSConventions.IERS_1996.getXYSpXY2Function();
        EOPHistory corrections = FramesFactory.getEOPHistory(IERSConventions.IERS_1996, true);
        java.util.function.ToDoubleFunction<AbsoluteDate> y = d -> pole.value(d)[1] + corrections.getNonRotatingOriginNutationCorrection(d)[1];
        List<AbsoluteDate> all = new ArrayList<>();
        AbsoluteDate from = new AbsoluteDate(2001, 1, 1, TimeScalesFactory.getTAI());
        for (int day = 0; day < 8000; day++) {
            AbsoluteDate a = from.shiftedBy(86400.0 * day), b = a.shiftedBy(86400.0);
            double first = y.applyAsDouble(a);
            if (first * y.applyAsDouble(b) > 0) continue;
            while (b.durationFrom(a) > 1e-3) { AbsoluteDate middle = a.shiftedBy(b.durationFrom(a) / 2); if (first * y.applyAsDouble(middle) > 0) a = middle; else b = middle; }
            all.add(a);
        }
        return all;
    }

    /** Frames of the conventions of 1996, whose nutation has terms that are too small to show often. */
    private void old(FieldKind<?> kind, RustFrameTree tree, World world, List<AbsoluteDate> dates, int n) {
        List<Pair> frames = new ArrayList<>();
        for (Frame f : List.of(FramesFactory.getCIRF(IERSConventions.IERS_1996, true), FramesFactory.getTOD(IERSConventions.IERS_1996, true)))
            frames.add(new Pair(world.exact.get(f), tree.earth(world.context(IERSConventions.IERS_1996, false), (f == FramesFactory.getCIRF(IERSConventions.IERS_1996, true) ? RustEarthFrames.Name.CIRF : RustEarthFrames.Name.TOD).ordinal())));
        List<AbsoluteDate> crossings = crossings();
        List<Asked> asked = new ArrayList<>();
        for (int i = 0; i < 100 * n; i++) { Pair p = frames.get(i % 2); asked.add(new Asked(3 + i % 3, p, p, any(dates), shift(kind, 1 + i % 4))); }
        // where the pole crosses the x axis the frame hardly turns, and the smallest terms show
        for (int i = 0; i < 100 * n; i++) asked.add(new Asked(3 + i % 3, frames.getFirst(), frames.getFirst(), any(crossings).shiftedBy(c.uniform(-1, 1)), shift(kind, i % 4)));
        each("nutation of 1996", kind, tree, asked);
    }

    /** Places and orbits in other frames of the Earth and of bodies. */
    private void states(FieldKind<?> kind, RustFrameTree tree, List<Pair> earth, List<Pair> bodies, List<AbsoluteDate> centers, int n) throws Exception {
        List<Pair> frames = new ArrayList<>(earth);
        frames.addAll(bodies);
        FieldStateCases cases = new FieldStateCases(this, c);
        List<FieldStateCases.Item> items = cases.items(kind, frames, centers.stream().map(this::close).toList(), 5 * n);
        report("places and orbits in other frames, " + kind.name, FieldStateCases.rust(kind, tree, items), cases.orekit(kind, items));
    }

    // the searches for the points L1 and L2, with more functions, intervals and accuracies than those need

    private static final MethodHandle SEARCH_COUNT = Native.bind("orekit_rs_field_search_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle SEARCHES = Native.bind("orekit_rs_field_searches", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private static int searchCount(int what) { try { return (int) (long) SEARCH_COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** A function by its coefficients and its shape, where its zero is looked for, and how closely in how many steps. */
    record Search(double[] x, double[] accuracy, int shape, int most) { }

    private Search search(FieldKind<?> kind, int i) {
        double size = Math.pow(10, c.uniform(-3, 6)), root = size * c.uniform(-1, 1), other = size * c.uniform(-1, 1), away = size * c.uniform(0, 1), slope = c.uniform(-3, 3) / size;
        double start = i % 5 == 0 ? root + 0.1 * size * c.uniform(-1, 1) : size * c.uniform(-1, 1), far = Math.pow(10, c.uniform(0, 3)) * size;
        // (x - root) ((x - other)^2 + away^2), or a line
        double[] f = i % 3 == 0 ? new double[] {-slope * root, slope, 0, 0}
            : new double[] {-root * (other * other + away * away), other * other + away * away + 2 * root * other, -root - 2 * other, 1};
        if (i % 3 > 0) for (int j = 0; j < 4; j++) f[j] *= slope / size / size;
        double[] values = {f[0], f[1], f[2], f[3], start, start - far * c.uniform(0, 1), start + far * c.uniform(0, 1), i % 50 == 1 ? -c.random.nextInt(2) : size * Math.pow(10, c.uniform(-2, 0)), List.of(0.0, 1.0, 1.0, 1.5, 2.0).get(c.random.nextInt(5))};
        double[] x = new double[values.length * kind.size];
        for (int j = 0; j < values.length; j++) {
            x[j * kind.size] = values[j];
            if (i % 7 > 0) for (int k = 1; k < kind.size; k++) x[j * kind.size + k] = values[j] * c.uniform(-1, 1);
        }
        double[] accuracy = {size * List.of(0.0, 1e-14, 1e-9, 1e-3).get(c.random.nextInt(4)), List.of(0.0, 1e-14, 1e-6, 1e-3, 1e-2).get(c.random.nextInt(5)), List.of(0.0, 0.0, 1e-15, 1e-6).get(c.random.nextInt(4))};
        return new Search(x, accuracy, c.random.nextInt(3), i % 20 == 2 ? 1 + c.random.nextInt(12) : 1000);
    }

    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Search s) {
        T[] x = new Numbers<>(kind, s.x).some(searchCount(0));
        T zero = kind.field.getZero();
        CalculusFieldUnivariateFunction<T> f = at -> {
            T y = x[3].multiply(at).add(x[2]).multiply(at).add(x[1]).multiply(at).add(x[0]);
            return s.shape == 0 ? y : s.shape == 1 ? y.multiply(y).multiply(y) : y.divide(y.multiply(y).add(1));
        };
        var solver = new FieldBracketingNthOrderBrentSolver<>(zero.newInstance(s.accuracy[1]), zero.newInstance(s.accuracy[0]), zero.newInstance(s.accuracy[2]), 5);
        Results<T> r = new Results<>(kind);
        r.orNothing(2, () -> { T[] ends = UnivariateSolverUtils.bracket(f, x[4], x[5], x[6], x[7], x[8], s.most); r.put(ends[0]); r.put(ends[1]); });
        r.orNothing(1, () -> r.put(solver.solve(s.most, f, x[5], x[6], AllowedSolution.ANY_SIDE)));
        r.orNothing(1, () -> { T[] ends = UnivariateSolverUtils.bracket(f, x[4], x[5], x[6], x[7], x[8], s.most); r.put(solver.solve(s.most, f, ends[0], ends[1], AllowedSolution.ANY_SIDE)); });
        return r.row(searchCount(1));
    }

    private void searches(FieldKind<?> kind, int n) {
        List<Search> all = new ArrayList<>();
        for (int i = 0; i < n; i++) all.add(search(kind, i));
        double[][] rust;
        try (Arena arena = Arena.ofConfined()) {
            int given = searchCount(0) * kind.size, results = searchCount(1) * kind.size;
            MemorySegment x = arena.allocate(JAVA_DOUBLE, (long) n * given), accuracy = arena.allocate(JAVA_DOUBLE, 3L * n), limits = arena.allocate(JAVA_INT, 2L * n), out = arena.allocate(JAVA_DOUBLE, (long) n * results);
            for (int i = 0; i < n; i++) {
                Search s = all.get(i);
                MemorySegment.copy(s.x, 0, x, JAVA_DOUBLE, 8L * i * given, given);
                MemorySegment.copy(s.accuracy, 0, accuracy, JAVA_DOUBLE, 24L * i, 3);
                limits.setAtIndex(JAVA_INT, 2L * i, s.shape);
                limits.setAtIndex(JAVA_INT, 2L * i + 1, s.most);
            }
            try { SEARCHES.invokeExact(kind.code, (long) n, x, accuracy, limits, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            rust = RustFrameTree.rows(out, n, results);
        }
        double[][] orekit = all.stream().map(s -> orekit(kind, s)).toArray(double[][]::new);
        report("searches for zeros, " + kind.name, rust, orekit);
        for (int j = 0; j < orekit[0].length; j += kind.size) { int at = j; long found = Arrays.stream(orekit).filter(row -> Double.isFinite(row[at])).count(); c.expect("searches for zeros, " + kind.name + ": result " + at / kind.size + " found " + found + " times of " + n, found > n / 4); }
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
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("steps", "earth", "old", "trees", "tables", "bodies", "poles", "formulas", "moving", "peers", "states", "searches", "series", "nested");
        // the formulas have random numbers of their own, so that the other parts keep theirs
        FieldFrameParity p = new FieldFrameParity(77), own = new FieldFrameParity(157), last = new FieldFrameParity(203), nested = new FieldFrameParity(211);
        var tally = new AlmanacFramesParity.Tally();
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        boolean far = parts.stream().anyMatch(List.of("bodies", "moving", "missing", "poles", "formulas", "states")::contains);
        List<AbsoluteDate> wide = EarthFramesParity.dates(3000, 5, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true)), special = wide.subList(0, 300);
        try (World world = new World(data, far ? new AbsoluteDate(1995, 1, 1, TimeScalesFactory.getTDB()) : start, far ? new AbsoluteDate(2030, 1, 1, TimeScalesFactory.getTDB()) : start.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            List<Known> known = world.earth();
            List<Pair> earth = known.stream().map(k -> k.in(tree)).toList();
            List<Known> all = new ArrayList<>(known);
            if (far) { all.addAll(world.bodies()); all.addAll(points(world)); }
            List<Pair> bodies = all.subList(known.size(), all.size()).stream().map(k -> k.in(tree)).toList();
            List<AbsoluteDate> centers = p.centers();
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
                if (parts.contains("tables")) p.tables(kind, world, known, wide, n, false);
                if (parts.contains("old")) p.old(kind, tree, world, wide, n);
                if (parts.contains("bodies")) { p.bodies(kind, world, tree, bodies, earth, centers, n); p.places(kind, world, centers, n); }
                if (parts.contains("poles")) p.poles(kind, world, centers, n);
                if (parts.contains("formulas")) own.formulas(kind, world, centers, n, tally);
                if (parts.contains("moving")) p.moving(kind, world, all, centers, n);
                if (parts.contains("moving") || parts.contains("missing")) p.missing(kind, world, known, centers, n);
                if (parts.contains("peers")) p.peers(kind, world, known, wide, n);
                if (parts.contains("states")) p.states(kind, tree, earth, bodies, centers, n);
                if (parts.contains("series")) last.series(kind, world, tree, earth, wide, n);
                if (parts.contains("searches")) p.searches(kind, 20 * n);
                if (parts.contains("nested")) nested.tables(kind, world, known, wide, n, true);
            }
            if (args.length == 0) for (FieldKind<?> kind : FieldOrbitParity.kinds()) if (kind.size > 1) {
                Pair gcrf = earth.get(0);
                p.speed(kind, tree, "GCRF to ITRF", gcrf, new Known(world.exact.get(FramesFactory.getITRF(IERSConventions.IERS_2010, true)), t -> t.earth(world.context(IERSConventions.IERS_2010, false), RustEarthFrames.Name.ITRF.ordinal())).in(tree), start);
                p.speed(kind, tree, "GCRF to TEME", gcrf, earth.getLast(), start);
            }
        }
        if (parts.contains("formulas")) {
            // few cases do not have all
            if (n >= 50) { FormulaPolesParity.Sample.want(tally); tally.want("points of two bodies"); }
            tally.report();
            p.c.failures += own.c.failures + ForceParity.failures;
        }
        p.c.failures += last.c.failures + nested.c.failures;
        p.c.finish();
    }
}
