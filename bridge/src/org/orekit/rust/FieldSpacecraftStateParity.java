package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FieldSpacecraftCases.Given;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares states of satellites with derivatives with Orekit bit for bit: the value and every derivative, for all types of numbers. These are states with orbits of all kinds or places in any
 * frame, their attitude, mass, additional data and rates, what they give in other frames and at other dates, what Orekit refuses, and the interpolation between states.
 */
public final class FieldSpacecraftStateParity {
    private static final MethodHandle PAIRS = Native.bind("orekit_rs_field_spacecraft", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle BETWEEN = Native.bind("orekit_rs_field_spacecraft_between", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = FieldSpacecraftCases.GIVEN, STATE = FieldSpacecraftCases.STATE, RESULTS = FieldSpacecraftCases.count(2);

    private final EnvironmentCheck c = new EnvironmentCheck(110);
    private final SplittableRandom r = c.random;
    private final FieldSpacecraftCases cases = new FieldSpacecraftCases(c);

    /** Two states, a time to shift by with derivatives and one without, and another frame. */
    private record Two(Given a, Given b, double[] dt, double seconds, Pair to) { }

    /** States, a date, the frames and rules as the Rust side wants them, and the thresholds. */
    private record Between(List<Given> samples, AbsoluteDate date, double[] shift, Pair[] frames, int[] rules, double[] limits) { }

    /** The state with the derivatives of its first numbers as rows of a transition matrix (DerivativeStateUtils), which only exists for one type of numbers. */
    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> FieldSpacecraftState<T> varied(FieldKind<T> kind, FieldSpacecraftState<T> a, Two two, AttitudeProvider law) {
        if (kind.code < 1 || kind.code > 4) throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR);
        double[][] rows = new double[two.seconds < 0 ? 6 : 7][];
        for (int i = 0; i < rows.length; i++) rows[i] = Arrays.copyOfRange(two.a.x(), i * kind.size + 1, (i + 1) * kind.size);
        var matrix = new org.hipparchus.linear.Array2DRowRealMatrix(rows.length, Math.max(1, kind.size - 1)) {
            public int getColumnDimension() { return kind.size - 1; }
            public double[] getRow(int i) { return rows[i]; }
        };
        return (FieldSpacecraftState<T>) DerivativeStateUtils.buildSpacecraftStateTransitionGradient(a.toSpacecraftState(), matrix, law);
    }

    private <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, List<Pair> frames, Two two) {
        Results<T> r = new Results<>(kind);
        FieldSpacecraftState<T> a = FieldSpacecraftCases.read(kind, new Numbers<>(kind, two.a.x()), two.a), b = FieldSpacecraftCases.read(kind, new Numbers<>(kind, two.b.x()), two.b);
        if (a == null || b == null) { for (int i = 0; i < RESULTS; i++) r.put(Double.NaN); return r.row(RESULTS); }
        T dt = kind.read(two.dt, 0);
        AbsoluteDate date = two.a.date();
        Frame to = two.to.orekit();
        for (Supplier<FieldSpacecraftState<T>> s : List.<Supplier<FieldSpacecraftState<T>>>of(() -> a, () -> a.isOrbitDefined() ? new FieldSpacecraftState<>(a.getOrbit()) : new FieldSpacecraftState<>(a.getAbsPVA()),
            () -> a.withAttitude(b.getAttitude()), () -> a.shiftedBy(two.seconds), () -> a.shiftedBy(dt), () -> new FieldSpacecraftState<>(kind.field, a.toSpacecraftState()), () -> varied(kind, a, two, null), () -> varied(kind, a, two, new FrameAlignedProvider(to)))) cases.describe(r, frames, date, true, s);
        for (Runnable run : List.<Runnable>of(() -> { if (a.isOrbitDefined()) new FieldSpacecraftState<>(a.getOrbit(), a.getAttitude()); else new FieldSpacecraftState<>(a.getAbsPVA(), a.getAttitude()); },
            () -> a.ensureCompatibleAdditionalStates(b), () -> b.ensureCompatibleAdditionalStates(a), () -> { for (String name : FieldSpacecraftCases.NAMES) a.getAdditionalState(name); })) r.put(FieldSpacecraftCases.works(run) ? 1 : 0);
        FieldSpacecraftCases.orNothing(r, 19, () -> FieldTransformParity.put(r, a.toTransform()));
        FieldSpacecraftCases.orNothing(r, 7, () -> { FieldStaticTransform<T> t = a.toStaticTransform(); r.vector(t.getTranslation()); r.rotation(t.getRotation()); });
        FieldSpacecraftCases.orNothing(r, 3, () -> {
            // the position of a place stays in its own frame in Orekit, see F233
            if (a.isOrbitDefined() || to == a.getFrame()) r.vector(a.getPosition(to));
            else r.vector(a.getFrame().getStaticTransformTo(to, a.getDate()).transformPosition(a.getPosition()));
        });
        FieldSpacecraftCases.orNothing(r, 10, () -> { TimeStampedFieldPVCoordinates<T> pv = a.getPVCoordinates(to); r.put(pv.getDate().durationFrom(date)); r.place(pv); });
        for (Supplier<FieldAttitude<T>> s : List.<Supplier<FieldAttitude<T>>>of(() -> a.getAttitude().withReferenceFrame(to), () -> new FrameAlignedProvider(to).getAttitude(null, a.getDate(), a.getFrame())))
            FieldSpacecraftCases.orNothing(r, 12, () -> { FieldAttitude<T> t = s.get(); r.put(t.getReferenceFrame() == to ? 1 : 0); r.put(t.getDate().durationFrom(date)); r.turn(t.getOrientation()); });
        return r.row(RESULTS);
    }

    private <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, List<Pair> frames, Between a) {
        Results<T> r = new Results<>(kind);
        List<FieldSpacecraftState<T>> samples = a.samples.stream().map(g -> FieldSpacecraftCases.read(kind, new Numbers<>(kind, g.x()), g)).toList();
        int[] k = a.rules;
        double most = a.limits[1];
        cases.describe(r, frames, a.date, false, () -> {
            if (samples.contains(null)) throw new NoSuchElementException();
            CartesianDerivativesFilter moving = CartesianDerivativesFilter.getFilter(k[10]);
            AngularDerivativesFilter turning = AngularDerivativesFilter.getFilter(k[11]);
            return new FieldSpacecraftStateInterpolator<T>(k[4], a.limits[0], a.frames[0].orekit(),
                k[5] == 0 ? null : new FieldOrbitHermiteInterpolator<>(k[5], most, a.frames[1].orekit(), moving),
                k[6] == 0 ? null : new FieldAbsolutePVCoordinatesHermiteInterpolator<>(k[6], most, a.frames[2].orekit(), moving),
                k[7] == 0 ? null : new TimeStampedFieldHermiteInterpolator<>(k[7], most),
                k[8] == 0 ? null : new FieldAttitudeInterpolator<T>(a.frames[3].orekit(), new TimeStampedFieldAngularCoordinatesHermiteInterpolator<T>(k[8], most, turning)),
                k[9] == 0 ? null : new TimeStampedFieldHermiteInterpolator<>(k[9], most)).interpolate(FieldCoordinateCases.at(kind, a.date, kind.read(a.shift, 0)), samples);
        });
        return r.row(STATE);
    }

    private double[][] rust(FieldKind<?> kind, RustFrameTree tree, List<Two> all) {
        int n = all.size(), width = 2 * GIVEN + 1;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment x = arena.allocate(JAVA_DOUBLE, (long) n * width * kind.size), dates = arena.allocate(JAVA_LONG, 8L * n), choices = arena.allocate(JAVA_INT, 2L * n * FieldSpacecraftCases.CHOICES);
            MemorySegment to = arena.allocate(JAVA_INT, n), seconds = arena.allocate(JAVA_DOUBLE, n), out = arena.allocate(JAVA_DOUBLE, (long) n * RESULTS * kind.size);
            for (int i = 0; i < n; i++) {
                Two two = all.get(i);
                long at = (long) i * width * kind.size;
                MemorySegment.copy(two.a.x(), 0, x, JAVA_DOUBLE, 8 * at, GIVEN * kind.size);
                MemorySegment.copy(two.b.x(), 0, x, JAVA_DOUBLE, 8 * (at + (long) GIVEN * kind.size), GIVEN * kind.size);
                MemorySegment.copy(two.dt, 0, x, JAVA_DOUBLE, 8 * (at + 2L * GIVEN * kind.size), kind.size);
                int k = 0;
                for (AbsoluteDate date : List.of(two.a.date(), two.a.turned(), two.b.date(), two.b.turned())) FieldCoordinateCases.write(dates, 8L * i + 2 * k++, date);
                FieldSpacecraftCases.write(choices, 2L * i, two.a);
                FieldSpacecraftCases.write(choices, 2L * i + 1, two.b);
                to.setAtIndex(JAVA_INT, i, two.to.rust());
                seconds.setAtIndex(JAVA_DOUBLE, i, two.seconds);
            }
            PAIRS.invokeExact(tree.handle, kind.code, (long) n, x, dates, choices, to, seconds, out);
            return RustFrameTree.rows(out, n, RESULTS * kind.size);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private double[] rust(FieldKind<?> kind, RustFrameTree tree, Between a) {
        int m = a.samples.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment x = arena.allocate(JAVA_DOUBLE, (long) (m * GIVEN + 1) * kind.size), dates = arena.allocate(JAVA_LONG, 4L * m + 2), choices = arena.allocate(JAVA_INT, (long) m * FieldSpacecraftCases.CHOICES);
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) STATE * kind.size);
            for (int i = 0; i < m; i++) {
                Given g = a.samples.get(i);
                MemorySegment.copy(g.x(), 0, x, JAVA_DOUBLE, 8L * i * GIVEN * kind.size, GIVEN * kind.size);
                FieldCoordinateCases.write(dates, 4L * i, g.date());
                FieldCoordinateCases.write(dates, 4L * i + 2, g.turned());
                FieldSpacecraftCases.write(choices, i, g);
            }
            MemorySegment.copy(a.shift, 0, x, JAVA_DOUBLE, 8L * m * GIVEN * kind.size, kind.size);
            FieldCoordinateCases.write(dates, 4L * m, a.date);
            int[] rules = a.rules.clone();
            for (int i = 0; i < 4; i++) rules[i] = a.frames[i].rust();
            BETWEEN.invokeExact(tree.handle, kind.code, 1L, (long) m, x, dates, choices, arena.allocateFrom(JAVA_INT, rules), arena.allocateFrom(JAVA_DOUBLE, a.limits), out);
            return out.toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private Pair any(List<Pair> frames) { return frames.get(r.nextInt(frames.size())); }

    /** An orbit as it is given in a frame, whatever that is. */
    private Orbit orbit(AbsoluteDate date) { return FrameTreeParity.orbit(r, FramesFactory.getGCRF(), date); }

    private TimeStampedAngularCoordinates turn(AbsoluteDate date) {
        return new TimeStampedAngularCoordinates(date, cases.rotation(), r.nextInt(5) == 0 ? Vector3D.ZERO : FrameTreeParity.vector(r, 1e-3), r.nextInt(3) == 0 ? Vector3D.ZERO : FrameTreeParity.vector(r, 1e-6));
    }

    private Given one(FieldKind<?> kind, List<Pair> frames, List<Pair> inertial, Orbit orbit, Pair in, int[] lengths) {
        boolean open = orbit.getE() > 1;
        int way = r.nextInt(4), set = r.nextInt(open ? 2 : 4);
        if (way < 3 && !in.orekit().isPseudoInertial() && r.nextInt(10) != 0) in = any(inertial);
        // dates that are just near enough, and just not
        double apart = switch (r.nextInt(8)) { case 0 -> 100e-9; case 1 -> -100e-9; case 2 -> r.nextBoolean() ? 100.001e-9 : -100.001e-9; case 3 -> c.uniform(-2e-7, 2e-7); default -> 0; };
        AbsoluteDate turned = orbit.getDate().shiftedBy(apart);
        return cases.given(kind, way, set, r.nextInt(3), orbit, turn(turned), c.uniform(10, 3000), r.nextInt(3) == 0 ? 0 : c.uniform(-1, 0.1), in, r.nextInt(10) == 0 ? any(frames) : in, lengths, cases.shift(kind), turned);
    }

    private void pairs(FieldKind<?> kind, RustFrameTree tree, List<Pair> frames, List<Pair> inertial, List<AbsoluteDate> dates, int n) {
        List<Two> all = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            Orbit orbit = orbit(dates.get(r.nextInt(dates.size())));
            Pair in = any(frames);
            int[] lengths = cases.lengths(r.nextInt(4) != 0), others = lengths.clone();
            if (r.nextInt(3) == 0) others[r.nextInt(6)] = r.nextInt(-1, 4);
            else if (r.nextInt(4) == 0) others = cases.lengths(true);
            Given a = one(kind, frames, inertial, orbit, in, lengths), b = one(kind, frames, inertial, r.nextInt(3) == 0 ? orbit(dates.get(r.nextInt(dates.size()))) : orbit, r.nextInt(4) == 0 ? any(frames) : a.in(), others);
            double[] dt = cases.shift(kind);
            dt[0] *= Math.pow(10, c.uniform(0, 4));
            all.add(new Two(a, b, dt, r.nextInt(8) == 0 ? 0 : c.uniform(-5000, 5000), r.nextInt(6) == 0 ? a.in() : any(frames)));
        }
        double[][] got = rust(kind, tree, all), want = IntStream.range(0, n).parallel().mapToObj(i -> orekit(kind, frames, all.get(i))).toArray(double[][]::new);
        long refused = Arrays.stream(want).filter(w -> Double.isNaN(w[0])).count();
        c.compare("states, " + kind.name + " (" + refused + " refused at once)", n, c.rows(n, i -> got[i]), i -> want[i]);
    }

    /** States on the way of one satellite, with a few errors on purpose. */
    private Between between(FieldKind<?> kind, List<Pair> frames, List<Pair> inertial, AbsoluteDate start) {
        int m = r.nextInt(1, 7), way = r.nextInt(4);
        Orbit orbit = orbit(start);
        int set = r.nextInt(orbit.getE() > 1 ? 2 : 4), angle = r.nextInt(3);
        Pair in = any(way == 3 ? frames : inertial);
        int[] lengths = cases.lengths(false);
        TimeStampedAngularCoordinates turn = turn(start);
        double step = c.uniform(1, 300);
        boolean still = r.nextInt(4) == 0;
        double[] same = cases.shift(kind);
        same[0] = 0;
        int wrong = r.nextInt(4) == 0 ? r.nextInt(m) : -1, how = r.nextInt(6);
        List<Given> samples = new ArrayList<>();
        for (int i = 0; i < m; i++) {
            double t = i * step + (still ? 0 : c.uniform(-0.3, 0.3) * step);
            if (i == wrong && how == 0 && i > 0) t = samples.get(i - 1).date().durationFrom(start);
            Orbit here = orbit.shiftedBy(t);
            if (i == wrong && how == 1) here = FieldOrbitCases.SETS[0].mapArrayToOrbit(array(here), null, PositionAngleType.MEAN, here.getDate(), here.getMu() * 1.001, here.getFrame());
            int[] own = lengths;
            if (i == wrong && how == 2) own = cases.lengths(false);
            // other values of what is not a number, but of the same type
            else { own = lengths.clone(); for (int k = 0; k < 3; k++) if (own[k] >= 10) own[k] = own[k] / 10 * 10 + r.nextInt(9); }
            Pair frame = i == wrong && how == 3 ? any(way == 3 ? List.of(in) : inertial) : in;
            AbsoluteDate turned = here.getDate().shiftedBy(r.nextInt(6) == 0 ? c.uniform(-1.05e-7, 1.05e-7) : 0);
            samples.add(cases.given(kind, i == wrong && how == 4 ? 3 - way : way, i > 0 && r.nextInt(8) == 0 && orbit.getE() < 1 ? r.nextInt(4) : set, angle, here, turn.shiftedBy(t), 1000 - 0.1 * t, -0.1, frame, i == wrong && how == 5 ? any(frames) : frame, own, r.nextInt(3) == 0 ? cases.shift(kind) : same, turned));
        }
        // not in the order of dates: this means something only if all states are used, since the search for the nearest ones needs that order
        if (m > 1 && r.nextInt(8) == 0) Collections.swap(samples, r.nextInt(m), r.nextInt(m));
        double end = samples.getLast().date().durationFrom(start), first = samples.getFirst().date().durationFrom(start), threshold = r.nextBoolean() ? 1e-3 : step;
        double at = switch (r.nextInt(8)) {
            case 0 -> samples.get(r.nextInt(m)).date().durationFrom(start);
            case 1 -> first - c.uniform(0, 1.3) * threshold;
            case 2 -> end + c.uniform(0, 1.3) * threshold;
            default -> c.uniform(first, end);
        };
        int[] rules = new int[12];
        for (int k = 4; k < 10; k++) rules[k] = r.nextInt(12) == 0 ? 0 : r.nextInt(25) == 0 ? m + 1 : r.nextInt(1, m + 1);
        // often all alike, as the short constructors have it
        if (r.nextInt(3) == 0) Arrays.fill(rules, 4, 10, Math.max(1, r.nextInt(m + 1)));
        // only one part, so that the number of points of the whole counts
        if (r.nextInt(10) == 0) { Arrays.fill(rules, 5, 10, 0); rules[way == 3 ? 6 : 5] = r.nextInt(1, m + 1); }
        if (rules[4] == 0) rules[4] = 1;
        for (int i = 1; i < m; i++) if (when(kind, samples.get(i)).isBefore(when(kind, samples.get(i - 1)))) for (int k = 4; k < 10; k++) if (rules[k] > 0) rules[k] = m;
        rules[10] = r.nextInt(3);
        rules[11] = r.nextInt(3);
        Pair out = r.nextInt(3) == 0 ? any(inertial) : r.nextInt(20) == 0 ? any(frames) : in.orekit().isPseudoInertial() ? in : any(inertial);
        Pair free = r.nextInt(3) == 0 ? any(frames) : r.nextBoolean() ? in : out;
        Pair[] to = {r.nextInt(6) == 0 ? any(frames) : way == 3 ? free : out, out, free, r.nextInt(6) == 0 ? any(frames) : way == 3 ? free : out};
        return new Between(samples, start.shiftedBy(at), r.nextInt(3) == 0 ? cases.shift(kind) : same, to, rules, new double[] {threshold, r.nextInt(6) == 0 ? threshold * c.uniform(0, 1) : threshold});
    }

    /** The date of a state, with what it is shifted by. */
    private static AbsoluteDate when(FieldKind<?> kind, Given g) { return g.date().shiftedBy(g.x()[22 * kind.size]); }

    private static double[] array(Orbit o) {
        double[] y = new double[6];
        OrbitParamsType.CARTESIAN.mapOrbitToArray(o, PositionAngleType.MEAN, y, new double[6]);
        return y;
    }

    private void interpolations(FieldKind<?> kind, RustFrameTree tree, List<Pair> frames, List<Pair> inertial, List<AbsoluteDate> dates, int n) {
        List<Between> all = new ArrayList<>();
        for (int i = 0; i < n; i++) all.add(between(kind, frames, inertial, dates.get(r.nextInt(dates.size()))));
        double[][] got = all.stream().map(a -> rust(kind, tree, a)).toArray(double[][]::new), want = IntStream.range(0, n).parallel().mapToObj(i -> orekit(kind, frames, all.get(i))).toArray(double[][]::new);
        long refused = Arrays.stream(want).filter(w -> Double.isNaN(w[0])).count();
        c.compare("interpolation, " + kind.name + " (" + refused + " refused)", n, c.rows(n, i -> got[i]), i -> want[i]);
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("states", "interpolation");
        FieldSpacecraftStateParity p = new FieldSpacecraftStateParity();
        Path data = Setup.orekitData();
        List<AbsoluteDate> dates = EarthFramesParity.dates(300, 5, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        try (World world = new World(data, start, start.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            // some frames of the Earth, and frames of the user below them
            List<Known> known = world.earth();
            List<Pair> frames = new ArrayList<>(List.of(known.getFirst().in(tree), known.getLast().in(tree)));
            for (int i = 1; i < known.size(); i += 5) { Pair f = known.get(i).in(tree); if (frames.stream().noneMatch(g -> g.rust() == f.rust() || g.orekit() == f.orekit())) frames.add(f); }
            for (int i = 0; i < 8; i++) frames.add(FrameTreeParity.hang(p.r, tree, p.any(frames), dates.get(p.r.nextInt(dates.size())), "frame " + i));
            List<Pair> inertial = frames.stream().filter(f -> f.orekit().isPseudoInertial()).toList();
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) {
                if (parts.contains("states")) p.pairs(kind, tree, frames, inertial, dates, n);
                if (parts.contains("interpolation")) p.interpolations(kind, tree, frames, inertial, dates, 2 * n);
            }
        }
        p.c.finish();
    }
}
