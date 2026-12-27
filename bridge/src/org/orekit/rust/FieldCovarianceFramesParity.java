package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.propagation.covariance.FieldStateCovariance;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FieldSpacecraftCases.Given;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares covariances with derivatives with Orekit bit for bit: in frames of all kinds, in local orbital frames, and after some time. Changes of elements alone are in FieldEncounterParity. */
public final class FieldCovarianceFramesParity {
    private static final MethodHandle FRAMES = Native.bind("orekit_rs_field_covariance_frames", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = FieldSpacecraftCases.GIVEN, WIDTH = GIVEN + 37, RESULTS = 2 + 2 * 36;

    private final EnvironmentCheck c = new EnvironmentCheck(117);
    private final SplittableRandom r = c.random;
    private final FieldSpacecraftCases cases = new FieldSpacecraftCases(c);

    /** What a covariance is about: a frame with elements and angle, or a local orbital frame. */
    private record About(Pair frame, int lof, int set, int angle) {
        int[] numbers() { return new int[] {frame == null ? -1 : frame.rust(), lof, set, angle}; }
    }

    /** A state, the numbers of the covariance and the time, what it is about and what it should be about. */
    private record One(Given state, double[] numbers, About from, About to) { }

    private static <T extends CalculusFieldElement<T>> void put(Results<T> r, FieldMatrix<T> m) { for (T[] row : m.getData()) for (T x : row) r.put(x); }

    private <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, List<Pair> frames, One one) {
        Results<T> r = new Results<>(kind);
        FieldSpacecraftState<T> state = FieldSpacecraftCases.read(kind, new Numbers<>(kind, one.state.x()), one.state);
        FieldOrbit<T> orbit = state == null ? null : state.getOrbit();
        Numbers<T> in = new Numbers<>(kind, one.numbers);
        FieldMatrix<T> m = MatrixUtils.createFieldMatrix(kind.field, 6, 6);
        for (int i = 0; i < 6; i++) m.setRow(i, in.some(6));
        T dt = in.next();
        FieldStateCovariance<T> covariance = orbit == null ? null : FieldSpacecraftCases.orNull(() -> one.from.frame == null ? new FieldStateCovariance<>(m, orbit.getDate(), LOFType.values()[one.from.lof])
            : new FieldStateCovariance<>(m, orbit.getDate(), one.from.frame.orekit(), FieldOrbitCases.SETS[one.from.set], FieldOrbitCases.ANGLES[one.from.angle]));
        FieldSpacecraftCases.orNothing(r, 2 + 36, () -> {
            if (covariance == null) throw new NoSuchElementException();
            FieldStateCovariance<T> there = one.to.frame == null ? covariance.changeCovarianceFrame(orbit, LOFType.values()[one.to.lof]) : covariance.changeCovarianceFrame(orbit, one.to.frame.orekit());
            r.put(there.getFrame() == null ? -1 : FieldSpacecraftCases.number(frames, there.getFrame()));
            r.put(there.getOrbitParamsType() == OrbitParamsType.CARTESIAN ? 1 : 0);
            put(r, there.getMatrix());
        });
        FieldSpacecraftCases.orNothing(r, 36, () -> {
            if (covariance == null) throw new NoSuchElementException();
            put(r, covariance.shiftedBy(kind.field, orbit, dt).getMatrix());
        });
        return r.row(RESULTS);
    }

    private double[][] rust(FieldKind<?> kind, RustFrameTree tree, List<One> all) {
        int n = all.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment x = arena.allocate(JAVA_DOUBLE, (long) n * WIDTH * kind.size), dates = arena.allocate(JAVA_LONG, 4L * n), choices = arena.allocate(JAVA_INT, (long) n * FieldSpacecraftCases.CHOICES);
            MemorySegment about = arena.allocate(JAVA_INT, 8L * n), out = arena.allocate(JAVA_DOUBLE, (long) n * RESULTS * kind.size);
            for (int i = 0; i < n; i++) {
                One one = all.get(i);
                long at = (long) i * WIDTH * kind.size;
                MemorySegment.copy(one.state.x(), 0, x, JAVA_DOUBLE, 8 * at, GIVEN * kind.size);
                MemorySegment.copy(one.numbers, 0, x, JAVA_DOUBLE, 8 * (at + (long) GIVEN * kind.size), 37 * kind.size);
                FieldCoordinateCases.write(dates, 4L * i, one.state.date());
                FieldCoordinateCases.write(dates, 4L * i + 2, one.state.turned());
                FieldSpacecraftCases.write(choices, i, one.state);
                MemorySegment.copy(one.from.numbers(), 0, about, JAVA_INT, 32L * i, 4);
                MemorySegment.copy(one.to.numbers(), 0, about, JAVA_INT, 32L * i + 16, 4);
            }
            FRAMES.invokeExact(tree.handle, kind.code, (long) n, x, dates, choices, about, out);
            return RustFrameTree.rows(out, n, RESULTS * kind.size);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private Pair any(List<Pair> frames) { return frames.get(r.nextInt(frames.size())); }

    private About about(List<Pair> frames, List<Pair> inertial, boolean open) {
        if (r.nextInt(3) == 0) return new About(null, r.nextInt(LOFType.values().length), 0, 0);
        Pair frame = r.nextBoolean() ? any(inertial) : any(frames);
        // only coordinates in a frame that is not inertial, with a few errors
        int set = frame.orekit().isPseudoInertial() || r.nextInt(12) == 0 ? r.nextInt(open ? 2 : 4) : 0;
        return new About(frame, 0, set, r.nextInt(3));
    }

    private void all(FieldKind<?> kind, RustFrameTree tree, List<Pair> frames, List<Pair> inertial, List<AbsoluteDate> dates, int n) {
        List<One> all = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            Orbit orbit = FrameTreeParity.orbit(r, FramesFactory.getGCRF(), dates.get(r.nextInt(dates.size())));
            boolean open = orbit.getE() > 1;
            Pair in = any(inertial);
            Given state = cases.given(kind, r.nextInt(3), r.nextInt(open ? 2 : 4), r.nextInt(3), orbit, new TimeStampedAngularCoordinates(orbit.getDate(), cases.rotation(), Vector3D.ZERO, Vector3D.ZERO), 1000, 0, in, in,
                new int[] {-1, -1, -1, -1, -1, -1}, cases.shift(kind), orbit.getDate());
            double[] numbers = new double[37 * kind.size];
            for (int j = 0; j < 6; j++) for (int k = 0; k < 6; k++) cases.put(numbers, kind.size, 6 * j + k, r.nextInt(12) == 0 ? 0 : c.uniform(-1, 1) * (j < 3 ? 100 : 0.1) * (k < 3 ? 100 : 0.1));
            cases.put(numbers, kind.size, 36, r.nextInt(12) == 0 ? 0 : c.uniform(-1, 1) * Math.pow(10, c.uniform(0, 4.5)));
            About from = about(frames, inertial, open), to = r.nextInt(8) == 0 ? from : about(frames, inertial, open);
            all.add(new One(state, numbers, from, to));
        }
        double[][] got = rust(kind, tree, all), want = IntStream.range(0, n).parallel().mapToObj(i -> orekit(kind, frames, all.get(i))).toArray(double[][]::new);
        long refused = Arrays.stream(want).filter(w -> Double.isNaN(w[0])).count();
        c.compare("covariances, " + kind.name + " (" + refused + " refused)", n, c.rows(n, i -> got[i]), i -> want[i]);
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        FieldCovarianceFramesParity p = new FieldCovarianceFramesParity();
        Path data = Setup.orekitData();
        List<AbsoluteDate> dates = EarthFramesParity.dates(300, 5, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        try (World world = new World(data, start, start.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            List<Known> known = world.earth();
            List<Pair> frames = new ArrayList<>(List.of(known.getFirst().in(tree), known.getLast().in(tree)));
            for (int i = 1; i < known.size(); i += 5) { Pair f = known.get(i).in(tree); if (frames.stream().noneMatch(g -> g.rust() == f.rust() || g.orekit() == f.orekit())) frames.add(f); }
            for (int i = 0; i < 8; i++) frames.add(FrameTreeParity.hang(p.r, tree, p.any(frames), dates.get(p.r.nextInt(dates.size())), "frame " + i));
            List<Pair> inertial = frames.stream().filter(f -> f.orekit().isPseudoInertial()).toList();
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.all(kind, tree, frames, inertial, dates, n);
        }
        p.c.finish();
    }
}
