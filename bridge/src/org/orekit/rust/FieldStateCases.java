package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.Field;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.FieldVector3D;
import org.hipparchus.util.FastMath;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.Pair;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** The part of {@link FieldFrameParity} about places and orbits with derivatives that are wanted in another frame. */
final class FieldStateCases {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_state_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle STATES = Native.bind("orekit_rs_field_tree_states", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = count(0), RESULTS = count(1), CHOICES = count(2);

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** A place in one frame and an orbit in an inertial one, both wanted in a third one, at two dates; how the orbit is made, its elements and angle. */
    record Item(double[] x, AbsoluteDate date, AbsoluteDate other, Pair place, Pair orbit, Pair to, int way, int set, int angle) { }

    private final FieldFrameParity p;
    private final EnvironmentCheck c;
    private final FieldOrbitCases orbits;

    FieldStateCases(FieldFrameParity p, EnvironmentCheck c) throws Exception { this.p = p; this.c = c; this.orbits = new FieldOrbitCases(new FieldOrbitParity()); }

    /** What there is, or none. Orekit throws exceptions of three kinds, and an ephemeris without any date those of a fourth. */
    private static <T extends CalculusFieldElement<T>> void orNothing(Results<T> r, int n, Runnable run) {
        r.orNothing(n, () -> { try { run.run(); } catch (OrekitIllegalArgumentException | OrekitIllegalStateException e) { throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR); } });
    }

    private static <T extends CalculusFieldElement<T>> void stamped(Results<T> r, AbsoluteDate date, Supplier<TimeStampedFieldPVCoordinates<T>> make) {
        orNothing(r, 10, () -> { TimeStampedFieldPVCoordinates<T> pv = make.get(); r.put(pv.getDate().durationFrom(date)); r.place(pv); });
    }

    <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Item a) {
        Results<T> r = new Results<>(kind);
        Numbers<T> in = new Numbers<>(kind, a.x);
        FieldPVCoordinates<T> place = in.place();
        T[] values = in.some(6), rates = in.some(6);
        T mu = in.next();
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, a.date, in.next()), other = FieldCoordinateCases.at(kind, a.other, in.next());
        Frame from = a.place.orekit(), own = a.orbit.orekit(), to = a.to.orekit();
        orNothing(r, 3, () -> r.vector(from.getStaticTransformTo(to, at).transformPosition(place.getPosition())));
        orNothing(r, 6, () -> { FieldPVCoordinates<T> pv = from.getKinematicTransformTo(to, at).transformOnlyPV(place); r.vector(pv.getPosition()); r.vector(pv.getVelocity()); });
        orNothing(r, 9, () -> r.place(from.getTransformTo(to, at).transformPVCoordinates(place)));
        FieldAbsolutePVCoordinates<T> absolute = new FieldAbsolutePVCoordinates<>(from, at, place);
        stamped(r, a.date, () -> absolute.getPVCoordinates(to));
        stamped(r, a.date, () -> absolute.getPVCoordinates(other, to));
        // getPosition(other, to) stays in the frame of the place, see F233
        orNothing(r, 3, () -> {
            FieldVector3D<T> position = absolute.getPosition(other, from);
            r.vector(from == to ? position : from.getStaticTransformTo(to, other).transformPosition(position));
        });
        OrbitParamsType set = FieldOrbitCases.SETS[a.set];
        PositionAngleType angle = FieldOrbitCases.ANGLES[a.angle];
        FieldOrbit<T> orbit = FieldOrbitCases.orNull(() -> a.way < 2 ? set.mapArrayToOrbit(values, a.way == 0 ? null : rates, angle, at, mu, own) : FieldOrbitCases.through(a.set, new TimeStampedFieldPVCoordinates<>(at, place), mu, own));
        if (orbit == null) { while (r.all.size() < RESULTS) r.put(Double.NaN); return r.row(RESULTS); }
        orNothing(r, 3, () -> r.vector(orbit.getPosition(at, to)));
        orNothing(r, 3, () -> r.vector(orbit.getPosition(other, to)));
        stamped(r, a.date, () -> orbit.getPVCoordinates(to));
        stamped(r, a.date, () -> orbit.getPVCoordinates(other, to));
        orNothing(r, 3, () -> r.vector(orbit.getVelocity(to)));
        orbits.describe(r, a.date, () -> orbit.inFrame(to));
        return r.row(RESULTS);
    }

    static double[][] rust(FieldKind<?> kind, RustFrameTree tree, List<Item> items) {
        int n = items.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment x = arena.allocate(JAVA_DOUBLE, (long) n * GIVEN * kind.size), dates = arena.allocate(JAVA_DOUBLE, 4L * n), choices = arena.allocate(JAVA_INT, (long) n * CHOICES), out = arena.allocate(JAVA_DOUBLE, (long) n * RESULTS * kind.size);
            for (int i = 0; i < n; i++) {
                Item a = items.get(i);
                MemorySegment.copy(a.x, 0, x, JAVA_DOUBLE, 8L * i * GIVEN * kind.size, GIVEN * kind.size);
                FieldCoordinateCases.write(dates, 4L * i, a.date);
                FieldCoordinateCases.write(dates, 4L * i + 2, a.other);
                MemorySegment.copy(new int[] {a.place.rust(), a.orbit.rust(), a.to.rust(), a.way, a.set, a.angle}, 0, choices, JAVA_INT, 4L * i * CHOICES, CHOICES);
            }
            STATES.invokeExact(tree.handle, kind.code, (long) n, x, dates, choices, out);
            return RustFrameTree.rows(out, n, RESULTS * kind.size);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** Numbers with derivatives, some of which are zero. */
    private void put(double[] x, int size, int at, double... values) {
        for (int j = 0; j < values.length; j++) {
            x[(at + j) * size] = values[j];
            for (int k = 1; k < size; k++) x[(at + j) * size + k] = c.random.nextInt(4) == 0 ? 0 : values[j] * c.uniform(-1, 1) * Math.pow(10, c.uniform(-3, 0));
        }
    }

    private Item item(FieldKind<?> kind, List<Pair> frames, List<Pair> inertial, AbsoluteDate date, AbsoluteDate other) {
        SplittableRandom r = c.random;
        double mu = Constants.EIGEN5C_EARTH_MU;
        double[] x = new double[GIVEN * kind.size];
        int set = r.nextInt(4), angle = r.nextInt(3), way = r.nextInt(3);
        // a place on an orbit, so that one can be made of it, with other forces or without
        Orbit orbit = FrameTreeParity.orbit(r, FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH);
        PVCoordinates pv = orbit.getPVCoordinates();
        double[] p = pv.getPosition().toArray(), v = pv.getVelocity().toArray(), a = r.nextInt(3) == 0 ? new double[3] : pv.getAcceleration().toArray();
        put(x, kind.size, 0, p); put(x, kind.size, 3, v); put(x, kind.size, 6, a);
        if (way == 2 && orbit.getE() > 1) set = r.nextInt(2);
        put(x, kind.size, 9, set == 0 ? new double[] {p[0], p[1], p[2], v[0], v[1], v[2]} : orbits.elements(set, FieldOrbitCases.ANGLES[angle], mu));
        for (int j = 0; j < 6; j++) put(x, kind.size, 15 + j, r.nextInt(4) == 0 ? 0 : x[(9 + j) * kind.size] * Math.pow(10, c.uniform(-9, -5)));
        put(x, kind.size, 21, mu);
        System.arraycopy(p(kind), 0, x, 22 * kind.size, kind.size);
        System.arraycopy(p(kind), 0, x, 23 * kind.size, kind.size);
        // now and then nothing has a derivative
        if (r.nextInt(6) == 0) for (int i = 0; i < x.length; i++) if (i % kind.size > 0) x[i] = 0;
        Pair from = frames.get(r.nextInt(frames.size())), own = inertial.get(r.nextInt(inertial.size())), to = switch (r.nextInt(6)) { case 0 -> from; case 1 -> own; case 2, 3 -> inertial.get(r.nextInt(inertial.size())); default -> frames.get(r.nextInt(frames.size())); };
        return new Item(x, date, switch (r.nextInt(5)) { case 0 -> date; case 1 -> other; default -> date.shiftedBy(c.uniform(-1e4, 1e4)); }, from, own, to, way, set, angle);
    }

    private double[] p(FieldKind<?> kind) { return p.shift(kind, c.random.nextInt(5)); }

    List<Item> items(FieldKind<?> kind, List<Pair> frames, List<AbsoluteDate> dates, int n) {
        List<Pair> inertial = frames.stream().filter(f -> f.orekit().isPseudoInertial()).toList();
        List<Item> items = new ArrayList<>();
        for (int i = 0; i < n; i++) items.add(item(kind, frames, inertial, dates.get(c.random.nextInt(dates.size())), dates.get(c.random.nextInt(dates.size()))));
        return items;
    }

    double[][] orekit(FieldKind<?> kind, List<Item> items) { return IntStream.range(0, items.size()).parallel().mapToObj(i -> orekit(kind, items.get(i))).toArray(double[][]::new); }
}
