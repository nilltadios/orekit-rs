package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.MathArrays;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares changes of frame with derivatives with Orekit bit for bit: the value and every derivative, for all types of numbers. These are FieldStaticTransform,
 * FieldKinematicTransform, FieldTransform and FieldTransformGenerator, and what Transform does to coordinates with derivatives. Then the speed.
 */
public final class FieldTransformParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_change_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle CHANGES = Native.bind("orekit_rs_field_changes", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle INTERPOLATE = Native.bind("orekit_rs_field_interpolate_changes", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle GENERATE = Native.bind("orekit_rs_field_generate_changes", FunctionDescriptor.of(JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, JAVA_DOUBLE, ADDRESS));
    private static final int NUMBERS = count(0), RESULTS = count(1), SAMPLE = count(2), MOST = count(3), CHANGE = count(4), DATES = count(5), DATED = count(6);
    private static final AbsoluteDate DATE = AbsoluteDate.J2000_EPOCH;

    private final FieldOrbitParity p = new FieldOrbitParity();
    private final EnvironmentCheck c = p.c;
    private final FieldCoordinateCases coordinates = new FieldCoordinateCases(p);

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    static <T extends CalculusFieldElement<T>> void put(Results<T> r, FieldTransform<T> t) { r.place(t.getCartesian()); r.turn(t.getAngular()); }
    static <T extends CalculusFieldElement<T>> void put(Results<T> r, FieldKinematicTransform<T> t) { r.vector(t.getTranslation()); r.vector(t.getVelocity()); r.rotation(t.getRotation()); r.vector(t.getRotationRate()); }
    static <T extends CalculusFieldElement<T>> void put(Results<T> r, FieldStaticTransform<T> t) { r.vector(t.getTranslation()); r.rotation(t.getRotation()); }

    private static final java.lang.reflect.Constructor<?> MAKE = constructor(FieldTransform.class, FieldAbsoluteDate.class, AbsoluteDate.class, FieldPVCoordinates.class, FieldAngularCoordinates.class),
        MAKE_PLAIN = constructor(Transform.class, AbsoluteDate.class, PVCoordinates.class, AngularCoordinates.class);
    private static java.lang.reflect.Constructor<?> constructor(Class<?> type, Class<?>... parts) {
        try { var make = type.getDeclaredConstructor(parts); make.setAccessible(true); return make; } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** A change of frame with exactly these parts. The public constructors take only one of them, and putting two together can change the sign of zeros. */
    @SuppressWarnings("unchecked")
    static <T extends CalculusFieldElement<T>> FieldTransform<T> change(FieldAbsoluteDate<T> date, FieldPVCoordinates<T> place, FieldAngularCoordinates<T> turn) {
        try { return (FieldTransform<T>) MAKE.newInstance(date, date.toAbsoluteDate(), place, turn); } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }
    static <T extends CalculusFieldElement<T>> FieldTransform<T> change(FieldAbsoluteDate<T> date, Numbers<T> in) { FieldPVCoordinates<T> place = in.place(); return change(date, place, in.turn()); }

    static <T extends CalculusFieldElement<T>> Transform plain(FieldTransform<T> t) {
        try { return (Transform) MAKE_PLAIN.newInstance(t.getDate(), t.getCartesian().toPVCoordinates(), t.getAngular().toAngularCoordinates()); } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    private <T extends CalculusFieldElement<T>> double[] changes(FieldKind<T> kind, double[] x, double seconds) {
        Numbers<T> in = new Numbers<>(kind, x);
        FieldAbsoluteDate<T> date = new FieldAbsoluteDate<>(kind.field, DATE);
        FieldTransform<T> a = change(date, in), b = change(date, in), none = FieldTransform.getIdentity(kind.field);
        FieldPVCoordinates<T> pv = in.place();
        T dt = in.next();
        FieldVector3D<T> u = pv.getPosition(), v = pv.getVelocity();
        PVCoordinates fixed = pv.toPVCoordinates();
        Transform plain = plain(a);
        Results<T> r = new Results<>(kind);
        for (FieldTransform<T> t : List.of(new FieldTransform<>(date, a, b), a.getInverse(), a.freeze(), a.shiftedBy(seconds), a.shiftedBy(dt), new FieldTransform<>(kind.field, plain), new FieldTransform<>(date, none, a),
            new FieldTransform<>(date, a, none), new FieldTransform<>(date, a.getTranslation(), a.getVelocity()), new FieldTransform<>(date, a.getRotation(), a.getRotationRate()))) put(r, t);
        FieldKinematicTransform<T> ka = FieldKinematicTransform.of(date, a.getCartesian(), a.getRotation(), a.getRotationRate()), kb = FieldKinematicTransform.of(date, b.getCartesian(), b.getRotation(), b.getRotationRate());
        for (FieldKinematicTransform<T> t : List.of(FieldKinematicTransform.compose(date, ka, kb), ka.getInverse(), FieldKinematicTransform.of(kind.field, plain))) put(r, t);
        FieldStaticTransform<T> sa = FieldStaticTransform.of(date, a.getTranslation(), a.getRotation()), sb = FieldStaticTransform.of(date, b.getTranslation(), b.getRotation());
        for (FieldStaticTransform<T> t : List.of(FieldStaticTransform.compose(date, sa, sb), sa.getInverse(), sa.getStaticInverse(), a.staticShiftedBy(dt), FieldStaticTransform.of(date, plain),
            FieldStaticTransform.compose(date, FieldStaticTransform.getIdentity(kind.field), sa), a.toStaticTransform())) put(r, t);
        for (FieldVector3D<T> w : List.of(a.transformPosition(u), a.transformPosition(fixed.getPosition()), a.transformVector(u), a.transformVector(fixed.getPosition()), plain.transformPosition(u), plain.transformVector(u))) r.vector(w);
        r.orNothing(6, () -> { FieldLine<T> l = a.transformLine(new FieldLine<>(u, v, 1e-10)); r.vector(l.getOrigin()); r.vector(l.getDirection()); });
        r.orNothing(6, () -> { FieldLine<T> l = a.transformLine(new Line(fixed.getPosition(), fixed.getVelocity(), 1e-10)); r.vector(l.getOrigin()); r.vector(l.getDirection()); });
        r.orNothing(4, () -> { FieldLine<T> l = new FieldLine<>(u, v, 1e-10); r.put(l.getAbscissa(pv.getAcceleration())); r.vector(l.pointAt(dt)); });
        FieldPVCoordinates<T> seen = ka.transformOnlyPV(pv);
        r.vector(seen.getPosition()); r.vector(seen.getVelocity());
        for (T[] row : a.getPVJacobian()) for (T number : row) r.put(number);
        for (FieldPVCoordinates<T> w : seconds > 0 ? List.of(a.transformPVCoordinates(new TimeStampedFieldPVCoordinates<>(date, pv)), a.transformPVCoordinates(new TimeStampedPVCoordinates(DATE, fixed)),
            plain.transformPVCoordinates(new TimeStampedFieldPVCoordinates<>(date, pv))) : List.of(a.transformPVCoordinates(pv), a.transformPVCoordinates(fixed), plain.transformPVCoordinates(pv))) r.place(w);
        T[][] jacobian = MathArrays.buildArray(kind.field, 9, 9);
        double[][] without = new double[9][9];
        // those of positions alone or with velocities are parts of the whole
        for (var part : List.of(CartesianDerivativesFilter.USE_PVA, CartesianDerivativesFilter.USE_PV, CartesianDerivativesFilter.USE_P)) { a.getJacobian(part, jacobian); plain.getJacobian(part, without); }
        for (T[] row : jacobian) for (T number : row) r.put(number);
        for (double[] row : without) for (double number : row) r.put(number);
        return r.row(RESULTS);
    }

    /** Numbers of a change of frame that starts at one of some numbers: without a translation, without a turn, without rates, or with everything. */
    private void turn(FieldKind<?> kind, double[] x, int at, int i) {
        int size = kind.size;
        coordinates.unit(kind, x, at + 9);
        if (i % 7 == 0) Arrays.fill(x, at * size, (at + 9) * size, 0.0);
        if (i % 7 == 1) Arrays.fill(x, (at + 13) * size, (at + 19) * size, 0.0);
        if (i % 7 == 2) Arrays.fill(x, (at + 16) * size, (at + 19) * size, 0.0);
        if (i % 7 == 3) { Arrays.fill(x, (at + 9) * size, (at + 19) * size, 0.0); x[(at + 9) * size] = 1; }
    }

    private double[] row(FieldKind<?> kind, int i) {
        double[] x = coordinates.numbers(kind, NUMBERS, i % 3 == 0 ? 1 : i % 3 == 1 ? 1e-2 : 1e7, i % 4 != 0);
        turn(kind, x, 0, i); turn(kind, x, CHANGE, i / 7);
        if (i % 5 == 0) coordinates.special(kind, x, 2 * CHANGE, 2 * CHANGE + 3);
        // accelerations of zero with both signs, in the translation and in the coordinates
        if (i % 13 == 0) for (int k = 6; k < 9; k++) { x[k * kind.size] = c.random.nextBoolean() ? 0.0 : -0.0; x[(2 * CHANGE + k) * kind.size] = c.random.nextBoolean() ? 0.0 : -0.0; }
        return x;
    }

    private MemorySegment changes(FieldKind<?> kind, int n, MemorySegment xs, MemorySegment seconds, MemorySegment out) {
        if (xs.byteSize() != 8L * n * NUMBERS * kind.size || seconds.byteSize() != 8L * n || out.byteSize() != 8L * n * RESULTS * kind.size) throw new IllegalArgumentException("sizes");
        try { CHANGES.invokeExact(kind.code, (long) n, xs, seconds, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        return out;
    }

    private static MemorySegment rows(Arena arena, double[][] x) {
        MemorySegment all = arena.allocate(8L * x.length * x[0].length, 8);
        for (int i = 0; i < x.length; i++) MemorySegment.copy(x[i], 0, all, JAVA_DOUBLE, 8L * i * x[0].length, x[0].length);
        return all;
    }

    private void compareChanges(FieldKind<?> kind, int n) {
        double[][] x = new double[n][], seconds = new double[n][];
        for (int i = 0; i < n; i++) { x[i] = row(kind, i); seconds[i] = new double[] {p.p.special(1e3)}; }
        // of its own, so that it is free again before the next ones
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = changes(kind, n, rows(arena, x), rows(arena, seconds), arena.allocate(8L * n * RESULTS * kind.size, 8));
            c.compare("changes of frame, " + kind.name, n, out, i -> changes(kind, x[i], seconds[i][0]));
        }
    }

    private <T extends CalculusFieldElement<T>> double[] interpolate(FieldKind<T> kind, double[] x, List<AbsoluteDate> dates, int[] use) {
        Numbers<T> in = new Numbers<>(kind, x);
        List<FieldTransform<T>> samples = new ArrayList<>();
        for (int k = 0; k + 1 < dates.size(); k++) { T shift = in.next(); samples.add(change(FieldCoordinateCases.at(kind, dates.get(k), shift), in)); }
        T shift = in.next();
        Results<T> r = new Results<>(kind);
        r.orNothing(CHANGE, () -> {
            try { put(r, FieldTransform.interpolate(FieldCoordinateCases.at(kind, dates.getLast(), shift), CartesianDerivativesFilter.values()[use[0] - 1], AngularDerivativesFilter.values()[use[1] - 1], samples)); }
            // no start is good for all samples
            catch (OrekitInternalError e) { throw new OrekitException(e, org.hipparchus.exception.LocalizedCoreFormats.SIMPLE_MESSAGE, "none"); }
        });
        return r.row(CHANGE);
    }

    private void compareInterpolations(FieldKind<?> kind, int n) {
        for (int m = 1; m <= MOST; m++) {
            int samples = m, given = (m * SAMPLE + 1) * kind.size;
            double[][] x = new double[n][];
            List<List<AbsoluteDate>> dates = new ArrayList<>();
            int[][] use = new int[n][];
            MemorySegment ds = c.allocate(2L * n * (m + 1)), us = c.arena.allocate(8L * n, 8);
            for (int i = 0; i < n; i++) {
                double[] row = x[i] = new double[given], rates = coordinates.numbers(kind, CHANGE, 1, true);
                double step = Math.pow(10, c.uniform(-1, 4)), first = c.uniform(-1e9, 1e9), speed = i % 5 == 0 ? c.uniform(-3, 3) : c.uniform(-0.3, 0.3);
                Vector3D axis = new Vector3D(rates[0], rates[kind.size], rates[2 * kind.size]);
                List<AbsoluteDate> all = new ArrayList<>();
                for (int k = 0; k < m; k++) {
                    double t = step * (k + (i % 3 == 0 ? c.uniform(-0.3, 0.3) : 0));
                    all.add(DATE.shiftedBy(first + t));
                    double[] one = coordinates.numbers(kind, SAMPLE, i % 2 == 0 ? 1 : 1e6, i % 4 != 0);
                    one[0] = 0;
                    for (int j = 1; j < kind.size; j++) one[j] = c.uniform(-1, 1);
                    System.arraycopy(one, 0, row, k * SAMPLE * kind.size, one.length);
                    // turns that belong together
                    Rotation q = new Rotation(axis, speed * t / step, RotationConvention.FRAME_TRANSFORM);
                    double[] v = {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), axis.normalize().getX() * speed / step, axis.normalize().getY() * speed / step, axis.normalize().getZ() * speed / step, 0, 0, 0};
                    for (int j = 0; j < 10; j++) row[(k * SAMPLE + 10 + j) * kind.size] = v[j];
                }
                // samples in another order, and two at the same date
                if (m > 1 && i % 6 == 0) Collections.swap(all, 0, c.random.nextInt(1, m));
                if (m > 1 && i % 41 == 0) all.set(0, all.get(1));
                all.add(i % 9 == 0 ? all.get(c.random.nextInt(m)) : DATE.shiftedBy(first + step * c.uniform(-0.5, m - 0.5)));
                double[] shift = coordinates.numbers(kind, 1, 0, true);
                shift[0] = 0;
                for (int j = 1; j < kind.size; j++) if (i % 4 == 1) shift[j] = 0; else shift[j] = c.uniform(-1, 1);
                System.arraycopy(shift, 0, row, m * SAMPLE * kind.size, kind.size);
                for (int k = 0; k <= m; k++) FieldCoordinateCases.write(ds, 2L * (i * (m + 1) + k), all.get(k));
                dates.add(all);
                use[i] = new int[] {c.random.nextInt(1, 4), c.random.nextInt(1, 4)};
                us.setAtIndex(JAVA_INT, 2L * i, use[i][0]); us.setAtIndex(JAVA_INT, 2L * i + 1, use[i][1]);
            }
            MemorySegment xs = c.rows(n, i -> x[i]), out = c.allocate((long) n * CHANGE * kind.size);
            try { INTERPOLATE.invokeExact(kind.code, (long) n, (long) samples, xs, ds, us, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            c.compare("a change between " + m + " samples, " + kind.name, n, out, i -> interpolate(kind, x[i], dates.get(i), use[i]));
        }
    }

    /** Goes on from a date with constant accelerations. */
    private record Coasting(FieldTransform<?> start) implements TransformProvider {
        @Override public Transform getTransform(AbsoluteDate date) { throw new UnsupportedOperationException(); }
        @SuppressWarnings("unchecked")
        @Override public <U extends CalculusFieldElement<U>> FieldTransform<U> getTransform(FieldAbsoluteDate<U> date) {
            FieldTransform<U> first = (FieldTransform<U>) start;
            return first.shiftedBy(date.durationFrom(first.getFieldDate()));
        }
    }

    private <T extends CalculusFieldElement<T>> void compareGenerators(FieldKind<T> kind, int n) {
        double[][] want = new double[n][];
        MemorySegment out = c.allocate((long) n * (1 + DATES * DATED * kind.size)), one = c.allocate((long) DATES * DATED * kind.size), ds = c.allocate(6);
        long row = 1 + (long) DATES * DATED * kind.size;
        for (int i = 0; i < n; i++) {
            double[] x = coordinates.numbers(kind, CHANGE, 1, true);
            turn(kind, x, 0, i);
            double step = c.uniform(1, 1000);
            AbsoluteDate from = DATE.shiftedBy(c.uniform(-1e9, 1e9)), known = from.shiftedBy(c.uniform(-1e4, 1e4)), date = known.shiftedBy(i % 5 == 0 ? step * c.random.nextInt(-3, 4) : step * c.uniform(-8, 8));
            int neighbors = c.random.nextInt(1, DATES + 1);
            boolean existing = i % 3 != 0;
            FieldCoordinateCases.write(ds, 0, from); FieldCoordinateCases.write(ds, 2, known); FieldCoordinateCases.write(ds, 4, date);
            FieldTransform<T> start = change(new FieldAbsoluteDate<>(kind.field, from), new Numbers<>(kind, x));
            List<FieldTransform<T>> made = new FieldTransformGenerator<>(kind.field, neighbors, new Coasting(start), step).generate(existing ? known : null, date);
            Results<T> r = new Results<>(kind);
            for (FieldTransform<T> t : made) { r.put(t.getFieldDate().durationFrom(from)); put(r, t); }
            double[] numbers = r.row(made.size() * DATED);
            want[i] = new double[(int) row];
            want[i][0] = made.size();
            System.arraycopy(numbers, 0, want[i], 1, numbers.length);
            one.fill((byte) 0);
            MemorySegment xs = c.rows(1, k -> x);
            long got;
            try { got = (long) GENERATE.invokeExact(kind.code, xs, ds, existing ? 1 : 0, (long) neighbors, step, one); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            out.setAtIndex(JAVA_DOUBLE, i * row, got);
            MemorySegment.copy(one, 0, out, 8 * (i * row + 1), one.byteSize());
        }
        c.compare("generators, " + kind.name, n, out, i -> want[i]);
    }

    private <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) {
        int n = 1_000;
        double[][] x = new double[n][];
        for (int i = 0; i < n; i++) { x[i] = coordinates.numbers(kind, NUMBERS, 1, true); turn(kind, x[i], 0, 4); turn(kind, x[i], CHANGE, 4); }
        MemorySegment xs = c.rows(n, i -> x[i]), seconds = c.rows(n, i -> new double[] {10}), out = c.allocate((long) n * RESULTS * kind.size);
        EnvironmentCheck.speed("everything about changes of frame, " + kind.name, n, () -> {
            double sum = 0;
            for (int i = 0; i < n; i++) sum += changes(kind, x[i], 10)[0];
            if (sum == 1) throw new IllegalStateException();
        }, () -> changes(kind, n, xs, seconds, out));
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? 10 * Integer.parseInt(args[0]) : 2_000;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("changes", "interpolation", "generators");
        FieldTransformParity p = new FieldTransformParity();
        for (FieldKind<?> kind : FieldOrbitParity.kinds()) {
            // in turn, for the sake of memory
            if (parts.contains("changes")) for (int left = n; left > 0; left -= 4000) p.compareChanges(kind, Math.min(left, 4000));
            if (parts.contains("interpolation")) p.compareInterpolations(kind, n / 10);
            if (parts.contains("generators")) p.compareGenerators(kind, n / 10);
        }
        if (args.length == 0) for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.speed(kind);
        p.c.finish();
    }
}
