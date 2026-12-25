package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Supplier;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.exception.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.MathArrays;
import org.orekit.errors.OrekitException;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;
import static org.hipparchus.geometry.euclidean.threed.RotationConvention.*;

/** The part of {@link FieldOrbitParity} about places and turns with derivatives. */
final class FieldCoordinateCases {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_coordinate_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle PLACES = Native.bind("orekit_rs_field_places", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle TURNS = Native.bind("orekit_rs_field_turns", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int PLAIN = count(4);

    private final EnvironmentCheck c;
    private final FieldTimeParity p;

    FieldCoordinateCases(FieldOrbitParity p) { this.c = p.c; this.p = p.p; }

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** Numbers read one after the other. */
    static final class Numbers<T extends CalculusFieldElement<T>> {
        final FieldKind<T> kind;
        final double[] x;
        int at = 0;
        Numbers(FieldKind<T> kind, double[] x) { this.kind = kind; this.x = x; }
        T next() { T number = kind.read(x, at); at += kind.size; return number; }
        FieldVector3D<T> vector() { return new FieldVector3D<>(next(), next(), next()); }
        FieldPVCoordinates<T> place() { return new FieldPVCoordinates<>(vector(), vector(), vector()); }
        FieldAngularCoordinates<T> turn() { return new FieldAngularCoordinates<>(new FieldRotation<>(next(), next(), next(), next(), false), vector(), vector()); }
        T[] some(int n) { T[] all = MathArrays.buildArray(kind.field, n); for (int i = 0; i < n; i++) all[i] = next(); return all; }
    }

    /** Results written one after the other. */
    static final class Results<T extends CalculusFieldElement<T>> {
        final FieldKind<T> kind;
        final List<T> all = new ArrayList<>();
        Results(FieldKind<T> kind) { this.kind = kind; }
        void put(T number) { all.add(number); }
        void put(double number) { all.add(kind.field.getZero().newInstance(number)); }
        void vector(FieldVector3D<T> v) { all.addAll(List.of(v.getX(), v.getY(), v.getZ())); }
        void vector(Vector3D v) { put(v.getX()); put(v.getY()); put(v.getZ()); }
        void place(FieldPVCoordinates<T> p) { vector(p.getPosition()); vector(p.getVelocity()); vector(p.getAcceleration()); }
        void rotation(FieldRotation<T> q) { all.addAll(List.of(q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3())); }
        void turn(FieldAngularCoordinates<T> t) { rotation(t.getRotation()); vector(t.getRotationRate()); vector(t.getRotationAcceleration()); }
        /** What there is, or so many numbers that are none where Orekit throws an exception. */
        void orNothing(int n, Runnable r) {
            int before = all.size();
            try { r.run(); } catch (OrekitException | MathRuntimeException e) { while (all.size() > before) all.removeLast(); for (int i = 0; i < n; i++) put(Double.NaN); }
        }
        double[] row(int count) {
            if (all.size() != count) throw new IllegalStateException(all.size() + " results, but " + count + " in Rust");
            return kind.row(all);
        }
    }

    private static Vector3D plain(FieldVector3D<?> v) { return v.toVector3D(); }

    private <T extends CalculusFieldElement<T>> double[] places(FieldKind<T> kind, double[] x, AbsoluteDate date, TimeOffset exact, double[] w) {
        Numbers<T> in = new Numbers<>(kind, x);
        List<FieldPVCoordinates<T>> b = List.of(in.place(), in.place(), in.place(), in.place());
        FieldPVCoordinates<T> b0 = b.get(0), b1 = b.get(1), b2 = b.get(2), b3 = b.get(3);
        T[] a = in.some(4);
        T dt = in.next(), shift = in.next();
        List<PVCoordinates> q = b.stream().map(FieldPVCoordinates::toPVCoordinates).toList();
        Results<T> r = new Results<>(kind);
        List.of(new FieldPVCoordinates<>(b1, b0), b0.negate(), new FieldPVCoordinates<>(a[0], b0), new FieldPVCoordinates<>(w[0], b0), new FieldPVCoordinates<>(a[0], q.get(0)),
            new FieldPVCoordinates<>(kind.field, q.get(1)), new FieldPVCoordinates<>(b0.getPosition(), b0.getVelocity()),
            new FieldPVCoordinates<>(a[0], b0, a[1], b1), new FieldPVCoordinates<>(a[0], b0, a[1], b1, a[2], b2), new FieldPVCoordinates<>(a[0], b0, a[1], b1, a[2], b2, a[3], b3)).forEach(r::place);
        List.of(new FieldPVCoordinates<>(w[0], b0, w[1], b1), new FieldPVCoordinates<>(w[0], b0, w[1], b1, w[2], b2), new FieldPVCoordinates<>(w[0], b0, w[1], b1, w[2], b2, w[3], b3),
            new FieldPVCoordinates<>(a[0], q.get(0), a[1], q.get(1)), new FieldPVCoordinates<>(a[0], q.get(0), a[1], q.get(1), a[2], q.get(2)),
            new FieldPVCoordinates<>(a[0], q.get(0), a[1], q.get(1), a[2], q.get(2), a[3], q.get(3)),
            b0.shiftedBy(w[4]), b0.shiftedBy(dt), b0.normalize(), b0.crossProduct(b1)).forEach(r::place);
        r.place(new FieldPVCoordinates<>(b0.toUnivariateDerivative1Vector()));
        r.place(new FieldPVCoordinates<>(b0.toUnivariateDerivative2Vector()));
        FieldPVCoordinates<FieldUnivariateDerivative1<T>> one = b0.toUnivariateDerivative1PV();
        for (FieldVector3D<FieldUnivariateDerivative1<T>> v : List.of(one.getPosition(), one.getVelocity(), one.getAcceleration())) for (var u : v.toArray()) { r.put(u.getValue()); r.put(u.getFirstDerivative()); }
        FieldPVCoordinates<FieldUnivariateDerivative2<T>> two = b0.toUnivariateDerivative2PV();
        for (FieldVector3D<FieldUnivariateDerivative2<T>> v : List.of(two.getPosition(), two.getVelocity(), two.getAcceleration())) for (var u : v.toArray()) { r.put(u.getValue()); r.put(u.getFirstDerivative()); r.put(u.getSecondDerivative()); }
        for (FieldVector3D<T> v : List.of(b0.positionShiftedBy(dt), b0.getMomentum(), b0.getAngularVelocity(), FieldPVCoordinates.estimateVelocity(b0.getPosition(), b1.getPosition(), w[4]))) r.vector(v);
        r.orNothing(9, () -> r.place(b0.blendArithmeticallyWith(b1, a[0].subtract(a[0].getReal()).add(w[5]))));
        FieldVector3D<T> u = b0.getPosition(), v = b1.getPosition();
        Vector3D fixed = plain(v);
        r.vector(new FieldVector3D<>(a[0], a[1]));
        r.vector(u.crossProduct(fixed));
        r.put(u.getAlpha()); r.put(u.getDelta()); r.put(u.dotProduct(fixed));
        r.orNothing(1, () -> r.put(FieldVector3D.angle(u, v)));
        r.orNothing(1, () -> r.put(FieldVector3D.angle(u, fixed)));
        r.orNothing(3, () -> r.vector(u.normalize()));
        TimeStampedFieldPVCoordinates<T> stamped = new TimeStampedFieldPVCoordinates<>(at(kind, date, shift), b0);
        for (TimeStampedFieldPVCoordinates<T> s : List.of(stamped.shiftedBy(w[4]), stamped.shiftedBy(dt), stamped.shiftedBy(exact), new TimeStampedFieldPVCoordinates<>(kind.field, new TimeStampedPVCoordinates(date, q.get(0))))) {
            r.put(s.getDate().durationFrom(date)); r.place(s);
        }
        var moving = stamped.toUnivariateDerivative1PV().getDate().durationFrom(date);
        var accelerating = stamped.toUnivariateDerivative2PV().getDate().durationFrom(date);
        r.put(moving.getValue()); r.put(moving.getFirstDerivative());
        r.put(accelerating.getValue()); r.put(accelerating.getFirstDerivative()); r.put(accelerating.getSecondDerivative());
        FieldTrackingCoordinates<T> t = new FieldTrackingCoordinates<>(kind.field, new TrackingCoordinates(w[0], w[1], w[2]));
        r.put(t.getAzimuth()); r.put(t.getElevation()); r.put(t.getRange());
        return r.row(count(1));
    }

    /** A date some time after another one. */
    static <T extends CalculusFieldElement<T>> FieldAbsoluteDate<T> at(FieldKind<T> kind, AbsoluteDate date, T shift) { return new FieldAbsoluteDate<>(kind.field, date).shiftedBy(shift); }

    private <T extends CalculusFieldElement<T>> double[] turns(FieldKind<T> kind, double[] x, AbsoluteDate date, TimeOffset exact, double[] w) {
        Numbers<T> in = new Numbers<>(kind, x);
        FieldAngularCoordinates<T> a = in.turn(), b = in.turn();
        FieldPVCoordinates<T> u1 = in.place(), u2 = in.place(), v1 = in.place(), v2 = in.place(), place = in.place();
        T dt = in.next(), shift = in.next();
        T[][] rodrigues = MathArrays.buildArray(kind.field, 3, 3);
        for (int i = 0; i < 3; i++) rodrigues[i] = in.some(3);
        Results<T> r = new Results<>(kind);
        List.of(a.revert(), a.addOffset(b), a.subtractOffset(b), a.shiftedBy(dt), a.shiftedBy(w[4]), new FieldAngularCoordinates<>(kind.field, a.toAngularCoordinates()),
            new FieldAngularCoordinates<>(a.getRotation(), a.getRotationRate()), new FieldAngularCoordinates<>(a.toUnivariateDerivative1Rotation()),
            new FieldAngularCoordinates<>(a.toUnivariateDerivative2Rotation()), FieldAngularCoordinates.createFromModifiedRodrigues(rodrigues)).forEach(r::turn);
        r.turn(FieldAngularCoordinates.getIdentity(kind.field).addOffset(a));
        r.orNothing(10, () -> r.turn(new FieldAngularCoordinates<>(u1, u2, v1, v2, w[6])));
        var one = a.toUnivariateDerivative1Rotation();
        for (var q : List.of(one.getQ0(), one.getQ1(), one.getQ2(), one.getQ3())) { r.put(q.getValue()); r.put(q.getFirstDerivative()); }
        var two = a.toUnivariateDerivative2Rotation();
        for (var q : List.of(two.getQ0(), two.getQ1(), two.getQ2(), two.getQ3())) { r.put(q.getValue()); r.put(q.getFirstDerivative()); r.put(q.getSecondDerivative()); }
        FieldRotation<T> q = a.getRotation(), s = b.getRotation();
        for (FieldRotation<T> o : List.of(a.rotationShiftedBy(dt), q.compose(s, VECTOR_OPERATOR), q.compose(s, FRAME_TRANSFORM), q.composeInverse(s, VECTOR_OPERATOR), q.composeInverse(s, FRAME_TRANSFORM),
            new FieldRotation<>(q.getQ0().multiply(2.0), q.getQ1().multiply(2.0), q.getQ2().multiply(2.0), q.getQ3().multiply(2.0), true), new FieldRotation<>(kind.field, q.toRotation()))) r.rotation(o);
        for (Supplier<FieldRotation<T>> o : List.<Supplier<FieldRotation<T>>>of(() -> new FieldRotation<>(a.getRotationRate(), dt, VECTOR_OPERATOR), () -> new FieldRotation<>(a.getRotationRate(), dt, FRAME_TRANSFORM),
            () -> new FieldRotation<>(u1.getPosition(), u2.getPosition()))) r.orNothing(4, () -> r.rotation(o.get()));
        r.vector(FieldAngularCoordinates.estimateRate(q, s, dt));
        r.vector(q.getAxis(VECTOR_OPERATOR)); r.vector(q.getAxis(FRAME_TRANSFORM));
        r.put(q.getAngle()); r.put(FieldRotation.distance(q, s));
        PVCoordinates fixed = place.toPVCoordinates();
        for (FieldVector3D<T> v : List.of(q.applyTo(place.getPosition()), q.applyInverseTo(place.getPosition()), q.applyTo(fixed.getPosition()), q.applyInverseTo(fixed.getPosition()))) r.vector(v);
        for (T[] row : q.getMatrix()) for (T number : row) r.put(number);
        for (T[] row : a.getModifiedRodrigues(w[7])) for (T number : row) r.put(number);
        r.place(a.applyTo(place)); r.place(a.applyTo(fixed));
        FieldAbsoluteDate<T> at = at(kind, date, shift);
        TimeStampedFieldAngularCoordinates<T> turn = new TimeStampedFieldAngularCoordinates<>(at, a.getRotation(), a.getRotationRate(), a.getRotationAcceleration());
        for (TimeStampedFieldAngularCoordinates<T> t : List.of(turn.shiftedBy(w[4]), turn.shiftedBy(dt), turn.shiftedBy(exact), turn.revert(), turn.addOffset(b), turn.subtractOffset(b),
            new TimeStampedFieldAngularCoordinates<>(kind.field, new TimeStampedAngularCoordinates(date, a.toAngularCoordinates())))) { r.put(t.getDate().durationFrom(date)); r.turn(t); }
        TimeStampedFieldPVCoordinates<T> seen = turn.applyTo(new TimeStampedFieldPVCoordinates<>(at, place));
        r.put(seen.getDate().durationFrom(date)); r.place(seen);
        return r.row(count(3));
    }

    /** Numbers of a size, of which some are special. */
    private double[] numbers(FieldKind<?> kind, int count, double size, boolean ordinary) {
        if (!ordinary) return p.numbers(kind.size, count, size);
        double[] x = new double[kind.size * count];
        double slope = Math.pow(10, c.uniform(-3, 3));
        for (int i = 0; i < x.length; i++) x[i] = c.uniform(-1, 1) * (i % kind.size == 0 ? size : size * slope);
        return x;
    }

    /** Vectors along the axes, opposite, parallel, equal, or zero with a sign. */
    private void special(FieldKind<?> kind, double[] x, int a, int b) {
        int size = kind.size;
        switch (c.random.nextInt(6)) {
            case 0 -> { int k = c.random.nextInt(3); for (int i = 0; i < 3; i++) if (i != k) x[(a + i) * size] = c.random.nextBoolean() ? 0.0 : -0.0; }
            case 1 -> { for (int i = 0; i < 3 * size; i++) x[b * size + i] = -x[a * size + i]; }
            case 2 -> { double f = c.uniform(-3, 3); for (int i = 0; i < 3 * size; i++) x[b * size + i] = f * x[a * size + i]; }
            case 3 -> System.arraycopy(x, a * size, x, b * size, 3 * size);
            case 4 -> { for (int i = 0; i < 3; i++) x[a * size + i * size] = c.random.nextBoolean() ? 0.0 : -0.0; }
            // nearly parallel
            default -> { double f = c.random.nextBoolean() ? 1 : -1, d = Math.pow(10, c.uniform(-17, -1)); for (int i = 0; i < 3; i++) x[(b + i) * size] = x[(a + i) * size] * (f + d * c.uniform(-1, 1)); }
        }
    }

    /** Makes a quaternion of length one from numbers, with the scalar part of any size and sign. */
    private <T extends CalculusFieldElement<T>> void unit(FieldKind<T> kind, double[] x, int at) {
        if (c.random.nextInt(12) == 0) {
            // no turn, or half a turn about an axis
            int k = c.random.nextInt(4);
            for (int i = 0; i < 4; i++) x[(at + i) * kind.size] = i == k ? c.random.nextBoolean() ? 1 : -1 : c.random.nextBoolean() ? 0.0 : -0.0;
            return;
        }
        T[] q = MathArrays.buildArray(kind.field, 4);
        for (int i = 0; i < 4; i++) q[i] = kind.read(x, (at + i) * kind.size);
        if (c.random.nextInt(4) == 0) q[0] = q[0].multiply(0.1);
        FieldRotation<T> r = new FieldRotation<>(q[0], q[1], q[2], q[3], true);
        kind.write(r.getQ0(), x, at * kind.size); kind.write(r.getQ1(), x, (at + 1) * kind.size); kind.write(r.getQ2(), x, (at + 2) * kind.size); kind.write(r.getQ3(), x, (at + 3) * kind.size);
    }

    private static <T extends CalculusFieldElement<T>> void write(FieldKind<T> kind, FieldPVCoordinates<T> p, double[] x, int at) {
        for (FieldVector3D<T> v : List.of(p.getPosition(), p.getVelocity(), p.getAcceleration())) for (T number : v.toArray()) kind.write(number, x, kind.size * at++);
    }

    private <T extends CalculusFieldElement<T>> void turnNumbers(FieldKind<T> kind, double[] x, int i, double[] w) {
        int size = kind.size;
        unit(kind, x, 0); unit(kind, x, 10);
        // the scalar part of the difference of both turns may be small, or they are the same
        if (i % 13 == 0) System.arraycopy(x, 0, x, 10 * size, 4 * size);
        // no rate, no acceleration
        if (i % 7 == 0) Arrays.fill(x, 4 * size, 7 * size, 0.0);
        if (i % 7 < 2) Arrays.fill(x, 7 * size, 10 * size, 0.0);
        if (i % 7 == 2) for (int k = 4; k < 10; k++) x[k * size] = 0.0;
        int[] at = {20, 29, 38, 47};
        if (i % 3 == 0) special(kind, x, at[0], at[1]);
        if (i % 9 == 1) for (int k = 0; k < 6; k++) x[(at[0] + (k < 3 ? k : 6 + k)) * size] = c.random.nextInt(-3, 4);
        if (i % 4 != 0) {
            // directions that do move with a turn
            Numbers<T> in = new Numbers<>(kind, x);
            FieldAngularCoordinates<T> t = in.turn();
            in.at = at[0] * size;
            write(kind, t.applyTo(in.place()), x, at[2]);
            in.at = at[1] * size;
            write(kind, t.applyTo(in.place()), x, at[3]);
            // those of nearly parallel vectors, with something wrong or with nothing to be explained
            if (i % 5 == 0) x[(at[2 + c.random.nextInt(2)] + c.random.nextInt(9)) * size] += p.special(w[6] * 3);
            if (i % 20 == 6) for (int k = 0; k < 18; k++) if (k % 9 > 2) x[(at[2] + k) * size] = x[(at[0] + k) * size] = 0.0;
        }
        if (i % 11 == 0) nearlyParallel(kind, x, at, w);
    }

    /** Pairs of directions that decompose to a matrix without inverse, although they span a plane. */
    private void nearlyParallel(FieldKind<?> kind, double[] x, int[] at, double[] w) {
        int size = kind.size;
        double[] v = {c.random.nextInt(1, 4), c.random.nextInt(-3, 4), c.random.nextInt(-3, 4)};
        int k = c.random.nextInt(3);
        for (int a = 0; a < 4; a++) for (int i = 0; i < 9; i++) if (i < 3 || a != 0 && a != 1 || c.random.nextInt(3) == 0) x[(at[a] + i) * size] = i < 3 ? v[i] : 0.0;
        for (int a = 1; a < 4; a += 2) x[(at[a] + k) * size] = Math.nextUp(v[k]);
        if (c.random.nextBoolean()) for (int a = 0; a < 2; a++) for (int i = 3; i < 9; i++) x[(at[a] + i) * size] = c.random.nextInt(3) == 0 ? p.special(1e-9) : 0.0;
        // a rate across both, which explains all there is, also where one of them is so short that it may not have any
        if (c.random.nextInt(3) == 0) {
            double rate = c.random.nextInt(1, 1000), length = v[0] * v[0] + v[1] * v[1] + v[2] * v[2], square = rate * rate * (v[0] * v[0] + v[1] * v[1]) / length;
            int small = c.random.nextInt(4);
            for (int a = 0; a < 4; a++) {
                double scale = small == a % 2 ? 0x1p-17 : 1;
                for (int i = 0; i < 9; i++) for (int j = 1; j < size; j++) if (i > 2) x[(at[a] + i) * size + j] = 0;
                double[] still = {-v[1] * rate, v[0] * rate, 0, -v[0] * square, -v[1] * square, -v[2] * square};
                for (int i = 0; i < 9; i++) x[(at[a] + i) * size] = scale * (i < 3 ? x[(at[a] + i) * size] : a < 2 ? still[i - 3] : 0);
            }
            if (small < 2) w[6] = 1e-4;
            return;
        }
        if (c.random.nextInt(3) == 0) for (int a = 0; a < 2; a++) { x[(at[a] + 3) * size] = -v[1]; x[(at[a] + 4) * size] = v[0]; x[(at[a] + 5) * size] = 0; }
    }

    <T extends CalculusFieldElement<T>> void compare(FieldKind<T> kind, int n) {
        double[][] places = new double[n][], turns = new double[n][], plain = new double[n][];
        List<AbsoluteDate> dates = new ArrayList<>();
        List<TimeOffset> offsets = new ArrayList<>();
        MemorySegment ds = c.allocate(4L * n);
        for (int i = 0; i < n; i++) {
            places[i] = numbers(kind, count(0), i % 3 == 0 ? 1 : i % 3 == 1 ? 1e4 : 1e7, i % 4 == 0);
            if (i % 5 == 0) special(kind, places[i], 0, 9);
            double tolerance = i % 6 == 0 ? 0 : Math.pow(10, c.uniform(-14, -4));
            plain[i] = new double[] {p.special(9), p.special(9), p.special(3), i % 4 == 0 ? 1 : p.special(3), p.special(1e4),
                switch (i % 10) { case 0 -> 0; case 1 -> 1; case 2 -> 1 + 1e-10; case 3 -> -1.5e-10; case 4 -> c.uniform(-1, 2); case 5 -> Double.NaN; case 6 -> -0.5e-10; case 7 -> 1 + 1.5e-10; default -> c.uniform(0, 1); }, tolerance, i % 2 == 0 ? 1 : -1};
            turns[i] = numbers(kind, count(2), i % 3 == 0 ? 1e-2 : 1, i % 4 != 0);
            turnNumbers(kind, turns[i], i, plain[i]);
            dates.add(AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e9, 1e9)));
            offsets.add(new TimeOffset(c.random.nextLong(-10_000, 10_000), c.random.nextLong(1_000_000_000_000_000_000L)));
            write(ds, 4L * i, dates.get(i)); write(ds, 4L * i + 2, offsets.get(i));
        }
        MemorySegment ps = c.rows(n, i -> plain[i]);
        c.compare("places, " + kind.name, n, call(PLACES, kind, n, places, ds, ps, count(1)), i -> places(kind, places[i], dates.get(i), offsets.get(i), plain[i]));
        c.compare("turns, " + kind.name, n, call(TURNS, kind, n, turns, ds, ps, count(3)), i -> turns(kind, turns[i], dates.get(i), offsets.get(i), plain[i]));
    }

    static void write(MemorySegment s, long at, TimeOffset t) { s.setAtIndex(JAVA_LONG, at, t.getSeconds()); s.setAtIndex(JAVA_LONG, at + 1, t.getAttoSeconds()); }

    private MemorySegment call(MethodHandle f, FieldKind<?> kind, int n, double[][] x, MemorySegment dates, MemorySegment plain, int results) {
        if (x[0].length != kind.size * count(f == PLACES ? 0 : 2) || plain.byteSize() != 8L * n * PLAIN) throw new IllegalArgumentException("sizes");
        MemorySegment xs = c.rows(n, i -> x[i]), out = c.allocate((long) n * results * kind.size);
        try { f.invokeExact(kind.code, (long) n, xs, dates, plain, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        return out;
    }

    <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) {
        int n = 1_000;
        double[][] places = new double[n][], turns = new double[n][], plain = new double[n][];
        MemorySegment ds = c.allocate(4L * n);
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        TimeOffset exact = new TimeOffset(10.0);
        for (int i = 0; i < n; i++) {
            places[i] = numbers(kind, count(0), 1e4, true);
            turns[i] = numbers(kind, count(2), 1, true);
            plain[i] = new double[] {1.5, 2.5, 3.5, 4.5, 10, 0.5, 1e-9, 1};
            turnNumbers(kind, turns[i], 3, plain[i]);
            write(ds, 4L * i, date); write(ds, 4L * i + 2, exact);
        }
        for (boolean first : new boolean[] {true, false}) {
            double[][] x = first ? places : turns;
            MethodHandle f = first ? PLACES : TURNS;
            MemorySegment xs = c.rows(n, i -> x[i]), ps = c.rows(n, i -> plain[i]), out = c.allocate((long) n * count(first ? 1 : 3) * kind.size);
            EnvironmentCheck.speed("everything about " + (first ? "places, " : "turns, ") + kind.name, n, () -> {
                double sum = 0;
                for (int i = 0; i < n; i++) sum += (first ? places(kind, x[i], date, exact, plain[i]) : turns(kind, x[i], date, exact, plain[i]))[0];
                if (sum == 1) throw new IllegalStateException();
            }, () -> { try { f.invokeExact(kind.code, (long) n, xs, ds, ps, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); } });
        }
    }
}
