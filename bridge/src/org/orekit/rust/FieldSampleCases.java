package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Supplier;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** The parts of {@link FieldOrbitParity} about interpolation of coordinates and orbits, places in frames, and values that hold for some time. */
final class FieldSampleCases {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_sample_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle INTERPOLATE = Native.bind("orekit_rs_field_interpolate_samples", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_INT, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle ABSOLUTE = Native.bind("orekit_rs_field_absolute_places", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle SPANS = Native.bind("orekit_rs_field_spans", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int SAMPLE = count(0), CHOICES = count(4), MOST = count(5), PLACES = count(6), PLACE_RESULTS = count(7), CHANGES = count(8), SPAN_RESULTS = count(9);
    private static final int[] RESULTS = {count(1), count(2), count(3)};
    private static final String[] WHAT = {"places", "turns", "orbits"};
    private static final Frame FRAME = FramesFactory.getGCRF();

    private final EnvironmentCheck c;
    private final FieldTimeParity p;
    private final FieldOrbitCases orbits;

    FieldSampleCases(FieldOrbitParity p, FieldOrbitCases orbits) { this.c = p.c; this.p = p.p; this.orbits = orbits; }

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** Samples of one item with the date at last, and how to interpolate. */
    private record Item(double[] x, List<AbsoluteDate> dates, int[] choices, double threshold) { }

    private static <T extends CalculusFieldElement<T>> void stamped(Results<T> r, AbsoluteDate date, Supplier<TimeStampedFieldPVCoordinates<T>> make) {
        TimeStampedFieldPVCoordinates<T> s = FieldOrbitCases.orNull(make);
        if (s == null) { for (int i = 0; i < 10; i++) r.put(Double.NaN); return; }
        r.put(s.getDate().durationFrom(date)); r.place(s);
    }

    private <T extends CalculusFieldElement<T>> double[] interpolate(FieldKind<T> kind, int what, Item item) {
        int m = item.dates.size() - 1, points = item.choices[0];
        AbsoluteDate date = item.dates.getLast();
        List<FieldAbsoluteDate<T>> dates = new ArrayList<>();
        List<Numbers<T>> in = new ArrayList<>();
        for (int k = 0; k <= m; k++) {
            Numbers<T> numbers = new Numbers<>(kind, item.x);
            numbers.at = k * SAMPLE * kind.size;
            dates.add(FieldCoordinateCases.at(kind, item.dates.get(k), numbers.next()));
            in.add(numbers);
        }
        FieldAbsoluteDate<T> at = dates.getLast();
        CartesianDerivativesFilter filter = CartesianDerivativesFilter.values()[item.choices[1]];
        Results<T> r = new Results<>(kind);
        if (what == 0) {
            List<TimeStampedFieldPVCoordinates<T>> places = new ArrayList<>();
            for (int k = 0; k < m; k++) places.add(new TimeStampedFieldPVCoordinates<>(dates.get(k), in.get(k).place()));
            stamped(r, date, () -> new TimeStampedFieldPVCoordinatesHermiteInterpolator<T>(points, item.threshold, filter).interpolate(at, places));
            List<FieldAbsolutePVCoordinates<T>> absolute = places.stream().map(place -> new FieldAbsolutePVCoordinates<>(FRAME, place)).toList();
            stamped(r, date, () -> new FieldAbsolutePVCoordinatesHermiteInterpolator<T>(points, item.threshold, FRAME, filter).interpolate(at, absolute).getPVCoordinates());
        } else if (what == 1) {
            List<TimeStampedFieldAngularCoordinates<T>> turns = new ArrayList<>();
            for (int k = 0; k < m; k++) { FieldAngularCoordinates<T> t = in.get(k).turn(); turns.add(new TimeStampedFieldAngularCoordinates<>(dates.get(k), t.getRotation(), t.getRotationRate(), t.getRotationAcceleration())); }
            TimeStampedFieldAngularCoordinates<T> t = FieldOrbitCases.orNull(() -> {
                try { return new TimeStampedFieldAngularCoordinatesHermiteInterpolator<T>(points, item.threshold, AngularDerivativesFilter.values()[item.choices[1]]).interpolate(at, turns); }
                // no start is good for all samples
                catch (org.orekit.errors.OrekitInternalError e) { return null; }
            });
            if (t == null) for (int i = 0; i < 11; i++) r.put(Double.NaN);
            else { r.put(t.getDate().durationFrom(date)); r.turn(t); }
        } else {
            orbits.describe(r, date, () -> {
                List<FieldOrbit<T>> all = new ArrayList<>();
                for (int k = 0; k < m; k++) {
                    int set = item.choices[2 + k];
                    T[] y = in.get(k).some(6), d = in.get(k).some(6);
                    all.add(FieldOrbitCases.SETS[set / 10].mapArrayToOrbit(y, d, FieldOrbitCases.ANGLES[set % 10], dates.get(k), in.get(k).next(), FRAME));
                }
                return new FieldOrbitHermiteInterpolator<T>(points, item.threshold, FRAME, filter).interpolate(at, all);
            });
        }
        return r.row(RESULTS[what]);
    }

    /** Dates of samples, and one more among them, at one of them or outside. */
    private List<AbsoluteDate> dates(int i, int m, double step, double threshold) {
        AbsoluteDate d = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e9, 1e9));
        List<AbsoluteDate> all = new ArrayList<>();
        boolean even = c.random.nextBoolean();
        for (int k = 0; k < m; k++) { all.add(d); d = d.shiftedBy(even ? step : step * c.uniform(0.01, 3)); }
        // sometimes two samples at the same date
        if (m > 1 && i % 29 == 0) { int k = 1 + c.random.nextInt(m - 1); all.set(k, all.get(k - 1)); }
        AbsoluteDate first = all.getFirst(), last = all.getLast();
        double beyond = c.random.nextInt(4) == 0 ? threshold : threshold * c.uniform(0, 1.2);
        all.add(switch (i % 9) {
            case 0 -> all.get(c.random.nextInt(m));
            case 1 -> first.shiftedBy(-beyond);
            case 2 -> last.shiftedBy(beyond);
            default -> first.shiftedBy(c.uniform(0, 1) * last.durationFrom(first));
        });
        return all;
    }

    /** Turns that belong together: around one axis at different speeds, half a turn or a whole one in all, some with rates that do not say so. */
    private void turns(FieldKind<?> kind, int i, double[] x, List<AbsoluteDate> dates) {
        int m = dates.size() - 1;
        Vector3D axis = new Vector3D(c.uniform(-1, 1), c.uniform(-1, 1), c.uniform(-1, 1));
        Rotation start = new Rotation(axis.orthogonal(), i % 4 == 0 ? 0 : c.uniform(-3, 3), RotationConvention.VECTOR_OPERATOR);
        double span = Math.max(1e-3, dates.get(m - 1).durationFrom(dates.getFirst())), all = switch (i % 5) { case 0 -> 2 * FastMath.PI; case 1 -> FastMath.PI; case 2 -> 1e-6; default -> c.uniform(-20, 20); };
        double wrong = i % 3 == 0 ? 0 : i % 3 == 1 ? 1 : c.uniform(0, 2), noise = i % 5 < 2 ? c.random.nextInt(3) * 1e-3 : 1e-2;
        for (int k = 0; k < m; k++) {
            double t = dates.get(k).durationFrom(dates.getFirst()) / span;
            Rotation q = new Rotation(axis, all * t + noise * c.uniform(-1, 1), RotationConvention.FRAME_TRANSFORM).compose(start, RotationConvention.VECTOR_OPERATOR);
            double sign = c.random.nextInt(3) == 0 ? -1 : 1;
            double[] v = {sign * q.getQ0(), sign * q.getQ1(), sign * q.getQ2(), sign * q.getQ3()};
            for (int j = 0; j < 4; j++) x[(k * SAMPLE + 1 + j) * kind.size] = v[j];
            Vector3D rate = axis.normalize().scalarMultiply(all / span * wrong);
            for (int j = 0; j < 3; j++) {
                x[(k * SAMPLE + 5 + j) * kind.size] = rate.toArray()[j] * (1 + noise * c.uniform(-1, 1));
                x[(k * SAMPLE + 8 + j) * kind.size] = i % 3 == 0 ? 0 : all / (span * span) * noise * c.uniform(-1, 1);
            }
        }
    }

    /** Orbits that belong together, of one or of several sets, with angles that differ by whole turns, and forces on all, some or none of them. */
    private void orbits(FieldKind<?> kind, int i, double[] x, List<AbsoluteDate> dates, int[] choices) {
        int m = dates.size() - 1, set = c.random.nextInt(4);
        double mu = i % 10 == 0 ? 1 : Constants.EIGEN5C_EARTH_MU;
        PositionAngleType angle = FieldOrbitCases.ANGLES[c.random.nextInt(3)];
        double[] start = orbits.elements(set, angle, mu);
        Orbit first = FieldOrbitCases.orNull(() -> FieldOrbitCases.SETS[set].mapArrayToOrbit(start, null, angle, dates.getFirst(), mu, FRAME));
        int forces = c.random.nextInt(3);
        double noise = c.random.nextInt(4) == 0 ? 0 : Math.pow(10, c.uniform(-12, -3)), slope = Math.pow(10, c.uniform(-6, 0));
        for (int k = 0; k < m; k++) {
            int s = i % 3 == 0 ? c.random.nextInt(4) : set;
            PositionAngleType a = i % 2 == 0 ? angle : FieldOrbitCases.ANGLES[c.random.nextInt(3)];
            choices[2 + k] = 10 * s + a.ordinal();
            AbsoluteDate date = dates.get(k);
            double[] y = new double[6], d = new double[6];
            if (first == null || FieldOrbitCases.orNull(() -> { Orbit o = FieldOrbitCases.SETS[s].convertType(first.shiftedBy(date.durationFrom(first))); FieldOrbitCases.SETS[s].mapOrbitToArray(o, a, y, d); return o; }) == null) System.arraycopy(orbits.elements(s, a, mu), 0, y, 0, 6);
            for (int j = 0; j < 6; j++) y[j] += y[j] * noise * c.uniform(-1, 1);
            if (s > 0 && y[0] > 0) for (int j = s == 1 ? 3 : s == 2 ? 4 : 5; j < 6; j++) if (c.random.nextInt(3) == 0) y[j] += 2 * FastMath.PI * c.random.nextInt(-3, 4);
            // forces on all, or only on some
            double[] rates = d;
            for (int tries = 0; tries < 20 && (tries == 0 || forces == 0 && Arrays.equals(rates, orbits.still(s, a, y, mu))); tries++) rates = orbits.rates(s, a, y, mu);
            if (forces == 1) rates = orbits.still(s, a, y, mu);
            for (int j = 0; j < 12; j++) x[(k * SAMPLE + 1 + j) * kind.size] = j < 6 ? y[j] : rates[j - 6];
            x[(k * SAMPLE + 13) * kind.size] = mu;
            for (int j = 1; j < SAMPLE; j++) for (int q = 1; q < kind.size; q++) {
                double size = (Math.abs(x[(k * SAMPLE + j) * kind.size]) + (j == 13 ? 0 : 1e-3)) * slope;
                x[(k * SAMPLE + j) * kind.size + q] = i % 7 == 0 ? 0 : c.uniform(-size, size);
            }
        }
        // another central body somewhere
        if (i % 41 == 0) { int k = c.random.nextInt(m); x[(k * SAMPLE + 13) * kind.size] = Math.nextUp(mu); }
    }

    private Item item(FieldKind<?> kind, int what, int i, int m) {
        double step = Math.pow(10, what == 2 ? c.uniform(0, 4) : c.uniform(-2, 5)), threshold = i % 6 == 0 ? 0 : step * c.uniform(0, 1);
        List<AbsoluteDate> dates = dates(i, m, step, threshold);
        double[] x = p.numbers(kind.size, m * SAMPLE + 1, i % 2 == 0 ? 1 : 1e4);
        int[] choices = new int[CHOICES];
        choices[0] = c.random.nextInt(4) == 0 ? c.random.nextInt(1, m + 2) : m > 1 && c.random.nextInt(3) == 0 ? m - 1 : m;
        choices[1] = c.random.nextInt(3);
        // dates of samples that have no derivatives, or do not differ by them
        if (i % 4 == 0) for (int k = 0; k <= m; k++) for (int q = 1; q < kind.size; q++) x[k * SAMPLE * kind.size + q] = 0;
        // the shift of a date by itself must leave the samples in order
        for (int k = 0; k <= m; k++) x[k * SAMPLE * kind.size] = 0;
        if (what == 1 && i % 8 != 0) turns(kind, i, x, dates);
        if (what == 2) orbits(kind, i, x, dates, choices);
        if (i % 97 == 5) x[(c.random.nextInt(m) * SAMPLE + 1 + c.random.nextInt(9)) * kind.size] = Double.NaN;
        return new Item(x, dates, choices, threshold);
    }

    private MemorySegment[] segments(FieldKind<?> kind, int what, List<Item> items) {
        int n = items.size();
        MemorySegment choices = c.arena.allocate(4L * CHOICES * n, 8);
        List<AbsoluteDate> dates = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            dates.addAll(items.get(i).dates);
            for (int j = 0; j < CHOICES; j++) choices.setAtIndex(JAVA_INT, (long) CHOICES * i + j, items.get(i).choices[j]);
        }
        return new MemorySegment[] {c.rows(n, i -> items.get(i).x), RustTles.epochs(c.arena, dates), choices, c.rows(n, i -> new double[] {items.get(i).threshold}), c.allocate((long) n * RESULTS[what] * kind.size)};
    }

    private static void call(FieldKind<?> kind, int what, long n, long m, MemorySegment[] s) {
        try { INTERPOLATE.invokeExact(kind.code, what, n, m, s[0], s[1], s[2], s[3], s[4]); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    <T extends CalculusFieldElement<T>> void interpolate(FieldKind<T> kind, int n) {
        for (int what = 0; what < 3; what++) for (int m : new int[] {1, 2, 3, 5, MOST}) {
            int w = what, all = n / 5;
            List<Item> items = new ArrayList<>();
            for (int i = 0; i < all; i++) items.add(item(kind, what, i, m));
            MemorySegment[] s = segments(kind, what, items);
            call(kind, what, all, m, s);
            c.compare("interpolation of " + WHAT[what] + ", " + m + " samples, " + kind.name, all, s[4], i -> interpolate(kind, w, items.get(i)));
        }
    }

    private <T extends CalculusFieldElement<T>> double[] absolute(FieldKind<T> kind, double[] x, AbsoluteDate date, AbsoluteDate other, TimeOffset exact, double seconds) {
        Numbers<T> in = new Numbers<>(kind, x);
        List<FieldPVCoordinates<T>> places = List.of(in.place(), in.place(), in.place(), in.place());
        T[] a = in.some(4);
        T dt = in.next();
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, date, in.next()), then = FieldCoordinateCases.at(kind, other, in.next());
        List<FieldAbsolutePVCoordinates<T>> b = places.stream().map(place -> new FieldAbsolutePVCoordinates<>(FRAME, at, place)).toList();
        FieldAbsolutePVCoordinates<T> p = b.get(0), q = b.get(1), s = b.get(2), t = b.get(3), elsewhere = new FieldAbsolutePVCoordinates<>(FramesFactory.getEME2000(), at, places.get(1));
        Results<T> r = new Results<>(kind);
        for (Supplier<FieldAbsolutePVCoordinates<T>> make : List.<Supplier<FieldAbsolutePVCoordinates<T>>>of(
            () -> new FieldAbsolutePVCoordinates<>(then, a[0], p), () -> new FieldAbsolutePVCoordinates<>(then, p, q), () -> new FieldAbsolutePVCoordinates<>(then, a[0], p, a[1], q),
            () -> new FieldAbsolutePVCoordinates<>(then, a[0], p, a[1], q, a[2], s), () -> new FieldAbsolutePVCoordinates<>(then, a[0], p, a[1], q, a[2], s, a[3], t),
            () -> p.shiftedBy(seconds), () -> p.shiftedBy(dt), () -> p.shiftedBy(exact), () -> new FieldAbsolutePVCoordinates<>(then, a[0], p, a[1], elsewhere))) stamped(r, date, () -> make.get().getPVCoordinates());
        stamped(r, date, () -> p.getPVCoordinates(FRAME));
        stamped(r, date, () -> p.getPVCoordinates(then, FRAME));
        r.vector(p.getPosition(then, FRAME));
        return r.row(PLACE_RESULTS);
    }

    <T extends CalculusFieldElement<T>> void absolute(FieldKind<T> kind, int n) {
        double[][] x = new double[n][], seconds = new double[n][];
        List<TimeOffset[]> times = new ArrayList<>();
        MemorySegment dates = c.allocate(6L * n), out = c.allocate((long) n * PLACE_RESULTS * kind.size);
        for (int i = 0; i < n; i++) {
            x[i] = p.numbers(kind.size, PLACES, i % 2 == 0 ? 1 : 1e4);
            for (int k = PLACES - 2; k < PLACES; k++) if (i % 3 == 0) Arrays.fill(x[i], k * kind.size, (k + 1) * kind.size, 0.0);
            // the same date with the same derivatives
            if (i % 5 == 0) System.arraycopy(x[i], (PLACES - 2) * kind.size, x[i], (PLACES - 1) * kind.size, kind.size);
            seconds[i] = new double[] {i % 7 == 0 ? 0 : p.special(1e4)};
            AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e9, 1e9));
            times.add(new TimeOffset[] {date, i % 5 == 0 ? date : date.shiftedBy(p.special(1e4)), new TimeOffset(c.random.nextLong(-10_000, 10_000), c.random.nextLong(1_000_000_000_000_000_000L))});
            for (int k = 0; k < 3; k++) FieldCoordinateCases.write(dates, 6L * i + 2L * k, times.get(i)[k]);
        }
        MemorySegment xs = c.rows(n, i -> x[i]), ts = c.rows(n, i -> seconds[i]);
        try { ABSOLUTE.invokeExact(kind.code, (long) n, xs, dates, ts, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        c.compare("places in frames, " + kind.name, n, out, i -> absolute(kind, x[i], (AbsoluteDate) times.get(i)[0], (AbsoluteDate) times.get(i)[1], times.get(i)[2], seconds[i][0]));
    }

    private <T extends CalculusFieldElement<T>> double[] spans(FieldKind<T> kind, double[] x, List<AbsoluteDate> dates, int[] changes) {
        Numbers<T> in = new Numbers<>(kind, x);
        List<FieldAbsoluteDate<T>> all = dates.stream().map(date -> FieldCoordinateCases.at(kind, date, in.next())).toList();
        AbsoluteDate origin = dates.getFirst();
        FieldTimeSpanMap<Integer, T> map = new FieldTimeSpanMap<>(0, kind.field);
        Results<T> r = new Results<>(kind);
        boolean replaced = false;
        if (changes[CHANGES] > 0) map.configureExpunge(changes[CHANGES], changes[CHANGES + 2] < 0 ? Double.POSITIVE_INFINITY : changes[CHANGES + 2], ExpungePolicy.values()[changes[CHANGES + 1]]);
        for (int i = 0; i < CHANGES; i++) {
            FieldAbsoluteDate<T> from = all.get(2 * i), to = all.get(2 * i + 1);
            int value = i + 1, change = changes[i] & 15;
            switch (change) {
                case 0, 3 -> map.addValidAfter(value, from, change == 3);
                case 1, 4 -> map.addValidBefore(value, from, change == 4);
                case 2 -> { map.addValidBetween(value, from, to); replaced |= from.toAbsoluteDate().equals(AbsoluteDate.PAST_INFINITY) && to.toAbsoluteDate().equals(AbsoluteDate.FUTURE_INFINITY); }
                default -> {
                    List<FieldTimeSpanMap.Transition<Integer, T>> there = new ArrayList<>();
                    for (var t = map.getFirstTransition(); t != null; t = t.next()) there.add(t);
                    if (!there.isEmpty()) try { there.get((changes[i] >> 4) % there.size()).resetDate(from, change == 6); } catch (OrekitException e) { there.clear(); }
                }
            }
            int count = 0;
            // after a change between two dates, getLastSpan can be another span than the last one
            var last = map.getFirstSpan();
            for (var span = last; span != null; span = span.next()) { count++; last = span; }
            // Orekit does not count again after a change that holds for ever, before and after
            if (!replaced && count != map.getSpansNumber()) throw new IllegalStateException(count + " spans, but Orekit says " + map.getSpansNumber());
            r.put(count);
            if (last.getStartTransition() == null) r.put(Double.NaN); else r.put(last.getStart().durationFrom(origin));
            for (FieldAbsoluteDate<T> at : all) r.put(there(() -> map.get(at)));
        }
        r.orNothing(2 + 4 * CHANGES + 1, () -> {
            FieldTimeSpanMap<Integer, T> range = map.extractRange(all.get(0), all.get(1));
            r.put(range.getSpansNumber());
            var span = range.getFirstSpan();
            for (int i = 0; i < 2 * CHANGES + 1; i++) {
                r.put(span == null ? Double.NaN : span.getData());
                if (span == null || span.getEndTransition() == null) r.put(Double.NaN); else r.put(span.getEnd().durationFrom(origin));
                if (span != null) span = span.next();
            }
        });
        return r.row(SPAN_RESULTS);
    }

    /** Not a number for a date whose value was given up. */
    private static double there(Supplier<Integer> value) { try { return value.get(); } catch (OrekitException e) { return Double.NaN; } }

    /** The same for TimeSpanMap. */
    private double[] plainSpans(List<AbsoluteDate> dates, int[] changes) {
        AbsoluteDate origin = dates.getFirst();
        TimeSpanMap<Integer> map = new TimeSpanMap<>(0);
        List<Double> r = new ArrayList<>();
        if (changes[CHANGES] > 0) map.configureExpunge(changes[CHANGES], changes[CHANGES + 2] < 0 ? Double.POSITIVE_INFINITY : changes[CHANGES + 2], ExpungePolicy.values()[changes[CHANGES + 1]]);
        for (int i = 0; i < CHANGES; i++) {
            AbsoluteDate from = dates.get(2 * i), to = dates.get(2 * i + 1);
            int value = i + 1, change = changes[i] & 15;
            switch (change) {
                case 0, 3 -> map.addValidAfter(value, from, change == 3);
                case 1, 4 -> map.addValidBefore(value, from, change == 4);
                case 2 -> map.addValidBetween(value, from, to);
                default -> {
                    List<TimeSpanMap.Transition<Integer>> there = new ArrayList<>();
                    for (var t = map.getFirstTransition(); t != null; t = t.next()) there.add(t);
                    if (!there.isEmpty()) try { there.get((changes[i] >> 4) % there.size()).resetDate(from, change == 6); } catch (OrekitException e) { there.clear(); }
                }
            }
            int count = 0;
            for (var span = map.getFirstSpan(); span != null; span = span.next()) count++;
            if (count != map.getSpansNumber()) throw new IllegalStateException(count + " spans, but Orekit says " + map.getSpansNumber());
            r.add((double) count);
            r.add(map.getLastTransition() == null ? Double.NaN : map.getLastTransition().getDate().durationFrom(origin));
            for (AbsoluteDate at : dates) r.add(there(() -> map.get(at)));
        }
        int before = r.size();
        try {
            TimeSpanMap<Integer> range = map.extractRange(dates.get(0), dates.get(1));
            r.add((double) range.getSpansNumber());
            var span = range.getFirstSpan();
            for (int i = 0; i < 2 * CHANGES + 1; i++) {
                r.add(span == null ? Double.NaN : span.getData());
                r.add(span == null || span.getEndTransition() == null ? Double.NaN : span.getEnd().durationFrom(origin));
                if (span != null) span = span.next();
            }
        } catch (OrekitException e) { while (r.size() > before) r.removeLast(); for (int i = 0; i < 3 + 4 * CHANGES; i++) r.add(Double.NaN); }
        return r.stream().mapToDouble(d -> d).toArray();
    }

    /** Without a kind for plain dates. */
    <T extends CalculusFieldElement<T>> void spans(FieldKind<T> kind, int n) {
        int size = kind == null ? 1 : kind.size;
        double[][] x = new double[n][];
        List<List<AbsoluteDate>> dates = new ArrayList<>();
        int[][] changes = new int[n][CHANGES + 3];
        MemorySegment ks = c.arena.allocate(4L * (CHANGES + 3) * n, 8), out = c.allocate((long) n * SPAN_RESULTS * size);
        for (int i = 0; i < n; i++) {
            x[i] = new double[2 * CHANGES * size];
            List<AbsoluteDate> row = new ArrayList<>();
            // few different dates and derivatives, so that some are the same
            for (int k = 0; k < CHANGES; k++) {
                changes[i][k] = c.random.nextInt(9) < 8 ? c.random.nextInt(3) : c.random.nextInt(3, 5);
                if (i % 2 == 0 && c.random.nextInt(4) == 0) changes[i][k] = c.random.nextInt(5, 7) + 16 * c.random.nextInt(8);
                AbsoluteDate a = date(k, i), b = date(k, i);
                boolean turned = b.compareTo(a) < 0;
                row.add(turned ? b : a); row.add(turned ? a : b);
                for (int j = 0; j < 2; j++) for (int q = 1; q < size; q++) x[i][(2 * k + j) * size + q] = i % 3 == 0 ? 0 : q == 1 ? c.random.nextInt(2) : 0.5;
            }
            dates.add(row);
            changes[i][CHANGES + 2] = -1;
            if (i % 5 == 1) {
                changes[i][CHANGES] = c.random.nextInt(1, 7);
                changes[i][CHANGES + 1] = c.random.nextInt(3);
                if (c.random.nextInt(3) == 0) changes[i][CHANGES + 2] = c.random.nextInt(40);
                // after a change between two dates Orekit does not know the last value of dates with derivatives
                if (kind != null) for (int k = 0; k < CHANGES; k++) if (changes[i][k] == 2) changes[i][k] = 0;
            }
            for (int k = 0; k < CHANGES + 3; k++) ks.setAtIndex(JAVA_INT, (long) (CHANGES + 3) * i + k, changes[i][k]);
        }
        MemorySegment xs = c.rows(n, i -> x[i]), ds = RustTles.epochs(c.arena, dates.stream().flatMap(List::stream).toList());
        try { SPANS.invokeExact(kind == null ? -1 : kind.code, (long) n, xs, ds, ks, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        c.compare("values that change, " + (kind == null ? "plain dates" : kind.name), n, out, i -> kind == null ? plainSpans(dates.get(i), changes[i]) : spans(kind, x[i], dates.get(i), changes[i]));
    }

    private AbsoluteDate date(int k, int i) {
        // the first one is what others are compared with
        if (k > 0 && c.random.nextInt(12) == 0) return c.random.nextBoolean() ? AbsoluteDate.PAST_INFINITY : AbsoluteDate.FUTURE_INFINITY;
        return AbsoluteDate.J2000_EPOCH.shiftedBy(c.random.nextInt(i % 2 == 0 ? 8 : 40));
    }

    <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) {
        int n = 200, m = 4;
        for (int what = 0; what < 3; what++) {
            int w = what;
            List<Item> items = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                List<AbsoluteDate> dates = new ArrayList<>();
                for (int k = 0; k < m; k++) dates.add(AbsoluteDate.J2000_EPOCH.shiftedBy(60.0 * k));
                dates.add(AbsoluteDate.J2000_EPOCH.shiftedBy(100.0));
                double[] x = p.numbers(kind.size, m * SAMPLE + 1, 1);
                int[] choices = new int[CHOICES];
                choices[0] = m; choices[1] = 1;
                for (int k = 0; k <= m; k++) x[k * SAMPLE * kind.size] = 0;
                if (what == 1) turns(kind, 4, x, dates);
                if (what == 2) for (int k = 0; k < m; k++) {
                    choices[2 + k] = 10 + 10 * (i % 3);
                    double[] y = switch (i % 3) { case 0 -> new double[] {7e6, 0.01, 1, 2, 3, 0.06 * k}; case 1 -> new double[] {7e6, 0.006, 0.008, 1, 3, 2 + 0.06 * k}; default -> new double[] {7e6, 0.006, 0.008, 0.3, -0.2, 5 + 0.06 * k}; };
                    for (int j = 0; j < 6; j++) { x[(k * SAMPLE + 1 + j) * kind.size] = y[j]; x[(k * SAMPLE + 7 + j) * kind.size] = j == 5 ? 1.08e-3 : 1e-9; }
                    x[(k * SAMPLE + 13) * kind.size] = Constants.EIGEN5C_EARTH_MU;
                }
                items.add(new Item(x, dates, choices, 1e-3));
            }
            MemorySegment[] s = segments(kind, what, items);
            EnvironmentCheck.speed("interpolation of " + WHAT[what] + ", " + kind.name, n, () -> { double sum = 0; for (Item item : items) sum += interpolate(kind, w, item)[0]; if (sum == 1) throw new IllegalStateException(); }, () -> call(kind, w, n, m, s));
        }
    }
}
