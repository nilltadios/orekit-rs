package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.*;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.analysis.interpolation.FieldHermiteInterpolator;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.util.MathArrays;
import org.orekit.errors.*;
import org.orekit.time.*;
import org.orekit.time.clocks.*;
import org.orekit.utils.drivers.ParameterDriver;
import org.orekit.utils.TimeSpanMap;

import static java.lang.foreign.ValueLayout.*;

/** The part of {@link FieldTimeParity} about interpolation in time, polynomials through samples, pairs, and clock offsets with derivatives. */
final class FieldInterpolationCases {
    private static final MethodHandle RESULTS = Native.bind("orekit_rs_field_interpolation_results", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle INTERPOLATE = Native.bind("orekit_rs_field_interpolate", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle CLOCKS = Native.bind("orekit_rs_field_clock_offsets", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PARAMETERS = Native.bind("orekit_rs_clock_with_parameters", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final int GIVEN = 7;

    private final FieldTimeParity p;
    private final EnvironmentCheck c;

    FieldInterpolationCases(FieldTimeParity p) { this.p = p; this.c = p.c; }

    private static int results(int what) { try { return (int) (long) RESULTS.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** Shows the time parameter, which only interpolators can compute. */
    private static final class Parameter<T extends CalculusFieldElement<T>> extends AbstractFieldTimeInterpolator<TimeStampedField<T>, T> {
        Parameter() { super(2, 1e-3); }
        @Override protected TimeStampedField<T> interpolate(InterpolationData data) { throw new UnsupportedOperationException(); }
        T at(FieldAbsoluteDate<T> date, FieldAbsoluteDate<T> previous, FieldAbsoluteDate<T> next) { return getTimeParameter(date, previous, next); }
    }

    private MemorySegment epochs(int n, java.util.function.IntFunction<List<AbsoluteDate>> dates) {
        List<AbsoluteDate> all = new ArrayList<>();
        for (int i = 0; i < n; i++) all.addAll(dates.apply(i));
        return RustTles.epochs(c.arena, all);
    }

    private static <T extends CalculusFieldElement<T>> FieldAbsoluteDate<T> at(FieldKind<T> kind, AbsoluteDate date, double[] x, int k) {
        return new FieldAbsoluteDate<>(kind.field, date).shiftedBy(kind.read(x, k * kind.size));
    }

    /** Derivatives of a date as a constructor leaves them. */
    private <T extends CalculusFieldElement<T>> void shift(FieldKind<T> kind, double[] x, int k, boolean none) {
        T shift = kind.field.getZero().add(kind.read(x, k * kind.size).getAddendum());
        kind.write(none ? kind.field.getZero() : shift, x, k * kind.size);
    }

    <T extends CalculusFieldElement<T>> void interpolate(FieldKind<T> kind, int n) {
        for (int m : new int[] {1, 2, 3, 4, 7, 12}) {
            double[][] x = new double[n][], limits = new double[n][];
            long[][] rules = new long[n][];
            List<List<AbsoluteDate>> dates = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                double step = Math.pow(10, c.uniform(-2, 5));
                boolean even = c.random.nextBoolean(), usual = c.random.nextInt(6) == 0;
                AbsoluteDate d = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e9, 1e9));
                List<AbsoluteDate> row = new ArrayList<>();
                for (int k = 0; k < m; k++) { row.add(d); d = d.shiftedBy(even ? step : step * c.uniform(0.01, 3)); }
                // sometimes two samples at the same date
                if (m > 1 && i % 29 == 0) { int k = 1 + c.random.nextInt(m - 1); row.set(k, row.get(k - 1)); }
                AbsoluteDate first = row.getFirst(), last = row.getLast();
                double span = last.durationFrom(first), threshold = usual ? 1e-3 : i % 6 == 0 ? 0 : step * c.uniform(0, 1);
                double beyond = c.random.nextInt(4) == 0 ? threshold : threshold * c.uniform(0, 2);
                row.add(switch (i % 9) {
                    case 0 -> row.get(c.random.nextInt(m));
                    case 1 -> row.get(c.random.nextInt(m)).shiftedBy(new TimeOffset(0L, c.random.nextLong(-2, 3)));
                    case 2 -> first.shiftedBy(-beyond);
                    case 3 -> last.shiftedBy(beyond);
                    case 4 -> i % 5 == 0 ? new AbsoluteDate(TimeOffset.NaN) : i % 5 == 1 ? AbsoluteDate.FUTURE_INFINITY : first.shiftedBy(c.uniform(-1, 2) * span);
                    default -> first.shiftedBy(c.uniform(0, 1) * span);
                });
                dates.add(row);
                x[i] = p.numbers(kind.size, m * GIVEN + 2, i % 2 == 0 ? 1 : 1e4);
                boolean plain = i % 8 == 0;
                for (int k = 0; k <= m; k++) shift(kind, x[i], k * GIVEN, plain);
                rules[i] = new long[] {usual ? 0 : c.random.nextInt(1, m + 2), c.random.nextInt(3)};
                limits[i] = new double[] {threshold, i % 3 == 0 ? 1e-9 : c.uniform(0, 2) * step};
            }
            int count = results(0), size = count * kind.size + 3;
            MemorySegment xs = c.rows(n, i -> x[i]), ls = c.rows(n, i -> limits[i]), rs = c.allocate(2L * n), es = epochs(n, dates::get), out = c.allocate((long) n * size);
            for (int i = 0; i < n; i++) for (int k = 0; k < 2; k++) rs.setAtIndex(JAVA_LONG, 2L * i + k, rules[i][k]);
            try { INTERPOLATE.invokeExact(kind.code, (long) n, (long) m, es, xs, rs, ls, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            c.compare("interpolation, " + m + " samples, " + kind.name, n, out, i -> {
                List<TimeStampedField<T>> samples = new ArrayList<>();
                for (int k = 0; k < m; k++) samples.add(new TimeStampedField<>(kind.read(x[i], (k * GIVEN + 1) * kind.size), at(kind, dates.get(i).get(k), x[i], k * GIVEN)));
                FieldAbsoluteDate<T> date = at(kind, dates.get(i).get(m), x[i], m * GIVEN);
                T nothing = kind.field.getZero().newInstance(Double.NaN), place = kind.read(x[i], (m * GIVEN + 1) * kind.size);
                // two times that are not a number are the same for Binary64, but neither for all others nor in Orekit's interpolators without derivatives, which give NaN as Rust does
                boolean none = kind.code == 0 && date.toAbsoluteDate().getSeconds() == TimeOffset.NaN.getSeconds() && date.toAbsoluteDate().isNaN();
                boolean near = true, all = true;
                List<T> numbers = new ArrayList<>();
                try { numbers.add((rules[i][0] == 0 ? new TimeStampedFieldHermiteInterpolator<T>() : new TimeStampedFieldHermiteInterpolator<T>((int) rules[i][0], limits[i][0])).interpolate(date, samples).getValue()); }
                catch (OrekitException | OrekitIllegalArgumentException e) { near = false; numbers.add(nothing); }
                catch (MathRuntimeException e) { near = none; numbers.add(nothing); }
                numbers.add(m > 1 ? new Parameter<T>().at(date, samples.get(0).getDate(), samples.get(1).getDate()) : nothing);
                FieldHermiteInterpolator<T> h = new FieldHermiteInterpolator<>();
                try {
                    for (int k = 0; k < m; k++) {
                        T[][] rows = MathArrays.buildArray(kind.field, 1 + (int) rules[i][1], 2);
                        for (int r = 0; r < rows.length; r++) for (int q = 0; q < 2; q++) rows[r][q] = kind.read(x[i], (k * GIVEN + 1 + 2 * r + q) * kind.size);
                        h.addSamplePoint(samples.get(k).getDate().durationFrom(date), rows);
                    }
                    numbers.addAll(List.of(h.value(place)));
                    for (T[] row : h.derivatives(place, 3)) numbers.addAll(List.of(row));
                } catch (MathRuntimeException e) { all = none; while (numbers.size() < count) numbers.add(nothing); }
                double[] row = Arrays.copyOf(kind.row(numbers), size);
                row[size - 3] = near ? 1 : 0; row[size - 2] = all ? 1 : 0; row[size - 1] = pair(samples.getFirst(), new TimeStampedField<>(nothing, date), limits[i][1]) ? 1 : 0;
                return row;
            });
        }
    }

    private static <T extends CalculusFieldElement<T>> boolean pair(TimeStampedField<T> a, TimeStampedField<T> b, double tolerance) {
        try { new FieldTimeStampedPair<>(a, b, tolerance); return true; }
        catch (OrekitException | OrekitIllegalArgumentException e) {
            if (tolerance <= 1e-9) return false;
            try { new FieldTimeStampedPair<>(a, b); return true; } catch (OrekitException | OrekitIllegalArgumentException f) { return false; }
        }
    }

    <T extends CalculusFieldElement<T>> void clocks(FieldKind<T> kind, int n) {
        for (int terms = 0; terms <= 4; terms++) {
            int width = 6 + terms, count = results(1), k = terms;
            double[][] x = new double[n][];
            List<List<AbsoluteDate>> dates = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                x[i] = p.numbers(kind.size, width, i % 2 == 0 ? 1e-3 : 1);
                List<AbsoluteDate> row = new ArrayList<>();
                for (int q = 0; q < 3; q++) { row.add(AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e5, 1e5))); shift(kind, x[i], q, false); }
                dates.add(row);
            }
            MemorySegment es = epochs(n, dates::get), xs = c.rows(n, i -> x[i]), out = c.allocate((long) n * count * kind.size);
            int status;
            try { status = (int) CLOCKS.invokeExact(kind.code, (long) n, (long) terms, es, xs, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            if (terms > 3) {
                boolean refused = false;
                try { new FieldClockOffset<>(at(kind, dates.get(0).get(0), x[0], 0), List.of(FieldTimeParity.read(kind, x[0], 4))); } catch (OrekitException e) { refused = true; }
                c.expect("clock offsets, too many terms are refused, " + kind.name, refused && status == 1);
                continue;
            }
            c.compare("clock offsets, " + terms + " terms, " + kind.name, n, out, i -> {
                T[] all = FieldTimeParity.read(kind, x[i], width);
                FieldAbsoluteDate<T> first = at(kind, dates.get(i).get(0), x[i], 0);
                FieldClockOffset<T> a = new FieldClockOffset<>(first, Arrays.asList(all).subList(6, 6 + k)), b = new FieldClockOffset<>(at(kind, dates.get(i).get(1), x[i], 1), all[3], all[4], all[5]);
                List<T> numbers = new ArrayList<>();
                for (FieldClockOffset<T> o : List.of(a, a.add(b), a.subtract(b), a.negate())) numbers.addAll(List.of(o.getBias(), o.getRate(), o.getAcceleration()));
                ClockOffset plain = i % 2 == 0 ? a.toNonField() : new ClockOffset(first.toAbsoluteDate(), Arrays.stream(all, 6, 6 + k).mapToDouble(CalculusFieldElement::getReal).toArray());
                for (double v : new double[] {plain.getBias(), plain.getRate(), plain.getAcceleration()}) numbers.add(kind.field.getZero().newInstance(v));
                numbers.add(a.getValue(at(kind, dates.get(i).get(2), x[i], 2)).add(a.subtract(b).getDate().durationFrom(first)));
                return kind.row(numbers);
            });
        }
    }

    /** Clock models with derivatives by their own terms. */
    void parameters(int n) {
        int free = 6;
        for (int round = 0; round < 12; round++) {
            AbsoluteDate[] references = {AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e5, 1e5)), AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e5, 1e5))};
            double[] terms = new double[6];
            long[] indices = new long[6];
            for (int k = 0; k < 6; k++) { terms[k] = p.special(Math.pow(10, -3 - 4 * (k % 3))); indices[k] = c.random.nextInt(-1, free); }
            PolynomialClockModel a = new PolynomialClockModel(references[0], "a", Arrays.copyOf(terms, 3)), b = new PolynomialClockModel(references[1], "b", Arrays.copyOfRange(terms, 3, 6));
            Map<String, Integer> map = new HashMap<>();
            List<ParameterDriver> drivers = new ArrayList<>(a.getParametersDrivers());
            drivers.addAll(b.getParametersDrivers());
            for (int k = 0; k < 6; k++) if (indices[k] >= 0) map.put(drivers.get(k).getName(), (int) indices[k]);
            TimeSpanMap<ClockModel> spans = new TimeSpanMap<>(a);
            spans.addValidAfter(b, references[1], false);
            List<FieldClockModel<Gradient>> models = List.of(new ClocksSum(a, b).toGradient(free, map), new ClocksDifference(a, b).toGradient(free, map), new AggregatedClockModel(spans).toGradient(free, map));
            List<AbsoluteDate> dates = new ArrayList<>();
            for (int i = 0; i < n; i++) dates.add(i == 0 ? references[1] : AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-3e5, 3e5)));
            MemorySegment out = c.allocate(63L * n), is = c.allocate(6), ts = c.rows(1, i -> terms);
            for (int k = 0; k < 6; k++) is.setAtIndex(JAVA_LONG, k, indices[k]);
            try { PARAMETERS.invokeExact(RustTles.epochs(c.arena, List.of(references)), ts, is, (long) n, RustTles.epochs(c.arena, dates), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            FieldKind<Gradient> kind = FieldKind.gradient(3, free);
            c.compare("clocks by their own terms, round " + round, n, out, i -> {
                List<Gradient> numbers = new ArrayList<>();
                for (FieldClockModel<Gradient> model : models) {
                    FieldClockOffset<Gradient> o = model.getOffset(new FieldAbsoluteDate<>(kind.field, dates.get(i)));
                    numbers.addAll(List.of(o.getBias(), o.getRate(), o.getAcceleration()));
                }
                return kind.row(numbers);
            });
        }
    }

    <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) {
        int n = 1_000, m = 12;
        double[][] x = new double[n][];
        List<List<AbsoluteDate>> dates = new ArrayList<>();
        List<List<TimeStampedField<T>>> samples = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            x[i] = new double[(m * GIVEN + 2) * kind.size];
            for (int k = 0; k < x[i].length; k++) x[i][k] = c.uniform(0.1, 0.9);
            List<AbsoluteDate> row = new ArrayList<>();
            for (int k = 0; k < m; k++) row.add(AbsoluteDate.J2000_EPOCH.shiftedBy(60.0 * k));
            row.add(AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(0, 660)));
            dates.add(row);
            for (int k = 0; k <= m; k++) shift(kind, x[i], k * GIVEN, false);
            List<TimeStampedField<T>> s = new ArrayList<>();
            for (int k = 0; k < m; k++) s.add(new TimeStampedField<>(kind.read(x[i], (k * GIVEN + 1) * kind.size), at(kind, row.get(k), x[i], k * GIVEN)));
            samples.add(s);
        }
        int size = results(0) * kind.size + 3;
        MemorySegment xs = c.rows(n, i -> x[i]), ls = c.rows(n, i -> new double[] {1e-3, 1e-9}), rs = c.allocate(2L * n), es = epochs(n, dates::get), out = c.allocate((long) n * size);
        for (int i = 0; i < n; i++) { rs.setAtIndex(JAVA_LONG, 2L * i, 4); rs.setAtIndex(JAVA_LONG, 2L * i + 1, 0); }
        List<FieldAbsoluteDate<T>> at = new ArrayList<>();
        for (int i = 0; i < n; i++) at.add(at(kind, dates.get(i).get(m), x[i], m * GIVEN));
        TimeStampedFieldHermiteInterpolator<T> interpolator = new TimeStampedFieldHermiteInterpolator<>(4);
        // both sides do the same: 4 of 12 samples, then the polynomial through all of them and its derivatives
        EnvironmentCheck.speed("interpolation, " + kind.name, n, () -> {
            double sum = 0;
            for (int i = 0; i < n; i++) {
                sum += interpolator.interpolate(at.get(i), samples.get(i)).getValue().getReal();
                FieldHermiteInterpolator<T> h = new FieldHermiteInterpolator<>();
                for (int k = 0; k < m; k++) {
                    T[] row = MathArrays.buildArray(kind.field, 2);
                    for (int q = 0; q < 2; q++) row[q] = kind.read(x[i], (k * GIVEN + 1 + q) * kind.size);
                    h.addSamplePoint(samples.get(i).get(k).getDate().durationFrom(at.get(i)), row);
                }
                T place = kind.read(x[i], (m * GIVEN + 1) * kind.size);
                sum += h.value(place)[0].getReal() + h.derivatives(place, 3)[3][1].getReal();
            }
            if (sum == 1) throw new IllegalStateException();
        }, () -> { try { INTERPOLATE.invokeExact(kind.code, (long) n, (long) m, es, xs, rs, ls, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); } });
    }
}
