package org.orekit.rust;

import java.lang.foreign.MemorySegment;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.IntStream;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.exception.MathRuntimeException;
import org.orekit.errors.*;
import org.orekit.time.*;
import org.orekit.time.clocks.*;
import org.orekit.utils.TimeSpanMap;

/** Compares clock models, plain and with derivatives, and the interpolation of their samples with Orekit, bit for bit; then the speed. */
public final class ClocksParity {
    static final int N = 4;
    static final GradientField FIELD = GradientField.getField(N);

    /** The same clock three times. */
    record Clock(ClockModel plain, FieldClockModel<Gradient> moving, RustClock rust) { }

    /** Offsets in Java and as the Rust side reads them. */
    record Samples(List<ClockOffset> plain, List<FieldClockOffset<Gradient>> moving, RustClock.Samples rust) { }

    /** A polynomial without terms that is valid at any time. */
    static final class Empty extends PolynomialClockModel {
        Empty(AbsoluteDate reference) { super(reference, "a", new double[0]); }
        @Override public AbsoluteDate getValidityStart() { return AbsoluteDate.PAST_INFINITY; }
        @Override public AbsoluteDate getValidityEnd() { return AbsoluteDate.FUTURE_INFINITY; }
    }

    final EnvironmentCheck c = new EnvironmentCheck(91);
    final AbsoluteDate middle = new AbsoluteDate(2021, 5, 3, 7, 11, 13.25, TimeScalesFactory.getTAI());

    static double[] row(Gradient g) {
        double[] all = Arrays.copyOf(new double[] {g.getValue()}, N + 1);
        System.arraycopy(g.getGradient(), 0, all, 1, N);
        return all;
    }

    static double[] rows(Gradient... g) { return Arrays.stream(g).map(ClocksParity::row).flatMapToDouble(Arrays::stream).toArray(); }

    static double[] orNaN(int n, Supplier<double[]> s) {
        try { return s.get(); }
        catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { double[] none = new double[n]; Arrays.fill(none, Double.NaN); return none; }
    }

    static double[] three(ClockOffset o) { return new double[] {o.getBias(), o.getRate(), o.getAcceleration()}; }
    static double[] three(FieldClockOffset<Gradient> o) { return rows(o.getBias(), o.getRate(), o.getAcceleration()); }

    double[] slopes(double size) {
        double[] d = new double[N];
        if (c.random.nextInt(4) > 0) for (int i = 0; i < N; i++) d[i] = c.random.nextInt(5) == 0 ? 0 : c.uniform(-size, size);
        return d;
    }

    /** Numbers of a size, or zero, of which one kind has the smallest possible derivative: that counts as zero for a polynomial. */
    Gradient number(double size) {
        double[] d = slopes(size);
        return switch (c.random.nextInt(9)) {
            case 0 -> new Gradient(0.0, new double[N]);
            case 1 -> new Gradient(-0.0, d);
            case 2 -> new Gradient(0.0, new double[] {0, c.random.nextBoolean() ? Double.MIN_VALUE : 2 * Double.MIN_VALUE, -0.0, c.random.nextBoolean() ? -Double.MIN_VALUE : 0});
            default -> new Gradient(c.uniform(-size, size), d);
        };
    }

    AbsoluteDate date(double range) { return middle.shiftedBy(c.random.nextInt(8) == 0 ? c.random.nextInt(-3, 4) : c.uniform(-range, range)); }

    FieldAbsoluteDate<Gradient> moving(AbsoluteDate date, double[] slopes) { return new FieldAbsoluteDate<>(FIELD, date).shiftedBy(new Gradient(0.0, slopes)); }

    /** What is known of each sample: only the bias, also the rate, everything, all but the rate, or (4) all of that mixed. */
    Samples samples(int n, boolean sorted, int known) {
        double step = Math.pow(10, c.uniform(-7, 4));
        List<AbsoluteDate> dates = new ArrayList<>();
        AbsoluteDate at = date(5 * step);
        for (int i = 0; i < n; i++) {
            dates.add(at);
            // now and then the same date again, which cannot be interpolated, or one that differs only by the last digit
            at = switch (c.random.nextInt(60)) { case 0 -> at; case 1 -> at.shiftedBy(new TimeOffset(0, 1)); default -> at.shiftedBy(c.random.nextInt(3) == 0 ? step : c.uniform(0.1, 3) * step); };
        }
        if (!sorted) for (int i = n - 1; i > 0; i--) Collections.swap(dates, i, c.random.nextInt(i + 1));
        List<double[]> slopes = new ArrayList<>(), values = new ArrayList<>();
        List<ClockOffset> plain = new ArrayList<>();
        List<FieldClockOffset<Gradient>> moving = new ArrayList<>();
        Gradient unknown = new Gradient(Double.NaN, new double[N]);
        for (AbsoluteDate date : dates) {
            // all samples with the same content, or mixed
            int content = known == 4 ? c.random.nextInt(4) : known;
            Gradient bias = number(1e-4), rate = content == 0 || content == 3 ? unknown : number(1e-9), acceleration = content == 2 || content == 3 ? number(1e-13) : unknown;
            double[] slope = slopes(1e-3 * step);
            // the same date with derivatives that differ by the last digit, or not at all, is the same for Orekit
            if (!plain.isEmpty() && plain.getLast().getDate().equals(date) && c.random.nextInt(4) > 0) { slope = slopes.getLast().clone(); if (c.random.nextInt(3) > 0) slope[1] = Math.nextUp(slope[1]); }
            slopes.add(slope);
            values.add(rows(bias, rate, acceleration));
            plain.add(new ClockOffset(date, bias.getValue(), rate.getValue(), acceleration.getValue()));
            moving.add(new FieldClockOffset<>(moving(date, slopes.getLast()), bias, rate, acceleration));
        }
        return new Samples(plain, moving, new RustClock.Samples(n, RustTles.epochs(c.arena, dates), c.rows(n, slopes::get), c.rows(n, values::get)));
    }

    Clock clock(int kind, int depth) {
        switch (kind) {
            case 0 -> {
                Gradient v = number(1e-3);
                return new Clock(new ConstantClockModel(v.getValue()), new ConstantFieldClockModel<>(v), RustClock.constant(row(v)));
            }
            case 1 -> { return new Clock(new PerfectClockModel(), new PerfectFieldClockModel<>(FIELD), RustClock.constant(new double[N + 1])); }
            case 2 -> {
                Gradient[] terms = new Gradient[c.random.nextInt(8)];
                double range = Math.pow(10, c.uniform(-3, 7));
                for (int i = 0; i < terms.length; i++) terms[i] = number(1e-3 * Math.pow(range, -i));
                double[] values = Arrays.stream(terms).mapToDouble(Gradient::getValue).toArray();
                AbsoluteDate reference = date(range);
                double[] slopes = slopes(1e-3);
                // a single term needs no date; without terms Orekit has no validity and no version with derivatives, see UPSTREAM-FINDINGS.md
                boolean dated = terms.length != 1 || c.random.nextBoolean();
                return new Clock(terms.length == 0 ? c.random.nextBoolean() ? new Empty(reference) : new PolynomialClockModel(reference, "a") : new PolynomialClockModel(dated ? reference : null, "a", values),
                    terms.length == 0 ? new PerfectFieldClockModel<>(FIELD) : new PolynomialFieldClockModel<>(moving(reference, slopes), "a", terms),
                    RustClock.polynomial(dated ? reference : null, slopes, rows(terms)));
            }
            case 3 -> {
                int points = c.random.nextInt(1, 7);
                Samples s = samples(points + c.random.nextInt(12), false, c.random.nextInt(5));
                return new Clock(new SampledClockModel(s.plain, points), new SampledFieldClockModel<>(s.moving, points), RustClock.sampled(s.rust, points));
            }
            case 4, 5 -> {
                Clock a = clock(depth), b = clock(depth);
                return kind == 4 ? new Clock(new ClocksSum(a.plain, b.plain), new FieldClocksSum<>(a.moving, b.moving), RustClock.sum(a.rust, b.rust))
                    : new Clock(new ClocksDifference(a.plain, b.plain), new FieldClocksDifference<>(a.moving, b.moving), RustClock.difference(a.rust, b.rust));
            }
            default -> {
                // before, between and after clocks there may be none, but there is one at least
                int n = c.random.nextInt(1, 6), sure = c.random.nextInt(n);
                List<Clock> clocks = new ArrayList<>();
                for (int i = 0; i < n; i++) clocks.add(i != sure && c.random.nextInt(3) == 0 ? null : clock(depth));
                List<AbsoluteDate> starts = new ArrayList<>(List.of(AbsoluteDate.PAST_INFINITY));
                Clock first = clocks.getFirst();
                TimeSpanMap<ClockModel> plain = new TimeSpanMap<>(first == null ? null : first.plain);
                TimeSpanMap<FieldClockModel<Gradient>> moving = new TimeSpanMap<>(first == null ? null : first.moving);
                AbsoluteDate start = date(300);
                for (Clock next : clocks.subList(1, n)) {
                    plain.addValidAfter(next == null ? null : next.plain, start, false);
                    moving.addValidAfter(next == null ? null : next.moving, start, false);
                    starts.add(start);
                    start = start.shiftedBy(c.uniform(0.01, 200));
                }
                return new Clock(new AggregatedClockModel(plain), new AggregatedFieldClockModel<>(moving),
                    RustClock.aggregated(clocks.stream().map(x -> x == null ? null : x.rust).toList(), starts));
            }
        }
    }

    Clock clock(int depth) { return clock(c.random.nextInt(depth > 1 ? 4 : 7), depth + 1); }

    /** Dates at which something may change, and others. */
    AbsoluteDate choose(AbsoluteDate start, AbsoluteDate end) {
        boolean first = start.isFinite(), last = end.isFinite();
        if (!first && !last) return date(Math.pow(10, c.uniform(-3, 8)));
        AbsoluteDate from = first ? start : end.shiftedBy(-500), to = last ? end : start.shiftedBy(500);
        double size = to.durationFrom(from);
        return switch (c.random.nextInt(12)) {
            case 0 -> from;
            case 1 -> to;
            case 2 -> from.shiftedBy(new TimeOffset(0, -1));
            case 3 -> to.shiftedBy(new TimeOffset(0, 1));
            case 4 -> from.shiftedBy(c.uniform(-0.2, 1.2) * size);
            default -> from.shiftedBy(c.random.nextDouble() * size);
        };
    }

    void models(String name, int kind, int clocks) {
        int each = 12, n = each * clocks;
        MemorySegment plain = c.allocate(3L * n), moving = c.allocate(15L * n);
        double[][] a = new double[n][], b = new double[n][];
        long validities = 0;
        for (int i = 0; i < clocks; i++) {
            Clock clock = clock(kind, 0);
            AbsoluteDate[] v = clock.rust.validity();
            AbsoluteDate start = clock.plain.getValidityStart(), end = clock.plain.getValidityEnd();
            if (!start.equals(v[0]) || !end.equals(v[1]) || !clock.moving.getValidityStart().equals(v[0]) || !clock.moving.getValidityEnd().equals(v[1])) validities++;
            List<AbsoluteDate> dates = new ArrayList<>();
            List<double[]> slopes = new ArrayList<>();
            for (int j = 0; j < each; j++) {
                AbsoluteDate date = kind == 3 && c.random.nextInt(4) == 0 ? sample(clock) : choose(start, end);
                double[] slope = slopes(1e-2);
                dates.add(date);
                slopes.add(slope);
                a[each * i + j] = orNaN(3, () -> three(clock.plain.getOffset(date)));
                b[each * i + j] = orNaN(15, () -> three(clock.moving.getOffset(moving(date, slope))));
            }
            MemorySegment epochs = RustTles.epochs(c.arena, dates);
            clock.rust.offsets(each, epochs, MemorySegment.NULL, plain.asSlice(24L * each * i, 24L * each), 1 + i % 2);
            clock.rust.offsets(each, epochs, c.rows(each, slopes::get), moving.asSlice(120L * each * i, 120L * each), 1 + i % 2);
            // clocks of which others are made are left to the end of the program
            clock.rust.close();
        }
        c.compare(name, n, plain, i -> a[i]);
        c.compare(name + ", with derivatives", n, moving, i -> b[i]);
        c.expect(name + ", first and last date of " + clocks + " clocks", validities == 0);
        System.out.printf("     %d of %d dates without an offset%n", Arrays.stream(a).filter(x -> Double.isNaN(x[0])).count(), n);
    }

    AbsoluteDate sample(Clock clock) {
        List<ClockOffset> all = ((SampledClockModel) clock.plain).getCache().getAll();
        return all.get(c.random.nextInt(all.size())).getDate();
    }

    void interpolation(int sets) {
        int each = 12, n = each * sets;
        MemorySegment plain = c.allocate(3L * n), moving = c.allocate(15L * n);
        double[][] a = new double[n][], b = new double[n][];
        for (int i = 0; i < sets; i++) {
            int points = c.random.nextInt(1, 7);
            // sometimes one too few
            Samples s = samples(Math.max(1, points + c.random.nextInt(-1, 8)), true, c.random.nextInt(5));
            AbsoluteDate start = s.plain.getFirst().getDate(), end = s.plain.getLast().getDate();
            double threshold = i % 3 == 0 ? 1e-3 : c.uniform(0, 0.3) * end.durationFrom(start);
            var java = i % 3 == 0 ? new ClockOffsetHermiteInterpolator(points) : new ClockOffsetHermiteInterpolator(points, threshold);
            var field = i % 3 == 0 ? new FieldClockOffsetHermiteInterpolator<Gradient>(points) : new FieldClockOffsetHermiteInterpolator<Gradient>(points, threshold);
            List<AbsoluteDate> dates = new ArrayList<>();
            List<double[]> slopes = new ArrayList<>();
            for (int j = 0; j < each; j++) {
                // also right at the threshold
                AbsoluteDate date = j == 0 ? start.shiftedBy(-threshold) : j == 1 ? end.shiftedBy(threshold) : choose(start, end);
                double[] slope = slopes(1e-2);
                dates.add(date);
                slopes.add(slope);
                a[each * i + j] = orNaN(3, () -> three(java.interpolate(date, s.plain)));
                b[each * i + j] = orNaN(15, () -> three(field.interpolate(moving(date, slope), s.moving)));
            }
            MemorySegment epochs = RustTles.epochs(c.arena, dates);
            RustClock.interpolate(s.rust, points, threshold, each, epochs, MemorySegment.NULL, plain.asSlice(24L * each * i, 24L * each), 1);
            RustClock.interpolate(s.rust, points, threshold, each, epochs, c.rows(each, slopes::get), moving.asSlice(120L * each * i, 120L * each), 1);
        }
        c.compare("interpolation of offsets", n, plain, i -> a[i]);
        c.compare("interpolation of offsets, with derivatives", n, moving, i -> b[i]);
        System.out.printf("     %d of %d dates without an offset%n", Arrays.stream(a).filter(x -> Double.isNaN(x[0])).count(), n);
    }

    void values(int n) {
        Samples s = samples(n, true, 2);
        List<AbsoluteDate> dates = IntStream.range(0, n).mapToObj(i -> i % 9 == 0 ? s.plain.get(i).getDate() : s.plain.get(i).getDate().shiftedBy(c.uniform(-1e5, 1e5))).toList();
        List<double[]> slopes = IntStream.range(0, n).mapToObj(i -> slopes(1e-2)).toList();
        MemorySegment out = c.allocate(6L * n);
        RustClock.values(s.rust, RustTles.epochs(c.arena, dates), c.rows(n, slopes::get), out);
        c.compare("offsets at other dates", n, out, i -> {
            double[] all = Arrays.copyOf(new double[] {s.plain.get(i).getValue(dates.get(i))}, 6);
            System.arraycopy(row(s.moving.get(i).getValue(moving(dates.get(i), slopes.get(i)))), 0, all, 1, 5);
            return all;
        });
    }

    void speed() {
        int n = 20_000;
        for (boolean sampled : new boolean[] {false, true}) {
            AbsoluteDate end = middle.shiftedBy(86400);
            ClockModel java = new PolynomialClockModel(middle, "a", 1e-4, 1e-9, 1e-14);
            RustClock rust = RustClock.polynomial(middle, new double[N], IntStream.range(0, 15).mapToDouble(i -> i == 0 ? 1e-4 : i == 5 ? 1e-9 : i == 10 ? 1e-14 : 0).toArray());
            if (sampled) {
                List<ClockOffset> some = new ArrayList<>();
                for (int i = 0; i <= 288; i++) some.add(java.getOffset(middle.shiftedBy(300 * i)));
                java = new SampledClockModel(some, 4);
                rust = RustClock.sampled(new RustClock.Samples(some.size(), RustTles.epochs(c.arena, some.stream().map(ClockOffset::getDate).toList()), c.allocate(4L * some.size()),
                    c.rows(some.size(), i -> { double[] r = new double[15], o = three(some.get(i)); for (int k = 0; k < 3; k++) r[5 * k] = o[k]; return r; })), 4);
            }
            List<AbsoluteDate> dates = IntStream.range(0, n).mapToObj(i -> middle.shiftedBy(c.uniform(0, 86400))).toList();
            MemorySegment epochs = RustTles.epochs(c.arena, dates), out = c.allocate(3L * n);
            ClockModel model = java;
            RustClock clock = rust;
            EnvironmentCheck.speed(sampled ? "4 of 289 samples" : "quadratic clock", n, () -> {
                double sum = 0;
                for (AbsoluteDate d : dates) sum += model.getOffset(d).getBias();
                if (sum == 1) throw new IllegalStateException();
            }, () -> clock.offsets(n, epochs, MemorySegment.NULL, out, 1));
        }
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? 5 * Integer.parseInt(args[0]) : 6000;
        ClocksParity p = new ClocksParity();
        String[] names = {"constant clocks", "perfect clocks", "polynomial clocks", "sampled clocks", "sums of clocks", "differences of clocks", "aggregated clocks"};
        for (int kind = 0; kind < names.length; kind++) p.models(names[kind], kind, kind < 2 ? n / 20 : n);
        p.interpolation(n);
        p.values(n);
        try (RustClock none = RustClock.aggregated(Collections.singletonList(null), List.of(AbsoluteDate.PAST_INFINITY))) { p.c.expect("nothing in an aggregate without clocks", none.validity() == null); }
        if (args.length == 0) p.speed();
        System.out.println(p.c.failures == 0 ? "ALL BIT-IDENTICAL" : p.c.failures + " VALUES DIFFER");
        System.exit(p.c.failures == 0 ? 0 : 1);
    }
}
