package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.analysis.differentiation.*;
import org.orekit.errors.*;
import org.orekit.time.*;
import org.orekit.time.clocks.*;
import org.orekit.estimation.measurements.ObservableSatellite;
import org.orekit.utils.TimeSpanMap;
import org.orekit.utils.drivers.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares clock models whose terms are parameters with Orekit's {@code ClockModel}s: both make the same random models, some with parameters in common, and then change values, reference dates and selections. After each
 * change all parameters with their names, scales and limits must be the same, the first and last date, and at some dates the offset, the rate and the acceleration, also with derivatives by the parameters that are selected.
 */
public final class ClockParametersParity {
    private static final MethodHandle RUN = Native.bind("orekit_rs_clock_parameters", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final AbsoluteDate DATE = new AbsoluteDate(new AbsoluteDate(TimeOffset.ZERO), 7.6e8);
    /** How many can be selected on the Rust side. */
    private static final int SELECTED = 8;
    private static final List<String> NAMES = List.of("GRSM", "sat-0", "G01", "ω", "x-clock-bias", "");

    private final SplittableRandom r;
    private final ParametersParity.Kinds kinds;
    /** Around which date models are made, how long before and after it samples reach (s), and the exponent of ten by which each term is smaller than the one before. */
    AbsoluteDate around = DATE;
    double width = 400;
    int step = 3;
    /** Whether some models may refuse to give an offset, or its derivatives. */
    boolean gaps = true;
    /** What Rust reads, and what Orekit has made so far. */
    final List<long[]> code = new ArrayList<>();
    final List<ClockModel> made = new ArrayList<>();
    private final List<ParameterDriver> given = new ArrayList<>();
    private int samples;

    ClockParametersParity(SplittableRandom r, ParametersParity.Kinds kinds) { this.r = r; this.kinds = kinds; }

    void write(Object... parts) { code.add(RustEvents.code(parts)); }
    private double uniform(double a, double b) { return ForceParity.uniform(r, a, b); }

    static long[] run(List<long[]> code) {
        long[] all = code.stream().flatMapToLong(Arrays::stream).toArray();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocateFrom(JAVA_LONG, all);
            for (long room = 1 << 16; ; ) {
                MemorySegment out = arena.allocate(JAVA_LONG, room);
                long n = (long) RUN.invokeExact(in, (long) all.length, out, room);
                if (n < 0) return new long[] {n};
                if (n <= room) return out.asSlice(0, 8 * n).toArray(JAVA_LONG);
                room = n;
            }
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The value of a term: some are zero, which counts for the degree of a polynomial. */
    double term(int i) { return r.nextInt(5) == 0 ? r.nextInt(3) == 0 ? -0.0 : 0.0 : uniform(-1, 1) * Math.pow(10, -3 - step * Math.min(i, step > 3 ? 9 : 5)); }
    private double[] terms(int n) { return IntStream.range(0, n).mapToDouble(this::term).toArray(); }
    private AbsoluteDate date() { return around.shiftedBy(uniform(-1.25, 1.25) * width); }

    /** Parameters for polynomials, which come first. Some of the names do not fit. */
    private void give() {
        int n = r.nextInt(8);
        String name = ParametersParity.pick(r, NAMES);
        write(n);
        for (int i = 0; i < n; i++) {
            String suffix = switch (i) { case 0 -> "-clock-bias"; case 1 -> "-clock-drift"; case 2 -> "-clock-acceleration"; default -> "-clock-term-" + i; };
            double value = term(i);
            AbsoluteDate date = r.nextInt(8) == 0 ? null : date();
            var d = new ParameterDriver(r.nextInt(30) == 0 ? ParametersParity.pick(r, List.of(name, "", "-clock-drift", name + "-clock-term-2")) : name + suffix, 0, 1, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, TimeInterval.UNLIMITED);
            d.setValue(value);
            d.setReferenceDate(date);
            write(d.getName(), value, date != null);
            if (date != null) write(date);
            given.add(d);
        }
    }

    private ClockModel keep(ClockModel model) { made.add(model); return model; }

    private ClockModel model(int kind, int depth) {
        switch (kind) {
            case 0 -> { double x = term(0); write(0, x); kinds.count("constant"); return keep(new ConstantClockModel(x)); }
            case 1 -> {
                int n = r.nextInt(12) == 0 && gaps ? 0 : r.nextInt(1, 8);
                AbsoluteDate date = r.nextInt(12) == 0 && (gaps || n == 1) || n == 1 && r.nextBoolean() ? null : date();
                String name = ParametersParity.pick(r, NAMES);
                double[] terms = terms(n);
                write(1, date != null);
                if (date != null) write(date);
                write(name, n, terms);
                kinds.count(n == 0 ? "no terms" : n > 3 ? "more than three terms" : "polynomial");
                return keep(new PolynomialClockModel(date, name, terms));
            }
            case 2 -> {
                String name = ParametersParity.pick(r, NAMES);
                write(2, name);
                kinds.count("of a satellite");
                return keep(new ObservableSatellite(0, name).getClockModel());
            }
            case 3 -> {
                int n = r.nextInt(given.size() + 1);
                write(3, IntStream.range(0, n).boxed().toList());
                kinds.count("of given parameters");
                return keep(new PolynomialClockModel(new ArrayList<>(given.subList(0, n))));
            }
            case 4 -> {
                int points = r.nextInt(1, 5), n = points + r.nextInt(6);
                // in the order of the dates, so that both sides have the same first one
                double[] at = r.doubles(n, -width, width).sorted().toArray();
                if (!gaps) { at[0] = -width; if (n > 1) at[n - 1] = width; }
                List<ClockOffset> all = Arrays.stream(at).mapToObj(t -> new ClockOffset(around.shiftedBy(t), term(0), term(1), term(2))).toList();
                write(4, points, n);
                for (ClockOffset o : all) write(o.getDate(), o.getBias(), o.getRate(), o.getAcceleration());
                kinds.count("samples");
                samples++;
                return keep(new SampledClockModel(all, points));
            }
            case 5 -> {
                int n = r.nextInt(1, 6), sure = r.nextInt(n);
                List<ClockModel> spans = new ArrayList<>();
                write(5, n);
                AbsoluteDate start = AbsoluteDate.PAST_INFINITY, next = around.shiftedBy(uniform(-1, 0) * width);
                TimeSpanMap<ClockModel> map = null;
                for (int i = 0; i < n; i++) {
                    boolean there = i == sure || !gaps || r.nextInt(5) > 0;
                    write(start, there);
                    ClockModel m = there ? any(depth + 1) : null;
                    if (map == null) map = new TimeSpanMap<>(m); else map.addValidAfter(m, start, false);
                    start = next;
                    next = next.shiftedBy(uniform(0.01, 0.75 * width));
                }
                kinds.count("one after the other");
                return keep(new AggregatedClockModel(map));
            }
            case 6, 7 -> {
                write(kind);
                ClockModel a = any(depth + 1), b = any(depth + 1);
                kinds.count(kind == 6 ? "sum" : "difference");
                return keep(kind == 6 ? new ClocksSum(a, b) : new ClocksDifference(a, b));
            }
            default -> {
                if (made.isEmpty()) return any(depth);
                int k = r.nextInt(made.size());
                write(8, k);
                kinds.count("parameters in common");
                return made.get(k);
            }
        }
    }

    ClockModel any(int depth) {
        // samples, sums and the others less often in the depth
        int kind = r.nextInt(10) == 0 ? 8 : r.nextInt(depth > 2 ? 5 : 8);
        return kind == 3 && given.isEmpty() ? model(1, depth) : model(kind, depth);
    }

    private static boolean holds(ClockModel m, java.util.function.Predicate<ClockModel> what) {
        return what.test(m) || switch (m) {
            case AggregatedClockModel a -> { boolean[] any = {false}; a.getModels().forEach(x -> any[0] |= holds(x, what)); yield any[0]; }
            case AbstractCombinedClocksPair p -> holds(p.getClock1(), what) || holds(p.getClock2(), what);
            default -> false;
        };
    }

    /** Everything about a clock now. */
    private void tell(ParametersParity.Out out, ClockModel clock) {
        List<ParameterDriver> all = clock.getParametersDrivers();
        int[] terms = {0, 1, 2, 3, 5};
        write(terms.length, Arrays.stream(terms).asLongStream().toArray());
        for (int t : terms) {
            int place = -1;
            try { ParameterDriver d = clock.getParameterDriverTerm(t); place = IntStream.range(0, all.size()).filter(k -> all.get(k) == d).findFirst().orElseThrow(); } catch (UnsupportedParameterException e) { }
            kinds.count(t > 2 ? "later term by its number" : place < 0 ? "no single term" : "term by its number");
            out.add(place);
        }
        out.add(all.size());
        for (ParameterDriver d : all) out.add(d);
        AbsoluteDate[] v = null;
        try { v = new AbsoluteDate[] {clock.getValidityStart(), clock.getValidityEnd()}; } catch (NoSuchElementException e) { kinds.count("no first and last date"); }
        out.add(v != null);
        if (v != null) out.add(v[0], v[1]);
        Map<String, Integer> indices = new LinkedHashMap<>();
        for (ParameterDriver d : all) if (d.isSelected()) indices.putIfAbsent(d.getName(), indices.size());
        kinds.count("same name twice", all.stream().filter(ParameterDriver::isSelected).count() > indices.size());
        int dates = 6;
        write(dates);
        for (int i = 0; i < dates; i++) {
            AbsoluteDate at = v != null && v[r.nextInt(2)] instanceof AbsoluteDate edge && edge.isFinite() && r.nextInt(3) == 0 ? edge.shiftedBy(new TimeOffset(0, r.nextInt(-1, 2))) : date();
            write(at);
            double[] plain = null, moving = null;
            try { ClockOffset o = clock.getOffset(at); plain = new double[] {o.getBias(), o.getRate(), o.getAcceleration()}; } catch (OrekitException e) { }
            out.add(plain != null);
            if (plain != null) for (double x : plain) out.add(x);
            if (indices.isEmpty()) kinds.count("nothing selected");
            try {
                // one more, as Hipparchus needs one at least
                int n = indices.size() + 1;
                var o = clock.toGradient(n, indices).getOffset(new FieldAbsoluteDate<>(GradientField.getField(n), at));
                moving = Stream.of(o.getBias(), o.getRate(), o.getAcceleration()).flatMapToDouble(g -> DoubleStream.concat(DoubleStream.of(g.getValue()), Arrays.stream(g.getGradient()).limit(n - 1))).toArray();
            } catch (OrekitException | org.hipparchus.exception.MathRuntimeException | NullPointerException e) { kinds.count("one term without a date", e instanceof NullPointerException); }
            out.add(moving != null);
            if (moving != null) for (double x : moving) out.add(x);
            kinds.count(plain == null ? "no offset" : moving == null ? "only without derivatives" : "offsets");
        }
    }

    /** One model and the changes of its parameters. */
    private long[] one() {
        ParametersParity.Out out = new ParametersParity.Out();
        give();
        ClockModel clock;
        int from = code.size();
        try { clock = any(0); } catch (OrekitException e) {
            // only what makes a model by itself can be told apart; elsewhere the script makes no sense
            if (!List.of(1L, 3L).contains(code.get(from)[0])) return null;
            Object[] parts = e.getParts();
            boolean reference = e.getSpecifier() == OrekitMessages.NO_REFERENCE_DATE_FOR_PARAMETER;
            if (!reference && e.getSpecifier() != OrekitMessages.UNSUPPORTED_PARAMETER_NAME) throw e;
            kinds.count(reference ? "refused without a date" : "refused by its names");
            return reference ? out.add(1, parts[0]).take() : out.add(2, parts[0], parts[1]).take();
        }
        List<ParameterDriver> all = clock.getParametersDrivers();
        out.add(0);
        tell(out, clock);
        ParameterDriversList list = null;
        for (int k = 0; k < 8 && !all.isEmpty(); k++) {
            int what = r.nextInt(12) == 0 && list == null ? 4 : r.nextInt(6) == 0 ? 3 : r.nextInt(3), place = r.nextInt(all.size());
            ParameterDriver d = all.get(place);
            write(what);
            if (what != 4) write(place);
            switch (what) {
                case 0 -> { double x = term(r.nextInt(3)); write(x); d.setValue(x); }
                case 1 -> {
                    boolean on = !d.isSelected() && all.stream().filter(ParameterDriver::isSelected).map(ParameterDriver::getName).distinct().count() < SELECTED;
                    write(on);
                    d.setSelected(on);
                }
                case 2 -> { AbsoluteDate date = r.nextInt(6) == 0 ? null : date(); write(date != null); if (date != null) write(date); d.setReferenceDate(date); }
                case 3 -> { AbsoluteDate a = date(), b = a.shiftedBy(uniform(0, 1000)); write(a, b); d.setValidity(TimeInterval.of(a, b)); }
                default -> { list = new ParameterDriversList(); for (ParameterDriver x : all) list.add(x); kinds.count("joined by names"); }
            }
            tell(out, clock);
        }
        kinds.count("samples among others", samples > 0 && !(clock instanceof SampledClockModel) && holds(clock, m -> m instanceof SampledClockModel));
        return out.take();
    }

    /** The number of cases. */
    public static void main(String[] args) {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 20000, bad = 0, unused = 0;
        ParametersParity.few = cases < 2000;
        SplittableRandom r = Seeds.random(130);
        var kinds = new ParametersParity.Kinds("constant", "polynomial", "no terms", "more than three terms", "one term without a date", "of a satellite", "of given parameters", "samples", "samples among others", "one after the other", "sum", "difference",
            "parameters in common", "term by its number", "no single term", "later term by its number", "no first and last date", "same name twice", "nothing selected", "no offset", "only without derivatives", "offsets", "refused without a date",
            "refused by its names", "joined by names");
        long values = 0;
        for (int i = 0; i < cases; i++) {
            var c = new ClockParametersParity(r.split(), kinds);
            long[] want = c.one();
            if (want == null) { unused++; continue; }
            values += want.length;
            bad += ParametersParity.differ("clocks", want, run(c.code), bad);
        }
        ParametersParity.report("clock models with parameters", bad, cases - unused, values, kinds);
        System.out.printf("     %,d more models have a part that Orekit refuses%n", unused);
        System.out.println(ParametersParity.failures == 0 ? "ALL BIT-IDENTICAL" : ParametersParity.failures + " FAILED");
        System.exit(ParametersParity.failures == 0 ? 0 : 1);
    }
}
