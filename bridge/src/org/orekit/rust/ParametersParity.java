package org.orekit.rust;

import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.*;
import org.orekit.errors.*;
import org.orekit.rust.RustParameters.Script;
import org.orekit.time.*;
import org.orekit.utils.drivers.*;

/**
 * Compares parameters with Orekit's {@code ParameterDriver}s: both do the same random things, and after each of them all names, numbers, limits, selections and dates must be the same, and the errors. Kinds of cases are
 * counted, and each must occur.
 */
public final class ParametersParity {
    static int failures;
    /** Whether some kinds of cases may be missing. */
    static boolean few;
    private static final AbsoluteDate DATE = new AbsoluteDate(new AbsoluteDate(TimeOffset.ZERO), 7.6e8);

    /** What Orekit has, in the words of the Rust side. */
    static final class Out {
        private LongStream.Builder words = LongStream.builder();
        Out add(Object... parts) {
            for (Object p : parts) switch (p) {
                case Double x -> words.add(Double.doubleToLongBits(x));
                case String s -> {
                    byte[] b = s.getBytes(StandardCharsets.UTF_8);
                    words.add(b.length);
                    ByteBuffer eights = ByteBuffer.wrap(Arrays.copyOf(b, (b.length + 7) / 8 * 8)).order(ByteOrder.LITTLE_ENDIAN);
                    while (eights.hasRemaining()) words.add(eights.getLong());
                }
                case ParameterDriver d -> {
                    add(d.getName(), d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue(), d.getValue(), d.getNormalizedValue(), d.isSelected(),
                        d.getValidity().getStartDate(), d.getValidity().getEndDate(), d.getReferenceDate() != null);
                    if (d.getReferenceDate() != null) add(d.getReferenceDate());
                }
                default -> { for (long x : RustEvents.code(p)) words.add(x); }
            }
            return this;
        }
        long[] take() { long[] all = words.build().toArray(); words = LongStream.builder(); return all; }
    }

    interface Action { void run(); }

    /** Counts how often each kind of case occurs. */
    static final class Kinds {
        private final Map<String, Integer> seen = new TreeMap<>();
        Kinds(String... all) { for (String k : all) seen.put(k, 0); }
        void count(String kind) { seen.merge(kind, 1, Integer::sum); }
        void count(String kind, boolean yes) { if (yes) count(kind); }
        void add(Kinds others) { others.seen.forEach((kind, n) -> seen.merge(kind, n, Integer::sum)); }
        /** Whether there is a case of each kind. The usual numbers must have them; with others a rare one may be missing, and this is only said. */
        boolean all() {
            List<String> missing = seen.entrySet().stream().filter(e -> e.getValue() == 0).map(Map.Entry::getKey).toList();
            if (Seeds.OTHER && !missing.isEmpty()) System.out.println("     with these numbers there is no case of: " + String.join(", ", missing));
            return Seeds.OTHER || missing.isEmpty();
        }
        @Override public String toString() { return seen.entrySet().stream().map(e -> "%s %,d".formatted(e.getKey(), e.getValue())).collect(Collectors.joining(", ")); }
    }

    /** Does something with Orekit, and writes 0 or the number of the error, with its dates. */
    static boolean attempt(Out out, Kinds kinds, Action action) {
        try { action.run(); } catch (OrekitException e) {
            Localizable why = e.getSpecifier();
            Object[] parts = e.getParts();
            int number = why == OrekitMessages.TOO_SMALL_SCALE_FOR_PARAMETER ? 1 : why == LocalizedCoreFormats.NUMBER_TOO_LARGE ? 2 : why == LocalizedCoreFormats.NUMBER_TOO_SMALL ? 3
                : why == OrekitMessages.NO_REFERENCE_VALUES_SET ? 4 : why == OrekitMessages.MISSING_REFERENCE_VALUE ? 5 : why == OrekitMessages.NON_CHRONOLOGICALLY_SORTED_ENTRIES ? 6
                : why == OrekitMessages.OUT_OF_RANGE_DATE ? 7 : e instanceof UnsupportedParameterException ? 8 : why == OrekitMessages.NO_CACHED_ENTRIES ? 9 : -1;
            if (number < 0) throw e;
            out.add(number);
            if (number == 5) out.add(parts[0], parts[1]);
            if (number == 7) out.add(parts[1], parts[2]);
            kinds.count("error " + number);
            return false;
        }
        out.add(0);
        return true;
    }

    static void report(String name, long bad, long cases, long values, Kinds kinds) {
        boolean good = bad == 0 && (few || kinds.all());
        if (!good) failures++;
        System.out.printf("%s %s: %,d of %,d cases differ, %,d values; %s%n", good ? "PASS" : "FAIL", name, bad, cases, values, kinds);
    }

    /** One if the two sides differ, and then says where the first time. */
    static int differ(String name, long[] want, long[] got, int before) {
        int at = Arrays.mismatch(want, got);
        if (at < 0) return 0;
        if (before == 0) System.out.printf("  %s: value %d of %d and %d is %s, not %s%n", name, at, want.length, got.length, at < got.length ? Long.toHexString(got[at]) : "missing",
            at < want.length ? Long.toHexString(want[at]) : "missing");
        return 1;
    }

    static <T> T pick(SplittableRandom r, List<T> all) { return all.get(r.nextInt(all.size())); }

    private static final List<Double> SPECIAL = List.of(Double.NaN, 0.0, -0.0, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.MAX_VALUE, Double.MIN_VALUE);
    static double number(SplittableRandom r) { return r.nextInt(8) == 0 ? pick(r, SPECIAL) : r.nextInt(4) == 0 ? r.nextInt(-4, 5) : ForceParity.uniform(r, -10, 10); }
    static double scale(SplittableRandom r, boolean small) {
        return small ? pick(r, List.of(0.0, -0.0, Double.MIN_NORMAL, -Double.MIN_NORMAL, Double.MIN_VALUE, 1e-310)) : r.nextInt(8) == 0 ? pick(r, List.of(Double.NaN, Math.nextUp(Double.MIN_NORMAL), -2.0, Double.POSITIVE_INFINITY))
            : Math.scalb(1.0, r.nextInt(-30, 10));
    }
    static double[] limits(SplittableRandom r) {
        return switch (r.nextInt(6)) {
            case 0 -> new double[] {Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY};
            case 1 -> new double[] {0, Double.POSITIVE_INFINITY};
            // not in order, or not numbers
            case 2 -> r.nextInt(4) == 0 ? new double[] {number(r), number(r)} : new double[] {Double.NEGATIVE_INFINITY, 0};
            default -> { double a = ForceParity.uniform(r, -10, 6); yield new double[] {a, a + ForceParity.uniform(r, 0, 12)}; }
        };
    }

    record Made(String name, double reference, double scale, double[] limits) {
        ParameterDriver java() { return new ParameterDriver(name, reference, scale, limits[0], limits[1], TimeInterval.UNLIMITED); }
        void write(Script s) { s.add(name, reference, scale, limits[0], limits[1]); }
    }

    /** The parameter by itself. */
    static void alone(int cases) {
        SplittableRandom r = Seeds.random(41);
        Kinds kinds = new Kinds("error 1", "error 2", "error 3", "clamped", "moved by a limit", "not a number", "reference outside the limits");
        int bad = 0;
        long values = 0;
        for (int i = 0; i < cases; i++) {
            Script s = new Script().add(0);
            Out out = new Out();
            Made made = new Made(pick(r, NAMES), number(r), scale(r, r.nextInt(20) == 0), limits(r));
            made.write(s);
            ParameterDriver[] d = new ParameterDriver[1];
            if (attempt(out, kinds, () -> d[0] = made.java())) {
                out.add(d[0]);
                kinds.count("reference outside the limits", made.reference < made.limits[0] || made.reference > made.limits[1]);
                for (int k = 0; k < 12; k++) {
                    int what = r.nextInt(6);
                    double x = what == 4 ? scale(r, r.nextInt(4) == 0) : number(r), before = d[0].getValue();
                    s.add(what, x);
                    boolean done = attempt(out, kinds, () -> {
                        switch (what) {
                            case 0 -> d[0].setValue(x);
                            case 1 -> d[0].setNormalizedValue(x);
                            case 2 -> d[0].setMinValue(x);
                            case 3 -> d[0].setMaxValue(x);
                            case 4 -> d[0].setScale(x);
                            default -> d[0].setReferenceValue(x);
                        }
                    });
                    out.add(d[0]);
                    kinds.count("clamped", what == 0 && x != d[0].getValue() && !Double.isNaN(d[0].getValue()));
                    kinds.count("moved by a limit", done && (what == 2 || what == 3) && before != d[0].getValue() && !Double.isNaN(before));
                    kinds.count("not a number", Double.isNaN(d[0].getValue()));
                }
            }
            long[] want = out.take();
            values += want.length;
            bad += differ("one parameter", want, RustParameters.run(s), bad);
        }
        report("one parameter", bad, cases, values, kinds);
    }

    /** Dates as parameters. */
    static void dates(int cases) {
        SplittableRandom r = Seeds.random(42);
        Kinds kinds = new Kinds("start", "end");
        int bad = 0;
        long values = 0;
        for (int i = 0; i < cases; i++) {
            AbsoluteDate base = DATE.shiftedBy(ForceParity.uniform(r, -1e6, 1e6));
            boolean start = r.nextBoolean();
            DateDriver d = new DateDriver(base, pick(r, NAMES), start);
            Script s = new Script().add(1, base, d.getName(), start);
            Out out = new Out().add(d, d.isStart());
            for (int k = 0; k < 10; k++) {
                double x = number(r) * (r.nextBoolean() ? 1 : 1e4);
                s.add(x);
                d.setValue(x);
                out.add(d.getValue(), d.getDate());
            }
            kinds.count(start ? "start" : "end");
            long[] want = out.take();
            values += want.length;
            bad += differ("dates", want, RustParameters.run(s), bad);
        }
        report("dates", bad, cases, values, kinds);
    }

    /** Among them two that UTF-8 and UTF-16 sort differently. */
    static final List<String> NAMES = List.of("drag coefficient", "global drag factor", "span-drag coefficient-0", "ω", "Ω", "\uFF5E", "\uD835\uDEFC", "");

    /** All parameters that were given, and then those of the lists. */
    static long[] dump(Out out, List<ParameterDriver> given, List<ParameterDriversList> lists, Kinds kinds) {
        for (ParameterDriver g : given) out.add(g);
        for (ParameterDriversList list : lists) {
            out.add(list.getNbParams());
            for (var g : list.getDrivers()) {
                out.add(g, g.getRawDrivers().size());
                for (ParameterDriver one : g.getRawDrivers()) out.add(IntStream.range(0, given.size()).filter(j -> given.get(j) == one).findFirst().orElse(-1));
                kinds.count("members with different values", g.getRawDrivers().stream().anyMatch(one -> one.getValue() != g.getValue()));
            }
        }
        return out.take();
    }

    /** Parameters of the same name in several lists. */
    static void joined(int cases) {
        SplittableRandom r = Seeds.random(43);
        Kinds kinds = new Kinds("error 1", "error 2", "error 3", "refused because of another parameter", "joined", "groups made one", "group in two lists", "in a list already", "renamed to a name in the list", "found", "not found",
            "members with different values", "selected by another");
        int bad = 0, stopped = 0;
        long values = 0;
        for (int i = 0; i < cases; i++) {
            int n = r.nextInt(2, 9), m = r.nextInt(1, 4), names = r.nextInt(2, NAMES.size() + 1);
            Script s = new Script().add(2, n);
            List<ParameterDriver> given = new ArrayList<>();
            for (int k = 0; k < n; k++) {
                Made made = new Made(NAMES.get(r.nextInt(names)), number(r), scale(r, false), limits(r));
                made.write(s);
                given.add(made.java());
            }
            s.add(m);
            List<ParameterDriversList> lists = Stream.generate(ParameterDriversList::new).limit(m).toList();
            Out out = new Out();
            List<long[]> want = new ArrayList<>();
            long[] before = null, start = dump(out, given, lists, kinds);
            for (int k = 0; k < 40; k++) {
                // most of the first things are additions
                int what = k < 12 && r.nextInt(3) > 0 || r.nextInt(4) == 0 ? 10 : r.nextInt(14), l = r.nextInt(m), size = lists.get(l).getNbParams();
                boolean raw = size == 0 || r.nextInt(3) > 0;
                int place = r.nextInt(raw ? n : size);
                ParameterDriver d = raw ? given.get(place) : lists.get(l).getDrivers().get(place);
                s.add(what, raw ? -1 : l, place);
                double x = what == 4 ? scale(r, r.nextInt(8) == 0) : number(r);
                boolean yes = r.nextBoolean();
                String name = pick(r, NAMES);
                AbsoluteDate from = DATE.shiftedBy(r.nextInt(100)), to = from.shiftedBy(r.nextInt(100));
                ParameterDriversList target = lists.get(r.nextInt(m));
                int t = lists.indexOf(target);
                switch (what) {
                    case 0, 1, 2, 3, 4, 5 -> s.add(x);
                    case 6 -> s.add(yes);
                    case 7 -> { s.add(yes); if (yes) s.add(from); }
                    case 8 -> { s.add(name); kinds.count("renamed to a name in the list", target.findByName(name) != null && !raw); }
                    case 9 -> s.add(from, to);
                    case 10 -> {
                        s.add(t);
                        var here = target.findByName(d.getName());
                        var bound = lists.stream().flatMap(a -> a.getDrivers().stream()).filter(g -> g == d || g.getRawDrivers().contains(d)).findFirst().orElse(null);
                        kinds.count("joined", here != null && bound == null);
                        kinds.count("groups made one", here != null && bound != null && here != bound);
                        kinds.count("in a list already", here != null && here == bound);
                        kinds.count("group in two lists", here == null && bound != null);
                        kinds.count("selected by another", here != null && bound == null && here.isSelected() && !d.isSelected());
                    }
                    case 11 -> s.add(t);
                    case 12 -> s.add(t, yes);
                    default -> { s.add(t, name); kinds.count(target.findByName(name) == null ? "not found" : "found"); }
                }
                long[] same = before;
                boolean own = what == 2 && x > d.getMaxValue() || what == 3 && x < d.getMinValue();
                boolean done = attempt(out, kinds, () -> {
                    switch (what) {
                        case 0 -> d.setValue(x);
                        case 1 -> d.setNormalizedValue(x);
                        case 2 -> d.setMinValue(x);
                        case 3 -> d.setMaxValue(x);
                        case 4 -> d.setScale(x);
                        case 5 -> d.setReferenceValue(x);
                        case 6 -> d.setSelected(yes);
                        case 7 -> d.setReferenceDate(yes ? from : null);
                        case 8 -> d.setName(name);
                        case 9 -> d.setValidity(TimeInterval.of(from, to));
                        case 10 -> target.add(d);
                        case 11 -> target.sort();
                        case 12 -> target.filter(yes);
                        default -> { }
                    }
                });
                if (what == 13) out.add(target.getDrivers().indexOf(target.findByName(name)));
                want.add(out.take());
                before = dump(out, given, lists, kinds);
                if (!done && !own && (what == 2 || what == 3)) {
                    // Orekit has changed some of them before the error, and no longer passes on changes (F376); here nothing changes
                    kinds.count("refused because of another parameter");
                    want.add(same == null ? start : same);
                    stopped++;
                    break;
                }
                want.add(before);
            }
            long[] all = want.stream().flatMapToLong(Arrays::stream).toArray();
            values += all.length;
            bad += differ("lists", all, RustParameters.run(s), bad);
        }
        report("lists", bad, cases, values, kinds);
        System.out.printf("     %,d cases end at an error after which Orekit's parameters are no longer joined%n", stopped);
    }

    /** Parameters that hold one after the other. */
    static void sequences(int cases) {
        SplittableRandom r = Seeds.random(44);
        Kinds kinds = new Kinds("error 1", "error 4", "error 5", "error 6", "error 7", "error 8", "error 9", "one value", "several values", "with a default value", "no parameter at a date", "date of a change",
            "number of another parameter");
        int bad = 0;
        long values = 0;
        for (int i = 0; i < cases; i++) {
            String name = pick(r, NAMES);
            double scale = scale(r, r.nextInt(30) == 0);
            double[] limits = limits(r);
            Double usual = r.nextInt(3) == 0 ? (Double) number(r) : null;
            var builder = new ParameterDriversSequenceBuilder(name, scale, limits[0], limits[1], usual);
            Script s = new Script().add(3, name, scale, limits[0], limits[1], usual != null);
            if (usual != null) s.add(usual);
            kinds.count("with a default value", usual != null);
            // most of the values follow each other, others are anywhere
            boolean chained = r.nextInt(3) > 0;
            int n = r.nextInt(7), at = r.nextInt(4);
            List<AbsoluteDate> borders = new ArrayList<>(List.of(AbsoluteDate.PAST_INFINITY, AbsoluteDate.FUTURE_INFINITY));
            s.add(n);
            for (int k = 0; k < n; k++) {
                int a = chained ? at : r.nextInt(16), b = chained ? at + r.nextInt(1, 4) : r.nextInt(20) == 0 ? r.nextInt(16) : a + r.nextInt(10);
                at = b;
                AbsoluteDate from = r.nextInt(chained && k > 0 ? 40 : 10) == 0 ? pick(r, borders.subList(0, r.nextInt(10) == 0 ? 2 : 1)) : DATE.shiftedBy(10 * a);
                AbsoluteDate to = r.nextInt(chained && k < n - 1 ? 40 : 10) == 0 ? pick(r, borders.subList(r.nextInt(10) == 0 ? 0 : 1, 2)) : DATE.shiftedBy(10 * b);
                Double value = r.nextInt(20) == 0 ? null : (Double) number(r);
                builder.addReferenceValue(value, from, to);
                s.add(value != null);
                if (value != null) s.add(value);
                s.add(from, to);
                borders.add(from);
                borders.add(to);
            }
            Out out = new Out();
            ParameterDriversSequence[] made = new ParameterDriversSequence[1];
            if (attempt(out, kinds, () -> made[0] = builder.build())) {
                List<ParameterDriver> all = made[0].getParametersDrivers();
                kinds.count(all.size() == 1 ? "one value" : "several values");
                out.add(all.size());
                for (ParameterDriver d : all) out.add(d);
                s.add(20);
                for (int k = 0; k < 20; k++) {
                    AbsoluteDate border = pick(r, borders), date = switch (r.nextInt(4)) {
                        case 0 -> border;
                        case 1 -> border.isInfinite() ? border : border.shiftedBy(new TimeOffset(0, r.nextBoolean() ? 1L : -1L));
                        default -> DATE.shiftedBy(ForceParity.uniform(r, -20, 200));
                    };
                    kinds.count("date of a change", date == border && !border.isInfinite());
                    s.add(date);
                    ParameterDriver active = made[0].getActiveDriver(date);
                    int place = all.indexOf(active);
                    out.add(place);
                    kinds.count("no parameter at a date", active == null);
                    int[] index = {-1};
                    if (attempt(out, kinds, () -> index[0] = made[0].getActiveDriverIndex(date))) out.add(index[0]);
                    kinds.count("number of another parameter", index[0] >= 0 && index[0] != place);
                }
                for (String wanted : List.of(name, "span-" + name + "-1", "-0", "span", "x")) {
                    s.add(wanted);
                    for (boolean part : new boolean[] {false, true}) {
                        ParameterDriver[] found = new ParameterDriver[1];
                        if (attempt(out, kinds, () -> found[0] = part ? made[0].getParameterDriverWithSubstring(wanted) : made[0].getParameterDriver(wanted))) out.add(all.indexOf(found[0]));
                    }
                }
            }
            long[] want = out.take();
            values += want.length;
            bad += differ("sequences", want, RustParameters.run(s), bad);
        }
        report("sequences", bad, cases, values, kinds);
    }

    /** The number of cases, of which 200 is the usual one, and the parts to run. */
    public static void main(String[] args) throws Exception {
        int n = args.length > 0 && args[0].matches("\\d+") ? Integer.parseInt(args[0]) : 200;
        Set<String> parts = Arrays.stream(args).filter(a -> !a.matches("\\d+")).collect(Collectors.toSet());
        Map<String, Runnable> all = new LinkedHashMap<>();
        all.put("alone", () -> alone(100 * n));
        all.put("dates", () -> dates(25 * n));
        all.put("joined", () -> joined(40 * n));
        all.put("sequences", () -> sequences(200 * n));
        few = n < 200;
        all.forEach((name, part) -> { if (parts.isEmpty() || parts.contains(name)) part.run(); });
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " FAILED");
        System.exit(failures == 0 ? 0 : 1);
    }
}
