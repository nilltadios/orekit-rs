package org.orekit.rust;

import java.util.*;
import java.util.function.Consumer;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.orekit.rust.ParametersParity.*;
import org.orekit.rust.RustParameters.Script;
import org.orekit.time.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ParametersParity.*;

/**
 * Compares parameters whose values have derivatives with Orekit's {@code FieldParameterDriver}s, their lists and their sequences, as {@link ParametersParity} does for plain ones. Argument: cases for each kind of number, of
 * which 40 is the usual one.
 */
public final class FieldParametersParity<T extends CalculusFieldElement<T>> {
    private static final AbsoluteDate DATE = new AbsoluteDate(new AbsoluteDate(TimeOffset.ZERO), 7.6e8);

    private final FieldKind<T> kind;
    private final SplittableRandom r;
    private final Out out = new Out();

    private FieldParametersParity(FieldKind<T> kind, SplittableRandom r) { this.kind = kind; this.r = r; }

    /** Its value and all of its derivatives. */
    private double[] parts(T x) { double[] all = new double[kind.size]; kind.write(x, all, 0); return all; }
    private void put(T x) { for (double d : parts(x)) out.add(d); }
    private void put(FieldParameterDriver<T> d) {
        out.add(d.getName());
        put(d.getReferenceValue());
        out.add(d.getScale(), d.getMinValue(), d.getMaxValue());
        put(d.getValue());
        put(d.getNormalizedValue());
        out.add(d.isSelected(), d.getValidity().getStartDate(), d.getValidity().getEndDate(), d.getReferenceDate() != null);
        if (d.getReferenceDate() != null) put(d.getReferenceDate().durationFrom(DATE));
    }

    /** A number whose value is often special, and now and then one of its derivatives too. */
    private T any(Script s) {
        double[] x = new double[kind.size];
        for (int i = 0; i < x.length; i++) { x[i] = i == 0 || r.nextInt(10) == 0 ? number(r) : r.nextInt(4) == 0 ? 0 : r.nextDouble(-2, 2); s.add(x[i]); }
        return kind.read(x, 0);
    }
    private FieldParameterDriver<T> driver(Script s, String name, double scale) {
        s.add(name);
        T reference = any(s);
        double[] limits = limits(r);
        // now and then the reference is a limit itself
        if (r.nextInt(5) == 0) { int k = r.nextInt(2); limits[k] = reference.getReal(); }
        s.add(scale, limits[0], limits[1]);
        return new FieldParameterDriver<>(name, reference, scale, limits[0], limits[1], TimeInterval.UNLIMITED);
    }

    /** Parameters of the same name in several lists, and what is done with them; one alone if there is no list. */
    private long[] joined(Script s, Kinds kinds) {
        int n = r.nextInt(2, 7), m = r.nextInt(1, 4), names = r.nextInt(2, NAMES.size() + 1);
        s.add(2, n);
        List<FieldParameterDriver<T>> given = new ArrayList<>();
        for (int k = 0; k < n; k++) given.add(driver(s, NAMES.get(r.nextInt(names)), scale(r, false)));
        s.add(m);
        List<FieldParameterDriversList<T>> lists = Stream.generate(FieldParameterDriversList<T>::new).limit(m).toList();
        List<long[]> want = new ArrayList<>();
        long[] before = null, start = dump(given, lists);
        for (int k = 0; k < 30; k++) {
            int what = k < 10 && r.nextInt(3) > 0 || r.nextInt(4) == 0 ? 10 : r.nextInt(14), l = r.nextInt(m), size = lists.get(l).getNbParams();
            boolean raw = size == 0 || r.nextInt(3) > 0, yes = r.nextBoolean();
            int place = r.nextInt(raw ? n : size), t = r.nextInt(m);
            FieldParameterDriver<T> d = raw ? given.get(place) : lists.get(l).getDrivers().get(place);
            FieldParameterDriversList<T> target = lists.get(t);
            s.add(what, raw ? -1 : l, place);
            Consumer<Kinds> then = x -> { };
            double limit = what == 2 || what == 3 ? number(r) : 0;
            Action action = switch (what) {
                case 0 -> { T x = limit(s, d); then = q -> { q.count("clamped", !Double.isNaN(x.getReal()) && x.getReal() != d.getValue().getReal()); q.count("at a limit", x.getReal() == d.getMinValue() || x.getReal() == d.getMaxValue()); }; yield () -> d.setValue(x); }
                case 1 -> { T x = any(s); yield () -> d.setNormalizedValue(x); }
                case 2 -> { s.add(limit); yield () -> d.setMinValue(limit); }
                case 3 -> { s.add(limit); yield () -> d.setMaxValue(limit); }
                case 4 -> { double x = scale(r, r.nextInt(8) == 0); s.add(x); yield () -> d.setScale(x); }
                case 5 -> { T x = any(s); yield () -> d.setReferenceValue(x); }
                case 6 -> { s.add(yes); yield () -> d.setSelected(yes); }
                case 7 -> {
                    s.add(yes);
                    if (!yes) yield () -> d.setReferenceDate(null);
                    AbsoluteDate at = DATE.shiftedBy(r.nextInt(100));
                    s.add(at);
                    T shift = finite(s);
                    yield () -> d.setReferenceDate(new FieldAbsoluteDate<>(kind.field, at).shiftedBy(shift));
                }
                case 8 -> { String name = pick(r, NAMES); s.add(name); yield () -> d.setName(name); }
                case 9 -> { AbsoluteDate from = DATE.shiftedBy(r.nextInt(100)), to = from.shiftedBy(r.nextInt(100)); s.add(from, to); yield () -> d.setValidity(TimeInterval.of(from, to)); }
                case 10 -> {
                    s.add(t);
                    var here = target.findByName(d.getName());
                    var bound = lists.stream().flatMap(a -> a.getDrivers().stream()).filter(g -> g == d || g.getRawDrivers().contains(d)).findFirst().orElse(null);
                    kinds.count("joined", here != null && bound == null);
                    kinds.count("groups made one", here != null && bound != null && here != bound);
                    kinds.count("group in two lists", here == null && bound != null);
                    yield () -> target.add(d);
                }
                case 11 -> { s.add(t); yield target::sort; }
                case 12 -> { s.add(t, yes); yield () -> target.filter(yes); }
                default -> { String name = pick(r, NAMES); s.add(t, name); then = q -> out.add(target.getDrivers().indexOf(target.findByName(name))); yield () -> { }; }
            };
            long[] same = before;
            boolean own = what == 2 && limit > d.getMaxValue() || what == 3 && limit < d.getMinValue();
            boolean done = attempt(out, kinds, action);
            then.accept(kinds);
            want.add(out.take());
            before = dump(given, lists);
            if (!done && !own && (what == 2 || what == 3)) {
                // as for plain parameters Orekit has changed some of them before the error, and no longer passes on changes (F376)
                kinds.count("refused because of another parameter");
                want.add(same == null ? start : same);
                break;
            }
            want.add(before);
        }
        return want.stream().flatMapToLong(Arrays::stream).toArray();
    }

    /** For a parameter that already has one, often one of its limits, but with derivatives. */
    private T limit(Script s, FieldParameterDriver<T> d) {
        if (r.nextInt(3) > 0) return any(s);
        double[] x = new double[kind.size];
        for (int i = 0; i < x.length; i++) { x[i] = i == 0 ? r.nextBoolean() ? d.getMinValue() : d.getMaxValue() : r.nextDouble(-2, 2); s.add(x[i]); }
        return kind.read(x, 0);
    }
    private T finite(Script s) {
        double[] x = new double[kind.size];
        for (int i = 0; i < x.length; i++) { x[i] = r.nextDouble(-2, 2); s.add(x[i]); }
        return kind.read(x, 0);
    }

    private long[] dump(List<FieldParameterDriver<T>> given, List<FieldParameterDriversList<T>> lists) {
        given.forEach(this::put);
        for (var list : lists) {
            out.add(list.getNbParams());
            for (var g : list.getDrivers()) {
                put(g);
                out.add(g.getRawDrivers().size());
                for (var one : g.getRawDrivers()) out.add(IntStream.range(0, given.size()).filter(j -> given.get(j) == one).findFirst().orElse(-1));
            }
        }
        return out.take();
    }

    private long[] sequence(Script s, Kinds kinds) {
        String name = pick(r, NAMES);
        double scale = scale(r, r.nextInt(30) == 0);
        double[] limits = limits(r);
        boolean usual = r.nextInt(3) == 0;
        s.add(3, name, scale, limits[0], limits[1], usual);
        var builder = new FieldParameterDriversSequenceBuilder<>(name, scale, limits[0], limits[1], usual ? any(s) : null);
        kinds.count("with a default value", usual);
        int n = r.nextInt(5), at = r.nextInt(4);
        s.add(n);
        for (int k = 0; k < n; k++) {
            int a = r.nextInt(6) > 0 ? at : r.nextInt(16);
            at = a + r.nextInt(1, 4);
            AbsoluteDate from = r.nextInt(10) == 0 ? AbsoluteDate.PAST_INFINITY : DATE.shiftedBy(10 * a), to = r.nextInt(10) == 0 ? AbsoluteDate.FUTURE_INFINITY : DATE.shiftedBy(10 * at);
            boolean some = r.nextInt(20) > 0;
            s.add(some);
            T value = some ? any(s) : null;
            builder.addReferenceValue(value, from, to);
            s.add(from, to);
        }
        var made = new Object() { FieldParameterDriversSequence<T> all; };
        if (attempt(out, kinds, () -> made.all = builder.build())) {
            var all = made.all.getParametersDrivers();
            kinds.count(all.size() == 1 ? "one value" : "several values");
            out.add(all.size());
            all.forEach(this::put);
            s.add(6);
            for (int k = 0; k < 6; k++) {
                AbsoluteDate date = DATE.shiftedBy(r.nextBoolean() ? 10 * r.nextInt(16) : ForceParity.uniform(r, -20, 200));
                s.add(date);
                out.add(all.indexOf(made.all.getActiveDriver(date)));
                int[] index = {-1};
                if (attempt(out, kinds, () -> index[0] = made.all.getActiveDriverIndex(date))) out.add(index[0]);
            }
            for (String wanted : List.of(name, "-0")) {
                s.add(wanted);
                for (boolean part : new boolean[] {false, true}) {
                    var found = new Object() { FieldParameterDriver<T> one; };
                    if (attempt(out, kinds, () -> found.one = part ? made.all.getParameterDriverWithSubstring(wanted) : made.all.getParameterDriver(wanted))) out.add(all.indexOf(found.one));
                }
            }
        }
        return out.take();
    }

    private void run(int cases) {
        Kinds lists = new Kinds("clamped", "at a limit", "joined", "groups made one", "group in two lists", "refused because of another parameter"),
            sequences = new Kinds("error 4", "error 5", "error 7", "error 8", "one value", "several values", "with a default value");
        int[] bad = new int[2];
        long[] values = new long[2];
        for (int i = 0; i < 2 * cases; i++) {
            int part = i % 2;
            Script s = new Script();
            long[] want = part == 0 ? joined(s, lists) : sequence(s, sequences);
            values[part] += want.length;
            bad[part] += differ(part == 0 ? "lists" : "sequences", want, RustParameters.run(kind.code, s), bad[part]);
        }
        report("lists, " + kind.name, bad[0], cases, values[0], lists);
        report("sequences, " + kind.name, bad[1], cases, values[1], sequences);
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 40;
        few = n < 40;
        for (FieldKind<?> kind : FieldOrbitParity.kinds()) new FieldParametersParity<>(kind, Seeds.random(617 + kind.code)).run(10 * n);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " FAILED");
        System.exit(failures == 0 ? 0 : 1);
    }
}
