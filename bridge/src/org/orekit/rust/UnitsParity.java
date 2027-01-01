package org.orekit.rust;

import java.util.*;
import java.util.function.Supplier;
import java.util.regex.Pattern;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.fraction.Fraction;
import org.orekit.errors.OrekitException;
import org.orekit.utils.units.*;

/** Compares units read and combined by Rust with those of Orekit, bit for bit: all names with all prefixes, and random products of them, some damaged. */
public final class UnitsParity {
    static final List<String> NAMES = List.of("s", "min", "h", "d", "day", "a", "yr", "Hz", "m", "g", "A", "rad", "°", "◦", "deg", "′", "'", "″", "''", "\"", "as", "rev", "N", "Pa", "bar", "J", "W", "C", "V", "Ω", "T", "SFU", "sfu",
        "TECU", "tecu", "ER", "cyc", "%", "1", "#", "n/a", "x");
    static final List<String> PREFIXES = List.of("", "Y", "Z", "E", "P", "T", "G", "M", "k", "h", "da", "d", "c", "m", "µ", "μ", "n", "p", "f", "a", "z", "y");
    static final List<String> SPOILERS = List.of("", " ", "\u00a0", "\u2003", "\u001c", "\t", "(", ")", "*", ".", "/", "^", "√", "0", "1", "2", "-", "+", "²", "⁻", "½", "é", "𝑎", "0.5", "1.5", "2147483648");

    /** Numbers whose square root is not the same as their power of a half. */
    static final List<Integer> ROOTS = List.of(2100, 2435, 2921, 9740, 12060);

    static final List<String> LARGE_NUMBERS = List.of("2147483648", "4294967295", "4294967296", "4294967297", "4294967298", "4294967299", "6442450944", "2147483650", "8589934595", "99999999999", "18446744073709551616", "18446744073709551619", "36893488147419103234", "004294967297");

    static <T> T pick(SplittableRandom r, List<T> all) { return all.get(r.nextInt(all.size())); }

    static String power(SplittableRandom r) {
        int n = r.nextInt(1, r.nextInt(8) == 0 ? 60 : 5);
        String raised = Integer.toString(n).chars().mapToObj(c -> "" + "⁰¹²³⁴⁵⁶⁷⁸⁹".charAt(c - '0')).collect(Collectors.joining());
        return switch (r.nextInt(10)) {
            case 0 -> "**" + n;
            case 1 -> "^" + (r.nextBoolean() ? "-" : "+") + n;
            case 2 -> raised;
            case 3 -> "⁻" + raised;
            case 4 -> pick(r, List.of("^", "**")) + pick(r, List.of("0.5", "1.5", "¼", "½", "¾", "⅐", "⅑", "⅒", "⅓", "⅔", "⅕", "⅖", "⅗", "⅘", "⅙", "⅚", "⅛", "⅜", "⅝", "⅞"));
            case 5 -> "^(" + (r.nextBoolean() ? "-" : "") + n + "/" + r.nextInt(1, 7) + ")";
            default -> "";
        };
    }

    static String expression(SplittableRandom r, int depth) {
        StringBuilder out = new StringBuilder();
        for (int k = 0, n = r.nextInt(1, 4); k < n; k++) {
            if (k > 0) out.append(pick(r, List.of("*", "×", ".", "·", "/", "⁄", " / ")));
            if (r.nextInt(6) == 0) out.append((int) (r.nextInt(5) == 0 ? pick(r, ROOTS) : r.nextInt(1, 100)));
            boolean root = r.nextInt(8) == 0;
            if (root) out.append('√');
            out.append(depth < 3 && r.nextInt(5) == 0 ? "(" + expression(r, depth + 1) + ")" : (r.nextInt(3) == 0 ? pick(r, PREFIXES) : "") + pick(r, NAMES));
            if (!root) out.append(power(r));
        }
        return out.toString();
    }

    static String damaged(SplittableRandom r, String text) {
        int at = r.nextInt(text.length() + 1), to = Math.min(text.length(), at + r.nextInt(2));
        return text.substring(0, at) + pick(r, SPOILERS) + text.substring(to);
    }

    static void unit(CrdParity.Lines l, double value, Supplier<Unit> unit) {
        try {
            Unit u = unit.get();
            l.add("unit", u.getScale(), u.toSI(value), u.fromSI(value), u.sameDimensionSI().getName(), u.getMass().getNumerator(), u.getMass().getDenominator(), u.getLength().getNumerator(), u.getLength().getDenominator(),
                u.getTime().getNumerator(), u.getTime().getDenominator(), u.getCurrent().getNumerator(), u.getCurrent().getDenominator(), u.getAngle().getNumerator(), u.getAngle().getDenominator());
        } catch (RuntimeException e) { l.add(error(e)); }
    }

    /** What the port refuses, by what it says then. */
    static final class Own extends RuntimeException {
        Own(String name) { super(name); }
    }

    static String error(RuntimeException e) {
        String line = e instanceof Own ? "!" + e.getMessage() : RustErrors.line(e);
        ERRORS.merge(line.split("!")[1], 1, Integer::sum);
        return line;
    }

    /** How often each error was compared. */
    static final Map<String, Integer> ERRORS = new java.util.concurrent.ConcurrentSkipListMap<>();

    /** Numbers of more than 31 bits, for which Orekit silently takes others; read strictly, there is no unit. */
    static final Pattern TOO_LARGE = Pattern.compile("0*([1-9][0-9]{10,}|[3-9][0-9]{9}|2[2-9][0-9]{8}|21[5-9][0-9]{7}|214[89][0-9]{6}|2147[5-9][0-9]{5}|21474[9][0-9]{4}|214748[4-9][0-9]{3}|2147483[7-9][0-9]{2}|21474836[5-9][0-9]|214748364[89])");

    /** With such numbers there is no unit if they are read strictly. */
    static Unit read(String text, boolean strict) {
        if (strict && TOO_LARGE.matcher(text).find()) throw new Own("DAMAGED");
        Unit u = Unit.parse(text);
        if (u == Unit.NONE) throw new Own("REFUSED");
        return u;
    }

    static boolean refused(String text) {
        try { return Unit.parse(text) == Unit.NONE; } catch (RuntimeException e) { return true; }
    }

    static String orekit(boolean strict, String a, String b, int numerator, int denominator, double value) {
        CrdParity.Lines l = new CrdParity.Lines();
        unit(l, value, () -> read(a, strict));
        unit(l, value, () -> read(b, strict));
        unit(l, value, () -> read(a, strict).multiply("", read(b, strict)));
        unit(l, value, () -> read(a, strict).divide("", read(b, strict)));
        unit(l, value, () -> read(a, strict).power("", new Fraction(numerator, denominator)));
        try { l.add("converted", new UnitsConverter(read(a, strict), read(b, strict)).convert(value)); } catch (RuntimeException e) { l.add(error(e)); }
        return l.all.toString();
    }

    /** Units that both sides know, and descriptions of differences. */
    record Result(long units, List<String> bad) { }

    static Result compare(SplittableRandom r, String a, String b) {
        int numerator = r.nextInt(-3, 4), denominator = r.nextInt(8) == 0 ? r.nextInt(-2, 7) : r.nextInt(1, 4);
        double value = (r.nextDouble() - 0.5) * Math.pow(10, r.nextInt(-5, 6));
        // with something else that is wrong, it depends on which comes first
        boolean strict = r.nextInt(4) == 0 && Stream.of(a, b).noneMatch(x -> TOO_LARGE.matcher(x).find() && refused(x));
        String java = orekit(strict, a, b, numerator, denominator, value), rust;
        try (RustReading how = strict ? RustReading.strict() : RustReading.likeOrekit()) {
            rust = RustUnits.text(a, b, numerator, denominator, value, how);
            // what is noted is what reading strictly refuses
            if (!strict && java.lines().skip(1).limit(2).noneMatch(x -> x.startsWith("!")) && how.problems().isEmpty() == TOO_LARGE.matcher(a + " " + b).find()) rust += "\nproblems: " + how.problems();
            if (!strict && !how.problems().isEmpty() && java.contains("\nunit|")) LARGE.increment();
        }
        return new Result(java.lines().filter(l -> l.startsWith("unit")).count(), java.equals(rust) ? List.of() : List.of("[" + a + "] and [" + b + "], power " + numerator + "/" + denominator + "\n  Orekit" + java.replace("\n", "\n    ") + "\n  Rust" + rust.replace("\n", "\n    ")));
    }

    /** Units read like Orekit with a number that does not fit. */
    static final java.util.concurrent.atomic.LongAdder LARGE = new java.util.concurrent.atomic.LongAdder();

    static void report(String what, Stream<Result> all, long[] total) {
        List<Result> results = all.toList();
        long units = results.stream().mapToLong(Result::units).sum(), bad = results.stream().mapToLong(x -> x.bad.size()).sum();
        System.out.printf("%s %s: %,d units, %,d comparisons, %,d differ%n", bad == 0 && units > 0 ? "PASS" : "FAIL", what, units, results.size(), bad);
        results.stream().flatMap(x -> x.bad.stream()).limit(5).forEach(System.out::println);
        total[0] += bad;
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 400_000;
        long[] bad = {0};
        report("names with prefixes", NAMES.stream().flatMap(name -> PREFIXES.stream().map(p -> p + name)).map(name -> compare(Seeds.random(name.hashCode()), name, "km/" + name)), bad);
        report("products", IntStream.range(0, n).parallel().mapToObj(i -> {
            SplittableRandom r = Seeds.random(i);
            String a = expression(r, 0), b = i % 4 == 0 ? pick(r, PREFIXES) + a : expression(r, 0);
            return compare(r, i % 3 == 0 ? damaged(r, a) : a, b);
        }), bad);
        report("products with large numbers", IntStream.range(0, n / 4).parallel().mapToObj(i -> {
            SplittableRandom r = Seeds.random(-1 - i);
            String large = pick(r, LARGE_NUMBERS), a = expression(r, 0) + pick(r, List.of("**", "^", "*", "/", "^(", "^(-", "/(", "^(3/")) + large + pick(r, List.of("", "", ")", "/3)", "/2)", "/4294967298)", "m", "*s"));
            return compare(r, r.nextInt(5) == 0 ? damaged(r, a) : a, r.nextBoolean() ? expression(r, 0) : large + expression(r, 0));
        }), bad);
        // so many parentheses that Java has no stack left for them; without a limit they ended the whole program in Rust
        List<String> bad1 = new ArrayList<>();
        for (int n1 : new int[] {10, 1000, 100_000}) for (String open : List.of("(", "2(", "√(")) {
            String deep = open.repeat(n1) + "m" + ")".repeat(n1);
            boolean java;
            try { java = Unit.parse(deep) != null; } catch (OrekitException | MathRuntimeException | StackOverflowError e) { java = false; }
            if (java == RustUnits.text(deep, "m", 1, 1, 1).lines().skip(1).findFirst().orElse("!").startsWith("!")) bad1.add(n1 + " times " + open + ": Orekit " + (java ? "reads" : "refuses") + " it");
        }
        System.out.printf("%s many parentheses: %d differ %s%n", bad1.isEmpty() ? "PASS" : "FAIL", bad1.size(), bad1);
        bad[0] += bad1.size();
        System.out.println("errors: " + ERRORS);
        System.out.printf("%,d of them with a number that does not fit in 32 bits%n", LARGE.sum());
        if (LARGE.sum() < n / 40) { System.out.println("too few"); bad[0]++; }
        System.out.println(bad[0] == 0 ? "ALL BIT-IDENTICAL" : bad[0] + " VALUES DIFFER");
        System.exit(bad[0] == 0 ? 0 : 1);
    }
}
