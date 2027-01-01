package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.orekit.data.*;
import org.orekit.rust.CrdParity.Lines;
import org.orekit.rust.RustIers.*;
import org.orekit.rust.TimeFilesParity.Outcome;
import org.orekit.time.*;
import org.orekit.utils.IERSConventions;

/**
 * Compares polynomials, arguments of the nutation and Poisson series read from files with Orekit's {@code PolynomialParser}, {@code FundamentalNutationArguments} and
 * {@code PoissonSeriesParser}: all tables of the IERS conventions that come with Orekit, random ones, and copies of both with damage.
 */
public final class IersTablesParity {
    static final TimeScales SCALES = DataContext.getDefault().getTimeScales();
    static final double MILLI = 1.0e-3 * 4.84813681109536e-6, MICRO = 1.0e-3 * MILLI;
    static final Path TABLES = Path.of(System.getProperty("orekit.repo"), "src/main/resources/assets/org/orekit/IERS-conventions");
    static TimeScale ut1;

    // polynomials

    static String one(SplittableRandom r, String... of) { return of[r.nextInt(of.length)]; }

    static String digits(SplittableRandom r, int from, int to) { return r.ints(r.nextInt(from, to), 0, 10).mapToObj(Integer::toString).collect(Collectors.joining()); }

    static String superscript(String digits) { return digits.chars().mapToObj(c -> "" + "⁰¹²³⁴⁵⁶⁷⁸⁹".charAt(c - '0')).collect(Collectors.joining()); }

    static String term(SplittableRandom r, char variable) {
        String space = one(r, "", " ", "  ", "\t"), sign = one(r, "-", "−", "+", "+", ""), unit = one(r, "°", "◦", "″", "''", "\"", "", "", "'");
        String part = r.nextInt(5) == 0 ? "" : "." + digits(r, 0, 12) + (r.nextInt(8) == 0 ? one(r, "e", "E") + one(r, "", "-", "+", r.nextInt(6) == 0 ? "−" : "") + digits(r, 0, 3) : "");
        String number = r.nextInt(4) == 0 ? digits(r, 1, 4) + unit + part : digits(r, 0, 7) + part + unit;
        String power = switch (r.nextInt(6)) {
            case 0 -> "";
            case 1 -> one(r, "", "*", "×", " × ") + space + variable;
            case 2 -> one(r, "*", "×", " ×") + space + variable + "^" + digits(r, 0, 2) + (r.nextInt(300) == 0 ? "00" : "");
            case 3 -> variable + "^" + r.nextInt(6);
            case 4 -> variable + superscript("" + r.nextInt(6));
            default -> one(r, "", "* ") + variable + superscript(digits(r, 0, 3));
        };
        return space + sign + space + number + space + power + space;
    }

    static String expression(SplittableRandom r, char variable) {
        StringBuilder text = new StringBuilder();
        for (int k = r.nextInt(6); k >= 0; k--) text.append(term(r, variable));
        String odd = "0123456789.eE+-−*×°◦″'\"^²¹⁴ t" + variable;
        while (r.nextInt(5) == 0) text.setCharAt(r.nextInt(text.length()), odd.charAt(r.nextInt(odd.length())));
        if (r.nextInt(200) == 0) text.append(variable).append("^").append(digits(r, 9, 14));
        return text.toString().replace('\n', ' ');
    }

    static Outcome polynomials(SplittableRandom r, int n) {
        char variable = "tTτx".charAt(r.nextInt(4));
        PolynomialParser.Unit unit = PolynomialParser.Unit.values()[r.nextInt(6)];
        List<String> all = IntStream.range(0, n).mapToObj(i -> expression(r, variable)).filter(e -> !e.matches(".*\\^\\d{7,}.*") || powerWraps(e)).toList();
        return TimeFilesParity.compare("polynomials in " + variable + " and " + unit, List.of(), () -> {
            Lines l = new Lines();
            PolynomialParser parser = new PolynomialParser(variable, unit);
            for (String e : all) {
                double[] c;
                try { c = parser.parse(e); } catch (RuntimeException x) { l.add("error"); errors++; continue; }
                if (c == null) none++; else some++;
                if (c == null) l.add("none"); else l.add("polynomial", Arrays.stream(c).boxed().toArray());
            }
            return l.all.toString().getBytes(StandardCharsets.UTF_8);
        }, () -> RustIers.polynomials(variable, unit, String.join("\n", all)));
    }

    static long errors, none, some;

    /** Whether a large power is a negative number for Java: Orekit would take all memory for the others. */
    static boolean powerWraps(String e) {
        java.util.regex.Matcher m = java.util.regex.Pattern.compile("\\^(\\d{7,})").matcher(e);
        while (m.find()) if ((int) new java.math.BigInteger(m.group(1)).longValue() >= 0) return false;
        return true;
    }

    // arguments

    static byte[] arguments(SplittableRandom r) throws IOException {
        String text = Files.readString(TABLES.resolve(one(r, "1996", "2003", "2010") + "/nutation-arguments.txt"));
        List<String> lines = new ArrayList<>(text.lines().toList());
        switch (r.nextInt(8)) {
            case 0 -> lines.remove(r.nextInt(lines.size()));
            case 1 -> lines.removeIf(l -> l.contains("LMe"));
            case 2 -> Collections.shuffle(lines, new Random(r.nextLong()));
            case 3 -> { String l = lines.get(r.nextInt(lines.size())); lines.add(r.nextInt(lines.size()), l.replace('5', '6')); }
            case 4 -> { int k = r.nextInt(lines.size()); lines.set(k, lines.get(k).replaceFirst("≡\\s*", "≡ " + one(r, "F", "l", "l'", "pA", "LMe"))); }
            case 5 -> { for (int k = r.nextInt(1, 4); k > 0; k--) damage(r, lines); }
            case 6 -> lines.add("F" + r.nextInt(1, 15) + " ≡ " + one(r, "l", "l'", "F", "D", "Ω", "LMe", "LVe", "LE", "LMa", "LJ", "LSa", "LU", "LNe", "pA") + " = " + expression(r, 't'));
            default -> { }
        }
        return String.join(one(r, "\n", "\n", "\r\n", "\r"), lines).getBytes(StandardCharsets.UTF_8);
    }

    static void damage(SplittableRandom r, List<String> lines) {
        int k = r.nextInt(lines.size());
        if (lines.get(k).isEmpty()) return;
        StringBuilder line = new StringBuilder(lines.get(k));
        for (int n = r.nextInt(1, 3); n > 0; n--) line.setCharAt(r.nextInt(line.length()), "0123456789.-+eE =F≡tj ".charAt(r.nextInt(22)));
        lines.set(k, line.toString());
    }

    private static final List<FieldKind<?>> KINDS = FieldKind.all();

    /** Dates with derivatives of any kind. */
    static RustIers.Dates dates(SplittableRandom r, int n) {
        FieldKind<?> kind = KINDS.get(r.nextInt(KINDS.size()));
        List<AbsoluteDate> dates = IntStream.range(0, n).mapToObj(i -> new AbsoluteDate(new TimeOffset(r.nextLong(-900_000_000L, 900_000_000L), r.nextLong(1_000_000_000_000_000_000L)))).toList();
        return new RustIers.Dates(dates, kind, IntStream.range(0, n * kind.size).mapToDouble(k -> k % kind.size == 0 ? 0 : r.nextDouble(-2, 2)).toArray());
    }

    /** A line for each list of numbers. */
    private static <T extends CalculusFieldElement<T>> void add(Lines l, FieldKind<T> kind, List<T> numbers) { l.add("field", Arrays.stream(kind.row(numbers)).boxed().toArray()); }

    /** The arguments at the dates with derivatives, or with series the values of each, and the values and rates of all together. */
    private static <T extends CalculusFieldElement<T>> void withDerivatives(Lines l, FieldKind<T> kind, RustIers.Dates dates, FundamentalNutationArguments all, List<PoissonSeries> series, PoissonSeries.CompiledSeries together) {
        for (int k = 0; k < dates.dates().size(); k++) {
            FieldBodiesElements<T> e = all.evaluateAll(new FieldAbsoluteDate<>(kind.field, dates.dates().get(k)).shiftedBy(kind.read(dates.shifts(), k * kind.size)));
            if (series == null) {
                add(l, kind, List.of(e.getTC()));
                add(l, kind, List.of(e.getGamma(), e.getL(), e.getLPrime(), e.getF(), e.getD(), e.getOmega(), e.getLMe(), e.getLVe(), e.getLE(), e.getLMa(), e.getLJu(), e.getLSa(), e.getLUr(), e.getLNe(), e.getPa()));
                add(l, kind, List.of(e.getGammaDot(), e.getLDot(), e.getLPrimeDot(), e.getFDot(), e.getDDot(), e.getOmegaDot(), e.getLMeDot(), e.getLVeDot(), e.getLEDot(), e.getLMaDot(), e.getLJuDot(), e.getLSaDot(), e.getLUrDot(), e.getLNeDot(), e.getPaDot()));
            } else {
                add(l, kind, series.stream().map(s -> s.value(e)).toList());
                add(l, kind, List.of(together.value(e)));
                add(l, kind, List.of(together.derivative(e)));
            }
        }
    }

    static FundamentalNutationArguments nutation(byte[] file, IERSConventions c) {
        return new FundamentalNutationArguments(c == null ? IERSConventions.IERS_2010 : c, c == null ? null : ut1, new ByteArrayInputStream(file), "arguments", SCALES);
    }

    static IERSConventions conventions(SplittableRandom r) { return r.nextInt(4) == 0 ? null : IERSConventions.values()[r.nextInt(3)]; }

    static Outcome arguments(SplittableRandom r, int i) {
        try {
            byte[] file = arguments(r);
            IERSConventions c = conventions(r);
            RustIers.Dates dates = dates(r, 5);
            return TimeFilesParity.compare("arguments " + i, List.of(), () -> {
                FundamentalNutationArguments all = nutation(file, c);
                Lines l = new Lines();
                for (AbsoluteDate d : dates.dates()) {
                    BodiesElements e = all.evaluateAll(d);
                    l.add("at", e.getTC(), e.getGamma(), e.getL(), e.getLPrime(), e.getF(), e.getD(), e.getOmega(), e.getLMe(), e.getLVe(), e.getLE(), e.getLMa(), e.getLJu(), e.getLSa(), e.getLUr(), e.getLNe(), e.getPa(),
                        e.getGammaDot(), e.getLDot(), e.getLPrimeDot(), e.getFDot(), e.getDDot(), e.getOmegaDot(), e.getLMeDot(), e.getLVeDot(), e.getLEDot(), e.getLMaDot(), e.getLJuDot(), e.getLSaDot(), e.getLUrDot(), e.getLNeDot(), e.getPaDot());
                }
                withDerivatives(l, dates.kind(), dates, all, null, null);
                return l.all.toString().getBytes(StandardCharsets.UTF_8);
            }, () -> RustIers.arguments(file, c, ut1, dates));
        } catch (IOException e) { throw new UncheckedIOException(e); }
    }

    // series

    record Table(String name, byte[] text, Columns columns) { }

    static PoissonSeries orekit(Table t) {
        Columns c = t.columns;
        PoissonSeriesParser p = new PoissonSeriesParser(c.total());
        if (c.unit() != null) p = p.withPolynomialPart(c.variable(), c.unit());
        if (c.optional() > 0) p = p.withOptionalColumn(c.optional());
        if (c.gamma() > 0) p = p.withGamma(c.gamma());
        if (c.doodson() > 0) p = p.withDoodson(c.doodson(), c.number());
        if (c.delaunay() > 0) p = p.withFirstDelaunay(c.delaunay());
        if (c.planetary() > 0) p = p.withFirstPlanetary(c.planetary());
        for (int d = 0; d < c.amplitudes().size(); d++) {
            Amplitudes a = c.amplitudes().get(d);
            // only what is said last counts
            if (t.text.length % 3 == 0) p = p.withSinCos(d, a.sin(), 7.0, a.cos(), -3.0);
            p = p.withSinCos(d, a.sin(), a.sinFactor(), a.cos(), a.cosFactor());
        }
        return p.parse(new ByteArrayInputStream(t.text), t.name);
    }

    static Outcome series(List<Table> tables, byte[] arguments, IERSConventions c, RustIers.Dates dates) {
        return TimeFilesParity.compare(tables.stream().map(Table::name).collect(Collectors.joining(" + ")), List.of(), () -> {
            FundamentalNutationArguments all = nutation(arguments, c);
            List<PoissonSeries> series = tables.stream().map(IersTablesParity::orekit).toList();
            Lines l = new Lines();
            for (PoissonSeries s : series) {
                double[] p = coefficients(s.getPolynomial());
                l.add("polynomial", Arrays.stream(p).boxed().toArray());
                l.add("terms", Stream.concat(Stream.of(s.getNonPolynomialSize()), dates.dates().stream().map(d -> s.value(all.evaluateAll(d)))).toArray());
            }
            PoissonSeries.CompiledSeries together = PoissonSeries.compile(series.toArray(PoissonSeries[]::new));
            for (AbsoluteDate d : dates.dates()) l.add("together", Stream.of(together.value(all.evaluateAll(d)), together.derivative(all.evaluateAll(d))).flatMap(v -> Arrays.stream(v).boxed()).toArray());
            withDerivatives(l, dates.kind(), dates, all, series, together);
            return l.all.toString().getBytes(StandardCharsets.UTF_8);
        }, () -> RustIers.series(arguments, c, ut1, dates, tables.stream().map(Table::columns).toList(), tables.stream().map(Table::text).toList()));
    }

    static double[] coefficients(PolynomialNutation p) {
        try {
            var f = PolynomialNutation.class.getDeclaredField("coefficients");
            f.setAccessible(true);
            return (double[]) f.get(p);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    static Amplitudes both(int sin, double a, int cos, double b) { return new Amplitudes(sin, a, cos, b); }

    static Table table(String file, Columns columns) {
        try { return new Table(file, Files.readAllBytes(TABLES.resolve(file)), columns); } catch (IOException e) { throw new UncheckedIOException(e); }
    }

    static Table table(String file, int total, int optional, int gamma, int doodson, int number, int delaunay, int planetary, PolynomialParser.Unit unit, Amplitudes... amplitudes) {
        return table(file, new Columns(total, optional, gamma, doodson, number, delaunay, planetary, 't', unit, List.of(amplitudes)));
    }

    /** The tables of the conventions with the columns that {@code IERSConventions} reads from them. */
    static List<Table> known() {
        double deci = 1.0e-4 * 4.84813681109536e-6, pico = 1.0e-12, milli = 1.0e-3;
        PolynomialParser.Unit micro = PolynomialParser.Unit.MICRO_ARC_SECONDS, seconds = PolynomialParser.Unit.ARC_SECONDS;
        List<Table> all = new ArrayList<>(List.of(
            table("1996/tab5.4.txt", 12, -1, -1, -1, -1, 1, -1, null, both(7, deci, -1, deci), both(8, deci, 9, deci)), table("1996/tab5.4.txt", 12, -1, -1, -1, -1, 1, -1, null, both(-1, deci, 10, deci), both(12, deci, 11, deci)),
            table("1996/tab5.1.txt", 10, -1, -1, -1, -1, 1, -1, null, both(7, deci, -1, deci), both(8, deci, -1, deci)), table("1996/tab5.1.txt", 10, -1, -1, -1, -1, 1, -1, null, both(-1, deci, 9, deci), both(-1, deci, 10, deci)),
            table("1996/tab8.4.txt", 17, 1, 7, -1, -1, 2, -1, null, both(14, MILLI, 15, MILLI)), table("1996/tab8.4.txt", 17, 1, 7, -1, -1, 2, -1, null, both(16, MILLI, 17, MILLI)),
            table("1996/tab8.3.txt", 17, 1, 7, -1, -1, 2, -1, null, both(16, 1.0e-4, 17, 1.0e-4)),
            table("1996/tab7.3a.txt", 18, 1, -1, 4, 3, 10, -1, null, both(17, milli, -1, milli)), table("1996/tab7.3b.txt", 20, 1, -1, 4, 2, 10, -1, null, both(17, milli, 19, milli)),
            table("2003/tab5.3a-first-table.txt", 14, -1, -1, -1, -1, 1, -1, null, both(7, MILLI, 11, MILLI), both(8, MILLI, 12, MILLI)), table("2003/tab5.3a-first-table.txt", 14, -1, -1, -1, -1, 1, -1, null, both(13, MILLI, 9, MILLI), both(14, MILLI, 10, MILLI)),
            table("2003/tab5.3b.txt", 21, -1, -1, -1, -1, 2, 7, null, both(17, MILLI, 18, MILLI)), table("2003/tab5.3b.txt", 21, -1, -1, -1, -1, 2, 7, null, both(19, MILLI, 20, MILLI)),
            table("2010/tab5.3a.txt", 17, -1, -1, -1, -1, 4, 9, null, both(2, MICRO, 3, MICRO)), table("2010/tab5.3b.txt", 17, -1, -1, -1, -1, 4, 9, null, both(2, MICRO, 3, MICRO))));
        for (String f : List.of("2003/tab5.2a", "2003/tab5.2b", "2003/tab5.2c", "2010/tab5.2a", "2010/tab5.2b", "2010/tab5.2d")) all.add(table(f + ".txt", 17, -1, -1, -1, -1, 4, 9, micro, both(2, MICRO, 3, MICRO)));
        for (String f : List.of("2003/tab5.4", "2010/tab5.2e")) all.add(table(f + ".txt", 17, -1, -1, -1, -1, 4, 9, seconds, both(2, MICRO, 3, MICRO)));
        for (String year : List.of("2003", "2010")) {
            all.add(table(year + "/tab8.2ab.txt", 13, 1, 2, -1, -1, 3, -1, null, both(10, MICRO, 11, MICRO)));
            all.add(table(year + "/tab8.2ab.txt", 13, 1, 2, -1, -1, 3, -1, null, both(12, MICRO, 13, MICRO)));
            all.add(table(year + "/tab8.3ab.txt", 11, 1, 2, -1, -1, 3, -1, null, both(10, 1.0e-6, 11, 1.0e-6)));
        }
        for (String f : List.of("1996/tab6.2", "2003/tab6.3", "2010/tab6.5")) {
            all.add(table(f + "b.txt", 18, 1, -1, 4, 2, 10, -1, null, both(18, -pico, 16, pico)));
            all.add(table(f + "a.txt", 18, 1, -1, 4, 3, 10, -1, null, both(17, pico, 18, pico)));
            all.add(table(f + "a.txt", 18, 1, -1, 4, 3, 10, -1, null, both(18, -pico, 17, pico)));
            all.add(table(f + "c.txt", 16, 1, -1, 4, 2, 10, -1, null, both(-1, pico, 16, pico)));
            all.add(table(f + "c.txt", 16, 1, -1, 4, 2, 10, -1, null, both(16, -pico, -1, pico)));
        }
        for (String f : List.of("2003/tab7.5", "2010/tab7.3")) {
            all.add(table(f + "a.txt", 18, 1, -1, 4, 3, 10, -1, null, both(15, milli, 16, milli)));
            all.add(table(f + "b.txt", 18, 1, -1, 4, 2, 10, -1, null, both(18, -milli, 17, milli)));
        }
        return all;
    }

    /** One cell for each column, by the numbers of the columns. */
    static String line(SplittableRandom r, Columns c, int index, String[] cells) {
        StringBuilder text = new StringBuilder(r.nextInt(4) == 0 ? "" : " ");
        for (int k = 1; k <= c.total(); k++) {
            String cell = cells[k] != null ? cells[k] : k == c.optional() ? one(r, "", "K1", "OO1", "-", "2N2") : k == 1 ? "" + index : one(r, "12.5", "x", "Mf", "0", "-7");
            // with only one blank the line has a column less, and does not count
            if (cell.isEmpty()) text.append(r.nextInt(12) == 0 ? "" : one(r, " ", " ", "\t")); else text.append(k == 1 ? "" : one(r, " ", " ", "  ", "\t")).append(cell);
        }
        if (cells[c.total()] == null && c.optional() == c.total()) text.append(r.nextInt(5) == 0 ? "" : " ");
        String made = text.append(one(r, "", "", " ")).toString();
        return r.nextInt(10) == 0 ? made.replace('-', '−') : made;
    }

    static String real(SplittableRandom r) {
        return switch (r.nextInt(12)) {
            case 0, 1 -> one(r, "0", "0.0", "-0.00", ".0");
            case 2 -> one(r, "+", "-", "") + "." + digits(r, 1, 5);
            case 3 -> r.nextInt(-9, 10) + one(r, "", ".") + one(r, "e3", "E-2", "e+1");
            case 4 -> "" + r.nextInt(-100, 100);
            default -> String.format("%.2f", r.nextDouble(-1, 1) * Math.pow(10, r.nextInt(8)));
        };
    }

    static int small(SplittableRandom r) { return r.nextInt(3) > 0 ? 0 : r.nextInt(400) == 0 ? r.nextInt(-90, 90) : r.nextInt(-5, 6); }

    static Table random(SplittableRandom r, String name) {
        boolean parts = r.nextInt(3) == 0, optional = !parts && r.nextInt(3) == 0;
        int kind = r.nextInt(4), next = 1, powers = r.nextInt(1, 4);
        List<String> order = new ArrayList<>(List.of("delaunay", "amplitudes", "other", "other"));
        if (kind == 1) order.add("gamma");
        if (kind == 2) { order.add("doodson"); order.add("number"); }
        if (kind == 0 || kind == 3 || r.nextInt(20) == 0) order.add("planetary");
        if (optional) order.add("optional");
        Collections.shuffle(order, new Random(r.nextLong()));
        if (parts) order.addFirst("index");
        int gamma = -1, doodson = -1, number = -1, delaunay = -1, planetary = -1, blank = -1;
        List<Amplitudes> amplitudes = new ArrayList<>();
        for (String what : order) switch (what) {
            case "gamma" -> gamma = next++;
            case "doodson" -> { doodson = next; next += 6; }
            case "number" -> number = next++;
            case "delaunay" -> { delaunay = next; next += 5; }
            case "planetary" -> { planetary = next; next += 9; }
            case "optional" -> blank = next++;
            case "amplitudes" -> {
                for (int d = 0; d < powers; d++) {
                    int sin = r.nextInt(6) == 0 ? -1 : next++, cos = r.nextInt(6) == 0 ? -1 : r.nextInt(12) == 0 && sin > 0 ? sin : next++;
                    amplitudes.add(both(sin, r.nextBoolean() ? 1.0e-3 : -1.0e-12, cos, r.nextBoolean() ? 1.0e-6 : MICRO));
                }
            }
            default -> next++;
        }
        PolynomialParser.Unit unit = r.nextInt(3) == 0 ? PolynomialParser.Unit.values()[r.nextInt(6)] : null;
        Columns c = new Columns(next - 1 + (r.nextInt(40) == 0 ? 1 : 0), blank, gamma, doodson, number, r.nextInt(100) == 0 ? -1 : delaunay, planetary, 't', unit, amplitudes);
        List<String> lines = new ArrayList<>(List.of("A table", "j without a number"));
        if (unit != null && r.nextInt(30) > 0) lines.add(term(r, 't').replace("''", "") + " + 1.5 × t");
        int sections = parts ? r.nextInt(1, 4) : 1, rows = r.nextInt(8) == 0 ? r.nextInt(600) : r.nextInt(1, 40), index = 1;
        for (int j = 0; j < sections; j++) {
            List<String> body = new ArrayList<>();
            int count = 0;
            for (int k = 0; k < rows; k++) {
                String[] cells = new String[next + 1];
                int[] m = r.ints(15, 0, 1).map(z -> small(r)).toArray();
                if (kind == 2) {
                    // Doodson multipliers that fit the others
                    int[] d = {r.nextInt(3), r.nextInt(-3, 4), r.nextInt(-3, 4), r.nextInt(-3, 4), r.nextInt(-2, 3), r.nextInt(-1, 2)};
                    m = new int[15];
                    m[1] = -d[3]; m[2] = -d[5]; m[4] = m[2] - d[2]; m[3] = d[1] - d[0] - m[1] - m[4]; m[5] = m[3] - d[4];
                    for (int q = 0; q < 6; q++) cells[doodson + q] = "" + (r.nextInt(3000) == 0 ? 1 : d[q]);
                    String text = "" + (((((d[0] * 10 + d[1] + 5) * 10 + d[2] + 5) * 10 + d[3] + 5) * 10 + d[4] + 5) * 10 + d[5] + 5);
                    while (text.length() < 5) text = "0" + text;
                    cells[number] = text.substring(0, text.length() - 3) + one(r, ".", ",") + text.substring(text.length() - 3);
                    for (int q = 1; q < 6; q++) m[q] = -m[q];
                }
                // rarely more multipliers than there is room for, or the sidereal time together with planets
                if (r.nextInt(300) > 0) { for (int q = r.nextInt(15), used = 0; used < 15; used++, q = (q + 1) % 15) if (IntStream.of(m).filter(x -> x != 0).count() > 7) m[q] = 0; }
                if (gamma > 0) cells[gamma] = "" + m[0];
                for (int q = 0; q < 5; q++) cells[delaunay + q] = (r.nextInt(30) == 0 && m[1 + q] >= 0 ? "+" : "") + m[1 + q];
                if (planetary > 0) for (int q = 0; q < 9; q++) cells[planetary + q] = "" + (gamma > 0 && r.nextInt(100) > 0 ? 0 : m[6 + q]);
                for (Amplitudes a : amplitudes) {
                    if (a.sin() > 0) cells[a.sin()] = real(r);
                    if (a.cos() > 0 && a.cos() != a.sin()) cells[a.cos()] = real(r);
                    if (a.sin() > 0 && Double.parseDouble(cells[a.sin()]) != 0 || a.cos() > 0 && Double.parseDouble(cells[a.cos()]) != 0) count++;
                }
                body.add(line(r, c, parts ? index++ + (r.nextInt(2000) == 0 ? 1 : 0) : r.nextInt(50), cells));
            }
            if (parts) lines.add((r.nextBoolean() ? " " : "") + "j = " + (r.nextInt(40) == 0 ? j + 1 : j) + "  " + one(r, "Number  of terms", "Nb of terms", "N") + " = " + (r.nextInt(40) == 0 ? count + 1 : count) + one(r, "", "  "));
            lines.addAll(body);
        }
        return new Table(name, String.join(one(r, "\n", "\n", "\r\n"), lines).getBytes(StandardCharsets.UTF_8), c);
    }

    static Table changed(SplittableRandom r, Table t) {
        List<String> lines = new ArrayList<>(new String(t.text, StandardCharsets.UTF_8).lines().toList());
        for (int k = r.nextInt(1, 5); k > 0; k--) switch (r.nextInt(4)) {
            case 0 -> lines.remove(r.nextInt(lines.size()));
            case 1 -> Collections.swap(lines, r.nextInt(lines.size()), r.nextInt(lines.size()));
            default -> damage(r, lines);
        }
        return new Table("changed " + t.name, String.join("\n", lines).getBytes(StandardCharsets.UTF_8), t.columns);
    }

    public static void main(String[] args) throws Exception {
        Setup.orekitData();
        ut1 = SCALES.getUT1(IERSConventions.IERS_2010, true);
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        SplittableRandom r = Seeds.random(125_4);
        TimeFilesParity.report("polynomials", IntStream.range(0, n / 10 + 1).mapToObj(i -> polynomials(r, 200)));
        System.out.printf("  polynomials: %,d read, %,d without a term, %,d refused by both%n", some, none, errors);
        TimeFilesParity.report("arguments of the nutation", IntStream.range(0, n).mapToObj(i -> arguments(r, i)));
        List<Table> known = known();
        byte[] arguments = Files.readAllBytes(TABLES.resolve("2010/nutation-arguments.txt"));
        TimeFilesParity.report("tables of the conventions", known.stream().map(t -> series(List.of(t), arguments, IERSConventions.IERS_2010, dates(r, 10))));
        TimeFilesParity.report("tables of the conventions together", IntStream.range(0, n / 20 + 1).mapToObj(i -> series(IntStream.range(0, r.nextInt(2, 5)).mapToObj(k -> known.get(r.nextInt(known.size()))).toList(), arguments, conventions(r), dates(r, 3))));
        TimeFilesParity.report("tables of the conventions with changes", IntStream.range(0, n / 4 + 1).mapToObj(i -> series(List.of(changed(r, known.get(r.nextInt(known.size())))), arguments, conventions(r), dates(r, 2))));
        TimeFilesParity.report("random tables", IntStream.range(0, 4 * n).mapToObj(i -> series(IntStream.range(0, r.nextInt(4) == 0 ? r.nextInt(2, 4) : 1).mapToObj(k -> random(r, "table " + i)).toList(), arguments, conventions(r), dates(r, 3))));
        System.out.println(TimeFilesParity.failures == 0 ? "ALL IDENTICAL" : "VALUES DIFFER");
        System.exit(TimeFilesParity.failures == 0 ? 0 : 1);
    }
}
