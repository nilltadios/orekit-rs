package org.orekit.rust;

import java.io.ByteArrayInputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.Supplier;
import org.orekit.forces.gravity.potential.*;
import org.orekit.time.*;

/** Compares gravity coefficients read by Rust and by Orekit from files in all formats, bit for bit, at several dates; then the reading speed. */
public final class GravityFileParity {
    public static void main(String[] args) throws Exception {
        byte[] file = Files.readAllBytes(Setup.orekitData().resolve("Potential/eigen-6s.gfc"));
        long failures = 0, best = Long.MAX_VALUE, bestJava = Long.MAX_VALUE;
        for (int[] size : new int[][] {{240, 240}, {60, 60}, {50, 7}, {2, 0}}) for (double years : new double[] {-40, 0, 5.3, 24.9}) {
            AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(years * 31557600);
            for (int round = 0; round < (size[0] == 240 ? 8 : 1); round++) {
                long t0 = System.nanoTime();
                ICGEMFormatReader reader = new ICGEMFormatReader("eigen", false);
                reader.setMaxParseDegree(size[0]);
                reader.setMaxParseOrder(size[1]);
                reader.loadData(new ByteArrayInputStream(file), "eigen");
                var provider = (NormalizedSphericalHarmonicsProvider) wrap(reader.getProvider(true, size[0], size[1]));
                RustGravity.Coefficients want = RustGravity.copy(provider, date);
                long t1 = System.nanoTime();
                RustGravity.Coefficients got = RustGravity.read(file, size[0], size[1], date);
                long t2 = System.nanoTime();
                if (size[0] == 240) { bestJava = Math.min(bestJava, t1 - t0); best = Math.min(best, t2 - t1); }
                long bad = want.ae() != got.ae() || want.mu() != got.mu() || want.degree() != got.degree() || want.order() != got.order() ? 1 : 0;
                for (int i = 0; i < want.cs().length; i++) if (!MathParity.same(want.cs()[i], got.cs()[i])) bad++;
                failures += bad;
                if (round == 0) System.out.printf("%-4s %dx%d, %.1f years from 2000: %,d coefficients, %,d differ%n", bad == 0 ? "PASS" : "FAIL", size[0], size[1], years, want.cs().length, bad);
            }
        }
        System.out.printf("reading EIGEN-6S to 240x240: Orekit %.1f ms, Rust %.1f ms (%.1fx)%n", bestJava / 1e6, best / 1e6, (double) bestJava / best);
        // with a second argument only the files whose name contains it
        failures += others(args.length > 0 ? Integer.parseInt(args[0]) : 1000, args.length > 1 ? args[1] : "");
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }

    static PotentialCoefficientsReader reader(RustGravity.Format format, boolean missing) {
        return switch (format) {
            case ICGEM -> new ICGEMFormatReader("", missing);
            case SHM -> new SHMFormatReader("", missing);
            case GRGS -> new GRGSFormatReader("", missing);
            case EGM -> new EGMFormatReader("", missing);
            case EGM_WGS84 -> new EGMFormatReader("", missing, true);
            case SHA -> new SHAFormatReader("", missing);
        };
    }

    /** Why Orekit refused the last file. */
    static String refusal;
    static RuntimeException thrown;
    /** For the dates in the texts of errors. */
    private static final RustContext LEAPS;
    static { try { LEAPS = new RustContext(Setup.orekitData()); } catch (java.io.IOException e) { throw new java.io.UncheckedIOException(e); } }

    /** The coefficients read by Orekit, or null if it refuses the file. */
    static RustGravity.Coefficients orekit(RustGravity.Format format, byte[] file, int degree, int order, AbsoluteDate date) { return orekit(format, file, degree, order, date, true, false); }

    /** The same with or without normalization, and with zeros for missing coefficients or not. */
    static RustGravity.Coefficients orekit(RustGravity.Format format, byte[] file, int degree, int order, AbsoluteDate date, boolean normalized, boolean missing) {
        try {
            PotentialCoefficientsReader reader = reader(format, missing);
            reader.setMaxParseDegree(degree);
            reader.setMaxParseOrder(order);
            reader.loadData(new ByteArrayInputStream(file), "x");
            var field = (NormalizedSphericalHarmonicsProvider) wrap(reader.getProvider(normalized, Math.min(degree, reader.getMaxAvailableDegree()), Math.min(order, reader.getMaxAvailableOrder())));
            // ends in an exception at a date without any values, also for a file of degree 1, of which nothing is compared (F10)
            field.onDate(date).getNormalizedCnm(0, 0);
            return RustGravity.copy(field, date);
        } catch (Exception e) { refusal = String.valueOf(e); thrown = e instanceof RuntimeException r ? r : new IllegalStateException(e); return null; }
    }

    /** The other formats: the files of Orekit's tests, copies with other digits, and damaged ones. */
    static long others(int copies, String part) throws Exception {
        long failures = "icgem made up".contains(part) ? madeUp(2 * copies) : 0;
        SplittableRandom r = Seeds.random(2);
        for (var from : new TreeMap<>(Map.of("icgem", RustGravity.Format.ICGEM, "shm", RustGravity.Format.SHM, "grgs", RustGravity.Format.GRGS, "egm", RustGravity.Format.EGM, "sha", RustGravity.Format.SHA)).entrySet()) try (var files = Files.list(Path.of(System.getProperty("orekit.repo"), "src/test/resources/potential", from.getKey() + "-format"))) {
            for (Path path : files.filter(f -> !f.endsWith("README") && f.toString().contains(part)).sorted().toList()) {
                byte[] text = EopFilesParity.bytes(path);
                // the largest files are cut, as only their first degrees are read
                if (text.length > 3_000_000) text = Arrays.copyOf(text, new String(text, 0, 3_000_000, StandardCharsets.ISO_8859_1).lastIndexOf('\n') + 1);
                Map<String, Integer> outcomes = new TreeMap<>();
                long values = 0, bad = 0;
                for (int i = 0; i <= Math.max(6, copies / (from.getValue() == RustGravity.Format.ICGEM ? 2 : 1) * 50_000L / Math.max(50_000, text.length)); i++) {
                    byte[] file = i < 6 ? text : i % 2 == 0 ? EopFilesParity.changed(r, text) : EphemerisFileParity.damaged(text, r, 400);
                    // the same numbers without normalization
                    if (from.getValue() == RustGravity.Format.SHM && i % 7 >= 5) file = new String(file, StandardCharsets.ISO_8859_1).replaceFirst("(?i)fully normalized", "as they are     ").getBytes(StandardCharsets.ISO_8859_1);
                    if (from.getValue() == RustGravity.Format.ICGEM && i % 4 > 1) file = new String(file, StandardCharsets.ISO_8859_1).replaceFirst("unnormalized", "fully_normalized").getBytes(StandardCharsets.ISO_8859_1);
                    if (from.getValue() == RustGravity.Format.SHA && i % 10 == 9) file = new String(text, StandardCharsets.ISO_8859_1).replaceFirst("\\d+\\s*\\R", r.nextInt(12) + "\n").getBytes(StandardCharsets.ISO_8859_1);
                    if (FORMS.containsKey(from.getValue()) && i % 8 == 7) file = formed(FORMS.get(from.getValue()), text, i / 8);
                    RustGravity.Format format = from.getValue() == RustGravity.Format.EGM && i % 2 == 1 ? RustGravity.Format.EGM_WGS84 : from.getValue();
                    int degree = new int[] {60, 4, 20, 5, 2, 120}[i % 6], order = new int[] {60, 4, 0, 2, 2, 10}[i % 6];
                    AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(31557600 * (60 * r.nextDouble() - 30));
                    RustGravity.Coefficients want, got = null;
                    // Orekit makes room for any degree that a damaged file has
                    try { want = orekit(format, file, degree, order, date); } catch (OutOfMemoryError | NegativeArraySizeException e) { continue; }
                    String why = "";
                    try { got = RustGravity.read(format, file, degree, order, date); } catch (IllegalArgumentException e) { why = e.getMessage(); }
                    outcomes.merge(want == null ? got == null ? "refused by both" : "refused by Orekit only" : got == null ? "refused by Rust only" : "read by both", 1, Integer::sum);
                    String error = want == null && got == null ? RustErrors.difference(thrown, LEAPS, true) : null;
                    if (error != null && bad++ < 3) System.out.printf("  %s %d: %s%n", path.getFileName(), i, error);
                    if (want == null && got == null || got == null && stricter(why, new String(file, StandardCharsets.UTF_8))) continue;
                    // an order above the degree means nothing
                    boolean same = want != null && got != null && want.ae() == got.ae() && want.mu() == got.mu() && want.degree() == got.degree() && Math.min(want.order(), want.degree()) == got.order();
                    if (want != null) values += want.cs().length;
                    if (same) for (int k = 0; k < want.cs().length; k++) same &= Double.compare(want.cs()[k], got.cs()[k]) == 0;
                    if (!same && bad++ < 3) System.out.printf("  %s %d: Orekit %s, Rust %s %s%n", path.getFileName(), i, want == null ? refusal : describe(want), describe(got), why);
                }
                failures += bad;
                System.out.printf("%-4s %s: %s, %,d coefficients, %d files differ%n", bad == 0 ? "PASS" : "FAIL", path.getFileName(), outcomes, values, bad);
            }
        }
        return failures;
    }

    private static final String NAMES = "L M DOT CBAR SBAR SIGMA C SIGMA S";

    /** Lines of files, and other forms of them, of which Orekit refuses some. */
    private static final Map<RustGravity.Format, String[][]> FORMS = Map.of(RustGravity.Format.GRGS, new String[][] {
        {"^ *L +M +DOT.*", " L  M\tDOT CBAR SBAR  SIGMA C SIGMA S ", NAMES + "\tLIB", NAMES + " LIB LIB", NAMES.replace("A C", "A  C"), NAMES.replace("A S", "A\tS"), NAMES.replace(" DOT", "\u00a0DOT")},
        {"^MAXIMAL DEGREE : +(\\d+).*", "MAXIMAL DEGREE : $1", "MAXIMAL DEGREE : $1 ", "MAXIMAL\tDEGREE :  $1\t", "MAXIMAL DEGREE : +$1 x", "MAXIMAL DEGREE : $1\u00a0x", "MAXIMAL DEGREE : $1 \u00a0", "MAXIMAL DEGREE : 99999999999 x"},
        {"^REFERENCE DATE : (\\d+).*", " REFERENCE\tDATE :  $1.0 ", "REFERENCE DATE : +$1.00", "REFERENCE DATE : $1.", "REFERENCE DATE :$1.00", "REFERENCE DATE : $1.00\u00a0"},
        {"^  2  0", " 02 00", " +2  0", "  2 +0", "\t 2  0", "2   0 ", "  2\u00a0 0", "  2  3", "  1  2"},
        {"^ +AE +1/F", "AE 1/F", "\tAE\t1/F", "\u00a0AE 1/F"},
        {"E-10 +(0?)\\.", "E-10 12.", "E-10$1.", "E-10\t$1.", "E-10\u00a0$1."}}, RustGravity.Format.SHA, new String[][] {
        {"(\\d+)\\s+(\\d+)\\s*$", "+$1 $2", "$1 +$2", "$1\t$2\t", "$1 $2\u00a0"},
        {"^ *(\\d+)\\s+(\\d+)\\s", "+$1 $2 ", "$1 +$2 ", "\t$1\t$2\t", "$1\u00a0$2 ", "0$1 0$2 ", "$1 9 "}},
        // coefficients that do not exist, which Orekit skips
        RustGravity.Format.SHM, new String[][] {
        {"^GRCO(F2|EF).*", "$0\nGRCOF2 2 3", "$0\nGRCOEF 3 -1", "$0\nGRCOF2 -3 1", "$0\nGRCOF2 +3 +5", "$0\nGRDOTA 1 2", "$0\nGRCOF2 99999999999 1", "$0\nGRCOF2 3", "$0\nGRCOF2 1\u00a01 2"},
        {"^SHM +(\\d+) ", "SHM +$1 ", "SHM 99999999999 ", "SHM -$1 ", "SHM\u00a0$1 ", "SHM\t$1\t"},
        // a value again after a zero, and a drift without normalization whose last digit counts next to C20
        {"^GRCOF2( +2 +1) .*", "GRCOF2$1 0.0 0.0\n$0", "GRCOF2$1 0.0 0.1\n$0", "GRCOF2$1 -0.0 0.0\n$0", "$0\n$0"},
        {"(?s)fully normalized(.*?\\n)GRDOTA( +2 +0) +\\S+", "as they are     $1GRDOTA$2 0.123456789012D-03", "as they are     $1GRDOTA$2 -.765432109876D-04", "fully normalized$1GRDOTA$2 0.987654321098D-03"}}, RustGravity.Format.EGM, new String[][] {
        {"^ *2 +0 .*", "$0\n 3 200 0.1 0.1 0.0 0.0", "$0\n 200 300 0.1 0.1 0.0 0.0", "$0\n -3 1 0.1 0.1 0.0 0.0", "$0\n 3 -1 0.1 0.1 0.0 0.0", "$0\n 99999999999 1 0.1 0.1 0.0 0.0", "$0\n 200 +1 0.1 0.1 0.0 0.0", "$0\n 200 1 0.1\u00a00.1 0.0 0.0"}}, RustGravity.Format.ICGEM, new String[][] {
        {"^gfc[ \\t].*", "$0\ngfc 2 3", "$0\ngfc 3 -1", "$0\ngfc -3 1", "$0\ngfc +3 +5", "$0\ngfct 1 2", "$0\ntrnd 1 2", "$0\ngfc 99999999999 1", "$0\ngfc 3", "$0\ngfc 1\u00a01 2"},
        {"^max_degree\\s+(\\d+)", "max_degree +$1", "max_degree 99999999999", "max_degree -$1", "max_degree\u00a0$1"}});

    /** A file with one of these. */
    static byte[] formed(String[][] all, byte[] text, int i) {
        String[] forms = all[i % all.length];
        return java.util.regex.Pattern.compile(forms[0], java.util.regex.Pattern.MULTILINE).matcher(new String(text, StandardCharsets.UTF_8)).replaceFirst(forms[1 + i / all.length % (forms.length - 1)]).getBytes(StandardCharsets.UTF_8);
    }

    /** Whether only Rust refuses a file for a known reason: Orekit loses the first one of two tables in an SHM file. */
    static boolean stricter(String why, String text) { return why.contains("a second table") && text.lines().filter(l -> l.startsWith("SHM ")).count() > 1; }

    /** Files in ICGEM format with many terms, whose values hold for some years each if the version is 2.0. */
    static long madeUp(int n) {
        SplittableRandom r = Seeds.random(8);
        long values = 0, bad = 0;
        Map<String, Integer> outcomes = new TreeMap<>();
        for (int i = 0; i < n; i++) {
            boolean spans = r.nextInt(3) > 0;
            int degree = 2 + r.nextInt(4), errors = r.nextInt(4), sigmas = new int[] {0, 2, 2, 4}[errors];
            StringBuilder s = new StringBuilder("product_type gravity_field\nearth_gravity_constant 0.3986004415E+15\nradius 0.6378136460" + "eEdD".charAt(r.nextInt(4)) + "+07\nmax_degree " + degree + "\nerrors "
                + new String[] {"no", "calibrated", "formal", "calibrated_and_formal"}[errors] + "\nformat icgem" + (spans ? "2.0" : r.nextBoolean() ? "1.0" : "0.9") + "\nnorm fully_normalized\nend_of_head\n");
            Supplier<String> two = () -> " " + (r.nextInt(9) == 0 ? "0.0" : 1e-9 * (r.nextDouble() - 0.5)) + " " + (r.nextInt(9) == 0 ? "0.0" : (String.valueOf(1e-9 * (r.nextDouble() - 0.5)).replace('E', "eEdD".charAt(r.nextInt(4))))) + " 1.0E-13".repeat(sigmas);
            // the same years for all, as far as they go
            String[] dates = new String[2 + r.nextInt(4)];
            for (int k = 0; k < dates.length; k++) dates[k] = String.format("%d%02d%02d%s", 1980 + 9 * k + r.nextInt(9), 1 + r.nextInt(12), 1 + r.nextInt(28),
                !spans && r.nextBoolean() ? "" : r.nextInt(3) == 0 ? ".0000" : String.format(".%02d%02d", r.nextInt(60) == 0 ? 24 : r.nextInt(24), r.nextInt(4) == 0 ? 0 : r.nextInt(61)));
            String[] periods = {"1.0", "0.5", "1.0000000000000002", "1.0000000000000004", "0.9999999999999999", "18.6", "0.5000000000000002"};
            for (int l = 0; l <= degree; l++) for (int m = 0; m <= l; m++) {
                String at = " " + l + " " + m;
                if (l < 2 && r.nextInt(3) == 0) continue;
                if (r.nextInt(3) == 0) { s.append("gfc" + at + two.get() + "\n"); continue; }
                // in some files a part of the coefficients has no value in one of the periods (1), one for two of them (2), one that ends (3) or begins (4) in its last year, or one with
                // exchanged dates (5); in others all have one value: with exchanged dates, after the last date, or between two others (6)
                int gap = i / 7 % (dates.length - 1), form = !spans ? 0 : i % 7 == 3 ? (l + m) % 2 == 1 ? 1 : (i / 7 + l) % 4 : i % 7 == 5 && (i / 7 + l + m) % 3 == 0 ? 4 : i % 14 == 6 && dates.length > 3 ? 6 : i % 7 == 6 && (i / 7 + l + m) % 4 == 0 ? 5 : 0;
                // others change less often, so that values with different dates of reference hold at once
                int every = spans && form == 0 && r.nextInt(4) == 0 ? 2 : 1;
                for (int k = 0; k < (spans ? dates.length - 1 : 1); k += every) {
                    int before = s.length();
                    // a second date of reference is refused
                    String within = dates[k + 1].substring(0, 4) + "0101.0000", start = dates[k], end = dates[Math.min(k + every, dates.length - 1)];
                    if (form == 2 && k == gap - 1) end = dates[k + 2];
                    if (form == 3 && k == gap && within.compareTo(start) > 0) end = within;
                    if (form == 4 && k == gap && within.compareTo(start) > 0) start = within;
                    // the last ones may also hold for longer than all before
                    if (form == 0 && i % 7 == 5 && l == degree && k + every >= dates.length - 1) end = "20991231.0000";
                    if (form == 6) {
                        int kind = (l * (l + 1) / 2 + m) % 3, last = dates.length - 1;
                        start = dates[kind == 2 ? 1 : last];
                        end = kind == 0 ? dates[0] : kind == 1 ? "20991231.0000" : dates[2];
                    }
                    if (form == 5 && k == gap) { end = start; start = dates[k + 1]; }
                    String when = spans ? " " + start + " " + end : " " + dates[r.nextInt(300) == 0 ? 1 : 0];
                    s.append("gfct" + at + two.get() + when + "\n");
                    for (int j = r.nextInt(3); j > 0; j--) s.append(((spans ? r.nextInt(900) > 0 : r.nextBoolean()) ? "trnd" : "dot") + at + two.get() + (spans ? when : "") + "\n");
                    for (int j = r.nextInt(6); j > 0; j--) s.append((r.nextBoolean() ? "asin" : "acos") + at + two.get() + (spans ? when : "") + " " + periods[r.nextInt(periods.length)] + "\n");
                    if ((form == 1 || form == 2 && k > 0) && k == gap || form == 6 && k > 0) s.setLength(before);
                }
                // a constant part besides
                if (r.nextInt(4) == 0) s.append("gfc" + at + two.get() + "\n");
            }
            // Orekit skips a coefficient whose order is above the degree
            if (r.nextInt(20) == 0) s.append("gfc " + r.nextInt(degree) + " " + (degree + r.nextInt(2)) + two.get() + "\n");
            // no coefficients at all
            if (i % 60 == 59) { s.setLength(s.indexOf("end_of_head") + 12); s.replace(0, s.length(), s.toString().replaceFirst("max_degree \\d", "max_degree 1")); }
            byte[] file = s.toString().getBytes(StandardCharsets.UTF_8);
            for (int k = 0; k < 6; k++) {
                String start = dates[r.nextInt(dates.length)];
                AbsoluteDate date = new AbsoluteDate(new DateComponents(Integer.parseInt(start.substring(0, 4)), Integer.parseInt(start.substring(4, 6)), Integer.parseInt(start.substring(6, 8))),
                    TimeScalesFactory.getTT()).shiftedBy(start.length() < 9 ? 43200 : 3600.0 * Integer.parseInt(start.substring(9, 11)) + 60.0 * Integer.parseInt(start.substring(11)));
                // on the date itself, right before it, or at any time
                if (k > 0) date = date.shiftedBy(k == 1 ? -1e-9 : 3e8 * (r.nextDouble() - 0.5));
                int most = 2 + r.nextInt(5), order = r.nextInt(6);
                RustGravity.Coefficients want = orekit(RustGravity.Format.ICGEM, file, most, order, date), got = null;
                String why = "";
                try { got = RustGravity.read(RustGravity.Format.ICGEM, file, most, order, date); } catch (IllegalArgumentException e) { why = e.getMessage(); }
                outcomes.merge(want == null ? got == null ? "refused by both" : "refused by Orekit only" : got == null ? "refused by Rust only" : "read by both", 1, Integer::sum);
                String error = want == null && got == null ? RustErrors.difference(thrown, LEAPS, true) : null;
                if (error != null && bad++ < 3) System.out.printf("  made up %d at %s: %s%n%s", i, date, error, s);
                if (want == null && got == null || got == null && stricter(why, s.toString())) continue;
                if (want != null) values += want.cs().length;
                if (want == null || got == null || want.degree() != got.degree() || want.order() != got.order() || !Arrays.equals(want.cs(), Arrays.copyOf(got.cs(), want.cs().length))) if (bad++ < 3) System.out.printf("  made up %d at %s: Orekit %s, Rust %s %s%n%s", i, date, want == null ? refusal : describe(want), describe(got), why, s);
            }
        }
        System.out.printf("%-4s made-up ICGEM files: %s, %,d coefficients, %d differ%n", bad == 0 ? "PASS" : "FAIL", outcomes, values, bad);
        return bad;
    }

    static String describe(RustGravity.Coefficients c) {
        return c == null ? "nothing" : c.degree() + "x" + c.order() + ", " + c.ae() + " m, " + c.mu() + " m3/s2, first coefficients " + Arrays.toString(Arrays.copyOf(c.cs(), 6));
    }

    /** The file is already normalized, so its raw coefficients are the normalized ones. */
    static NormalizedSphericalHarmonicsProvider wrap(RawSphericalHarmonicsProvider raw) {
        return new NormalizedSphericalHarmonicsProvider() {
            public int getMaxDegree() { return raw.getMaxDegree(); }
            public int getMaxOrder() { return raw.getMaxOrder(); }
            public double getMu() { return raw.getMu(); }
            public double getAe() { return raw.getAe(); }
            public AbsoluteDate getReferenceDate() { return raw.getReferenceDate(); }
            public TideSystem getTideSystem() { return raw.getTideSystem(); }
            public NormalizedSphericalHarmonics onDate(AbsoluteDate date) {
                var h = raw.onDate(date);
                return new NormalizedSphericalHarmonics() {
                    public double getNormalizedCnm(int n, int m) { return h.getRawCnm(n, m); }
                    public double getNormalizedSnm(int n, int m) { return h.getRawSnm(n, m); }
                    public AbsoluteDate getDate() { return date; }
                };
            }
        };
    }
}
