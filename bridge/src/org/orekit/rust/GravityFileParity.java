package org.orekit.rust;

import java.io.ByteArrayInputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.time.AbsoluteDate;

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
                for (int i = 0; i < want.cs().length; i++) if (want.cs()[i] != got.cs()[i]) bad++;
                failures += bad;
                if (round == 0) System.out.printf("%-4s %dx%d, %.1f years from 2000: %,d coefficients, %,d differ%n", bad == 0 ? "PASS" : "FAIL", size[0], size[1], years, want.cs().length, bad);
            }
        }
        System.out.printf("reading EIGEN-6S to 240x240: Orekit %.1f ms, Rust %.1f ms (%.1fx)%n", bestJava / 1e6, best / 1e6, (double) bestJava / best);
        failures += others(args.length > 0 ? Integer.parseInt(args[0]) : 1000);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }

    static PotentialCoefficientsReader reader(RustGravity.Format format) {
        return switch (format) {
            case ICGEM -> new ICGEMFormatReader("", false);
            case SHM -> new SHMFormatReader("", false);
            case GRGS -> new GRGSFormatReader("", false);
            case EGM -> new EGMFormatReader("", false);
            case EGM_WGS84 -> new EGMFormatReader("", false, true);
            case SHA -> new SHAFormatReader("", false);
        };
    }

    /** The coefficients read by Orekit, or null if it refuses the file. */
    static RustGravity.Coefficients orekit(RustGravity.Format format, byte[] file, int degree, int order, AbsoluteDate date) {
        try {
            PotentialCoefficientsReader reader = reader(format);
            reader.setMaxParseDegree(degree);
            reader.setMaxParseOrder(order);
            reader.loadData(new ByteArrayInputStream(file), "file");
            return RustGravity.copy((NormalizedSphericalHarmonicsProvider) wrap(reader.getProvider(true, Math.min(degree, reader.getMaxAvailableDegree()), Math.min(order, reader.getMaxAvailableOrder()))), date);
        } catch (Exception e) { return null; }
    }

    /** The other formats: the files of Orekit's tests, copies with other digits, and damaged ones. */
    static long others(int copies) throws Exception {
        long failures = 0;
        SplittableRandom r = Seeds.random(2);
        for (var from : new TreeMap<>(Map.of("shm", RustGravity.Format.SHM, "grgs", RustGravity.Format.GRGS, "egm", RustGravity.Format.EGM, "sha", RustGravity.Format.SHA)).entrySet()) try (var files = Files.list(Path.of(System.getProperty("orekit.repo"), "src/test/resources/potential", from.getKey() + "-format"))) {
            for (Path path : files.filter(f -> !f.endsWith("README")).sorted().toList()) {
                byte[] text = EopFilesParity.bytes(path);
                // the largest files are cut, as only their first degrees are read
                if (text.length > 3_000_000) text = Arrays.copyOf(text, new String(text, 0, 3_000_000, StandardCharsets.ISO_8859_1).lastIndexOf('\n') + 1);
                Map<String, Integer> outcomes = new TreeMap<>();
                long values = 0, bad = 0;
                // two blanks in a header, and orders above the degree
                List<byte[]> special = new ArrayList<>();
                String all = new String(text, 0, Math.min(text.length, 200_000), StandardCharsets.ISO_8859_1);
                if (from.getValue() == RustGravity.Format.GRGS) special.add(all.replaceFirst("SIGMA C", "SIGMA  C").getBytes(StandardCharsets.ISO_8859_1));
                if (from.getValue() == RustGravity.Format.SHA) for (int more : new int[] {1, 4}) {
                    String[] header = all.lines().findFirst().orElse("").trim().split("\\s+");
                    if (header.length == 4) special.add(all.replaceFirst("(\\d+) *(\\R)", Integer.parseInt(header[2]) + more + "$2").getBytes(StandardCharsets.ISO_8859_1));
                }
                int random = (int) Math.max(6, copies * 50_000L / Math.max(50_000, text.length));
                for (int i = 0; i <= random + special.size(); i++) {
                    byte[] file = i > random ? special.get(i - random - 1) : i < 6 ? text : i % 2 == 0 ? EopFilesParity.changed(r, text) : EphemerisFileParity.damaged(text, r, 400);
                    // the same numbers without normalization
                    if (from.getValue() == RustGravity.Format.SHM && i % 7 >= 5) file = new String(file, StandardCharsets.ISO_8859_1).replaceFirst("(?i)fully normalized", "as they are     ").getBytes(StandardCharsets.ISO_8859_1);
                    RustGravity.Format format = from.getValue() == RustGravity.Format.EGM && i % 2 == 1 ? RustGravity.Format.EGM_WGS84 : from.getValue();
                    int degree = new int[] {60, 4, 20, 5, 2, 120}[i % 6], order = new int[] {60, 4, 0, 2, 2, 10}[i % 6];
                    AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(i > random ? 0 : 31557600 * (60 * r.nextDouble() - 30));
                    RustGravity.Coefficients want, got = null;
                    // Orekit makes room for any degree that a damaged file has
                    try { want = orekit(format, file, degree, order, date); } catch (OutOfMemoryError | NegativeArraySizeException e) { continue; }
                    String why = "";
                    try { got = RustGravity.read(format, file, degree, order, date); } catch (IllegalArgumentException e) { why = e.getMessage(); }
                    outcomes.merge(want == null ? got == null ? "refused by both" : "refused by Orekit only" : got == null ? "refused by Rust only" : "read by both", 1, Integer::sum);
                    if (want == null && got == null || got == null && i >= 6 && stricter(why, new String(file, StandardCharsets.UTF_8))) continue;
                    boolean same = want != null && got != null && want.ae() == got.ae() && want.mu() == got.mu() && want.degree() == got.degree() && want.order() == got.order();
                    if (want != null) values += want.cs().length;
                    if (same) for (int k = 0; k < want.cs().length; k++) same &= Double.compare(want.cs()[k], got.cs()[k]) == 0;
                    if (!same && bad++ < 3) System.out.printf("  %s %d: Orekit %s, Rust %s %s%n", path.getFileName(), i, describe(want), describe(got), why);
                }
                failures += bad;
                System.out.printf("%-4s %s: %s, %,d coefficients, %d files differ%n", bad == 0 ? "PASS" : "FAIL", path.getFileName(), outcomes, values, bad);
            }
        }
        return failures;
    }

    /** Whether only Rust refuses a file for a good reason: SHM files with two tables are not ported, and Orekit skips coefficients whose order is above the degree, or mixes them up if the header has such an order. */
    static boolean stricter(String why, String text) {
        if (!why.startsWith("cannot read line ")) return why.startsWith("there is no") || why.startsWith("there are no");
        String line = why.replaceFirst("cannot read line \\d+: ", "");
        if (line.startsWith("SHM ")) return true;
        String[] tab = line.replaceFirst("^(GRCOF2|GRCOEF|GRDOTA)", "").replaceFirst("DOT", " ").trim().split("\\s+");
        // the header of SHA files
        if (tab.length == 4 && tab[2].matches("\\d+") && tab[3].matches("\\d+") && Integer.parseInt(tab[3]) > Integer.parseInt(tab[2])) return true;
        return tab.length > 1 && tab[0].matches("\\d+") && tab[1].matches("\\d+") && Integer.parseInt(tab[1]) > Integer.parseInt(tab[0]);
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
