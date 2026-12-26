package org.orekit.rust;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.orekit.rust.RustGravity.Format;
import org.orekit.time.AbsoluteDate;

import static org.orekit.rust.DamagedFilesParity.*;

/** The part of {@link DamagedFilesParity} for gravity fields and models of the Earth's environment. */
final class DamagedModels {
    private DamagedModels() { }

    /** Two numbers as in files of a format. */
    static String two(Format format) {
        String digits = switch (format) {
            case GRGS -> "  .%012dE-%02d  .%012dE-%02d";
            case SHA -> " 0.%012dE-%02d -0.%012dE-%02d";
            case SHM -> " 0.%012dD-%02d -0.%012dE-%02d";
            default -> " 0.%012de-%02d -.%012dD-%02d";
        };
        return String.format(digits, R.nextLong(1_000_000_000_000L), R.nextInt(3, 12), R.nextLong(1_000_000_000_000L), R.nextInt(3, 12));
    }

    /** A small file with all coefficients. */
    static String gravity(Format format) {
        int degree = R.nextInt(2, 6);
        StringBuilder out = new StringBuilder();
        BiConsumer<String, Boolean> all = (key, some) -> {
            for (int n = 0; n <= degree; n++) for (int m = 0; m <= n; m++) if (n > 1 && !some || R.nextInt(3) == 0) out.append(String.format(key, n, m)).append(two(format)).append(format == Format.GRGS ? "  .1000E-11  .0000E+00\n" : format == Format.ICGEM ? "\n" : "  0.0000E+00  0.0000E+00\n");
        };
        switch (format) {
            case ICGEM -> {
                out.append("product_type gravity_field\nmodelname made_up\nformat icgem").append(pick(List.of("1.0", "2.0"))).append("\nearth_gravity_constant 0.3986004415E+15\nradius 0.6378136460E+07\nmax_degree ").append(degree)
                    .append("\nerrors no\nnorm ").append(pick(List.of("fully_normalized", "unnormalized"))).append("\ntide_system tide_free\nend_of_head =====\n");
                boolean spans = out.indexOf("icgem2") > 0;
                all.accept("gfc %d %d", false);
                String dates = spans ? " 20000101.0000 20100101.0000" : " 20050101";
                if (R.nextBoolean()) for (String at : List.of(" 2 0", " 2 1")) {
                    out.append("gfct").append(at).append(two(format)).append(dates).append("\ntrnd").append(at).append(two(format)).append(spans ? dates : "").append("\nacos").append(at).append(two(format)).append(spans ? dates : "").append(" 1.0\n");
                    if (R.nextBoolean()) out.append("asin").append(at).append(two(format)).append(spans ? dates : "").append(" 0.5\n");
                }
            }
            case SHM -> {
                out.append(String.format("%-49s%s", "FIRST", "SHM     made up\nCMMNT   nothing\nEARTH    0.3986004415E+15 0.6378136460E+07\n"));
                for (int tables = pick(List.of(1, 1, 2)); tables > 0; tables--) {
                    out.append("SHM    ").append(tables == 1 ? degree : R.nextInt(degree, 7)).append("  ").append(degree).append(pick(List.of(" 1.00 fully normalized", " 1.00 Fully Normalized", " 1.00 as they are"))).append(pick(List.of(" inclusive", " exclusive"))).append(" permanent tide\n");
                    all.accept(pick(List.of("GRCOF2 %4d%5d", "GRCOEF %4d%5d")), false);
                    if (R.nextBoolean()) {
                        int start = out.length();
                        all.accept("GRDOTA %4d%5d", true);
                        var drifts = new ArrayList<>(out.substring(start).lines().map(l -> l + " 19970101.0000\n").toList());
                        if (R.nextBoolean()) Collections.reverse(drifts);
                        out.setLength(start);
                        drifts.forEach(out::append);
                    }
                }
            }
            case GRGS -> {
                out.append("FIELD - MADE UP\n AE                  1/F                 GM                  OMEGA\n 0.63781364600000E+070.29825765000000E+030.39860044150000E+150.72921150000000E-04\nREFERENCE DATE : 1997.00\nMAXIMAL DEGREE : ");
                out.append(degree).append("     Sigmas\n L  M DOT CBAR SBAR SIGMA C SIGMA S LIB\n");
                all.accept("%3d%3d   ", false);
                if (R.nextBoolean()) all.accept("%3d%3dDOT", true);
            }
            case EGM, EGM_WGS84 -> all.accept("%5d%5d", false);
            case SHA -> { out.append("  0.3986004415E+15  .6378136460E+07  ").append(degree).append("  ").append(degree).append("\n"); all.accept("%5d%5d", false); }
        }
        return out.toString();
    }

    static boolean gravityGoesOn(Format format, String text, int degree, int order) {
        if (format != Format.EGM && format != Format.EGM_WGS84) return false;
        // Orekit makes room for a coefficient whose order is above its degree until there is no memory left
        for (String line : text.lines().toList()) if (line.length() >= 15) try {
            String[] words = line.trim().split("\\s+");
            int n = Integer.parseInt(words[0]), m = Integer.parseInt(words[1]);
            if (n >= 0 && n <= degree && m <= order && m > n) return true;
        } catch (RuntimeException e) { return false; }
        return false;
    }

    static final RustGravity.Format[] FORMATS = Format.values();

    static Reader gravityReader(Format format) {
        return (name, text) -> {
            int degree = pick(List.of(2, 3, 5, 8)), order = Math.min(degree, pick(List.of(0, 2, 5, 8)));
            boolean normalized = R.nextInt(3) > 0, missing = R.nextInt(3) == 0;
            List<AbsoluteDate> dates = List.of(AbsoluteDate.J2000_EPOCH.shiftedBy(R.nextDouble(0, 3e8)), AbsoluteDate.J2000_EPOCH.shiftedBy(R.nextDouble(-1e9, 1e9)));
            if (gravityGoesOn(format, text, degree, order)) {
                try (RustReading how = RustReading.likeOrekit()) { RustGravity.read(format, text.getBytes(StandardCharsets.UTF_8), degree, order, dates.getFirst(), normalized, missing, how); GnssFilesParity.fail("not refused: " + name); }
                catch (IllegalArgumentException e) { GnssFilesParity.kept.merge("Orekit takes all memory", 1, Integer::sum); }
                return 2;
            }
            return text(name + " " + degree + "x" + order + (normalized ? "" : ", not normalized") + (missing ? ", some may be missing" : ""), text, StandardCharsets.UTF_8,
                all -> dates.stream().map(d -> {
                    var c = GravityFileParity.orekit(format, all, degree, order, d, normalized, missing);
                    if (c == null) throw new IllegalStateException(GravityFileParity.refusal);
                    return describe(c);
                }).collect(Collectors.joining("|")),
                (all, how) -> {
                    // the second one must not note the same problems again
                    try (RustReading again = how == null ? RustReading.strict() : RustReading.likeOrekit()) {
                        return describe(RustGravity.read(format, all, degree, order, dates.getFirst(), normalized, missing, how)) + "|" + describe(RustGravity.read(format, all, degree, order, dates.getLast(), normalized, missing, again));
                    } catch (IllegalArgumentException e) { throw new IOException(e.getMessage()); }
                });
        };
    }

    static String describe(RustGravity.Coefficients c) {
        int order = Math.min(c.order(), c.degree()), n = IntStream.rangeClosed(0, order).map(m -> 2 * Math.max(0, c.degree() - Math.max(2, m) + 1)).sum();
        return c.degree() + "|" + order + "|" + c.ae() + "|" + c.mu() + "|" + Arrays.stream(c.cs()).limit(n).mapToObj(Double::toString).collect(Collectors.joining("|"));
    }

    static void gravity(Format format, int rounds) {
        run("gravity fields, " + format, rounds, () -> gravity(format), gravityReader(format));
    }

    static void onPurpose() {
        GnssFilesParity.likeOrekit = true;
        GnssFilesParity.R = R;
        purposely("a second table, which replaces the first one", () -> gravity(Format.SHM), text -> text, gravityReader(Format.SHM));
        refused("drifts from another date than those of the first table", () -> gravity(Format.SHM), text -> text + text.substring(text.indexOf("\nSHM") + 1).replace("19970101", "19980101"), gravityReader(Format.SHM));
        purposely("the file is empty", () -> "", text -> text, gravityReader(Format.SHA));
        reportPurposes();
        GnssFilesParity.likeOrekit = false;
    }
}
