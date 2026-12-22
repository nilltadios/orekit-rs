package org.orekit.rust;

import java.io.*;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.frames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Prints src/frames/tables.rs: what the three editions of the IERS conventions need beyond src/frames/series.rs, and
 * the transformations between ITRF realizations.
 * Nutation and sidereal time share one table of arguments per edition; each sum keeps Orekit's own order of terms.
 */
public final class GenerateFrameTables {
    /** Drops trailing powers of time whose sine and cosine amplitudes are both zero; they change nothing. */
    static int degree(double[] s, double[] c) {
        int n = s.length;
        while (n > 1 && s[n - 1] == 0 && c[n - 1] == 0) n--;
        return n;
    }

    static String joined(Object... compiled) throws Exception {
        // every distinct argument once, those of the Moon and the Sun first
        Map<List<Integer>, Integer> at = new LinkedHashMap<>();
        for (boolean planets : new boolean[] {false, true}) for (Object c : compiled) for (Object t : (Object[]) GenerateSeries.field(c, "joinedTerms")) {
            List<Integer> m = multipliers(t);
            if (planets != m.subList(6, 15).stream().allMatch(v -> v == 0)) at.putIfAbsent(m, at.size());
        }
        List<List<Integer>> all = new ArrayList<>(at.keySet());
        long near = all.stream().filter(m -> m.subList(6, 15).stream().allMatch(v -> v == 0)).count();
        StringWriter text = new StringWriter();
        PrintWriter out = new PrintWriter(text);
        int sums = 0;
        for (Object c : compiled) sums += ((Object[]) GenerateSeries.field(c, "polynomials")).length;
        out.printf("Series<%d> = Series {%n    near: %d,%n    multipliers: &[%n", sums, near);
        for (int i = 0; i < all.size(); i += 8) {
            StringJoiner columns = new StringJoiner(", ", "        [", "],");
            for (int k = 0; k < 15; k++) {
                int[] column = new int[8];
                for (int j = i; j < Math.min(all.size(), i + 8); j++) column[j - i] = all.get(j).get(k);
                columns.add(Arrays.toString(column));
            }
            out.println(columns);
        }
        out.print("    ],\n    sums: [\n");
        for (Object c : compiled) {
            Object[] terms = (Object[]) GenerateSeries.field(c, "joinedTerms"), polynomials = (Object[]) GenerateSeries.field(c, "polynomials");
            for (int k = 0; k < polynomials.length; k++) {
                StringBuilder flat = new StringBuilder(), high = new StringBuilder();
                int count = 0;
                for (Object t : terms) {
                    double[][] s = (double[][]) GenerateSeries.field(t, "sinCoeff"), o = (double[][]) GenerateSeries.field(t, "cosCoeff");
                    if (s.length <= k || s[k].length == 0) continue;
                    int n = degree(s[k], o[k]);
                    flat.append(count % 6 == 0 ? "\n            " : " ").append('(').append(at.get(multipliers(t))).append(", ").append(s[k][0]).append(", ").append(o[k][0]).append("),");
                    if (n > 1) high.append("\n            (").append(count).append(", &").append(GenerateSeries.list(Arrays.copyOf(s[k], n)))
                        .append(", &").append(GenerateSeries.list(Arrays.copyOf(o[k], n))).append("),");
                    count++;
                }
                out.printf("        Sum {%n        polynomial: &%s,%n        terms: &[%s%n        ],%n        high: &[%s%n        ] },%n",
                    GenerateSeries.list((double[]) GenerateSeries.field(polynomials[k], "coefficients")), flat, high);
            }
        }
        out.println("    ],\n};");
        return text.toString();
    }

    static List<Integer> multipliers(Object term) throws Exception {
        List<Integer> m = new ArrayList<>();
        for (String name : GenerateSeries.NAMES) { Object v = GenerateSeries.field(term, name); m.add(v == null ? 0 : (int) v); }
        return m;
    }

    static String coefficients(Object holder, String name) throws Exception {
        return GenerateSeries.list((double[]) GenerateSeries.field(GenerateSeries.field(holder, name), "coefficients"));
    }

    static String vector(Vector3D v) { return "Vector3::new(" + v.getX() + ", " + v.getY() + ", " + v.getZ() + ")"; }

    static String helmert(HelmertTransformation h) throws Exception {
        PVCoordinates t = (PVCoordinates) GenerateSeries.field(h, "cartesian");
        TimeOffset epoch = h.getEpoch().accurateDurationFrom(new AbsoluteDate(2000, 1, 1, 12, 0, 0, TimeScalesFactory.getTAI()));
        return String.format("Helmert::new(%d, %d, [%s, %s, %s, %s])", epoch.getSeconds(), epoch.getAttoSeconds(), vector(t.getPosition()), vector(t.getVelocity()),
            vector((Vector3D) GenerateSeries.field(h, "rotationVector")), vector((Vector3D) GenerateSeries.field(h, "rotationRate")));
    }

    public static void main(String[] args) throws Exception {
        Setup.orekitData();
        TimeScales ts = org.orekit.data.DataContext.getDefault().getTimeScales();
        PrintStream out = new PrintStream(args[0], "UTF-8");
        out.println("//! Tables of the IERS 1996, 2003 and 2010 conventions that `series.rs` does not have, and transformations between ITRF");
        out.println("//! realizations. Generated by tools/gen_series.sh");
        out.println("//! from Orekit's own compiled series; do not edit.");
        out.println("use super::poisson::{Series, Sum};\nuse super::realizations::{Helmert, ItrfVersion};\nuse crate::math::Vector3;");
        for (IERSConventions c : IERSConventions.values()) {
            String year = c.name().substring(5);
            Object precession = c.getPrecessionFunction(ts);
            out.println("\n/// Precession psi, omega and chi, and mean obliquity; polynomials in Julian centuries.");
            out.printf("pub static PRECESSION_%s: [&[f64]; 4] = [%n    &%s,%n    &%s,%n    &%s,%n    &%s,%n];%n", year, coefficients(precession, "psiA"),
                coefficients(precession, "omegaA"), coefficients(precession, "chiA"), coefficients(c.getMeanObliquityFunction(ts), "epsilonA"));
        }
        IERSConventions old = IERSConventions.IERS_1996, middle = IERSConventions.IERS_2003, recent = IERSConventions.IERS_2010;
        Object xys = middle.getXYSpXY2Function(ts), nutation = middle.getNutationFunction(ts);
        TimeScale tt = ts.getTT();
        out.println("\n/// Polynomials in Julian centuries for the fundamental arguments of the 2003 edition.");
        GenerateSeries.arguments(out, "ARGUMENTS_2003", xys);
        out.println("\n/// Greenwich mean sidereal time minus the Earth rotation angle, 2003 edition.");
        out.println("pub static GMST_MINUS_ERA_2003: &[f64] = &" + coefficients(middle.getGMSTFunction(tt, ts), "minusEO") + ";");
        out.println("\n/// Sine of the mean obliquity at J2000.0, 1996 edition.");
        out.println("pub const SIN_OBLIQUITY_1996: f64 = " + org.hipparchus.util.FastMath.sin(old.getMeanObliquityFunction(ts).value(AbsoluteDate.J2000_EPOCH)) + ";");
        out.println("\n/// Periodic parts of X (before the factor sin(epsilon0)) and Y.");
        out.print("pub static XY_1996: " + joined(GenerateSeries.field(old.getXYSpXY2Function(ts), "xySum")));
        out.print("\npub static XYS_2003: " + joined(GenerateSeries.field(xys, "xys")));
        out.println("\n/// Nutation in longitude and obliquity due to the Moon and Sun, then due to planets; the two longitude sums again in the");
        out.println("/// order used for sidereal time; the equation of the origins without its nutation part.");
        out.print("pub static NUTATION_2003: " + joined(GenerateSeries.field(nutation, "luniSolarSeries"), GenerateSeries.field(nutation, "planetarySeries"),
            GenerateSeries.field(middle.getGASTFunction(tt, null, ts), "psiGstSeries")));
        out.println("\n/// Nutation in longitude and obliquity; longitude again in the order used for sidereal time; the equation of the origins");
        out.println("/// without its nutation part.");
        out.print("pub static NUTATION_2010: " + joined(GenerateSeries.field(recent.getNutationFunction(ts), "psiEpsilonSeries"),
            GenerateSeries.field(recent.getGASTFunction(tt, null, ts), "psiGstSeries")));
        String tides = joined(GenerateSeries.field(recent.getEOPTidalCorrection(ts), "correctionSeries"));
        for (IERSConventions c : new IERSConventions[] {old, middle}) {
            String s = joined(GenerateSeries.field(c.getEOPTidalCorrection(ts), "correctionSeries")), name = "TIDES_" + c.name().substring(5);
            out.println("\n/// Ocean tide corrections of the pole and of UT1.");
            out.print(s.equals(tides) ? "pub use super::series::TIDES as " + name + ";\n" : "pub static " + name + ": " + s);
        }
        out.println("\n/// Every published transformation: from, to, and its parameters.");
        out.println("pub static HELMERT: &[(ItrfVersion, ItrfVersion, Helmert)] = &[");
        for (var p : HelmertTransformation.Predefined.values())
            out.printf("    (ItrfVersion::I%d, ItrfVersion::I%d, %s),%n", p.getOrigin().getYear(), p.getDestination().getYear(), helmert(p.getTransformation(tt)));
        out.println("];");
        TransformProvider pz90 = FramesFactory.getPZ9011(recent, true).getTransformProvider();
        out.println("\n/// From ITRF 2008 to PZ-90.11, the frame of GLONASS.");
        out.println("pub static PZ90_11: Helmert = " + helmert((HelmertTransformation) pz90) + ";");
        out.close();
    }
}
