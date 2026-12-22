package org.orekit.rust;

import java.util.*;
import java.util.function.DoubleUnaryOperator;
import org.hipparchus.geometry.euclidean.threed.Rotation;
import org.hipparchus.ode.*;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.hipparchus.util.*;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Reproduces, with Java code only, the upstream issues listed in docs/UPSTREAM-FINDINGS.md. */
public final class UpstreamFindings {
    static void worst(String name, double scale, DoubleUnaryOperator fast, DoubleUnaryOperator strict) {
        SplittableRandom r = new SplittableRandom(1);
        double worst = 0, at = 0;
        for (int i = 0; i < 3_000_000; i++) {
            double x = (r.nextDouble() * 2 - 1) * scale, a = fast.applyAsDouble(x), b = strict.applyAsDouble(x);
            double ulps = Math.abs(a - b) / Math.ulp(b);
            if (ulps > worst) { worst = ulps; at = x; }
        }
        System.out.printf("ulp   %-6s |x|<%-7.0e largest difference from StrictMath: %.0f ulp at %s%n", name, scale, worst, at);
    }

    /** Time of the third derivative call, which is the first trial step times a constant. */
    static double firstStep(double end) {
        List<Double> times = new ArrayList<>();
        new DormandPrince853Integrator(1e-9, 1e3, 1e-10, 1e-10).integrate(new OrdinaryDifferentialEquation() {
            public int getDimension() { return 1; }
            public double[] computeDerivatives(double t, double[] y) { times.add(t); return new double[] {1 + 1e4 * t * t}; }
        }, new ODEState(0, new double[] {1}), end);
        return times.get(2) / ((12 - 2 * Math.sqrt(6)) / 135);
    }

    /** Gravity field files in ICGEM 2.0 format, whose terms are valid between dates. */
    static void gravityFile() throws Exception {
        String head = "product_type gravity_field\nformat icgem2.0\nearth_gravity_constant 0.3986004415E+15\nradius 0.6378136460E+07\nmax_degree 3\nerrors no\nnorm fully_normalized\nend_of_head\n";
        String c20 = "gfct 2 0 -4.8e-4 0 20000101.0000 20100101.0000\n", c30 = "gfct 3 0 9e-7 0 20030101.0000 20050101.0000\n";
        String annual = "asin 2 0 1e-10 0 20000101.0000 20100101.0000 1.0\n";
        AbsoluteDate quarter = new AbsoluteDate(2000, 1, 1, TimeScalesFactory.getTT()).shiftedBy(0.25 * Constants.JULIAN_YEAR);
        for (String body : new String[] {c20 + annual + c30, c20 + c30 + annual}) {
            var field = gravity(head + body);
            System.out.println("F9    annual term of 1e-10 on C20, a quarter of a year after its start, with the C30 line " + (body.endsWith(annual) ? "before" : "after")
                + " it: C20 + 4.8e-4 = " + (field.onDate(quarter).getRawCnm(2, 0) + 4.8e-4));
        }
        try {
            System.out.println("F10   C20 five years after the last interval: " + gravity(head + c20).onDate(quarter.shiftedBy(15 * Constants.JULIAN_YEAR)).getRawCnm(2, 0));
        } catch (RuntimeException e) { System.out.println("F10   C20 five years after the last interval: " + e); }
    }

    static RawSphericalHarmonicsProvider gravity(String text) throws Exception {
        ICGEMFormatReader reader = new ICGEMFormatReader("x", true);
        reader.loadData(new java.io.ByteArrayInputStream(text.getBytes()), "x");
        return reader.getProvider(true, 3, 0);
    }

    static void earth() throws Exception {
        UTCScale utc = TimeScalesFactory.getUTC();
        EOPHistory plain = FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true);
        for (double day : new double[] {0, 0.5, 1, 1.5, 2}) {
            AbsoluteDate d = new AbsoluteDate(2027, 12, 2, utc).shiftedBy(day * 86400);
            System.out.printf("F4    %s UT1-UTC = %.6f s, type %s (last row with data: 2027-12-03, blank rows follow)%n", d.toString(utc), plain.getUT1MinusUTC(d), plain.getEopDataType(d));
        }
        AbsoluteDate d = new AbsoluteDate(2024, 3, 1, 7, 13, 0, utc);
        System.out.println("F5    history built without tides: UT1-UTC = " + plain.getUT1MinusUTC(d) + "; its getEOPHistoryWithoutCachedTidalCorrection(): "
            + plain.getEOPHistoryWithoutCachedTidalCorrection().getUT1MinusUTC(d));
        ExactEarth exact = new ExactEarth(true);
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, false);
        double worst = 0;
        for (int i = 0; i < 100; i++) {
            AbsoluteDate t = d.shiftedBy(12345.6 * i);
            worst = Math.max(worst, Rotation.distance(exact.getTransform(t).getRotation(), FramesFactory.getNonInterpolatingTransform(gcrf, itrf, t).getRotation()));
        }
        System.out.println("F6    getNonInterpolatingTransform with tides differs from a chain without any cache by up to " + worst + " rad");
        TimeScale ut1 = TimeScalesFactory.getUT1(IERSConventions.IERS_2010, true);
        AbsoluteDate leap = new AbsoluteDate(2017, 1, 1, utc);
        for (double dt : new double[] {-1.5, -0.5, 0.5}) {
            AbsoluteDate t = leap.shiftedBy(dt);
            System.out.println("F7    " + t.toString(utc) + " UT1-UTC: double version " + plain.getUT1MinusUTC(t) + ", field version "
                + plain.getUT1MinusUTC(new FieldAbsoluteDate<>(Binary64Field.getInstance(), t)).getReal()
                + "; UT1-TAI: " + ut1.offsetFromTAI(t).toDouble() + " and " + ut1.offsetFromTAI(new FieldAbsoluteDate<>(Binary64Field.getInstance(), t)).getReal());
        }
    }

    /** The loader takes the date before "BEGIN MONTHLY_FIT", not "BEGIN MONTHLY_PREDICTED", as the end of the daily values. */
    static void spaceWeather() throws Exception {
        CssiSpaceWeatherData data = new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES);
        UTCScale utc = TimeScalesFactory.getUTC();
        var loader = new CssiSpaceWeatherDataLoader(utc);
        try (var in = java.nio.file.Files.newInputStream(Setup.weather(Setup.orekitData()))) { loader.loadData(in, "weather"); }
        System.out.println("F11   last daily predicted date " + loader.getLastDailyPredictedDate().toString(utc) + ", last date in the file " + loader.getMaxDate().toString(utc));
        for (int day : new int[] {1, 15, 30})
            System.out.println("F11   81-day F10.7 on 2030-06-" + day + ": " + data.getAverageFlux(new AbsoluteDate(2030, 6, day, utc)));
        System.out.println("F11   81-day F10.7 on 2030-07-1: " + data.getAverageFlux(new AbsoluteDate(2030, 7, 1, utc)));
    }

    public static void main(String[] args) throws Exception {
        Setup.orekitData();
        spaceWeather();
        earth();
        gravityFile();
        System.out.println("F8    first trial step for y' = 1 + 10000 t^2, whose backward solution mirrors the forward one: forward " + firstStep(5) + ", backward " + firstStep(-5));
        System.out.println("F1    FastMath.rint(-0.5) = " + FastMath.rint(-0.5) + ", Math.rint(-0.5) = " + Math.rint(-0.5));
        TimeOffset tiny = new TimeOffset(-1e-20);
        System.out.println("F2    new TimeOffset(-1e-20) = " + tiny.getSeconds() + " s + " + tiny.getAttoSeconds() + " as; isZero = " + tiny.isZero()
            + ", toDouble = " + tiny.toDouble() + ", equals ZERO = " + tiny.equals(TimeOffset.ZERO) + ", compareTo ZERO = " + tiny.compareTo(TimeOffset.ZERO));
        TimeOffset neg = new TimeOffset(-1L, 999_999_999_999_999_999L);
        System.out.println("F3    (-1 as) / 2 = " + neg.divide(2).getSeconds() + " s + " + neg.divide(2).getAttoSeconds() + " as; (-1 s) / 3 = "
            + new TimeOffset(-1L, 0L).divide(3).getSeconds() + " s + " + new TimeOffset(-1L, 0L).divide(3).getAttoSeconds() + " as");
        for (double s : new double[] {1, 1e4, 1e9, 1e15}) {
            worst("sin", s, FastMath::sin, StrictMath::sin);
            worst("cos", s, FastMath::cos, StrictMath::cos);
        }
        worst("tan", 1, FastMath::tan, StrictMath::tan);
        worst("atan", 10, FastMath::atan, StrictMath::atan);
        worst("exp", 100, FastMath::exp, StrictMath::exp);
        worst("log", 1e6, x -> FastMath.log(Math.abs(x)), x -> StrictMath.log(Math.abs(x)));
        worst("cbrt", 1e6, FastMath::cbrt, StrictMath::cbrt);
    }
}
