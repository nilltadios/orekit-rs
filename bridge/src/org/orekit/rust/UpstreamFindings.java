package org.orekit.rust;

import java.util.*;
import java.util.function.DoubleUnaryOperator;
import org.hipparchus.geometry.euclidean.threed.Rotation;
import org.hipparchus.ode.*;
import org.hipparchus.ode.events.Action;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.ContinueOnEvent;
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

    static void events() throws Exception {
        UTCScale utc = TimeScalesFactory.getUTC();
        // in Orekit's own test resources (SatCode-entry)
        TLE decaying = new TLE("1 22312U 93002D   06094.46235912  .99999999  81888-5  49949-3 0  3953", "2 22312  62.1486  77.4698 0308723 267.9229  88.7392 15.95744531 98783", utc);
        AbsoluteDate epoch = decaying.getDate();
        for (int day : new int[] {19, 20}) System.out.println("G1    decaying TLE, day " + day + ": " + TLEPropagator.selectExtrapolator(decaying).getPVCoordinates(epoch.shiftedBy(day * 86400.0)));
        for (double hours : new double[] {480, 480.5, 481, 481.5}) {
            TLEPropagator p = TLEPropagator.selectExtrapolator(decaying);
            p.addEventDetector(new NodeDetector(p.getFrame()).withHandler(new ContinueOnEvent()));
            String end;
            try { end = "position " + p.propagate(epoch, epoch.shiftedBy(hours * 3600)).getPosition(); } catch (RuntimeException e) { end = e.toString(); }
            System.out.println("G1    propagation with a NodeDetector for " + hours + " hours ends with " + end);
        }

        TLE low = new TLE("1 49077U 00001A   23076.00000000  .00000000  00000-0  10978-3 0  9994", "2 49077  87.9002 120.8989 0139687 172.7716 258.1274 15.10985291    18", utc);
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        AbsoluteDate from = low.getDate(), to = from.shiftedBy(20 * 86400.0);
        double[][] places = {{48, 11}, {50, 5}, {45, 15}, {52, 13}, {40, -3}, {55, 12}};
        List<AbsoluteDate> log = new ArrayList<>();
        java.util.function.Consumer<TLEPropagator> watch = q -> {
            for (double[] at : places) q.addEventDetector(new ElevationDetector(new TopocentricFrame(earth, new GeodeticPoint(Math.toRadians(at[0]), Math.toRadians(at[1]), 0), "station"))
                .withConstantElevation(Math.toRadians(20)).withHandler((x, d, increasing) -> { log.add(x.getDate()); return Action.CONTINUE; }));
        };
        String[] names = {"a new propagator", "one that first went forward", "one that first went forward, then with new detectors"};
        for (int i = 0; i < 3; i++) {
            TLEPropagator q = TLEPropagator.selectExtrapolator(low);
            watch.accept(q);
            if (i > 0) q.propagate(from, to);
            if (i > 1) { q.clearEventsDetectors(); watch.accept(q); }
            log.clear();
            q.propagate(to, from);
            System.out.println("G2    rises and sets over 6 stations, 20 days backward: " + log.size() + " with " + names[i]);
        }
    }

    public static void main(String[] args) throws Exception {
        Setup.orekitData();
        events();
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
