package org.orekit.rust;

import org.orekit.forces.gravity.NewtonianAttraction;
import org.orekit.attitudes.FrameAlignedProvider;
import org.hipparchus.analysis.differentiation.Gradient;
import org.hipparchus.util.Binary64Field;
import org.hipparchus.util.Binary64;
import org.orekit.control.indirect.shooting.propagation.*;
import org.orekit.control.indirect.shooting.boundary.*;
import org.orekit.control.indirect.shooting.*;
import org.orekit.control.indirect.adjoint.cost.*;
import org.orekit.control.indirect.adjoint.*;
import org.orekit.control.relative.natural.CoEllipticNaturalCircumnavigation;
import org.orekit.control.relative.natural.CWNaturalCircumnavigation;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.*;
import java.nio.file.*;
import java.text.ParseException;
import java.util.function.Supplier;
import java.util.*;
import java.util.function.DoubleUnaryOperator;
import java.util.stream.*;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.analysis.polynomials.SmoothStepFactory;
import org.hipparchus.analysis.solvers.BracketingNthOrderBrentSolver;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.partitioning.RegionFactory;
import org.hipparchus.geometry.spherical.twod.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.linear.*;
import org.hipparchus.ode.*;
import org.hipparchus.ode.events.Action;
import org.hipparchus.ode.nonstiff.*;
import org.hipparchus.optim.nonlinear.vector.leastsquares.GaussNewtonOptimizer;
import org.hipparchus.optim.nonlinear.vector.leastsquares.LeastSquaresOptimizer;
import org.hipparchus.optim.nonlinear.vector.leastsquares.LevenbergMarquardtOptimizer;
import org.hipparchus.util.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.errors.OrekitException;
import org.orekit.estimation.iod.*;
import org.orekit.estimation.leastsquares.BatchLSEstimator;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.filtering.SingleFrequencySmoother;
import org.orekit.estimation.measurements.generation.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.estimation.measurements.modifiers.Bias;
import org.orekit.estimation.measurements.modifiers.PhaseCentersRangeModifier;
import org.orekit.estimation.sequential.*;
import org.orekit.files.ccsds.ndm.*;
import org.orekit.files.ccsds.ndm.cdm.Cdm;
import org.orekit.files.ccsds.ndm.odm.ocm.*;
import org.orekit.files.ccsds.ndm.odm.oem.*;
import org.orekit.files.ccsds.ndm.odm.omm.Omm;
import org.orekit.files.ccsds.ndm.odm.opm.Opm;
import org.orekit.files.ccsds.utils.generation.KvnGenerator;
import org.orekit.files.ilrs.*;
import org.orekit.files.rinex.HatanakaCompressFilter;
import org.orekit.files.rinex.navigation.*;
import org.orekit.files.rinex.observation.*;
import org.orekit.files.sinex.*;
import org.orekit.files.stk.*;
import org.orekit.forces.empirical.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.*;
import org.orekit.models.earth.atmosphere.JB2008;
import org.orekit.gnss.*;
import org.orekit.gnss.antenna.*;
import org.orekit.gnss.attitude.GNSSAttitudeProvider;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.models.earth.displacement.*;
import org.orekit.models.earth.ionosphere.GlobalIonosphereMapModel;
import org.orekit.models.earth.tessellation.*;
import org.orekit.models.earth.troposphere.*;
import org.orekit.models.earth.weather.*;
import org.orekit.orbits.*;
import org.orekit.orbits.cr3bp.*;
import org.orekit.propagation.*;
import org.orekit.propagation.ToleranceProvider;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.conversion.ClassicalRungeKuttaIntegratorBuilder;
import org.orekit.propagation.conversion.DSSTPropagatorBuilder;
import org.orekit.propagation.conversion.DormandPrince853IntegratorBuilder;
import org.orekit.propagation.conversion.KeplerianPropagatorBuilder;
import org.orekit.propagation.conversion.NumericalPropagatorBuilder;
import org.orekit.propagation.conversion.PropagatorBuilder;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.DSSTSolarRadiationPressure;
import org.orekit.propagation.semianalytical.dsst.forces.DSSTZonal;
import org.orekit.propagation.covariance.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.functions.PlaneCrossingFunction;
import org.orekit.propagation.events.handlers.ContinueOnEvent;
import org.orekit.propagation.numerical.EpochDerivativesEquations;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.propagation.numerical.cr3bp.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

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

    /** Infinite times and the last second that there is. */
    static void infiniteOrder() {
        TimeOffset last = new TimeOffset(Long.MAX_VALUE, 5L), first = new TimeOffset(Long.MIN_VALUE, 5L);
        System.out.println("F498 infinity compared with the last second: " + TimeOffset.POSITIVE_INFINITY.compareTo(last) + ", the last second with infinity: " + last.compareTo(TimeOffset.POSITIVE_INFINITY)
            + "; the same in the past: " + TimeOffset.NEGATIVE_INFINITY.compareTo(first) + " and " + first.compareTo(TimeOffset.NEGATIVE_INFINITY));
        AbsoluteDate date = new AbsoluteDate(last);
        System.out.println("F498 FUTURE_INFINITY.isAfter(last): " + AbsoluteDate.FUTURE_INFINITY.isAfter(date) + ", last.isBefore(FUTURE_INFINITY): " + date.isBefore(AbsoluteDate.FUTURE_INFINITY));
    }

    /** A time of almost a second, taken as often as a whole number of 64 bits allows. */
    static void productTooLarge() {
        TimeOffset t = new TimeOffset(0L, 999999999999999999L);
        long times = Long.MAX_VALUE;
        TimeOffset product = t.multiply(times);
        java.math.BigInteger attos = java.math.BigInteger.valueOf(t.getAttoSeconds()).multiply(java.math.BigInteger.valueOf(times));
        java.math.BigInteger given = java.math.BigInteger.valueOf(product.getSeconds()).multiply(java.math.BigInteger.TEN.pow(18)).add(java.math.BigInteger.valueOf(product.getAttoSeconds()));
        System.out.println("F499 " + t + " s times " + times + " is " + product + " s, too small by " + new java.math.BigDecimal(attos.subtract(given), 18) + " s");
    }

    /** Ten positions of an orbit whose semi-major axis is guessed 50 m and whose component ex is guessed 1e-5 too small, for filters with covariances of three sizes. */
    static void smallCovariance() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        var guess = new EquinoctialOrbit(7e6, 1e-3, 1e-3, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, Constants.EIGEN5C_EARTH_MU);
        var truth = new EquinoctialOrbit(7e6 + 50, 1.01e-3, 1e-3, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, Constants.EIGEN5C_EARTH_MU);
        var satellite = new ObservableSatellite(0);
        List<PositionMeasurement> seen = new ArrayList<>();
        for (int i = 0; i < 10; i++) seen.add(new PositionMeasurement(start.shiftedBy(600 * i), truth.shiftedBy(600 * i).getPosition(), 1, 1, satellite));
        double[] sigma = {100, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4};
        for (int rows : new int[] {6, 1}) {
            double[] found = meanFilter(false, guess, Arrays.copyOf(sigma, rows), seen);
            System.out.printf("F500 extended filter over mean elements, covariance with %d rows: the semi-major axis changes by %.3f m, ex by %.3g%n", rows, found[0], found[1]);
        }
        var builder = new NumericalPropagatorBuilder(new EquinoctialOrbitFactory(guess, 1, PositionAngleType.MEAN), new DormandPrince853IntegratorBuilder(0.001, 300, 1));
        try {
            new KalmanEstimatorBuilder().addPropagationConfiguration(builder, new ConstantProcessNoise(MatrixUtils.createRealIdentityMatrix(1), MatrixUtils.createRealMatrix(6, 6))).build();
            System.out.println("F500 extended filter over osculating elements, covariance with 1 row: accepted");
        } catch (OrekitException e) { System.out.println("F500 extended filter over osculating elements, covariance with 1 row: " + e.getMessage()); }
    }

    /** An example of Orekit's tests in which one covariance is replaced by blanks. */
    static void blankCovariance() throws Exception {
        String text = Files.readString(Path.of(System.getProperty("orekit.repo"), "src/test/resources/ccsds/odm/oem/OEMExample3.xml"));
        int start = text.indexOf("<covarianceMatrix>"), end = text.indexOf("</covarianceMatrix>");
        Oem oem = oem(text.substring(0, start) + "<covarianceMatrix> " + text.substring(end));
        System.out.println("F501 OEM with a covarianceMatrix of blanks: covariances " + oem.getSegments().getFirst().getCovarianceMatrices().stream().map(c -> c == null ? "null" : "of " + c.getEpoch()).toList());
    }

    /** y' = -y^3 from 1, whose slope becomes infinite in a step that is much too long. */
    static void infiniteStages() {
        int[] ends = new int[3];
        String first = null;
        for (int i = 0; i < 1000; i++) {
            double h = Math.pow(10, 0.003 * i);
            List<Double> slopes = new ArrayList<>();
            var integrator = new DormandPrince853Integrator(1e-9, 1e3, 1e-10, 1e-10);
            integrator.setInitialStepSize(h);
            try {
                integrator.integrate(new OrdinaryDifferentialEquation() {
                    public int getDimension() { return 1; }
                    public double[] computeDerivatives(double t, double[] y) { double slope = -y[0] * y[0] * y[0]; slopes.add(slope); return new double[] {slope}; }
                }, new ODEState(0, new double[] {1}), 2e3);
                ends[0]++;
            } catch (MathRuntimeException e) {
                // the last 15 slopes are those of the step, after the one at its start
                var step = slopes.subList(slopes.size() - 15, slopes.size());
                boolean unused = step.subList(0, 11).stream().allMatch(Double::isFinite);
                ends[unused ? 1 : 2]++;
                if (unused && first == null) first = "first step of " + h + " s: " + e.getMessage();
            }
        }
        System.out.println("F290 y' = -y^3 with 1000 different first steps: " + ends[0] + " reach the end, " + ends[1] + " stop though only slopes with weight 0 are infinite, " + ends[2] + " stop for others; " + first);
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
        // normalized coefficients that are 1, 2, 3, ... in the file
        for (String limits : List.of("3 3", "3 4", "3 5")) {
            try {
                var reader = new SHAFormatReader("x", false);
                var file = new StringBuilder("0.3986004415E+15 0.6378136460E+07 " + limits + "\n");
                for (int n = 2, i = 1; n < 4; n++) for (int m = 0; m <= n; m++) file.append(n + " " + m + " " + i++ + ".0E+00 0.0E+00 0.0E+00 0.0E+00\n");
                reader.loadData(new java.io.ByteArrayInputStream(file.toString().getBytes()), "x");
                var c = reader.getProvider(true, 3, 3).onDate(quarter);
                System.out.println("F359 SHA file of degree and order " + limits + ": C20 to C22 = " + c.getRawCnm(2, 0) + " " + c.getRawCnm(2, 1) + " " + c.getRawCnm(2, 2)
                    + ", C30 to C33 = " + c.getRawCnm(3, 0) + " " + c.getRawCnm(3, 1) + " " + c.getRawCnm(3, 2) + " " + c.getRawCnm(3, 3));
            } catch (RuntimeException e) { System.out.println("F359 SHA file of degree and order " + limits + ": " + e); }
        }
    }

    /** C20 until 2005 and C30 until 2010. */
    static void missingInterval() throws Exception {
        String text = "product_type gravity_field\nformat icgem2.0\nearth_gravity_constant 0.398E+15\nradius 0.637E+07\nmax_degree 3\nerrors no\nnorm fully_normalized\nend_of_head\n"
            + "gfct 2 0 -4.8e-4 0 20000101.0000 20050101.0000\ngfct 3 0 9e-7 0 20000101.0000 20100101.0000\n";
        for (int year : new int[] {2004, 2006}) {
            var now = gravity(text).onDate(new AbsoluteDate(year, 1, 1, TimeScalesFactory.getTT()));
            System.out.println("F338 in " + year + " C20 = " + now.getRawCnm(2, 0) + ", C30 = " + now.getRawCnm(3, 0));
        }
    }

    /** C20 until 2005 and again from 2010, C30 all the time. */
    static void coveredGap() throws Exception {
        String head = "product_type gravity_field\nformat icgem2.0\nearth_gravity_constant 0.398E+15\nradius 0.637E+07\nmax_degree 3\nerrors no\nnorm fully_normalized\nend_of_head\n";
        String c20 = "gfct 2 0 -4.8e-4 0 20000101.0000 20050101.0000\ngfct 2 0 -4.9e-4 0 20100101.0000 20150101.0000\n", c30 = "gfct 3 0 9e-7 0 20000101.0000 20150101.0000\n";
        for (String body : new String[] {c30 + c20, c20 + c30}) {
            String what = "F339 C30 in 2004, its line " + (body.endsWith(c30) ? "after" : "before") + " those of C20: ";
            try { System.out.println(what + gravity(head + body).onDate(new AbsoluteDate(2004, 1, 1, TimeScalesFactory.getTT())).getRawCnm(3, 0)); }
            catch (RuntimeException e) { System.out.println(what + e); }
        }
    }

    /** Terms that begin later than C20 and end with one of its values: a trend of 0 for C20, and C30. */
    static void replacedSpan() throws Exception {
        String head = "product_type gravity_field\nformat icgem2.0\nearth_gravity_constant 0.398E+15\nradius 0.637E+07\nmax_degree 3\nerrors no\nnorm fully_normalized\nend_of_head\n";
        String value = "gfct 2 0 -4.8e-4 0 20000101.0000 20050101.0000\n", next = "gfct 2 0 -4.9e-4 0 20050101.0000 20100101.0000\n", trend = "trnd 2 0 0.0 0 20030101.0000 20050101.0000\n";
        for (String body : new String[] {value + next, value + next + trend, value + trend + next}) {
            String lines = body.equals(value + next) ? "without a trend" : body.endsWith(trend) ? "trend after all values" : "trend after its value";
            try { System.out.println("F277 C20 in 2006, " + lines + ": " + gravity(head + body).onDate(new AbsoluteDate(2006, 4, 1, TimeScalesFactory.getTT())).getRawCnm(2, 0)); }
            catch (org.orekit.errors.OrekitException e) { System.out.println("F277 " + lines + ": " + e.getMessage()); }
        }
        // C20 until 2003, and maybe with another value afterwards
        String first = "gfct 2 0 1e-6 0 19810101.0000 20030101.0000\n", second = "gfct 2 0 2e-6 0 20030101.0000 20130101.0000\n", c30 = "gfct 3 0 3e-6 0 19900101.0000 20030101.0000\n";
        for (String body : new String[] {first + second, c30 + first + second, first + second + c30, first, first + c30}) {
            String what = "F277 C20 in 2008, given until " + (body.contains(second) ? "2013" : "2003") + ", " + (!body.contains(c30) ? "without C30" : "the line of C30 " + (body.endsWith(c30) ? "last" : "first")) + ": ";
            try { System.out.println(what + gravity(head + body).onDate(new AbsoluteDate(2008, 6, 1, TimeScalesFactory.getTT())).getRawCnm(2, 0)); }
            catch (RuntimeException e) { System.out.println(what + e); }
        }
    }

    /** Files of degree 3 in which the line of C31 has degree and order exchanged. */
    static void exchangedOrder() throws Exception {
        StringBuilder grgs = new StringBuilder("FIELD - X\n AE 1/F GM OMEGA\n0.637D+070.298D+030.398D+150.729D-04\nREFERENCE DATE : 1997.00\nMAXIMAL DEGREE : 3 X\n L  M DOT CBAR SBAR SIGMA C SIGMA S\n");
        StringBuilder shm = new StringBuilder(String.format("%-49sSHM    %n", "FIRST ") + "EARTH 0.398D+15 0.637D+07\nSHM 3 3 1.00 fully normalized\n"), egm = new StringBuilder();
        StringBuilder icgem = new StringBuilder("product_type gravity_field\nformat icgem1.0\nearth_gravity_constant 0.398E+15\nradius 0.637E+07\nmax_degree 3\nerrors no\nnorm fully_normalized\nend_of_head\n");
        for (int n = 0; n < 4; n++) for (int m = 0; m <= n; m++) {
            int a = n == 3 && m == 1 ? 1 : n, b = n == 3 && m == 1 ? 3 : m;
            grgs.append(String.format("%3d%3d    .100E-05 .000E+00 .1E-11 .0E+00%n", a, b));
            shm.append("GRCOF2 " + a + " " + b + " 0.1D-05 0.0D+00 0.0 0.0\n");
            icgem.append("gfc " + a + " " + b + " 0.1E-05 0.0E+00\n");
            egm.append(a + " " + b + " 0.1E-05 0.0E+00 0.0 0.0\n");
        }
        for (boolean missing : new boolean[] {true, false}) {
            Map<PotentialCoefficientsReader, StringBuilder> files = new LinkedHashMap<>();
            files.put(new GRGSFormatReader("x", missing), grgs);
            files.put(new SHMFormatReader("x", missing), shm);
            files.put(new ICGEMFormatReader("x", missing), icgem);
            files.put(new EGMFormatReader("x", missing), egm);
            files.forEach((reader, text) -> {
                String what = "F337 " + reader.getClass().getSimpleName() + ", missing coefficients " + (missing ? "allowed" : "refused") + ", C31 given as C13: ";
                try {
                    reader.loadData(new java.io.ByteArrayInputStream(text.toString().getBytes()), "x");
                    System.out.println(what + reader.getProvider(true, 3, 3).onDate(AbsoluteDate.J2000_EPOCH).getRawCnm(3, 1));
                } catch (Exception | OutOfMemoryError e) { System.out.println(what + e); }
            });
        }
    }

    static RawSphericalHarmonicsProvider gravity(String text) throws Exception {
        ICGEMFormatReader reader = new ICGEMFormatReader("x", true);
        reader.loadData(new java.io.ByteArrayInputStream(text.getBytes()), "x");
        return reader.getProvider(true, 3, 0);
    }

    /** An ocean tide model given as text, with the coefficients in the format of fes2004_Cnm-Snm.dat. */
    static double c30(String text) throws Exception {
        FESCnmSnmReader reader = new FESCnmSnmReader("x", 1e-11);
        reader.setMaxParseDegree(3);
        reader.setMaxParseOrder(1);
        reader.loadData(new java.io.ByteArrayInputStream(text.getBytes()), "x");
        double[][] c = new double[4][4], s = new double[4][4];
        var arguments = IERSConventions.IERS_2010.getNutationArguments(TimeScalesFactory.getTT());
        for (OceanTidesWave wave : reader.getWaves()) wave.addContribution(arguments.evaluateAll(AbsoluteDate.J2000_EPOCH), c, s);
        return c[3][0];
    }

    static void tides() throws Exception {
        String line = " 65.455 Mm    2   0   1.0   0.0   0.0   0.0\n 65.455 Mm    3   1   1.0   0.0   0.0   0.0\n";
        System.out.println("F12   ocean tide wave with only (2,0) and (3,1) in the file: its part of C30 is " + c30(line)
            + "; with a line of zeros for (3,0) it is " + c30(line + " 65.455 Mm    2   1   0.0   0.0   0.0   0.0\n 65.455 Mm    3   0   0.0   0.0   0.0   0.0\n"));
        try { GravityFieldFactory.getOceanTidesWaves(4, 5); }
        catch (org.orekit.errors.OrekitException e) { System.out.println("F13   getOceanTidesWaves(4, 5) with fes2004_Cnm-Snm.dat (up to 100x100) present: " + e.getMessage()); }
        UTCScale utc = TimeScalesFactory.getUTC();
        EOPHistory eop = FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true);
        TimeVectorFunction pole = IERSConventions.IERS_2010.getSolidPoleTide(eop);
        for (int year : new int[] {2005, 2015, 2024}) {
            AbsoluteDate d = new AbsoluteDate(year, 1, 1, utc);
            double[] v = pole.value(d);
            // the two equations of getSolidPoleTide solved for m1 and m2
            double k = -1.333e-9, r = 0.0115, m1 = (v[0] - r * v[1]) / k / (1 + r * r), m2 = (v[1] + r * v[0]) / k / (1 + r * r);
            double as = Constants.ARC_SECONDS_TO_RADIANS;
            System.out.printf("F14   %d: mean pole used for the pole tide x = %.1f, y = %.1f mas%n", year,
                (eop.getPoleCorrection(d).getXp() / as - m1) * 1000, (m2 + eop.getPoleCorrection(d).getYp() / as) * 1000);
        }
    }

    static PVCoordinates dayLater(Orbit o, OrbitParamsType set, double dP, Frame itrf, NormalizedSphericalHarmonicsProvider field) {
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(dP).getTolerances(o, set, PositionAngleType.ECCENTRIC);
        NumericalPropagator p = PropagationParity.java(new CartesianOrbit(o), tol, itrf, field);
        p.setOrbitParamsType(set);
        p.setPositionAngleType(PositionAngleType.ECCENTRIC);
        return p.propagate(o.getDate().shiftedBy(86400)).getPVCoordinates();
    }

    static void tolerances() throws Exception {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var field = GravityFieldFactory.getConstantNormalizedProvider(36, 36, date);
        Frame usual = FramesFactory.getITRF(IERSConventions.IERS_2010, true), exact = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        Orbit o = new KeplerianOrbit(7e6 / (1 - 0.002), 0.002, 0.6, 1, 2, 3, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, field.getMu());
        Orbit low = new CartesianOrbit(new KeplerianOrbit(6.9e6, 0.002, 0.6, 1, 2, 3, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, field.getMu()));
        var truth = dayLater(o, OrbitParamsType.CARTESIAN, 1e-4, usual, field).getPosition();
        for (OrbitParamsType set : List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.EQUINOCTIAL)) {
            for (double dP : new double[] {1, 0.01}) System.out.printf("F23   %s, tolerance %s m: %.1f m off after a day%n", set, dP, dayLater(o, set, dP, usual, field).getPosition().subtract(truth).getNorm());
            System.out.printf("F23   %s, tolerance 1 m: usual and exact Earth frame lead to positions %.1e m apart%n", set,
                dayLater(low, set, 1, usual, field).getPosition().subtract(dayLater(low, set, 1, exact, field).getPosition()).getNorm());
        }
    }

    static void elements() {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        for (double e : new double[] {0.99, 0.9999, 0.99999}) {
            int[] thrown = new int[3];
            for (int i = 0; i < 100_000; i++) {
                double ex = e * Math.cos(0.7), ey = e * Math.sin(0.7), angle = -Math.PI + 2 * Math.PI * (i + 0.5) / 100_000, a = 7e6 / (1 - e);
                Orbit[] orbits = {new CircularOrbit(a, ex, ey, 1, 0, angle, PositionAngleType.TRUE, gcrf, date, mu),
                    new EquinoctialOrbit(a, ex, ey, 0.5, 0, angle, PositionAngleType.TRUE, gcrf, date, mu), new KeplerianOrbit(a, e, 1, 0.7, 0, angle, PositionAngleType.TRUE, gcrf, date, mu)};
                for (int k = 0; k < 3; k++) try { orbits[k].shiftedBy(1.0).getPosition(); } catch (RuntimeException x) { thrown[k]++; }
            }
            System.out.println("F22   e = " + e + ", shifted by 1 s from 100,000 places: CircularOrbit throws " + thrown[0] + " times, EquinoctialOrbit " + thrown[1] + ", KeplerianOrbit " + thrown[2]);
        }
        for (double i : new double[] {Math.PI - 1e-9, Math.PI})
            System.out.println("F21   i = " + i + ": KeplerianOrbit at " + new KeplerianOrbit(7e6, 0, i, 0, 0, 1, PositionAngleType.TRUE, gcrf, date, mu).getPosition()
                + ", CircularOrbit at " + new CircularOrbit(7e6, 0, 0, i, 0, 1, PositionAngleType.TRUE, gcrf, date, mu).getPosition());
        Orbit o = new EquinoctialOrbit(2.6e7, 0.7, 0, 0.5, 0, 0, PositionAngleType.TRUE, gcrf, date, mu);
        for (PositionAngleType type : PositionAngleType.values()) {
            double[] pv = {10, 10, 10, 10 * mu / (o.getVelocity().getNorm() * o.getPosition().getNorm2Sq())};
            double[][] jacobian = new double[6][6];
            o.getJacobianWrtCartesian(type, jacobian);
            double want = 0;
            for (int j = 0; j < 6; j++) want += Math.abs(jacobian[5][j]) * pv[Math.min(j, 3)];
            System.out.println("F20   tolerance of the " + type + " longitude argument for 10 m at perigee, e = 0.7: "
                + ToleranceProvider.getDefaultToleranceProvider(10).getTolerances(o, OrbitParamsType.EQUINOCTIAL, type)[0][5] + " rad; from the Jacobian for this angle: " + want);
        }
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

    static final double RE = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, MU = Constants.EIGEN5C_EARTH_MU;
    static final double[] C = {0, 0, Constants.EIGEN5C_EARTH_C20, Constants.EIGEN5C_EARTH_C30, Constants.EIGEN5C_EARTH_C40, Constants.EIGEN5C_EARTH_C50, 0};

    static KeplerianOrbit orbit(double e, double i, double node, double anomaly) {
        return new KeplerianOrbit(7.2e6 / (1 - e), e, i, 0.5, node, anomaly, PositionAngleType.MEAN, FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, MU);
    }

    /** With zonal terms multiplied by a factor. */
    static BrouwerLyddanePropagator brouwer(Orbit o, PropagationType type, double k, double tolerance) {
        return new BrouwerLyddanePropagator(o, new FrameAlignedProvider(o.getFrame()), 1000, RE, MU, k * C[2], k * C[3], k * C[4], k * C[5], type, 0, tolerance, 200);
    }

    static EcksteinHechlerPropagator eckstein(Orbit o, PropagationType type, double k) {
        return new EcksteinHechlerPropagator(o, new FrameAlignedProvider(o.getFrame()), 1000, RE, MU, k * C[2], k * C[3], k * C[4], k * C[5], 0, type);
    }

    /** Largest difference between velocity and the derivative of position over 100 dates. */
    static double velocityError(AbstractAnalyticalPropagator p) {
        double worst = 0;
        for (int j = 0; j < 100; j++) {
            AbsoluteDate d = AbsoluteDate.J2000_EPOCH.shiftedBy(97.0 * j);
            Vector3D[] x = new Vector3D[4];
            for (int k = 0; k < 4; k++) x[k] = p.propagateOrbit(d.shiftedBy(new double[] {-2, -1, 1, 2}[k])).getPosition();
            worst = Math.max(worst, new Vector3D(8 / 12.0, x[2].subtract(x[1]), -1 / 12.0, x[3].subtract(x[0])).distance(p.propagateOrbit(d).getVelocity()));
        }
        return worst;
    }

    static void analytical() {
        for (double e : new double[] {0.002, 0.3}) {
            KeplerianOrbit o = orbit(e, 1.7, 1, 0.7);
            boolean low = e < 0.1;
            for (double k : new double[] {1, 1e-3}) System.out.printf("F15   e = %.3f, zonal terms times %.3f: velocity and derivative of position differ by up to %.2g m/s in Brouwer-Lyddane%s%n", e, k,
                velocityError(brouwer(o, PropagationType.MEAN, k, 1e-10)), low ? String.format(", %.1g in Eckstein-Hechler", velocityError(eckstein(o, PropagationType.MEAN, k))) : "");
            BrouwerLyddanePropagator bl = brouwer(o, PropagationType.OSCULATING, 1, 1e-10);
            NumericalPropagator num = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 100, 1e-6, 1e-9));
            num.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            num.addForceModel(new HolmesFeatherstoneAttractionModel(o.getFrame(), GravityFieldFactory.getNormalizedProvider(GravityFieldFactory.getUnnormalizedProvider(RE, MU,
                TideSystem.UNKNOWN, new double[][] {{0}, {0}, {C[2]}, {C[3]}, {C[4]}, {C[5]}}, new double[6][1]))));
            num.setInitialState(new SpacecraftState(o));
            for (double t : new double[] {0, 600, 3000, 20000}) {
                AbsoluteDate d = o.getDate().shiftedBy(t);
                Vector3D x = num.propagate(d).getPosition();
                System.out.printf("F15   e = %.3f, distance to numerical integration of the same terms after %5.0f s: Brouwer-Lyddane %.0f m%s%n", e, t, x.distance(bl.propagateOrbit(d).getPosition()),
                    low ? String.format(", Eckstein-Hechler %.0f m", x.distance(eckstein(o, PropagationType.OSCULATING, 1).propagateOrbit(d).getPosition())) : "");
            }
        }
        for (double tolerance : new double[] {1e-13, 1e-10}) {
            SplittableRandom r = new SplittableRandom(1);
            int failed = 0;
            for (int i = 0; i < 1000; i++) {
                try { brouwer(orbit(2e-3 * r.nextDouble(), 0.2 + 2.7 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble()), PropagationType.OSCULATING, 1, tolerance); }
                catch (RuntimeException e) { if (failed++ == 0) System.out.println("F15 F17 200 iterations allowed: " + e.getMessage()); }
            }
            System.out.println("F15   no Brouwer-Lyddane mean elements with tolerance " + tolerance + " for " + failed + " of 1000 orbits with e < 0.002");
        }
        for (double degrees : new double[] {179.9, 180}) System.out.println("F16   Brouwer-Lyddane from mean elements, e = 0.1, i = " + degrees + " degrees: position after 1000 s = "
            + brouwer(orbit(0.1, Math.toRadians(degrees), 1, 0.7), PropagationType.MEAN, 1, 1e-13).propagateOrbit(AbsoluteDate.J2000_EPOCH.shiftedBy(1000)).getPosition());
    }

    static void events() throws Exception {
        UTCScale utc = TimeScalesFactory.getUTC();
        // in Orekit's own test resources (SatCode-entry)
        TLE decaying = new TLE("1 22312U 93002D   06094.46235912  .99999999  81888-5  49949-3 0  3953", "2 22312  62.1486  77.4698 0308723 267.9229  88.7392 15.95744531 98783", utc);
        AbsoluteDate epoch = decaying.getDate();
        for (int day : new int[] {19, 20}) System.out.println("F18   decaying TLE, day " + day + ": " + TLEPropagator.selectExtrapolator(decaying).getPVCoordinates(epoch.shiftedBy(day * 86400.0)));
        for (double hours : new double[] {480, 480.5, 481, 481.5}) {
            TLEPropagator p = TLEPropagator.selectExtrapolator(decaying);
            p.addEventDetector(new NodeDetector(p.getFrame()).withHandler(new ContinueOnEvent()));
            String end;
            try { end = "position " + p.propagate(epoch, epoch.shiftedBy(hours * 3600)).getPosition(); } catch (RuntimeException e) { end = e.toString(); }
            System.out.println("F18   propagation with a NodeDetector for " + hours + " hours ends with " + end);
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
            System.out.println("F19   rises and sets over 6 stations, 20 days backward: " + log.size() + " with " + names[i]);
        }
    }

    /** Event detectors and the attitudes they look at. */
    static void detectors() throws Exception {
        Frame gcrf = FramesFactory.getGCRF();
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        AbsoluteDate t0 = new AbsoluteDate(2023, 3, 17, TimeScalesFactory.getUTC());
        double mu = Constants.EIGEN5C_EARTH_MU;
        AttitudeProvider nadir = new NadirPointing(gcrf, earth);
        int bad = 0;
        String why = "";
        for (int i = 0; i < 2000; i++) {
            Orbit far = new KeplerianOrbit(1e9, 0.1, 0.5, 0.3, 0.5, i * 0.00314, PositionAngleType.MEAN, gcrf, t0.shiftedBy(i * 10), mu);
            nadir.getAttitudeRotation(far, far.getDate(), gcrf);
            try { nadir.getAttitude(far, far.getDate(), gcrf); } catch (RuntimeException e) { bad++; why = e.getMessage(); }
        }
        System.out.println("F75    NadirPointing on an orbit with a = 1e9 m: getAttitude fails at " + bad + " of 2000 places (" + why + "), getAttitudeRotation at none");

        Orbit low = new KeplerianOrbit(7e6, 0.001, 0.9, 0, 0, 0, PositionAngleType.MEAN, gcrf, t0, mu);
        for (boolean combined : new boolean[] {false, true}) {
            NumericalPropagator p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 100, 1e-3, 1e-9));
            p.setInitialState(new SpacecraftState(low).withMass(500));
            var latest = new org.orekit.propagation.events.handlers.RecallLastOccurrence(new ContinueOnEvent());
            EventDetector d = new DateDetector(t0.shiftedBy(100));
            p.addEventDetector(combined ? BooleanDetector.andCombine(d, new DateDetector(t0.shiftedBy(50))).withHandler(latest) : new DateDetector(t0.shiftedBy(100)).withHandler(latest));
            p.addEventDetector(new ImpulseManeuver(new DateDetector(t0.shiftedBy(200)), new Vector3D(1, 0, 0), 300));
            p.propagate(t0.shiftedBy(300));
            System.out.println("F76    event at 100 s, impulse at 200 s, latest event according to the handler of " + (combined ? "a BooleanDetector: " : "a DateDetector: ") + latest.getLastOccurrence());
        }

        var view = new org.orekit.geometry.fov.CircularFieldOfView(Vector3D.PLUS_K, 1, 0);
        var station = new TopocentricFrame(earth, new GeodeticPoint(0, 0, 0), "station");
        // the target is wider than its distance, so the function is not a number
        EventDetector wide = new FieldOfViewDetector(station, 2e7, org.orekit.propagation.events.VisibilityTrigger.VISIBLE_ONLY_WHEN_FULLY_IN_FOV, view).withHandler(new ContinueOnEvent());
        for (boolean filtered : new boolean[] {false, true}) {
            KeplerianPropagator p = new KeplerianPropagator(low);
            p.addEventDetector(filtered ? new EventSlopeFilter<>(wide, FilterType.TRIGGER_ONLY_INCREASING_EVENTS) : wide);
            Thread run = new Thread(() -> p.propagate(t0.shiftedBy(600)));
            run.setDaemon(true);
            run.start();
            run.join(5000);
            System.out.println("F77    600 s with a detector that is not a number" + (filtered ? ", in an EventSlopeFilter: " : ": ") + (run.isAlive() ? "still running after 5 s" : "finished"));
        }
    }

    static org.orekit.data.DataSource text(String text) { return new org.orekit.data.DataSource("x", () -> new java.io.ByteArrayInputStream(text.getBytes())); }

    static Oem oem(String text) { return new ParserBuilder().withMu(Constants.EIGEN5C_EARTH_MU).buildOemParser().parse(text(text)); }

    /** What reading an orbit ephemeris message gives, one item per segment. */
    static String segments(String text) {
        try {
            StringBuilder b = new StringBuilder();
            for (OemSegment s : oem(text).getSegments()) {
                PVCoordinates first = s.getCoordinates().get(0);
                b.append(" [").append(s.getCoordinates().size()).append(" states, the first at ").append(s.getCoordinates().get(0).getDate()).append(" x = ").append(first.getPosition().getX())
                    .append(", ").append(s.getCovarianceMatrices().size()).append(" covariances]");
            }
            return b.toString();
        } catch (RuntimeException e) { return " " + e; }
    }

    /** Orbit files that are damaged or not fully used. */
    static void ephemerisFiles() throws Exception {
        String head = "CCSDS_OEM_VERS = 2.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = TEST\n";
        String meta = "META_START\nOBJECT_NAME = SAT\nOBJECT_ID = 2020-001A\nCENTER_NAME = EARTH\nREF_FRAME = GCRF\nTIME_SYSTEM = UTC\n"
            + "START_TIME = 2020-01-01T00:00:00\nSTOP_TIME = 2020-01-01T00:03:00\nINTERPOLATION = HERMITE\nINTERPOLATION_DEGREE = 1\nMETA_STOP\n";
        StringBuilder states = new StringBuilder();
        for (int i = 0; i < 4; i++) states.append(String.format(Locale.US, "2020-01-01T00:0%d:00 %.6f %.6f 0 %.9f %.9f 0%n", i, 7000 * Math.cos(0.06 * i), 7000 * Math.sin(0.06 * i), -7 * Math.sin(0.06 * i), 7 * Math.cos(0.06 * i)));
        String covariance = "COVARIANCE_START\nEPOCH = 2020-01-01T00:00:00\n1\n0 1\n0 0 1\n0 0 0 1\n0 0 0 0 1\n0 0 0 0 0 1\nCOVARIANCE_STOP\n";
        System.out.println("F24   OEM with 2 segments:" + segments(head + meta + states + covariance + meta + states));
        System.out.println("F24   without the states of the first:" + segments(head + meta + meta + states));
        System.out.println("F24   cut off within the covariance:" + segments(head + meta + states + covariance.substring(0, covariance.indexOf("0 0 0 1"))));
        System.out.println("F24   cut off before the states:" + segments(head + meta));

        String[] keys = {"X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"};
        StringBuilder xml = new StringBuilder("<?xml version=\"1.0\"?>\n<oem id=\"CCSDS_OEM_VERS\" version=\"2.0\"><header><CREATION_DATE>2020-01-01T00:00:00</CREATION_DATE><ORIGINATOR>TEST</ORIGINATOR></header><body><segment><metadata>");
        for (String line : meta.split("\n")) if (line.contains("=")) xml.append(line.replaceAll("(\\w+) = (.*)", "<$1>$2</$1>"));
        xml.append("</metadata><data>");
        for (String line : states.toString().lines().toList()) {
            String[] f = line.split(" ");
            xml.append("<stateVector><EPOCH>").append(f[0]).append("</EPOCH>");
            for (int k = 0; k < 6; k++) xml.append('<').append(keys[k]).append('>').append(f[k + 1]).append("</").append(keys[k]).append('>');
            xml.append("</stateVector>");
        }
        xml.append("</data></segment></body></oem>");
        System.out.println("F25   OEM in XML:" + segments(xml.toString()));
        System.out.println("F25   without the first X:" + segments(xml.toString().replaceFirst("<X>[^<]*</X>", "")));
        System.out.println("F25   without the first EPOCH:" + segments(xml.toString().replaceFirst("<EPOCH>[^<]*</EPOCH>", "")));

        AbsoluteDate middle = new AbsoluteDate(2020, 1, 1, 0, 1, 30, TimeScalesFactory.getUTC());
        for (String method : new String[] {"HERMITE", "LAGRANGE", "LINEAR"}) {
            OemSegment s = oem(head + meta.replace("HERMITE", method) + states).getSegments().get(0);
            System.out.println("F26   INTERPOLATION = " + method + ", degree 1: position between two states " + s.getPropagator().getPosition(middle, s.getInertialFrame()));
        }

        StringBuilder written = new StringBuilder();
        new WriterBuilder().buildOemWriter().writeMessage(new KvnGenerator(written, 20, "x", 0, 0), oem(head + meta + states.toString().replaceFirst(" 0 ", " NaN ")));
        System.out.println("F27   state with a NaN as written: " + written.toString().lines().filter(l -> l.contains("null")).findFirst().orElse("") + "; read again:" + segments(written.toString()));

        String cpf = "H1 CPF  1  TST 2020  1  1  1  0011 sat\nH2  1234567 1234    12345 2020  1  1  0  0  0 2020  1  1  0  3  0    60 1 1  0 0 0\nH9\n";
        StringBuilder records = new StringBuilder();
        for (int i = 0; i < 4; i++) records.append(String.format(Locale.US, "10 0 58849 %d.0 0 %.3f %.3f 0.000%n20 0 1000.0 2000.0 3000.0%n", 60 * i, 7e6 * Math.cos(0.06 * i), 7e6 * Math.sin(0.06 * i)));
        for (boolean typo : new boolean[] {false, true}) {
            CPF file = new CPFParser(Constants.EIGEN5C_EARTH_MU, 2, IERSConventions.IERS_2010, TimeScalesFactory.getUTC(), org.orekit.data.DataContext.getDefault().getFrames())
                .parse(text(cpf + (typo ? records.toString().replace("10 0 58849 60.0", "1O 0 58849 60.0") : records) + "99\n"));
            var segment = file.getSatellites().get("1234567").getSegments().get(0);
            var point = segment.getCoordinates().get(1);
            System.out.println("F28   CPF" + (typo ? " with 1O for 10 in the second position record: " : ": ") + segment.getCoordinates().size() + " positions; second velocity in the file " + point.getVelocity()
                + ", interpolated at the same date " + segment.getPropagator().getPVCoordinates(point.getDate(), segment.getFrame()).getVelocity());
        }

        try {
            new CPFParser().parse(text(cpf + "00\n" + records + "99\n"));
            System.out.println("F28   CPF with an empty comment: read");
        } catch (RuntimeException e) { System.out.println("F28   CPF with an empty comment: " + e); }

        Map<STKEphemerisFile.STKCoordinateSystem, Frame> frames = new EnumMap<>(STKEphemerisFile.STKCoordinateSystem.class);
        frames.put(STKEphemerisFile.STKCoordinateSystem.ICRF, FramesFactory.getGCRF());
        String stk = "stk.v.12.0\nBEGIN Ephemeris\nNumberOfEphemerisPoints 1000\nScenarioEpoch 01 Jan 2020 00:00:00.000\nInterpolationSamplesM1 1\nCoordinateSystem ICRF\nEphemerisTimePos\n"
            + "0 7e6 0 0\n60 7e6 4e5 0\n120 7e6 8e5 0\nEND Ephemeris\n";
        System.out.println("F29   STK file that announces 1000 points: " + new STKEphemerisFileParser("sat", Constants.EIGEN5C_EARTH_MU, TimeScalesFactory.getUTC(), frames).parse(text(stk))
            .getSatellites().get("sat").getSegments().get(0).getCoordinates().size() + " points read");
    }

    /** Changes a position computed with the usual equations into one of a geostationary BeiDou satellite, dt after the reference time. */
    static Vector3D geostationary(Vector3D x, double dt) {
        Rotation turn = new Rotation(Vector3D.PLUS_K, GNSSConstants.BEIDOU_AV * dt, RotationConvention.VECTOR_OPERATOR);
        Rotation tilt = new Rotation(Vector3D.PLUS_I, Math.toRadians(5), RotationConvention.VECTOR_OPERATOR);
        return turn.applyInverseTo(tilt.applyTo(turn.applyTo(x)));
    }

    static GLONASSFdmaNavigationMessage copy(GLONASSFdmaNavigationMessage m) {
        var c = new GLONASSFdmaNavigationMessage();
        c.setPRN(m.getPRN()); c.setDate(m.getDate()); c.setToc(m.getToc()); c.setTime(m.getTime());
        c.setX(m.getX()); c.setY(m.getY()); c.setZ(m.getZ());
        c.setXDot(m.getXDot()); c.setYDot(m.getYDot()); c.setZDot(m.getZDot());
        c.setXDotDot(m.getXDotDot()); c.setYDotDot(m.getYDotDot()); c.setZDotDot(m.getZDotDot());
        return c;
    }

    static RinexNavigation navigation(String text) throws java.io.IOException {
        return new RinexNavigationParser().parse(new DataSource("x", () -> new java.io.ByteArrayInputStream(text.getBytes())));
    }

    static void gnss() throws Exception {
        java.nio.file.Path folder = java.nio.file.Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss/navigation");
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true), pz90 = FramesFactory.getPZ9011(IERSConventions.IERS_2010, true);
        AttitudeProvider attitude = FrameAlignedProvider.of(gcrf);

        for (var list : navigation(Files.readString(folder.resolve("Example_Beidou_Rinex400.n"))).getBeidouLegacyNavigationMessages().values()) {
            var one = list.get(0);
            var two = list.get(1);
            var p = new GNSSPropagator<>(one, gcrf, itrf, attitude, 1000);
            var q = new GNSSPropagator<>(two, gcrf, itrf, attitude, 1000);
            for (double t : new double[] {0, 3600}) {
                AbsoluteDate d = one.getDate().shiftedBy(t);
                Vector3D x = p.propagateInEcef(d).getPosition(), y = q.propagateInEcef(d).getPosition();
                System.out.printf("F30   BeiDou C%02d (%s), messages with reference times one hour apart, %4.0f s after the first: positions differ by %.1f m%s%n", one.getPrn(), one.isD2() ? "D2, geostationary" : "D1", t, x.distance(y),
                    one.isD2() ? String.format(", by %.1f m with the rotations for geostationary satellites", geostationary(x, t).distance(geostationary(y, t - 3600))) : "");
            }
        }

        TimeScale moscow = TimeScalesFactory.getGLONASS();
        var glonass = navigation(Files.readString(folder.resolve("brdc0130.22g"))).getGlonassNavigationMessages().values();
        for (int mode = 0; mode < 3; mode++) {
            List<Double> same = new ArrayList<>(), next = new ArrayList<>();
            for (var list : glonass) for (int i = 0; i + 1 < list.size(); i++) {
                var from = list.get(i);
                var to = list.get(i + 1);
                double dt = to.getDate().durationFrom(from.getDate());
                if (dt <= 0 || dt > 1800 || from.getHealth() != 0 || to.getHealth() != 0) continue;
                GLONASSDate start = new GLONASSDate(from.getDate(), moscow), end = new GLONASSDate(to.getDate(), moscow);
                var m = copy(from);
                if (mode > 0) { m.setXDotDot(0); m.setYDotDot(0); m.setZDotDot(0); }
                if (mode > 1) m.setTime(start.getSecInDay());
                Vector3D x = m.getPropagator(60, DataContext.getDefault(), attitude, gcrf, 1000).propagate(to.getDate()).getPosition(pz90);
                (start.getDayNumber() == end.getDayNumber() ? same : next).add(x.distance(new Vector3D(to.getX(), to.getY(), to.getZ())));
            }
            Collections.sort(same); Collections.sort(next);
            String[] names = {"as read", "without accelerations", "without accelerations, with the time of day in Moscow as time"};
            System.out.printf("F%s   GLONASS messages %s, propagated to the next one within 30 minutes: median distance to it %.1f m for %d pairs", mode == 0 ? "31" : "36", names[mode], same.get(same.size() / 2), same.size());
            System.out.println(mode == 0 ? String.format("; %.0f to %.0f km for the %d pairs with midnight in Moscow in between", next.getFirst() / 1e3, next.getLast() / 1e3, next.size()) : "");
        }

        String gps = Files.readString(folder.resolve("Example_GPS_Rinex304.n"));
        for (int lines : new int[] {15, 11, 9}) {
            var m = navigation(String.join("\n", gps.lines().limit(lines).toList())).getGPSLegacyNavigationMessages().values().iterator().next().getFirst();
            System.out.println("F32   RINEX file " + (lines == 15 ? "with one whole message" : "cut after line " + lines + ", within its only message") + ": a = " + m.getOrbit().getA() + ", e = " + m.getOrbit().getE()
                + ", i = " + m.getOrbit().getI() + ", crc = " + m.getCrc() + ", week " + m.getTimeOfEphemeris().getWeekNumber());
        }

        for (var list : navigation(Files.readString(folder.resolve("Example_GPS_Rinex400.n"))).getGPSLegacyNavigationMessages().values()) {
            var m = list.getFirst();
            var direct = new GNSSPropagator<>(m, gcrf, itrf, attitude, 1000);
            var made = new GNSSPropagator<>(m.factory(gcrf, itrf));
            System.out.println("F33   GPS message with deltaN0 = " + m.getDeltaN0() + ", deltaN0Dot = " + m.getDeltaN0Dot() + "; in the propagator from message.factory(...) deltaN0Dot = " + made.getOrbitalElements().getDeltaN0Dot());
            for (double t : new double[] {900, 3600, 7200}) System.out.printf("F33   distance to the propagator made from the message itself after %.0f s: %.0f km%n", t,
                direct.propagateInEcef(m.getDate().shiftedBy(t)).getPosition().distance(made.propagateInEcef(m.getDate().shiftedBy(t)).getPosition()) / 1e3);
        }

        UT1Scale ut1 = TimeScalesFactory.getUT1(IERSConventions.IERS_2010, true);
        for (int year : new int[] {2000, 2012, 2024}) {
            GLONASSDate g = new GLONASSDate(new AbsoluteDate(year, 1, 1, 12, 0, 0, moscow), moscow);
            AbsoluteDate same = new AbsoluteDate(new DateComponents(DateComponents.JULIAN_EPOCH, (int) (g.getJD0() + 0.5)), TimeComponents.H00, ut1);
            System.out.printf("F34   GLONASSDate.getGMST() on %d-01-01 minus that of the IERS 2010 conventions at the same Julian date: %.4f degrees%n", year,
                Math.toDegrees(MathUtils.normalizeAngle(g.getGMST() - IERSConventions.IERS_2010.getGMSTFunction(ut1).value(same), 0)));
        }

        String old = gps.replace("2021 03 05 23 59 44", "1998 07 05 00 00 00").replace("5.183840000000E+05", "0.000000000000E+00").replace("2.147000000000E+03", "9.650000000000E+02");
        var first = navigation(old).getGPSLegacyNavigationMessages().values().iterator().next().getFirst();
        System.out.println("F35   GPS message dated 1998-07-05, week 965, as read: clock date " + first.getTimeOfClock().getDate() + ", reference date " + first.getDate() + "; rollover reference " + GNSSDate.getRolloverReference());

        var galileo = navigation(Files.readString(folder.resolve("Example_Galileo_Rinex400.n"))).getGalileoNavigationMessages().values().iterator().next().getFirst();
        double[] clock = new ClockCorrectionsProvider(galileo, galileo.getCycleDuration()).getAdditionalData(new GNSSPropagator<>(galileo, gcrf, itrf, attitude, 1000).getInitialState());
        System.out.println("F37   Galileo message with a group delay E5a/E1 of " + galileo.getBGDE1E5a() + " s: group delay from ClockCorrectionsProvider " + clock[2] + " s");

        try { navigation(gps.replaceFirst("(?m)^ *18 .*LEAP SECONDS.*$", "    18")); }
        catch (RuntimeException e) { System.out.println("F38   RINEX file with a header line of 6 characters: " + e); }

        // issue of data 17 for the first satellite
        String navic = Files.readString(folder.resolve("Example_NavIC_Rinex304.n")).replaceFirst("(?m)^     0.000000000000D[+]00 1.590625", "     1.700000000000D+01 1.590625");
        for (int lines : new int[] {15, 9}) {
            var m = navigation(String.join("\n", navic.lines().limit(lines).toList())).getNavICLegacyNavigationMessages().values().iterator().next().getFirst();
            System.out.println("F305 NavIC message with issue of data 17, " + (lines == 15 ? "whole" : "cut after its second line") + ": getIODE " + m.getIODE() + ", getIODC " + m.getIODC());
        }
    }

    /** The angular velocity of a change of frame against the rotation half a step before and after. */
    static String rates(java.util.function.DoubleFunction<Transform> at, double step) {
        Rotation before = at.apply(-step / 2).getRotation(), after = at.apply(step / 2).getRotation();
        return "getRotationRate " + at.apply(0).getRotationRate() + ", from two rotations " + AngularCoordinates.estimateRate(before, after, step);
    }

    static void frames() throws Exception {
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate d = new AbsoluteDate(2015, 1, 1, utc);
        Frame first = FramesFactory.getPZ9011(IERSConventions.IERS_2010, true), second = FramesFactory.getPZ9011(IERSConventions.IERS_1996, false);
        System.out.println("F39   getPZ9011(IERS_2010, true), then getPZ9011(IERS_1996, false): same object " + (first == second) + "; parent of the second: " + second.getParent());
        ITRFVersion.Converter c = ITRFVersion.getConverter(ITRFVersion.ITRF_2014, ITRFVersion.ITRF_1993);
        Vector3D station = new Vector3D(6378137, 0, 0);
        double year = Constants.JULIAN_YEAR;
        Vector3D moved = c.getTransform(d.shiftedBy(year / 2)).transformPosition(station).subtract(c.getTransform(d.shiftedBy(-year / 2)).transformPosition(station));
        System.out.println("F40   ITRF-2014 to ITRF-93, point fixed in ITRF-2014: velocity " + c.getTransform(d).transformPVCoordinates(new PVCoordinates(station)).getVelocity().scalarMultiply(1000 * year)
            + " mm/yr, change of position over one year " + moved.scalarMultiply(1000) + " mm");
        Vector3D rate = c.getTransform(d).getRotationRate(), seen = AngularCoordinates.estimateRate(c.getTransform(d.shiftedBy(-year / 2)).getRotation(), c.getTransform(d.shiftedBy(year / 2)).getRotation(), year);
        double mas = year / Constants.ARC_SECONDS_TO_RADIANS * 1000;
        System.out.println("F40   ITRF-2014 to ITRF-93 getRotationRate " + rate.scalarMultiply(mas) + ", from two rotations " + seen.scalarMultiply(mas) + " mas/yr");
        KeplerianOrbit orbit = new KeplerianOrbit(1e7, 0.3, 1, 0.5, 0.2, 1.2, PositionAngleType.TRUE, FramesFactory.getEME2000(), d, Constants.EIGEN5C_EARTH_MU);
        for (LOFType type : new LOFType[] {LOFType.QSW, LOFType.TNW, LOFType.VNC, LOFType.ENU}) for (boolean known : new boolean[] {true, false})
            System.out.println("F41   inertial to " + type + ", e = 0.3, acceleration " + (known ? "known" : "zero ") + ": " + rates(dt -> {
                PVCoordinates pv = orbit.shiftedBy(dt).getPVCoordinates();
                return type.transformFromInertial(d.shiftedBy(dt), known ? pv : new PVCoordinates(pv.getPosition(), pv.getVelocity()));
            }, 0.1));
        EOPHistory eop = FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true);
        double worst = 0;
        AbsoluteDate at = d;
        for (int i = 0; i < 100000; i++) {
            AbsoluteDate t = new AbsoluteDate(1995, 1, 1, utc).shiftedBy(9876.5 * i);
            double gap = Math.abs(eop.getPoleCorrection(t).getXp() - eop.getPoleCorrection(new FieldAbsoluteDate<>(Binary64Field.getInstance(), t)).getXp().getReal());
            if (gap > worst) { worst = gap; at = t; }
        }
        System.out.printf("F42   pole x from getPoleCorrection, double and field versions, differ by up to %.3e rad (%.4f mas) from 1995 to 2026, at %s%n", worst, worst / Constants.ARC_SECONDS_TO_RADIANS * 1000, at.toString(utc));
        TimeScales ts = org.orekit.data.DataContext.getDefault().getTimeScales();
        var noon = EopHistoryLoader.Parser.newEopC04Parser(IERSConventions.IERS_2010, ts).parse(new org.orekit.data.DataSource(new java.io.File(System.getProperty("orekit.repo"), "src/test/resources/eopc04/eopc04.15")));
        EOPHistory fromNoon = new EOPHistory(IERSConventions.IERS_2010, 3, noon, true, ts);
        for (double hour : new double[] {-1, 1, 6, 11.9, 12.1}) {
            AbsoluteDate t = new AbsoluteDate(2015, 7, 1, utc).shiftedBy(hour * 3600);
            System.out.printf("F44   %s UT1-UTC %.4f s from the C04 file with values at 12h UTC, %.4f s from finals2000A%n", t.toString(utc), fromNoon.getUT1MinusUTC(t), eop.getUT1MinusUTC(t));
        }
        for (Vector3D a : new Vector3D[] {Vector3D.ZERO, new Vector3D(0, 0, -8)}) {
            PVCoordinates overPole = new PVCoordinates(new Vector3D(0, 0, 7e6), new Vector3D(7500, 0, 0), a);
            String result;
            try { result = LOFType.ENU.transformFromInertial(d, overPole).getRotation().getQ0() + " (q0)"; } catch (RuntimeException e) { result = e.toString(); }
            System.out.println("F43   inertial to ENU above the pole, acceleration " + a + ": " + result);
        }
    }

    /** A propagator of 500 kg around the Earth at J2000; {@code direction} is -1 to mirror the motion in time. */
    static NumericalPropagator ship(DormandPrince853Integrator integrator, double direction) {
        Frame gcrf = FramesFactory.getGCRF();
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 5e3 * direction, 5.6e3 * direction)), gcrf, AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU);
        double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(0.001).getTolerances(orbit, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
        integrator.setStepSizeControl(integrator.getMinStep(), integrator.getMaxStep(), tolerances[0], tolerances[1]);
        NumericalPropagator p = new NumericalPropagator(integrator, new FrameAlignedProvider(gcrf));
        p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
        p.setInitialState(new SpacecraftState(orbit).withMass(500));
        return p;
    }

    static void maneuvers() {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate t0 = AbsoluteDate.J2000_EPOCH;
        AttitudeProvider fixed = new FrameAlignedProvider(gcrf);
        for (int direction : new int[] {1, -1}) {
            String way = direction > 0 ? "forward" : "backward";
            var inside = new ConstantThrustManeuver(t0.shiftedBy(-500), 1000, 400, 300, fixed, Vector3D.PLUS_I);
            SpacecraftState s = ship(new DormandPrince853Integrator(1e-6, 1000, 1, 1), direction).getInitialState();
            inside.init(s, t0.shiftedBy(direction * 4000));
            System.out.println("F45   " + way + ", started in the middle of a burn: acceleration at the start " + inside.acceleration(s, inside.getParameters()).getNorm()
                + " m/s2, 1 ms later " + inside.acceleration(new SpacecraftState(s.getOrbit().shiftedBy(direction * 1e-3)).withMass(500), inside.getParameters()).getNorm());
            for (double minStep : new double[] {1e-6, 0.1}) {
                var integrator = new DormandPrince853Integrator(minStep, 1000, 1, 1);
                NumericalPropagator p = ship(integrator, direction);
                p.addForceModel(new ConstantThrustManeuver(t0.shiftedBy(direction * 2000 - 500), 1000, 400, 300, fixed, Vector3D.PLUS_I));
                String end;
                try { end = "mass " + p.propagate(t0.shiftedBy(direction * 4000)).getMass(); } catch (RuntimeException e) { end = e.getMessage(); }
                System.out.println("F45   " + way + " through a burn, smallest step " + minStep + " s: " + integrator.getEvaluations() + " evaluations, " + end);
            }
        }
        for (double end : new double[] {2000, 1000}) {
            NumericalPropagator p = ship(new DormandPrince853Integrator(1e-6, 1000, 1, 1), 1);
            for (int k = 0; k < 2; k++) p.addEventDetector(new ImpulseManeuver(new DateDetector(t0.shiftedBy(1000)), Vector3D.PLUS_I, 300));
            StringBuilder masses = new StringBuilder();
            for (double t : new double[] {end, 3000}) masses.append(", ").append(p.propagate(t0.shiftedBy(t)).getMass()).append(" kg at ").append(t).append(" s");
            System.out.println("F46   two impulses of 0.17 kg after 1000 s, propagated to " + end + " s and then on to 3000 s" + masses);
        }
        for (LOFType type : new LOFType[] {LOFType.ENU, LOFType.NED}) {
            var above = new CartesianOrbit(new PVCoordinates(new Vector3D(0, 0, 7e6), new Vector3D(7.5e3, 0, 0)), gcrf, t0, Constants.EIGEN5C_EARTH_MU);
            var law = new LofOffset(gcrf, type);
            String full;
            try { full = "" + law.getAttitude(above, t0, gcrf).getSpin(); } catch (RuntimeException e) { full = e.getMessage(); }
            System.out.println("F43   " + type + " over the pole: getAttitudeRotation gives an angle of " + law.getAttitudeRotation(above, t0, gcrf).getAngle() + ", getAttitude: " + full);
        }
        for (double length : new double[] {600, 3600, 15600, 30600}) {
            NumericalPropagator p = ship(new DormandPrince853Integrator(1e-6, 1000, 1, 1), 1);
            p.addEventDetector(new ImpulseManeuver(new DateDetector(t0.shiftedBy(500)), new Vector3D(100, 0, 0), 300));
            EphemerisGenerator generator = p.getEphemerisGenerator();
            p.propagate(t0.shiftedBy(length));
            System.out.println("F47   ephemeris of " + length + " s, mass at the date of an impulse from 500 to 483.29 kg: " + generator.getGeneratedEphemeris().propagate(t0.shiftedBy(500)).getMass());
        }
        List<Double> asked = new ArrayList<>();
        new BracketingNthOrderBrentSolver(0, 1e-11, 0, 5).solveInterval(200, x -> { asked.add(x); return -5e7 * (x + 1e-13); }, -100, 0);
        System.out.println("F48   solver of order 5 on a straight line from -100 to 0 with its root at -1e-13: " + asked.size() + " evaluations, the low end moves each time; (1 << 32) - 1 = " + ((1 << 32) - 1));
    }

    /** NeQuick for numbers with derivatives, where it works without them. */
    static void nequickDerivatives() {
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate date = new AbsoluteDate(2019, 1, 15, utc);
        var field = GradientField.getField(3);
        for (int version = 0; version < 2; version++) for (int place = 0; place < 3; place++) {
            boolean itu = version == 0, lowest = place == 1;
            var model = itu ? new org.orekit.models.earth.ionosphere.nequick.NeQuickItu(null, 150, utc) : new org.orekit.models.earth.ionosphere.nequick.NeQuickGalileo(null, new double[] {80, 0, 0}, utc);
            int n = itu ? 500 : 20, plain = 0, value = 0, slopes = 0;
            double worst = 0;
            String first = null;
            for (int k = 0; k < n; k++) {
                // a satellite right above the receiver, or below it where the straight line between them is closest to the centre of the Earth, or almost above it
                double x = (double) k / n, r = 6571200 + 1e5 * x, a = 0.3, latitude = -1.2 + 2.4 * x;
                var receiver = lowest ? new GeodeticPoint(FastMath.PI / 2 - a, 0, r / FastMath.cos(a) - 6371200) : new GeodeticPoint(latitude, 0.5, 100);
                var satellite = lowest ? new GeodeticPoint(FastMath.PI / 2 - 2 * a, 0, r - 6371200) : new GeodeticPoint(latitude + (place == 2 ? 5e-8 : 0), 0.5, 2e7);
                double content;
                try { content = model.stec(date, receiver, satellite); } catch (ArrayIndexOutOfBoundsException e) { continue; }
                if (Double.isNaN(content)) continue;
                plain++;
                String result;
                try {
                    Gradient g = model.stec(new FieldAbsoluteDate<>(field, date), new FieldGeodeticPoint<>(field, receiver),
                        new FieldGeodeticPoint<>(Gradient.variable(3, 0, satellite.getLatitude()), Gradient.variable(3, 1, satellite.getLongitude()), Gradient.variable(3, 2, satellite.getAltitude())));
                    if (!Double.isNaN(g.getValue())) { value++; worst = FastMath.max(worst, FastMath.abs(g.getValue() / content - 1)); }
                    if (Arrays.stream(g.getGradient()).noneMatch(Double::isNaN)) slopes++;
                    result = g.getValue() + ", derivatives " + Arrays.toString(g.getGradient());
                } catch (ArrayIndexOutOfBoundsException e) { result = e.toString(); }
                if (first == null) first = content + " TECU, with derivatives " + result;
            }
            System.out.println("F" + (place + 306) + " " + model.getClass().getSimpleName() + ", " + new String[] {"satellite right above the receiver", "satellite at the lowest point of the ray", "line of sight 0.4 m from the centre of the Earth"}[place] + ": "
                + plain + " contents, " + value + " of them also with derivatives, at most " + worst + " off, " + slopes + " derivatives that are numbers; the first: " + first);
        }
    }

    /** Satellites straight above a receiver at a pole and next to it. */
    static void nequickAtPoles() {
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate date = new AbsoluteDate(2019, 1, 15, utc);
        for (var model : new org.orekit.models.earth.ionosphere.nequick.NeQuickModel[] {
                new org.orekit.models.earth.ionosphere.nequick.NeQuickItu(null, 150, utc), new org.orekit.models.earth.ionosphere.nequick.NeQuickGalileo(null, new double[] {80, 0, 0}, utc)})
            for (double pole : new double[] {90, -90}) {
                StringBuilder s = new StringBuilder();
                for (double latitude : new double[] {pole, pole * (1 - 1e-9), pole * (1 - 1e-3), 0}) {
                    double angle = FastMath.toRadians(latitude);
                    s.append(String.format(Locale.US, " %.7f: %.4f TECU;", latitude, model.stec(date, new GeodeticPoint(angle, 0.5, 100), new GeodeticPoint(angle, 0.5, 2e7))));
                }
                System.out.println("F309 " + model.getClass().getSimpleName() + ", satellite straight above a receiver at the latitude" + s);
            }
    }

    /** Troposphere, ionosphere, geoid, activity indices, air density and ocean loading. */
    static void environment() throws Exception {
        var resources = java.nio.file.Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate date = new AbsoluteDate(2019, 1, 15, utc);
        for (double vapour : new double[] {0, 1000, 3000}) {
            var weather = new PressureTemperatureHumidity(0, 101325, 288.15, vapour, 280, 3);
            System.out.println("F49   modified Hopfield, wet zenith delay with a water vapour pressure of " + vapour + " Pa: "
                + new ModifiedHopfieldModel(new ConstantPressureTemperatureHumidityProvider(weather)).pathDelay(new TrackingCoordinates(0, 1, 1e6), new GeodeticPoint(0.8, 0, 0), null, date).getZw() + " m");
        }

        var gpt = new GlobalPressureTemperature3(new org.orekit.data.DataSource(resources.resolve("gpt-grid/gpt3_5.grd").toFile()), utc);
        for (double latitude : new double[] {90, 88, -87, -88, -90}) {
            String result;
            try { result = gpt.getWeatherParameters(new GeodeticPoint(FastMath.toRadians(latitude), 0, 3000), date).getPressure() + " Pa"; } catch (RuntimeException e) { result = e.toString(); }
            System.out.println("F50   GPT3 pressure at latitude " + latitude + ": " + result);
        }
        // the first meridian of the grid, and the next numbers to the west of it
        double meridian = FastMath.toRadians(-177.5);
        int failed = 0;
        String error = "";
        for (int k = 0; k < 100; k++, meridian = Math.nextDown(meridian)) {
            try { gpt.getWeatherParameters(new GeodeticPoint(0.8, meridian, 3000), date); } catch (ArrayIndexOutOfBoundsException e) { failed++; error = "longitude " + meridian + " rad: " + e; }
        }
        System.out.println("F274 GPT3 at -177.5 degrees and the next 99 numbers below: " + failed + " exceptions, the last one at " + error);
        var quick = new org.orekit.models.earth.ionosphere.nequick.NeQuickItu(null, 150, utc);
        for (boolean pole : new boolean[] {true, false}) {
            int fail = 0;
            String first = "none";
            for (int k = 0; k < 1000; k++) {
                // two points on the tangent of the sphere of radius r, which touches it above the pole or at the satellite
                double r = 6371200 + 200000 + 100 * k, a = 0.3, b = pole ? 1 : 0;
                var receiver = new GeodeticPoint(FastMath.PI / 2 - a, 0, r / FastMath.cos(a) - 6371200);
                var satellite = pole ? new GeodeticPoint(FastMath.PI / 2 - b, FastMath.PI, r / FastMath.cos(b) - 6371200) : new GeodeticPoint(FastMath.PI / 2 - 2 * a, 0, r - 6371200);
                try { quick.stec(date, receiver, satellite); } catch (ArrayIndexOutOfBoundsException e) { if (fail++ == 0) first = receiver + " to " + satellite + ": " + e; }
            }
            System.out.println("F275 NeQuick for 1000 rays with their lowest point " + (pole ? "above the pole: " : "at the satellite: ") + fail + " exceptions, the first one from " + first);
        }

        for (String name : new String[] {"vmf1-tropospheric-coefficients/VMFG_20181119.H18", "vmf3-5x5-tropospheric-coefficients/VMF3_20181125.H00"}) {
            StringBuilder s = new StringBuilder();
            for (double longitude : new double[] {355, 357.5, 358.75, 359.9, 0, 1.25, 2.5, 5}) s.append(String.format(Locale.US, " %s: %.4f", longitude, wetDelay(resources.resolve(name), 7.5, longitude)));
            System.out.println("F51   zenith wet delay (m) at latitude 7.5 by longitude, " + name + ":" + s);
        }

        String ionex = java.nio.file.Files.readString(resources.resolve("ionex/gpsg0150.19i"));
        Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        TopocentricFrame pole = new TopocentricFrame(earth, new GeodeticPoint(FastMath.toRadians(87.5), 0, 0), "north");
        for (boolean missing : new boolean[] {false, true}) {
            String text = missing ? ionex.replaceAll("(?m)^(   92){16}$", " 9999".repeat(16)) : ionex;
            var model = new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.SIMPLE_LINEAR, new org.orekit.data.DataSource("maps", () -> new java.io.StringReader(text)));
            System.out.println("F52   vertical delay of L1 near the pole from IONEX maps" + (missing ? " with 9999, no value available, there: " : ": ")
                + model.pathDelay(Vector3D.ZERO, new Vector3D(0, 0, 2e7), pole, date.shiftedBy(60), 1575.42e6, new double[0]) + " m");
        }

        var field = GravityFieldFactory.getUnnormalizedProvider(8, 0);
        for (double k : new double[] {1, 1.001}) {
            double[][] c = new double[9][], s = new double[9][];
            var on = field.onDate(date);
            for (int n = 0; n < 9; n++) { c[n] = new double[1]; s[n] = new double[1]; c[n][0] = on.getUnnormalizedCnm(n, 0) * Math.pow(k, -n); }
            var same = GravityFieldFactory.getNormalizedProvider(GravityFieldFactory.getUnnormalizedProvider(field.getAe() * k, field.getMu(), field.getTideSystem(), c, s));
            System.out.println("F53   undulation at 45 degrees north from zonal terms given for a radius of " + field.getAe() * k + " m: "
                + new Geoid(same, ReferenceEllipsoid.getWgs84(itrf)).getUndulation(FastMath.PI / 4, 0, date) + " m");
        }

        CssiSpaceWeatherData activity = new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES);
        for (double hour : new double[] {-0.01, 0, 5.99, 6.01, 9.01, 12.01}) {
            AbsoluteDate d = new AbsoluteDate(2003, 10, 29, utc).shiftedBy(3600 * hour);
            System.out.println("F54   Kp at " + d.toString(utc) + ": 3 hours " + activity.getThreeHourlyKP(d) + ", 24 hours " + activity.get24HoursKp(d));
        }

        JB2008 jb = new JB2008(null, CelestialBodyFactory.getSun(), earth, utc);
        DoubleUnaryOperator density = h -> jb.getDensity(54000.3, 1, 0.2, 0.3, 0.4, h, 80, 80, 80, 80, 80, 80, 80, 80, 0);
        double h = 105000;
        while (!Double.isInfinite(density.applyAsDouble(h)) && h < 105000 + 1e-9) h = Math.nextUp(h);
        double low = h;
        while (Double.isInfinite(density.applyAsDouble(h))) h = Math.nextUp(h);
        System.out.println("F55   JB2008 density at 105 km: " + density.applyAsDouble(105000) + "; infinite from " + (low - 105000) + " to " + (Math.nextDown(h) - 105000) + " m above; then " + density.applyAsDouble(h));

        String site = "$$ A,  lon/lat:  11.9264  57.3958  0.00\n", row = "  .00352 .00123 .00080 .00032 .00187 .00112 .00063 .00003 .00082 .00044 .00037\n";
        for (String first : new String[] {row, row.replace(" .00063", "")}) {
            var read = new OceanLoadingCoefficientsBlqParser().parse(new org.orekit.data.DataSource("blq", () -> new java.io.StringReader(site + first + row.repeat(5)))).get(0);
            System.out.println("F56   amplitudes read from" + first.stripTrailing() + ": Q1 " + read.getZenithAmplitude(1, 0) + ", Mf " + read.getZenithAmplitude(0, 2) + ", Mm " + read.getZenithAmplitude(0, 1) + ", Ssa " + read.getZenithAmplitude(0, 0));
        }
        System.out.println("F57   sites read from a file whose only site has a typing error in its longitude: "
            + new OceanLoadingCoefficientsBlqParser().parse(new org.orekit.data.DataSource("blq", () -> new java.io.StringReader(site.replace("11.9264", "11.92o4") + row.repeat(6)))).size());
    }

    /** From a grid of Vienna mapping functions, at a place in degrees. */
    static double wetDelay(java.nio.file.Path file, double latitude, double longitude) throws Exception {
        var loader = new ViennaModelCoefficientsLoader(".*", FastMath.toRadians(latitude), FastMath.toRadians(longitude),
            file.toString().contains("vmf1") ? ViennaModelType.VIENNA_ONE : ViennaModelType.VIENNA_THREE);
        try (var in = java.nio.file.Files.newInputStream(file)) { loader.loadData(in, "grid"); }
        return loader.getZenithDelay()[1];
    }

    /** A header line of a RINEX file. */
    static String field(String contents, String label) { return String.format("%-60s%s%n", contents, label); }

    /** A RINEX observation file with GPS observations, or mixed ones in version 2. */
    static String observations(boolean old, String types, String more, String records) {
        return field(old ? "     2.11           OBSERVATION DATA    M" : "     3.04           OBSERVATION DATA    G", "RINEX VERSION / TYPE") + field("program             agency              20190201 000000 UTC", "PGM / RUN BY / DATE")
            + field("MARK", "MARKER NAME") + field("GEODETIC", "MARKER TYPE") + field("someone             agency", "OBSERVER / AGENCY") + field("1                   RECEIVER            1", "REC # / TYPE / VERS")
            + field("1                   ANTENNA", "ANT # / TYPE") + field("  4000000.0000  1000000.0000  4800000.0000", "APPROX POSITION XYZ") + field("        0.0000        0.0000        0.0000", "ANTENNA: DELTA H/E/N")
            + (old ? field("     1     1", "WAVELENGTH FACT L1/2") : "") + types + field("  2019     2     1     0     0    0.0000000     GPS", "TIME OF FIRST OBS") + more + field("", "END OF HEADER") + records;
    }

    static RinexObservation observations(String text) {
        boolean compact = text.startsWith("3.0") || text.startsWith("1.0");
        DataSource source = new DataSource("AAAA00AAA_R_20190320000_15M_30S_MO." + (compact ? "crx" : "rnx"), () -> new java.io.ByteArrayInputStream(text.getBytes()));
        return new RinexObservationParser().parse(compact ? new HatanakaCompressFilter().filter(source) : source);
    }

    static String show(ObservationDataSet set) {
        StringBuilder s = new StringBuilder(set.getSatellite() + ":");
        for (ObservationData d : set.getObservationData()) s.append(" ").append(d.getObservationType().getName()).append(" ").append(d.getValue());
        return s.toString();
    }

    static Sinex sinex(String text) { return new SinexParser(DataContext.getDefault().getTimeScales()).parse(text(text)); }

    /** The antenna of a receiver whose phase center is 1 m to the north. */
    static void receiverAntennas() throws Exception {
        String line = "     -0.01     +0.57    +80.51", text = Files.readString(Path.of(System.getProperty("orekit.repo"), "src/test/resources/antex/igs14-small.atx")).replace(line, "%10.2f%10.2f%10.2f".formatted(1000., 0., 0.));
        var antex = new AntexLoader(new DataSource("north.atx", () -> new ByteArrayInputStream(text.getBytes(StandardCharsets.US_ASCII))), TimeScalesFactory.getGPS());
        FrequencyPattern pattern = antex.getReceiversAntennas().stream().filter(a -> a.getType().startsWith("AERAT1675_120")).findFirst().orElseThrow().getPattern(PredefinedGnssSignal.G01);
        System.out.println("F336  AERAT1675_120 with NORTH / EAST / UP of 1000, 0 and 0 mm: eccentricities " + pattern.getEccentricities());
        Frame gcrf = FramesFactory.getGCRF();
        // an Earth that does not turn
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, gcrf);
        var frame = new TopocentricFrame(earth, new GeodeticPoint(0, 0, 0), "station");
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        for (int azimuth = 0; azimuth < 360; azimuth += 90) {
            Vector3D p = earth.transform(frame.pointAtDistance(FastMath.toRadians(azimuth), FastMath.toRadians(1), 2e7));
            var state = new SpacecraftState(new CartesianOrbit(new PVCoordinates(p, Vector3D.crossProduct(p, new Vector3D(1, 2, 3)).normalize().scalarMultiply(3000)), gcrf, date, Constants.EIGEN5C_EARTH_MU));
            double[] range = new double[2];
            for (int k = 0; k < 2; k++) {
                var m = new Range(new GroundStation(frame), false, date, 0, 1, 1, new ObservableSatellite(0));
                if (k == 1) m.addModifier(new PhaseCentersRangeModifier(new FrequencyPattern(pattern.getEccentricities(), null), FrequencyPattern.ZERO_CORRECTION));
                for (var d : m.getParametersDrivers()) d.setReferenceDate(date);
                range[k] = m.estimateWithoutDerivatives(new SpacecraftState[] {state}).getEstimatedValue()[0];
            }
            System.out.printf("       satellite at azimuth %3d deg, elevation 1 deg: PhaseCentersRangeModifier changes the range by %+.3f m%n", azimuth, range[1] - range[0]);
        }
    }

    static void gnssFiles() throws Exception {
        Path resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        StringBuilder odd = new StringBuilder();
        for (PredefinedObservationType t : PredefinedObservationType.values())
            if (t.getName().length() == 3 && t.getName().charAt(1) == '1' && t.getSignal(SatelliteSystem.GPS) == PredefinedGnssSignal.G02) odd.append(" ").append(t.getName());
        System.out.println("F58    observation types on band 1 whose GPS signal is G02:" + odd + "; C1M has " + PredefinedObservationType.C1M.getSignal(SatelliteSystem.GPS));

        String one = field("G    1 C1C", "SYS / # / OBS TYPES");
        String day = "> 2019 02 01 00 %02d  0.0000000  0%3d%n", ranges = "G01  20000000.000  %nG02  21000000.000  %n".formatted();
        String whole = observations(false, one, "", day.formatted(0, 2) + ranges + day.formatted(1, 2) + ranges);
        for (String end : new String[] {"", "END OF HEADER", "MARKER TYPE", "G02"}) {
            String cut = end.isEmpty() ? whole : whole.substring(0, whole.lastIndexOf('\n', whole.lastIndexOf(end)) + 1);
            System.out.println("F59    observation file with 4 observations, " + (end.isEmpty() ? "whole" : "cut before the last line with " + end) + ": " + observations(cut).getObservationDataSets().size() + " read");
        }

        String two = field("     1    C1", "# / TYPES OF OBSERV"), row = "  20000000.000%n".formatted();
        for (int event : new int[] {0, 4}) {
            String old = observations(true, two, "", " 19  2  1  0  0  0.0000000  0  1G01%n%s 19  2  1  0  1  0.0000000  %d  0%n 19  2  1  0  2  0.0000000  0  1G01%n%s".formatted(row, event, row));
            try { System.out.println("F60    version 2 file with 2 epochs and " + (event == 0 ? "one without satellites" : "an event without lines") + " in between: " + observations(old).getObservationDataSets().size() + " read"); }
            catch (RuntimeException e) { System.out.println("F60    version 2 file with 2 epochs and " + (event == 0 ? "one without satellites" : "an event without lines") + " in between: " + e.toString().replace("\n", " ")); }
        }
        for (int lines : new int[] {0, 1}) {
            String event = day.formatted(0, 2) + ranges + "> 2019 02 01 00 01  0.0000000  4  %d%n".formatted(lines) + (lines == 0 ? "" : field("OTHER", "MARKER NAME")) + day.formatted(2, 2) + ranges;
            try { System.out.println("F60    version 3 file with 2 epochs and an event with " + lines + " header lines in between: " + observations(observations(false, one, "", event)).getObservationDataSets().size() + " read"); }
            catch (RuntimeException e) { System.out.println("F60    version 3 file with 2 epochs and an event with " + lines + " header lines in between: " + e.toString().replace("\n", " ")); }
        }

        String[] names = "C1C L1C D1C S1C C1W L1W D1W S1W C2W L2W D2W S2W C5Q L5Q".split(" ");
        String many = field("G   14 " + String.join(" ", List.of(names).subList(0, 13)), "SYS / # / OBS TYPES") + field("       " + names[13], "SYS / # / OBS TYPES");
        String scale = field("G  100  14 " + String.join(" ", List.of(names).subList(0, 12)), "SYS / SCALE FACTOR") + field("           " + names[12] + " " + names[13], "SYS / SCALE FACTOR");
        String record = day.formatted(0, 1) + "G01" + "       100.000  ".repeat(14) + "\n";
        System.out.println("F61    14 observations of 100, all with a scale factor of 100: " + show(observations(observations(false, many, scale, record)).getObservationDataSets().getFirst()));

        String epoch = " 19  2  1  0  0  0.0000000  0  1G01%n       100.000%n".formatted();
        for (String factor : new String[] {"    10     1    C1", "    10     0"})
            System.out.println("F62    version 2 observation of 100 with the scale factor line \"" + factor + "\": " + show(observations(observations(true, two, field(factor, "OBS SCALE FACTOR"), epoch)).getObservationDataSets().getFirst()));

        String crinex = field("3.0                 COMPACT RINEX FORMAT", "CRINEX VERS   / TYPE") + field("program", "CRINEX PROG / DATE");
        String header = observations(false, one, "", "");
        String gap = "> 2019 02 01 00 00  0.0000000  0  1      G01%n%n3&20000000000 17%n%17s1%25s2%n%n3&21000000000%n%17s2%25s1%n%n3&20000000000%n".formatted("", "", "", "");
        for (ObservationDataSet set : observations(crinex + header + gap).getObservationDataSets()) {
            ObservationData d = set.getObservationData().getFirst();
            System.out.println("F63    compressed file, " + set.getDate() + ", " + set.getSatellite() + ": loss of lock " + d.getLossOfLockIndicator() + ", signal strength " + d.getSignalStrength());
        }

        String counts = field("     1", "# OF SATELLITES") + field("   G01     1", "PRN / # OF OBS");
        try { System.out.println("F65    version 2 file of several systems with PRN / # OF OBS: " + observations(observations(true, two, counts, epoch)).getHeader().getNbObsPerSat()); }
        catch (RuntimeException e) { System.out.println("F65    version 2 file of several systems with PRN / # OF OBS: " + e.toString().replace("\n", " ")); }

        TimeScale utc = TimeScalesFactory.getUTC();
        AntexLoader antex = new AntexLoader(new DataSource(resources.resolve("antex/igs20-small.atx").toFile()), TimeScalesFactory.getGPS());
        for (var map : antex.getSatellitesAntennas()) if (map.get(AbsoluteDate.J2000_EPOCH).getSatInSystem().toString().equals("C19")) for (String date : new String[] {"2016-01-01", "2018-01-01", "2018-08-01", "2030-01-01"}) {
            SatelliteAntenna a = map.get(new AbsoluteDate(date, utc));
            System.out.println("F66    igs20-small.atx, antenna of C19 on " + date + ": C" + a.getSatelliteCode() + ", valid from " + a.getValidFrom() + " until " + a.getValidUntil());
        }

        String eccentricities = Files.readString(resources.resolve("sinex/ecc_une-small.snx"));
        for (String date : new String[] {"15:100:00000", "15:200:00000"})
            System.out.println("F67   SINEX date " + date + ": " + sinex(eccentricities.replace("88:001:00000 91:365:86399", date + " 16:001:00000").replace("%=SNX 2.02 JCT 20:111:61200 JCT 68:041:00000", "%=SNX 2.02 JCT 20:111:61200 JCT " + date))
                .getStations().get("1148").getEccentricitiesTimeSpanMap().getFirstTransition().getDate().toString(utc) + " UTC");

        Sinex itrf = new SinexParser(DataContext.getDefault().getTimeScales()).parse(new DataSource(resources.resolve("sinex/ITRF2020-psd-gnss.snx").toFile()));
        var tskb = itrf.getStations().get("TSKB").getPsdTimeSpanMap();
        GeodeticPoint place = new GeodeticPoint(Math.toRadians(36.1), Math.toRadians(140.1), 0);
        AbsoluteDate quake = tskb.getLastTransition().getDate();
        for (double t : new double[] {-1, 1}) {
            Vector3D sum = Vector3D.ZERO;
            for (var c : tskb.get(quake.shiftedBy(t))) sum = sum.add(c.displacement(quake.shiftedBy(t), place));
            System.out.printf("F68   post-seismic corrections of TSKB %2.0f s after the earthquake of %s: %d, together %.2f mm%n", t, quake.toString(utc), tskb.get(quake.shiftedBy(t)).size(), 1000 * sum.getNorm());
        }

        String entry = eccentricities.lines().filter(l -> l.contains("88:001:00000")).findFirst().orElseThrow();
        String later = entry.replace("88:001:00000 91:365:86399", "95:001:00000 96:001:00000").replace("0.0000   0.0000   0.0000", "1.0000   0.0000   0.0000");
        Station station = sinex(eccentricities.replace(entry, entry + "\n" + later)).getStations().get("1148");
        for (String date : new String[] {"1990-01-01", "1993-01-01", "1995-06-01"})
            System.out.println("F69   eccentricities given for 1988 to 1991 (0 m) and for 1995 (1 m up), on " + date + ": " + station.getEccentricities(new AbsoluteDate(date, utc)));
        Path slr = resources.resolve("sinex/SLRF2008_150928_2015.09.28.snx");
        System.out.println("F69   " + slr.getFileName() + ", position lines of station 7839:");
        try (var lines = Files.lines(slr, java.nio.charset.StandardCharsets.ISO_8859_1)) { lines.filter(l -> l.matches(".*STAX +7839 .*")).forEach(l -> System.out.println("         " + l)); }
        System.out.println("      read: " + new SinexParser(DataContext.getDefault().getTimeScales()).parse(new DataSource(slr.toFile())).getStations().get("7839").getPosition());

        Path esa = resources.resolve("sinex/ESA0OPSFIN_20241850000_01D_01D_SOL.SNX");
        try (var lines = Files.lines(esa, java.nio.charset.StandardCharsets.ISO_8859_1)) { lines.filter(l -> l.startsWith(" G061 ")).forEach(l -> System.out.println("F70   " + l)); }
        System.out.println("      phase centers read for: " + new TreeSet<>(new SinexParser(DataContext.getDefault().getTimeScales()).parse(new DataSource(esa.toFile())).getSatellitesPhaseCenters().keySet().stream().map(Object::toString).toList()));

        String codes = field("G    6 C1X C2X C5X L1X L2X L5X", "SYS / # / OBS TYPES");
        StringBuilder values = new StringBuilder(day.formatted(0, 1) + "G01");
        for (int sign : new int[] {1, -1}) for (GnssSignal signal : new GnssSignal[] {PredefinedGnssSignal.G01, PredefinedGnssSignal.G02, PredefinedGnssSignal.G05}) {
            double ratio = PredefinedGnssSignal.G01.getFrequency() / signal.getFrequency();
            values.append(String.format("%14.3f  ", (2e7 + sign * 10 * ratio * ratio) / (sign > 0 ? 1 : signal.getWavelength())));
        }
        ObservationDataSet set = observations(observations(false, codes, "", values + "\n")).getObservationDataSets().getFirst();
        for (var c : MeasurementCombinationFactory.getMelbourneWubbenaCombination(SatelliteSystem.GPS).combine(set).getObservationData())
            System.out.println(String.format("F71   no ambiguities, 10 m of ionosphere on G01, Melbourne-Wubbena combination of %s: %.2f m", String.join(", ", c.getUsedObservationData().stream().map(d -> d.getObservationType().getName()).toList()), c.getValue()));
        String e = field("     3.04           OBSERVATION DATA    E", "RINEX VERSION / TYPE") + observations(false, field("E    4 C1X C5X C7X C8X", "SYS / # / OBS TYPES"), "", day.formatted(0, 1)
            + "E01  20000000.000    20000001.000    20000002.000    20000003.000  \n").split("\n", 2)[1];
        for (var c : MeasurementCombinationFactory.getWideLaneCombination(SatelliteSystem.GALILEO).combine(observations(e).getObservationDataSets().getFirst()).getObservationData())
            System.out.println("F71   wide lane combination of " + String.join(", ", c.getUsedObservationData().stream().map(d -> d.getObservationType().getName()).toList()) + ", " + c.getCombinedFrequency() / 1e6 + " MHz");

        Thread endless = new Thread(() -> { try { observations(crinex + "\n" + header + gap); } catch (RuntimeException x) { System.out.println("F64    " + x); } });
        endless.setDaemon(true);
        endless.start();
        endless.join(5000);
        System.out.println("F64    compressed file with a blank third line: " + (endless.isAlive() ? "still reading after 5 s, at " + endless.getStackTrace()[0] : "read"));
    }

    /** Largest difference between the state transition matrix and central differences, over the largest value, for each block of 3x3. */
    static double[] matrixError(java.util.function.Supplier<NumericalPropagator> make, double length) {
        NumericalPropagator p = make.get();
        MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
        SpacecraftState s = p.getInitialState();
        AbsoluteDate end = s.getDate().shiftedBy(length);
        var matrix = h.getStateTransitionMatrix(p.propagate(end));
        double[] error = new double[4], size = new double[4];
        for (int k = 0; k < 6; k++) {
            double step = k < 3 ? 1 : 1e-3;
            PVCoordinates[] at = new PVCoordinates[2];
            for (int side = 0; side < 2; side++) {
                double[] x = new double[6];
                x[k] = side == 0 ? -step : step;
                PVCoordinates pv = s.getPVCoordinates();
                NumericalPropagator q = make.get();
                q.setInitialState(new SpacecraftState(new CartesianOrbit(new PVCoordinates(pv.getPosition().add(new Vector3D(x[0], x[1], x[2])), pv.getVelocity().add(new Vector3D(x[3], x[4], x[5]))),
                    s.getFrame(), s.getDate(), s.getOrbit().getMu())).withMass(s.getMass()));
                at[side] = q.propagate(end).getPVCoordinates();
            }
            double[] dp = at[1].getPosition().subtract(at[0].getPosition()).toArray(), dv = at[1].getVelocity().subtract(at[0].getVelocity()).toArray();
            for (int i = 0; i < 6; i++) {
                int block = i / 3 * 2 + k / 3;
                double want = (i < 3 ? dp[i] : dv[i - 3]) / (2 * step);
                size[block] = Math.max(size[block], Math.abs(want));
                error[block] = Math.max(error[block], Math.abs(want - matrix.getEntry(i, k)));
            }
        }
        for (int i = 0; i < 4; i++) error[i] /= size[i];
        return error;
    }

    static void partials() {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate t0 = AbsoluteDate.J2000_EPOCH;
        for (String kind : new String[] {"no impulse", "fixed direction, fixed date", "along the velocity, fixed date", "fixed direction, at the ascending node"}) {
            double[] error = matrixError(() -> {
                NumericalPropagator p = ship(new DormandPrince853Integrator(1e-6, 1000, 1, 1), 1);
                // away from the node, where it would start
                p.setInitialState(new SpacecraftState(p.getInitialState().getOrbit().shiftedBy(500)).withMass(500));
                AttitudeProvider law = kind.contains("velocity") ? new LofOffset(gcrf, LOFType.TNW) : new FrameAlignedProvider(gcrf);
                EventDetector when = kind.contains("node") ? new NodeDetector(gcrf).withHandler(new org.orekit.propagation.events.handlers.StopOnIncreasing()) : new DateDetector(t0.shiftedBy(3000));
                if (!kind.startsWith("no")) p.addEventDetector(new ImpulseManeuver(when, law, new Vector3D(100, 0, 0), 300));
                return p;
            }, 8000);
            System.out.printf("F72    state transition matrix over 8000 s, impulse of 100 m/s: %s: off by %.1e, %.1e, %.1e, %.1e of the largest value (position by position, position by velocity, velocity by position, velocity by velocity)%n",
                kind, error[0], error[1], error[2], error[3]);
        }
        var field = GravityFieldFactory.getNormalizedProvider(2, 0);
        for (String kind : new String[] {"never", "after", "before"}) {
            // the mu of the orbit is not that of the gravity field
            double mu = field.getMu() * (1 + 1e-6);
            var orbit = new CartesianOrbit(ship(new DormandPrince853Integrator(1e-6, 1000, 1, 1), 1).getInitialState().getPVCoordinates(), gcrf, t0, mu);
            double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(0.001).getTolerances(orbit, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
            NumericalPropagator p = new NumericalPropagator(new DormandPrince853Integrator(1e-6, 1000, tolerances[0], tolerances[1]));
            p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            p.setInitialState(new SpacecraftState(orbit).withMass(500));
            if (kind.equals("before")) p.setupMatricesComputation("stm", null, null);
            p.addForceModel(new HolmesFeatherstoneAttractionModel(FramesFactory.getITRF(IERSConventions.IERS_2010, true), field));
            if (kind.equals("after")) p.setupMatricesComputation("stm", null, null);
            SpacecraftState end = p.propagate(t0.shiftedBy(86400));
            StringBuilder mus = new StringBuilder();
            for (var f : p.getAllForceModels()) for (var d : f.getParametersDrivers()) mus.append(' ').append(d.getValue());
            System.out.println("F73    matrices asked for: " + kind + "; position after a day " + end.getPosition() + ", mu of the force models" + mus);
        }

        Vector3D[] ends = new Vector3D[2];
        var date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var low = new CartesianOrbit(new PVCoordinates(new Vector3D(6678000, 0, 0), new Vector3D(0, 5000, 5900)), gcrf, date, Constants.EIGEN5C_EARTH_MU);
        var sun = CelestialBodyFactory.getSun();
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        String[] reflections = new String[2];
        for (int k = 0; k < 2; k++) {
            var p = new NumericalPropagator(new DormandPrince853Integrator(0.001, 100, 1e-6, 1e-9));
            p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            p.addForceModel(new NewtonianAttraction(low.getMu()));
            // a body that reflects much, and a sail that reflects little
            p.addForceModel(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(10, 1.9)));
            p.addForceModel(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(100, 1.1)));
            p.setInitialState(new SpacecraftState(low));
            if (k == 1) p.setupMatricesComputation("stm", null, null);
            ends[k] = p.propagate(date.shiftedBy(86400)).getPosition();
            reflections[k] = p.getAllForceModels().stream().flatMap(f -> f.getParametersDrivers().stream()).filter(d -> d.getName().equals(org.orekit.forces.radiation.RadiationSensitive.REFLECTION_COEFFICIENT)).map(d -> "" + d.getValue()).toList().toString();
        }
        System.out.println("F73    sunlight on a body and a sail, reflection coefficients " + reflections[0] + ", after matrices were asked for " + reflections[1] + "; position after a day " + ends[1].distance(ends[0]) + " m from that without matrices");
    }

    /** Derivative of the lighting ratio along the orbit (1/m) next to the edges of the shadow, and the matrix with sunlight. */
    static void shadow() {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate t0 = AbsoluteDate.J2000_EPOCH;
        CelestialBody sunBody = CelestialBodyFactory.getSun();
        double radius = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, mu = Constants.EIGEN5C_EARTH_MU;
        var earth = new OneAxisEllipsoid(radius, 0, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        var craft = new IsotropicRadiationSingleCoefficient(5, 1.3);
        var classic = new SolarRadiationPressure(sunBody, earth, craft);
        var newer = new ConicallyShadowedLightFluxModel(Constants.SUN_RADIUS, sunBody, radius);
        Vector3D sun = sunBody.getPosition(t0, gcrf).normalize(), side = sun.orthogonal();
        // on a circle of 7000 km through the shadow, by the distance along it (m)
        java.util.function.DoubleFunction<Vector3D> at = x -> new Vector3D(-7e6 * Math.cos(x / 7e6), sun, 7e6 * Math.sin(x / 7e6), side);
        java.util.function.DoubleFunction<SpacecraftState> state = x -> new SpacecraftState(new CartesianOrbit(new PVCoordinates(at.apply(x), new Vector3D(7.5e3, side)), gcrf, t0, mu));
        double[] edges = new double[2];
        for (int k = 0; k < 2; k++) {
            double low = 5e6, high = 9e6;
            while (Math.nextUp(low) < high && high - low > 1e-8) {
                double x = (low + high) / 2;
                if (k == 0 ? classic.getLightingRatio(state.apply(x)) == 0 : classic.getLightingRatio(state.apply(x)) < 1) low = x; else high = x;
            }
            edges[k] = high;
        }
        GradientField one = GradientField.getField(1);
        for (int k = 0; k < 2; k++) for (double away : new double[] {100, 1, 1e-2, 1e-3, 1e-4, 1e-5}) {
            double x = edges[k] + (k == 0 ? away : -away);
            Gradient angle = Gradient.variable(1, 0, x).divide(7e6);
            var p = new FieldVector3D<>(angle.cos().multiply(-7e6), sun).add(new FieldVector3D<>(angle.sin().multiply(7e6), side));
            var pv = new FieldPVCoordinates<>(p, new FieldVector3D<>(one, new Vector3D(7.5e3, side)));
            var s = new FieldSpacecraftState<>(new FieldCartesianOrbit<>(pv, gcrf, new FieldAbsoluteDate<>(one, t0), one.getZero().newInstance(mu)));
            newer.init(state.apply(x), t0);
            // it grows with the square root of the distance: from differences where rounding does not disturb them, at 100 m
            double middle = edges[k] + (k == 0 ? 100 : -100);
            double expected = (classic.getLightingRatio(state.apply(middle + 10)) - classic.getLightingRatio(state.apply(middle - 10))) / 20 * Math.sqrt(away / 100);
            System.out.printf("F74    %.0e m inside the penumbra from the edge of the %s (%.0f km wide): derivative of the lighting ratio %.3e /m by SolarRadiationPressure, %.3e /m by ConicallyShadowedLightFluxModel, expected %.3e /m%n",
                away, k == 0 ? "umbra" : "light", (edges[1] - edges[0]) / 1e3, classic.getLightingRatio(s).getPartialDerivative(0), newer.getLightingRatio(s).getPartialDerivative(0), expected);
        }
        for (String kind : new String[] {"no sunlight", "SolarRadiationPressure", "ConicallyShadowedLightFluxModel"}) for (double tolerance : new double[] {1, 1e-3, 1e-5}) {
            RealMatrix[] m = new RealMatrix[2];
            java.util.function.IntFunction<NumericalPropagator> make = k -> {
                var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6 + 1e-4 * k, 0, 0), new Vector3D(0, 5e3, 5.6e3)), gcrf, t0, mu);
                double[][] t = ToleranceProvider.getDefaultToleranceProvider(tolerance).getTolerances(orbit, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
                NumericalPropagator p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 1000, t[0], t[1]));
                p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
                p.setInitialState(new SpacecraftState(orbit).withMass(500));
                if (kind.startsWith("Solar")) p.addForceModel(new SolarRadiationPressure(sunBody, earth, craft));
                if (kind.startsWith("Con")) p.addForceModel(new RadiationPressureModel(new ConicallyShadowedLightFluxModel(Constants.SUN_RADIUS, sunBody, radius), craft));
                return p;
            };
            for (int k = 0; k < 2; k++) {
                NumericalPropagator p = make.apply(k);
                MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
                m[k] = h.getStateTransitionMatrix(p.propagate(t0.shiftedBy(86400)));
            }
            double size = 0, change = 0;
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { size = Math.max(size, Math.abs(m[0].getEntry(i, j))); change = Math.max(change, Math.abs(m[0].getEntry(i, j) - m[1].getEntry(i, j))); }
            System.out.printf("F74    %s, tolerance %.0e m: starting 0.1 mm away changes the matrix after a day by %.1e of its largest value (position by position); it is off by %.1e from differences%n", kind, tolerance, change / size, matrixError(() -> make.apply(0), 86400)[0]);
        }
    }

    static String ccsds(String name) throws Exception { return Files.readString(Path.of(System.getProperty("orekit.repo"), "src/test/resources/ccsds", name)); }

    static ParserBuilder parsers() { return new ParserBuilder().withMu(Constants.EIGEN5C_EARTH_MU).withDefaultMass(1000.0); }

    interface Reading { Object read(String text) throws Exception; }

    static void show(String what, Reading reading, String text) {
        String result;
        try { result = String.valueOf(reading.read(text)); } catch (Exception e) { result = e.toString(); }
        System.out.println(what + ": " + result.replaceAll("\\s+", " "));
    }

    /** The lines of a text written by Orekit that contain one of some words. */
    static String lines(CharSequence text, String... words) {
        return text.toString().lines().filter(l -> Arrays.stream(words).anyMatch(l::contains)).toList().toString();
    }

    static CharSequence written(Omm m) throws Exception { StringBuilder b = new StringBuilder(); new WriterBuilder().buildOmmWriter().writeMessage(new KvnGenerator(b, 1, "x", 0, 0), m); return b; }
    static CharSequence written(Opm m) throws Exception { StringBuilder b = new StringBuilder(); new WriterBuilder().buildOpmWriter().writeMessage(new KvnGenerator(b, 1, "x", 0, 0), m); return b; }
    static CharSequence written(Cdm m) throws Exception { StringBuilder b = new StringBuilder(); new WriterBuilder().buildCdmWriter().writeMessage(new KvnGenerator(b, 1, "x", 0, 0), m); return b; }

    static void ccsdsMessages() throws Exception {
        // a spacecraft whose X axis is that of the outer frame, turned by 90 degrees around it, that spins around its own Z axis
        String half = Double.toString(Math.sqrt(0.5));
        String aem = "CCSDS_AEM_VERS = 2.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nMETA_START\nOBJECT_NAME = A\nOBJECT_ID = 2020-001A\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\n"
            + "TIME_SYSTEM = UTC\nSTART_TIME = 2020-01-01T00:00:00\nSTOP_TIME = 2020-01-01T00:01:00\nATTITUDE_TYPE = QUATERNION/ANGVEL\nANGVEL_FRAME = SC_BODY_1\nMETA_STOP\nDATA_START\n"
            + "2020-01-01T00:00:00 " + half + " 0 0 " + half + " 0 0 1\n2020-01-01T00:01:00 " + half + " 0 0 " + half + " 0 0 1\nDATA_STOP\n";
        Reading rate = s -> {
            Vector3D v = parsers().buildAemParser().parseMessage(text(s)).getSegments().get(0).getAngularCoordinates().get(0).getRotationRate();
            return String.format(Locale.US, "(%.3f, %.3f, %.3f) deg/s along the spacecraft axes", FastMath.toDegrees(v.getX()), FastMath.toDegrees(v.getY()), FastMath.toDegrees(v.getZ()));
        };
        show("F78    AEM with the angular velocity (0, 0, 1) deg/s in the spacecraft frame", rate, aem);
        show("F78    the same numbers in the outer frame", rate, aem.replace("ANGVEL_FRAME = SC_BODY_1", "ANGVEL_FRAME = EME2000"));
        String swapped = aem.replace("REF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1", "REF_FRAME_A = SC_BODY_1\nREF_FRAME_B = EME2000");
        show("F78    attitudes from the spacecraft to the outer frame, angular velocity in the spacecraft frame", rate, swapped);
        show("F78    the same numbers in the outer frame", rate, swapped.replace("ANGVEL_FRAME = SC_BODY_1", "ANGVEL_FRAME = EME2000"));

        String quaternion = aem.replace("/ANGVEL", "").replace("ANGVEL_FRAME = SC_BODY_1\n", "").replace(" 0 0 1\n", "\n");
        AbsoluteDate date = new AbsoluteDate(2020, 1, 1, TimeScalesFactory.getUTC());
        Reading attitude = s -> {
            var segment = parsers().buildAemParser().parseMessage(text(s)).getSegments().get(0);
            Vector3D x = Vector3D.PLUS_J;
            return "+Y of the outer frame is " + segment.getAngularCoordinates().get(0).getRotation().applyTo(x) + " from the coordinates, "
                + segment.getAttitudeProvider().getAttitude((d, f) -> new TimeStampedPVCoordinates(d, new Vector3D(7e6, 0, 0), new Vector3D(0, 7.5e3, 0)), date, FramesFactory.getEME2000()).getRotation().applyTo(x)
                + " from the provider";
        };
        show("F79    AEM from EME2000 to the spacecraft", attitude, quaternion);
        show("F79    the same numbers from the spacecraft to EME2000", attitude, quaternion.replace("REF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1", "REF_FRAME_A = SC_BODY_1\nREF_FRAME_B = EME2000"));

        String apm = "CCSDS_APM_VERS = 2.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nOBJECT_NAME = A\nOBJECT_ID = 2020-001A\nTIME_SYSTEM = UTC\nEPOCH = 2020-01-01T00:00:00\n"
            + "QUAT_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nQ1 = " + half + "\nQ2 = 0\nQ3 = 0\nQC = " + half + "\nQUAT_STOP\n"
            + "ANGVEL_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nANGVEL_FRAME = SC_BODY_1\nANGVEL_X = 0 [deg/s]\nANGVEL_Y = 0 [deg/s]\nANGVEL_Z = 1 [deg/s]\nANGVEL_STOP\n";
        Reading spin = s -> {
            Vector3D v = parsers().buildApmParser().parseMessage(text(s)).getSegments().get(0).getData().getAttitude(FramesFactory.getEME2000(), null).getSpin();
            return String.format(Locale.US, "(%.3f, %.3f, %.3f) deg/s along the spacecraft axes", FastMath.toDegrees(v.getX()), FastMath.toDegrees(v.getY()), FastMath.toDegrees(v.getZ()));
        };
        show("F80    APM with the angular velocity (0, 0, 1) deg/s in the spacecraft frame", spin, apm);
        show("F80    the same numbers in the outer frame", spin, apm.replace("ANGVEL_FRAME = SC_BODY_1", "ANGVEL_FRAME = EME2000"));
        show("F80    APM without EPOCH", s -> "read, epoch " + parsers().buildApmParser().parseMessage(text(s)).getSegments().get(0).getData().getEpoch(), apm.replace("EPOCH = 2020-01-01T00:00:00\n", ""));

        String cdm = ccsds("cdm/CDMExample1.txt");
        Reading miss = s -> parsers().buildCdmParser().parseMessage(text(s)).getRelativeMetadata().getMissDistance() + " m";
        show("F81    CDM, miss distance", miss, cdm);
        show("F81    CDM without MISS_DISTANCE", miss, cdm.replaceAll("MISS_DISTANCE.*\n", ""));
        Reading owners = s -> parsers().buildCdmParser().parseMessage(text(s)).getSegments().stream().map(o -> o.getData().getUserDefinedBlock().map(u -> u.getParameters().toString()).orElse("none")).toList();
        String xmlCdm = ccsds("cdm/CDMExample_issue_940.xml"), block = "<userDefinedParameters><USER_DEFINED_OWNER>%s</USER_DEFINED_OWNER></userDefinedParameters>";
        String second = xmlCdm.replaceAll("(?s)<userDefinedParameters>.*?</userDefinedParameters>", block.formatted("SECOND"));
        int end = second.indexOf("</data>", second.indexOf("<segment>"));
        show("F82    CDM with OWNER = FIRST in the first object and OWNER = SECOND in the second one, parameters of both", owners, second.substring(0, end) + block.formatted("FIRST") + second.substring(end));
        show("F82    CDM with this parameter in the second object only, in the form of the other XML messages, USER_DEFINED with an attribute", owners,
            second.replace("<USER_DEFINED_OWNER>SECOND</USER_DEFINED_OWNER>", "<USER_DEFINED parameter=\"OWNER\">SECOND</USER_DEFINED>"));
        String textCdm = ccsds("cdm/CDMExample_issue_940.txt");
        show("F82    CDM of version 2 in text with a parameter, second object with an alternate covariance", owners, textCdm);
        show("F82    the same without the alternate covariance", owners, textCdm.replaceAll("(?s)(OBJECT2.*?)ALT_COV_TYPE[^\n]*\n(.*?)CSIG3EIGVEC3[^\n]*\n", "$1$2"));

        String opm = "CCSDS_OPM_VERS = 3.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nOBJECT_NAME = A\nOBJECT_ID = 2020-001A\nCENTER_NAME = EARTH\nREF_FRAME = GCRF\nTIME_SYSTEM = UTC\n"
            + "EPOCH = 2020-01-01T00:00:00\nX = 7000\nY = 0\nZ = 0\nX_DOT = 0\nY_DOT = 7.5\nZ_DOT = 0\n";
        String burn = "MAN_EPOCH_IGNITION = 2020-01-01T01:00:00\nMAN_DURATION = 10\nMAN_DELTA_MASS = -1\nMAN_REF_FRAME = RTN\nMAN_DV_1 = 0\nMAN_DV_2 = 0.001\nMAN_DV_3 = 0\n";
        Reading burns = s -> parsers().buildOpmParser().parseMessage(text(s)).getData().getManeuvers().size() + " manoeuvres";
        show("F83    OPM with 2 manoeuvres", burns, opm + burn + burn);
        show("F83    OPM without the last line of the second", burns, opm + burn + burn.replace("MAN_DV_3 = 0\n", ""));
        String tdm = "CCSDS_TDM_VERS = 2.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = UTC\nPARTICIPANT_1 = A\nMETA_STOP\nDATA_START\n"
            + "ANGLE_1 = 2020-01-01T00:00:00 1\nANGLE_1 = 2020-01-01T00:00:01 2\nDATA_STOP\n";
        Reading segments = s -> parsers().buildTdmParser().parseMessage(text(s)).getSegments().stream().map(x -> x.getData().getObservations().size()).toList();
        show("F83    TDM, observations in each segment", segments, tdm);
        show("F83    TDM without DATA_STOP", segments, tdm.replace("DATA_STOP\n", ""));
        show("F83    TDM with DATA_START again before the second observation", segments, tdm.replace("ANGLE_1 = 2020-01-01T00:00:01", "DATA_START\nANGLE_1 = 2020-01-01T00:00:01"));
        show("F83    AEM without DATA_STOP, segments", s -> parsers().buildAemParser().parseMessage(text(s)).getSegments().size(), aem.replace("DATA_STOP\n", ""));
        String ocm = "CCSDS_OCM_VERS = 3.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = UTC\nEPOCH_TZERO = 2020-01-01T00:00:00\nMETA_STOP\n"
            + "TRAJ_START\nTRAJ_REF_FRAME = GCRF\nTRAJ_TYPE = KEPLERIAN\n0 7000 0.01 50 0 0 90\nTRAJ_STOP\n";
        Reading trajectories = s -> parsers().buildOcmParser().parseMessage(text(s)).getData().getTrajectoryBlocks().size() + " trajectories";
        show("F83    OCM with TRAJ_STOP twice", trajectories, ocm + "TRAJ_STOP\n");
        show("F83    OCM without TRAJ_STOP", s -> parsers().buildOcmParser().parseMessage(text(s)).getData().getTrajectoryBlocks(), ocm.replace("TRAJ_STOP\n", ""));

        Reading gm = s -> {
            Ocm m = parsers().buildOcmParser().parseMessage(text(s));
            var trajectory = m.getData().getTrajectoryBlocks().get(0);
            return trajectory.getCoordinates().get(0).getVelocity().getNorm() + " m/s, computed with " + trajectory.getMu() + " m3/s2, while the message has " + m.getData().getPerturbationsBlock().map(PerturbationsShow::gm).orElse("none");
        };
        show("F84    OCM with Keplerian elements, velocity", gm, ocm);
        show("F84    the same with GM = 300000 km3/s2 in the message", gm, ocm + "PERT_START\nGM = 300000 [km**3/s**2]\nPERT_STOP\n");

        String omm = ccsds("odm/omm/OMMExample1.txt");
        show("F85    OMM with a true anomaly, written again", s -> lines(written(parsers().buildOmmParser().parseMessage(text(s))), "ANOMALY"), omm.replace("MEAN_ANOMALY", "TRUE_ANOMALY"));
        show("F85    OMM with BTERM and AGOM instead of BSTAR, read", s -> "BTERM = " + parsers().buildOmmParser().parseMessage(text(s)).getData().getTLEBlock().get().getBTerm(), sgp4Xp(omm));
        show("F85    the same, written again", s -> lines(written(parsers().buildOmmParser().parseMessage(text(s))), "BTERM", "AGOM"), sgp4Xp(omm));
        show("F85    OPM with X_DDOT = 0.001 km/s2, written again", s -> lines(written(parsers().buildOpmParser().parseMessage(text(s))), "DDOT"), opm + "X_DDOT = 0.001\nY_DDOT = 0\nZ_DDOT = 0\n");
        show("F85    OPM with a manoeuvre without MAN_DURATION, written again", s -> lines(written(parsers().buildOpmParser().parseMessage(text(s))), "MAN_"), opm + burn.replace("MAN_DURATION = 10\n", ""));
        String[] kept = {"CLASSIFICATION", "CONJUNCTION_ID", "ALT_COV_TYPE", "CX_X", "USER_DEFINED"};
        String cdm2 = ccsds("cdm/CDMExample_issue_940.txt");
        show("F85    CDM 2.0, lines read", s -> lines(s, kept).length() > 2, cdm2);
        show("F85    the same lines written again", s -> lines(written(parsers().buildCdmParser().parseMessage(text(s))), kept), cdm2);

        show("F86    TDM without RANGE_MODULUS, getRangeModulus", s -> parsers().buildTdmParser().parseMessage(text(s)).getSegments().get(0).getMetadata().getRangeModulus(null), tdm.replace("META_STOP", "RANGE_UNITS = km\nMETA_STOP"));
        show("F86    TDM without CORRECTION_RANGE, getCorrectionRange", s -> parsers().buildTdmParser().parseMessage(text(s)).getSegments().get(0).getMetadata().getCorrectionRange(null), tdm.replace("META_STOP", "RANGE_UNITS = km\nMETA_STOP"));
        for (String word : List.of("YES", "UNKNOWN", "UNKOWN"))
            show("F86    CDM with OBS_BEFORE_NEXT_MESSAGE = " + word, s -> parsers().buildCdmParser().parseMessage(text(s)).getSegments().get(0).getMetadata().getObsBeforeNextMessage(),
                ccsds("cdm/CDMExample_issue_940.txt").replaceFirst("(?m)^OBS_BEFORE_NEXT_MESSAGE .*", "OBS_BEFORE_NEXT_MESSAGE = " + word));
        System.out.println("F86    values of YesNoUnknown: " + Arrays.toString(org.orekit.files.ccsds.definitions.YesNoUnknown.values()));
        show("F86    XML element whose only child has the same name", s -> parsers().buildOmmParser().parseMessage(text(s)), "<?xml version=\"1.0\"?>\n<omm id=\"CCSDS_OMM_VERS\" version=\"3.0\"><header><COMMENT><COMMENT>a</COMMENT></COMMENT></header></omm>");
    }

    static final class PerturbationsShow { static String gm(Perturbations p) { return "GM = " + p.getGm(); } }

    /** Turns the drag term of an OMM into those of the extended SGP4 model. */
    static String sgp4Xp(String omm) {
        return omm.replaceAll("EPHEMERIS_TYPE.*", "EPHEMERIS_TYPE = 4").replaceAll("BSTAR.*", "BTERM = 0.02 [m**2/kg]\nAGOM = 0.01 [m**2/kg]");
    }

    /** Yaw compensation towards a point that does not slide over the ground. */
    static void attitudes() {
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(7.0e6, 0.001, 1.7, 0.3, 0.5, 0.2, PositionAngleType.TRUE, gcrf, date, Constants.EIGEN5C_EARTH_MU);
        GeodeticPoint below = earth.transform(orbit.getPosition(), gcrf, date);
        var fixed = new org.orekit.attitudes.TargetPointing(gcrf, itrf, earth.transform(new GeodeticPoint(below.getLatitude() + 0.05, below.getLongitude(), 0)));
        for (var law : List.of(new org.orekit.attitudes.NadirPointing(gcrf, earth), fixed)) {
            var yaw = new org.orekit.attitudes.YawCompensation(gcrf, law);
            StringBuilder angles = new StringBuilder();
            for (int i = 0; i < 6; i++) angles.append(String.format(" %.2f", FastMath.toDegrees(yaw.getYawAngle(orbit, date.shiftedBy(i), gcrf))));
            System.out.println("F87  yaw compensation of " + law.getClass().getSimpleName() + ", one second apart, in degrees:" + angles);
        }
    }

    /** Thrust along the first axis of a satellite whose law turns it around the line to the ground. */
    static void yawUnderThrust() {
        Frame gcrf = FramesFactory.getGCRF();
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        AbsoluteDate t0 = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var orbit = new CartesianOrbit(new KeplerianOrbit(7.0e6, 0.001, 1.7, 0.3, 0.5, 0.2, PositionAngleType.TRUE, gcrf, t0, Constants.EIGEN5C_EARTH_MU));
        var nadir = new NadirPointing(gcrf, earth);
        for (AttitudeProvider law : List.of(nadir, new YawCompensation(gcrf, nadir), new YawSteering(gcrf, nadir, CelestialBodyFactory.getSun(), Vector3D.PLUS_I))) {
            Rotation full = law.getAttitude(orbit, t0, gcrf).getRotation(), alone = law.getAttitudeRotation(orbit, t0, gcrf);
            // the same law, but its rotation is always the one of the attitude
            AttitudeProvider same = new AttitudeProvider() {
                public Attitude getAttitude(PVCoordinatesProvider p, AbsoluteDate d, Frame f) { return law.getAttitude(p, d, f); }
                public <T extends org.hipparchus.CalculusFieldElement<T>> FieldAttitude<T> getAttitude(FieldPVCoordinatesProvider<T> p, FieldAbsoluteDate<T> d, Frame f) { return law.getAttitude(p, d, f); }
            };
            List<Vector3D> ends = new ArrayList<>();
            for (AttitudeProvider used : List.of(law, same)) {
                var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 100, 1e-6, 1e-9), used);
                p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
                p.setInitialState(new SpacecraftState(orbit).withMass(500));
                p.addForceModel(new ConstantThrustManeuver(t0.shiftedBy(100), 1000, 10, 300, Vector3D.PLUS_I));
                ends.add(p.propagate(t0.shiftedBy(3600)).getPosition());
            }
            System.out.printf("F320 %s: getAttitudeRotation and the rotation of getAttitude are %.3f degrees apart; an hour with 10 N for 1000 s ends %.3f m from where the rotation of getAttitude leads%n",
                law.getClass().getSimpleName(), FastMath.toDegrees(Rotation.distance(full, alone)), Vector3D.distance(ends.get(0), ends.get(1)));
        }
    }

    /** Finds an orbit from 20 pairs of angles, all without error except that the elevation is 1 mrad too high. */
    static void estimation() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        var truth = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), gcrf, start, Constants.EIGEN5C_EARTH_MU);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        var satellite = new ObservableSatellite(0);
        for (boolean both : new boolean[] {true, false}) {
            var builder = new KeplerianPropagatorBuilder(new CartesianOrbitFactory(new CartesianOrbit(new PVCoordinates(truth.getPosition().add(new Vector3D(100, 100, 100)), truth.getVelocity()), gcrf, start, truth.getMu()), 1));
            var estimator = new BatchLSEstimator(new GaussNewtonOptimizer(), builder);
            estimator.setMaxIterations(50);
            estimator.setMaxEvaluations(50);
            estimator.setParametersConvergenceThreshold(1e-3);
            double[] one = {1, 1}, sigma = {1e-5, 1e-5}, zero = {0, 0}, scale = {1e-5, 1e-5}, least = {-1, -1};
            AngularAzEl last = null;
            Bias<AngularAzEl> bias = null;
            for (int i = 0; i < 20; i++) {
                var station = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(0.5, i, 100), "station " + i));
                AbsoluteDate date = start.shiftedBy(300 * i);
                for (var d : station.getParametersDrivers()) d.setReferenceDate(start);
                for (var d : satellite.getParametersDrivers()) d.setReferenceDate(start);
                double[] value = new AngularAzEl(station, date, zero, sigma, one, satellite)
                    .estimateWithoutDerivatives(0, 0, new SpacecraftState[] {new SpacecraftState(truth.shiftedBy(300 * i))}).getEstimatedValue();
                last = new AngularAzEl(station, date, new double[] {value[0], value[1] + 1e-3}, sigma, one, satellite);
                bias = new Bias<>(new String[] {"azimuth bias", "elevation bias"}, zero, scale, least, one);
                bias.getParametersDrivers().get(0).setSelected(both);
                bias.getParametersDrivers().get(1).setSelected(true);
                last.addModifier(bias);
                estimator.addMeasurement(last);
            }
            var elevation = bias.getParametersDrivers().get(1);
            String derivatives = Arrays.toString(last.estimate(0, 0, new SpacecraftState[] {new SpacecraftState(truth.shiftedBy(300 * 19))}).getParameterDerivatives(elevation));
            String found;
            try {
                Vector3D p = estimator.estimate()[0].getInitialState().getPosition();
                found = String.format("elevation bias %.6f, orbit %.3f m off after %d iterations", elevation.getValue(), p.distance(truth.getPosition()), estimator.getIterationsCount());
            } catch (OrekitException e) { found = e.getMessage(); }
            System.out.println("F88  selected: " + (both ? "both biases" : "the elevation bias only") + "; derivatives of azimuth and elevation with respect to the elevation bias " + derivatives + "; " + found);
        }
    }

    /** Transition matrix of a Kalman filter over 600 s that does not estimate x, or not vz. */
    static void filterWithFixedCoordinates() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), gcrf, start, Constants.EIGEN5C_EARTH_MU);
        for (int fixed : new int[] {-1, 0, 5}) {
            var builder = new KeplerianPropagatorBuilder(new CartesianOrbitFactory(orbit, 1));
            var drivers = builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers();
            if (fixed >= 0) drivers.get(fixed).setSelected(false);
            var covariance = org.hipparchus.linear.MatrixUtils.createRealIdentityMatrix(fixed < 0 ? 6 : 5);
            var estimator = new KalmanEstimatorBuilder().addPropagationConfiguration(builder, new ConstantProcessNoise(covariance)).build();
            RealMatrix[] transition = new RealMatrix[1];
            estimator.setObserver(e -> transition[0] = e.getPhysicalStateTransitionMatrix());
            var later = orbit.shiftedBy(600);
            var satellite = new ObservableSatellite(0);
            for (var d : satellite.getParametersDrivers()) d.setReferenceDate(start);
            estimator.estimationStep(new PositionMeasurement(later.getDate(), later.getPosition(), 1, 1, satellite));
            // the row of y, without the columns that are not estimated
            var row = new StringBuilder();
            for (double x : transition[0].getRow(fixed == 0 ? 0 : 1)) row.append(String.format(" %.3f", x));
            System.out.println("F89  " + (fixed < 0 ? "all coordinates estimated" : drivers.get(fixed).getName() + " not estimated") + "; change of y after 600 s with each coordinate that is:" + row);
        }
    }

    /** Orbit determination of two satellites at once, and with measurements that count as one. */
    static void severalSatellites() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        var one = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), gcrf, start, Constants.EIGEN5C_EARTH_MU);
        var two = new CartesianOrbit(new PVCoordinates(new Vector3D(0, 7.5e6, 1e5), new Vector3D(-5e3, 0, 5.3e3)), gcrf, start, Constants.EIGEN5C_EARTH_MU);
        AbsoluteDate later = start.shiftedBy(600);
        java.util.function.Supplier<ObservableSatellite[]> satellites = () -> IntStream.range(0, 2).mapToObj(k -> {
            var satellite = new ObservableSatellite(k);
            for (var d : satellite.getParametersDrivers()) d.setReferenceDate(start);
            return satellite;
        }).toArray(ObservableSatellite[]::new);

        // each has an engine, of which only the first one burns 10 % more than expected; only this satellite is observed
        for (String[] names : new String[][] {{"a ", "b "}, {"b ", "a "}}) {
            var filter = new KalmanEstimatorBuilder();
            Propagator truth = null;
            for (int k = -1; k < 2; k++) {
                var orbit = k < 1 ? one : two;
                var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory(orbit, 1), new DormandPrince853IntegratorBuilder(0.001, 300, 0.01));
                builder.setMass(1000);
                builder.addForceModel(new ConstantThrustManeuver(start.shiftedBy(60), 300, k < 0 ? 11 : 10, 300, new FrameAlignedProvider(gcrf), Vector3D.PLUS_I, k < 0 ? "" : names[k]));
                if (k < 0) {
                    truth = builder.buildPropagator();
                    continue;
                }
                for (var d : builder.getPropagationParametersDrivers().getDrivers()) d.setSelected(d.getName().endsWith("thrust"));
                var errors = MatrixUtils.createRealDiagonalMatrix(new double[] {1e-4, 1e-4, 1e-4, 1e-10, 1e-10, 1e-10, 1});
                filter.addPropagationConfiguration(builder, new ConstantProcessNoise(errors, errors.scalarMultiply(1e-9)));
            }
            var estimator = filter.build();
            var satellite = satellites.get();
            for (int i = 1; i < 10; i++) {
                AbsoluteDate date = start.shiftedBy(60 * i);
                estimator.estimationStep(new PositionMeasurement(date, truth.propagate(date).getPosition(), 0.01, 1, satellite[0]));
            }
            var found = new StringBuilder();
            for (var d : estimator.getPropagationParametersDrivers(true).getDrivers()) found.append(String.format(", %s %.3f N", d.getName(), d.getValue()));
            System.out.println("F310 the first satellite burns with 11 N instead of 10 N, the other one is not observed" + found);
        }

        // the orbit of the second satellite is known, and so is the first one but for a bias of 5 m
        for (boolean known : new boolean[] {false, true}) {
            var builder = new KeplerianPropagatorBuilder(new CartesianOrbitFactory(one, 1));
            var other = new KeplerianPropagatorBuilder(new CartesianOrbitFactory(two, 1));
            var bias = new Bias<InterSatellitesRange>(new String[] {"bias"}, new double[] {0}, new double[] {1}, new double[] {-100}, new double[] {100});
            var driver = bias.getParametersDrivers().getFirst();
            driver.setSelected(true);
            var list = new ParameterDriversList();
            list.add(driver);
            var filter = new KalmanEstimatorBuilder().estimatedMeasurementsParameters(list, null);
            filter.addPropagationConfiguration(builder, new ConstantProcessNoise(MatrixUtils.createRealDiagonalMatrix(new double[] {1e-6, 1e-6, 1e-6, 1e-12, 1e-12, 1e-12, 100})));
            if (known) for (var d : other.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers()) d.setSelected(false);
            filter.addPropagationConfiguration(other, new ConstantProcessNoise(MatrixUtils.createRealDiagonalMatrix(known ? new double[] {100} : new double[] {1e-6, 1e-6, 1e-6, 1e-12, 1e-12, 1e-12, 100})));
            var estimator = filter.build();
            var satellite = satellites.get();
            var m = new InterSatellitesRange(satellite[0], satellite[1], false, later, 0, 0.1, 1);
            m.setObservedValue(new double[] {5 + m.estimateWithoutDerivatives(0, 0, new SpacecraftState[] {new SpacecraftState(one.shiftedBy(600)), new SpacecraftState(two.shiftedBy(600))}).getEstimatedValue()[0]});
            m.addModifier(bias);
            var before = estimator.getPhysicalEstimatedCovarianceMatrix();
            estimator.estimationStep(m);
            System.out.printf("F311 range with a bias of 5 m, orbit of the second satellite %s: variance of the first guess %.0f m^2, bias found %.3f m%n", known ? "known" : "looked for",
                before.getEntry(before.getRowDimension() - 1, before.getRowDimension() - 1), driver.getValue());
        }

        java.util.function.Supplier<PropagatorBuilder[]> builders = () -> Stream.of(one, two).map(o -> new KeplerianPropagatorBuilder(new CartesianOrbitFactory(o, 1))).toArray(PropagatorBuilder[]::new);
        var noise = new ConstantProcessNoise(MatrixUtils.createRealIdentityMatrix(6));
        for (boolean both : new boolean[] {false, true}) for (boolean unscented : new boolean[] {false, true}) {
            var satellite = satellites.get();
            var b = builders.get();
            var second = new PositionMeasurement(later, two.shiftedBy(600).getPosition(), 1, 1, satellite[1]);
            ObservedMeasurement<?> m = both ? new MultiplexedMeasurement(List.of(second, new PositionMeasurement(later, one.shiftedBy(600).getPosition(), 1, 1, satellite[0]))) : second;
            String result;
            try {
                double[][] predicted = new double[1][];
                KalmanObserver observer = e -> predicted[0] = e.getPredictedMeasurement().getEstimatedValue();
                if (unscented) {
                    var filter = new UnscentedKalmanEstimatorBuilder().addPropagationConfiguration(b[0], noise).addPropagationConfiguration(b[1], noise).unscentedTransformProvider(new JulierUnscentedTransform(12)).build();
                    filter.setObserver(observer);
                    filter.estimationStep(m);
                } else {
                    var filter = new KalmanEstimatorBuilder().addPropagationConfiguration(b[0], noise).addPropagationConfiguration(b[1], noise).build();
                    filter.setObserver(observer);
                    filter.estimationStep(m);
                }
                result = String.format("the first position is %.0f m off the prediction", new Vector3D(Arrays.copyOf(predicted[0], 3)).distance(new Vector3D(Arrays.copyOf(m.getObservedValue(), 3))));
            } catch (RuntimeException e) { result = e.toString(); }
            System.out.println("F312 perfect orbits, " + (both ? "position of the second and of the first satellite together, " : "position of the second satellite, ") + (unscented ? "unscented" : "extended") + " filter: " + result);
        }

        // both have the same attraction, so the order of the two must not matter
        for (int first = 0; first < 2; first++) {
            var filter = new KalmanEstimatorBuilder();
            for (var orbit : List.of(one, two)) {
                var b = new NumericalPropagatorBuilder(new CartesianOrbitFactory(orbit, 1), new DormandPrince853IntegratorBuilder(0.001, 300, 0.01));
                b.getPropagationParametersDrivers().getDrivers().getFirst().setSelected(true);
                filter.addPropagationConfiguration(b, new ConstantProcessNoise(MatrixUtils.createRealIdentityMatrix(7)));
            }
            var estimator = filter.build();
            RealMatrix[] slopes = new RealMatrix[1];
            estimator.setObserver(e -> slopes[0] = e.getPhysicalMeasurementJacobian());
            var satellite = satellites.get();
            estimator.estimationStep(new InterSatellitesRange(satellite[first], satellite[1 - first], true, later, 1e7, 1, 1));
            double[] range = new double[2];
            for (int k = 0; k < 2; k++) {
                double mu = Constants.EIGEN5C_EARTH_MU + (k == 0 ? -1e8 : 1e8);
                range[k] = Stream.of(one, two).map(o -> new CartesianOrbit(new PVCoordinates(o.getPosition(), o.getVelocity()), gcrf, start, mu).shiftedBy(600).getPosition()).reduce(Vector3D::subtract).get().getNorm();
            }
            System.out.printf("F313 derivative of the two-way range from satellite %d to %d by the attraction that both have: %.4e, of the distance: %.4e%n", first, 1 - first, slopes[0].getEntry(0, 12), (range[1] - range[0]) / 2e8);
        }

        // the attraction is looked for with the first satellite, and known or looked for with the second one
        for (boolean known : new boolean[] {false, true}) {
            var filter = new KalmanEstimatorBuilder();
            for (int k = 0; k < 2; k++) {
                var b = builders.get()[k];
                boolean wanted = k == 0 || !known;
                b.getPropagationParametersDrivers().getDrivers().getFirst().setSelected(wanted);
                filter.addPropagationConfiguration(b, new ConstantProcessNoise(MatrixUtils.createRealIdentityMatrix(wanted ? 7 : 6)));
            }
            String result;
            try {
                result = filter.build().getPhysicalEstimatedCovarianceMatrix().getRowDimension() + " numbers to find";
            } catch (RuntimeException e) { result = e.toString(); }
            System.out.println("F318 filter that looks for the attraction with the first of two satellites, and with the second one " + (known ? "not: " : "too: ") + result);
        }
        {
            var both = builders.get();
            for (int k = 0; k < 2; k++) both[k].getPropagationParametersDrivers().getDrivers().getFirst().setSelected(k == 0);
            var fit = new BatchLSEstimator(new GaussNewtonOptimizer(), both);
            fit.getPropagationParametersDrivers(false);
            System.out.println("F318 the same with a fit: the attraction of the second satellite is " + (both[1].getPropagationParametersDrivers().getDrivers().getFirst().isSelected() ? "looked for too" : "known"));
        }

        for (boolean together : new boolean[] {false, true}) {
            var satellite = satellites.get();
            var clock = satellite[0].getParametersDrivers().getFirst();
            clock.setSelected(true);
            var estimator = new BatchLSEstimator(new GaussNewtonOptimizer(), builders.get()[0]);
            estimator.setParametersConvergenceThreshold(1e-3);
            estimator.setMaxIterations(20);
            estimator.setMaxEvaluations(20);
            var station = new GroundStation(new TopocentricFrame(new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true)), new GeodeticPoint(0.1, 0.2, 0), "station"));
            for (int i = 0; i < 20; i++) {
                AbsoluteDate date = start.shiftedBy(300 * i);
                clock.setValue(1e-6);
                List<ObservedMeasurement<?>> parts = new ArrayList<>();
                for (boolean rate : new boolean[] {false, true}) {
                    ObservedMeasurement<?> m = rate ? new RangeRate(station, date, 0, 1e-3, 1, false, satellite[0]) : new org.orekit.estimation.measurements.Range(station, false, date, 0, 1, 1, satellite[0]);
                    for (var d : m.getParametersDrivers()) d.setReferenceDate(start);
                    m.setObservedValue(m.estimateWithoutDerivatives(0, 0, new SpacecraftState[] {new SpacecraftState(one.shiftedBy(300 * i))}).getEstimatedValue());
                    parts.add(m);
                }
                clock.setValue(0);
                if (together) estimator.addMeasurement(new MultiplexedMeasurement(parts)); else parts.forEach(estimator::addMeasurement);
            }
            String result;
            try {
                estimator.estimate();
                result = String.format("clock bias found %.3e s", clock.getValue());
            } catch (RuntimeException e) { result = e.toString().replaceAll("(.{150}).*", "$1..."); }
            System.out.println("F314 ranges and range rates with a clock bias of 1e-6 s of the satellite, " + (together ? "each two as one measurement: " : "on their own: ") + result);
        }

        // two ranges with the same bias, but each with a modifier of its own
        for (boolean same : new boolean[] {true, false}) {
            var satellite = satellites.get();
            var estimator = new BatchLSEstimator(new GaussNewtonOptimizer(), builders.get());
            estimator.setParametersConvergenceThreshold(1e-3);
            estimator.setMaxIterations(20);
            estimator.setMaxEvaluations(20);
            java.util.function.Supplier<Bias<InterSatellitesRange>> made = () -> {
                var bias = new Bias<InterSatellitesRange>(new String[] {"bias"}, new double[] {0}, new double[] {1}, new double[] {-100}, new double[] {100});
                bias.getParametersDrivers().getFirst().setSelected(true);
                return bias;
            };
            var shared = made.get();
            for (int i = 0; i < 10; i++) {
                AbsoluteDate date = start.shiftedBy(300 * i);
                var states = Stream.of(one, two).map(o -> new SpacecraftState(o.shiftedBy(date.durationFrom(start)))).toArray(SpacecraftState[]::new);
                var range = new InterSatellitesRange(satellite[0], satellite[1], false, date, 0, 1, 1);
                range.setObservedValue(new double[] {5 + range.estimateWithoutDerivatives(0, 0, states).getEstimatedValue()[0]});
                range.addModifier(same ? shared : made.get());
                List<ObservedMeasurement<?>> parts = new ArrayList<>(List.of(range));
                for (int k = 0; k < 2; k++) parts.add(new PositionMeasurement(date, states[k].getPosition(), 1, 1, satellite[k]));
                estimator.addMeasurement(new MultiplexedMeasurement(parts));
            }
            String result;
            try {
                estimator.estimate();
                result = String.format("bias found %.3f m", estimator.getMeasurementsParametersDrivers(true).getDrivers().getFirst().getValue());
            } catch (RuntimeException e) { result = e.toString().replaceAll("(.{150}).*", "$1..."); }
            System.out.println("F315 positions and a range as one measurement, ten times, " + (same ? "with one modifier: " : "with a modifier each: ") + result);
        }

        // the row of y of the last position, and its derivative by the speed along x at the start
        for (boolean last : new boolean[] {false, true}) {
            var satellite = satellites.get();
            var estimator = new BatchLSEstimator(new GaussNewtonOptimizer(), Stream.of(one, two).map(o -> new KeplerianPropagatorBuilder(new CartesianOrbitFactory(
                new CartesianOrbit(new PVCoordinates(o.getPosition().add(new Vector3D(10, 10, 10)), o.getVelocity()), gcrf, start, o.getMu()), 1))).toArray(PropagatorBuilder[]::new));
            estimator.setParametersConvergenceThreshold(1e-3);
            estimator.setMaxIterations(20);
            estimator.setMaxEvaluations(20);
            for (int i = 0; i < 10; i++) {
                AbsoluteDate date = start.shiftedBy(300 * i);
                var states = Stream.of(one, two).map(o -> new SpacecraftState(o.shiftedBy(date.durationFrom(start)))).toArray(SpacecraftState[]::new);
                List<ObservedMeasurement<?>> parts = new ArrayList<>();
                for (int k = 0; k < 2; k++) parts.add(new PositionMeasurement(date, states[k].getPosition(), 1, 1, satellite[k]));
                var range = new InterSatellitesRange(satellite[0], satellite[1], false, date, 0, 1, 1);
                range.setObservedValue(range.estimateWithoutDerivatives(0, 0, states).getEstimatedValue());
                parts.add(last ? 2 : 0, range);
                estimator.addMeasurement(new MultiplexedMeasurement(parts));
            }
            Propagator found = estimator.estimate()[0];
            var slopes = estimator.getOptimum().getJacobian();
            System.out.printf("F316 positions of two satellites and a range between them as one measurement, the range %s: derivative of y of the first satellite after 2700 s by its speed along y at the start %.6f s%n", last ? "last" : "first",
                slopes.getEntry(9 * 7 + (last ? 1 : 2), 4));
            System.out.printf("F317 the same measurements, without errors, from a guess that is 17 m off: orbit of the first satellite %.3f m off, root mean square of the residuals %.3f%n",
                found.getInitialState().getPosition().distance(one.getPosition()), estimator.getOptimum().getRMS());
        }
    }

    /** What Gooding's method gives to a guess of the ranges, and how it fails when no guess leads to an orbit. */
    static void gooding() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        AbsoluteDate[] d = {start, start.shiftedBy(300), start.shiftedBy(600)};
        // an observer in one low orbit and a satellite in another
        var observer = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 7.5e3, 0)), gcrf, d[0], mu);
        var satellite = new CartesianOrbit(new PVCoordinates(new Vector3D(7.5e6, 1e6, 0), new Vector3D(0, 5e3, 5e3)), gcrf, d[0], mu);
        Vector3D[] o = new Vector3D[3], s = new Vector3D[3];
        for (int i = 0; i < 3; i++) {
            o[i] = observer.shiftedBy(300 * i).getPosition();
            s[i] = satellite.shiftedBy(300 * i).getPosition().subtract(o[i]).normalize();
        }
        IodGoodingRangeGuess spy = (o1, o2, o3, s1, s2, s3) -> {
            System.out.printf("F90  a range guess gets the second observer %.0f km from its position, and %.0f km from the third one%n", o2.distance(o[1]) / 1e3, o2.distance(o3) / 1e3);
            return new org.hipparchus.util.Pair<>(satellite.getPosition().distance(o[0]), satellite.shiftedBy(600).getPosition().distance(o[2]));
        };
        new IodGooding(mu).estimate(gcrf, o[0], o[1], o[2], s[0], d[0], s[1], d[1], s[2], d[2], List.of(spy));
        // the Gauss guess, whose estimate at the second date should be about right
        double right = new GaussRangeGuess(gcrf, mu, d[0], d[1], d[2]).getRangeGuess(o[0], o[1], o[2], s[0], s[1], s[2]).getFirst();
        double given = new GaussRangeGuess(gcrf, mu, d[0], d[1], d[2]).getRangeGuess(o[0], o[2], o[2], s[0], s[1], s[2]).getFirst();
        System.out.printf("F90  first range %.0f km; GaussRangeGuess with the right second observer: %.0f km, with the third one twice: %.0f km%n", satellite.getPosition().distance(o[0]) / 1e3, right / 1e3, given / 1e3);
        try {
            new IodGooding(mu).estimate(gcrf, o[0], o[1], o[2], s[0], d[0], s[1], d[1], s[2], d[2], List.of(new GoodingDefaultRangeGuess()));
        } catch (RuntimeException e) { System.out.println("F90  no guess leads to an orbit: " + e); }
    }

    /** One encounter; the covariance of the second object is given in three ways that mean the same. */
    static void collision() {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var first = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), gcrf, date, mu);
        var second = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6 + 30, 1e5 + 20, 10), new Vector3D(100, -5e3, 5.6e3)), gcrf, date, mu);
        RealMatrix m = org.hipparchus.linear.MatrixUtils.createRealDiagonalMatrix(new double[] {100 * 100, 200 * 200, 50 * 50, 0.01, 0.01, 0.01});
        var given = new org.orekit.propagation.covariance.StateCovariance(m, date, gcrf, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
        for (var c : List.of(given, given.changeCovarianceFrame(second, LOFType.QSW_INERTIAL), given.changeCovarianceType(second, OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE))) {
            var swapped = new org.orekit.ssa.collision.shorttermencounter.probability.twod.Patera2005();
            System.out.printf("F91  covariance of one object in %s: probability of collision %.4e if it is the first object, %.4e if it is the second%n",
                c.getLOF() != null ? "QSW_INERTIAL" : c.getOrbitParamsType(), swapped.compute(second, c, first, given, 10, 1e-15).getValue(), swapped.compute(first, given, second, c, 10, 1e-15).getValue());
        }
    }

    /** A transfer orbit whose perigee is so low that its period falls by some percent. */
    static void resonance() {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        var field = GravityFieldFactory.getConstantUnnormalizedProvider(20, 20, date);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        double perigee = 6378e3 + 150e3, apogee = 6378e3 + 35786e3, a = (perigee + apogee) / 2;
        var start = new SpacecraftState(new EquinoctialOrbit(new KeplerianOrbit(a, (apogee - perigee) / (apogee + perigee), 0.1, 1, 1, 1, PositionAngleType.MEAN, gcrf, date, field.getMu()))).withMass(1000);
        for (var type : List.of(PropagationType.OSCULATING, PropagationType.MEAN)) {
            var p = new org.orekit.propagation.semianalytical.dsst.DSSTPropagator(new DormandPrince853Integrator(100, 86400, 1, 1e-9), type);
            p.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTTesseral(itrf, Constants.WGS84_EARTH_ANGULAR_VELOCITY, field));
            p.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTAtmosphericDrag(new org.orekit.models.earth.atmosphere.HarrisPriester(CelestialBodyFactory.getSun(), earth), 2.2, 10, field.getMu()));
            p.setInitialState(start, PropagationType.MEAN);
            double[] last = {0, a};
            p.getMultiplexer().add(5000, s -> { last[0] = s.getDate().durationFrom(date) / 86400; last[1] = s.getOrbit().getA(); });
            String end;
            try { end = String.format("ends at %.0f km", p.propagate(date.shiftedBy(90 * 86400)).getOrbit().getA() / 1e3); } catch (RuntimeException e) { end = e.getClass().getSimpleName() + String.format(" after %.1f days at %.0f km", last[0], last[1] / 1e3); }
            System.out.printf("F92  DSST of type %s with tesseral harmonics and drag, from a = %.0f km: %s%n", type, a / 1e3, end);
        }
    }

    /** Jacobi polynomials, each with other parameters, from several threads. */
    static void jacobi() throws InterruptedException {
        var messages = new java.util.concurrent.ConcurrentSkipListSet<String>();
        var failed = new java.util.concurrent.atomic.AtomicInteger();
        Thread run = new Thread(() -> java.util.stream.IntStream.range(0, 160000).parallel().forEach(i -> {
            try { org.hipparchus.analysis.polynomials.PolynomialsUtils.createJacobiPolynomial(1, i / 400, i % 400); } catch (RuntimeException e) { failed.incrementAndGet(); messages.add(e.toString()); }
        }));
        run.setDaemon(true);
        run.start();
        run.join(20000);
        System.out.printf("F93  %s of 160000 Jacobi polynomials fail in several threads (varies): %s%s%n", failed, messages, run.isAlive() ? "; still running after 20 s" : "");
    }

    /** Osculating elements of DSST against numerical propagation over one revolution, with forces so weak that their square does not matter. */
    static void shortPeriods() {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var sun = CelestialBodyFactory.getSun();
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, gcrf);
        double[][] c = {{1}, {0, 0}, {0, 0, 0}, {1e-8, 0, 0, 0}}, zero = {{0}, {0, 0}, {0, 0, 0}, {0, 0, 0, 0}};
        var field = GravityFieldFactory.getUnnormalizedProvider(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, mu, TideSystem.UNKNOWN, c, zero);
        // an orbital plane that the shadow of the Earth never meets
        Vector3D toSun = sun.getPosition(date, gcrf).normalize(), axis = toSun.add(0.8, toSun.orthogonal()).normalize();
        double i = Vector3D.angle(axis, Vector3D.PLUS_K), node = Vector3D.PLUS_K.crossProduct(axis).getAlpha();
        for (boolean light : new boolean[] {false, true}) for (double e : new double[] {0.01, 0.2, 0.4}) {
            double a = 2e7 / (1 - e);
            var mean = new EquinoctialOrbit(new KeplerianOrbit(a, e, i, 1, node, 0.5, PositionAngleType.MEAN, gcrf, date, mu));
            double period = mean.getKeplerianPeriod();
            var dsst = new org.orekit.propagation.semianalytical.dsst.DSSTPropagator(new DormandPrince853Integrator(period / 100, period / 4, 1e-6, 1e-14), PropagationType.OSCULATING);
            dsst.addForceModel(light ? new org.orekit.propagation.semianalytical.dsst.forces.DSSTSolarRadiationPressure(1.3, 1, sun, earth, mu) : new org.orekit.propagation.semianalytical.dsst.forces.DSSTZonal(gcrf, field));
            dsst.setInitialState(new SpacecraftState(mean).withMass(1000), PropagationType.MEAN);
            var generator = dsst.getEphemerisGenerator();
            dsst.propagate(date.shiftedBy(period));
            var ephemeris = generator.getGeneratedEphemeris();
            var numerical = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 60, 1e-7, 1e-15));
            numerical.addForceModel(light ? new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(1, 1.3)) : new HolmesFeatherstoneAttractionModel(gcrf, GravityFieldFactory.getNormalizedProvider(field)));
            numerical.setInitialState(ephemeris.propagate(date));
            double error = 0, size = 0;
            for (int k = 0; k <= 100; k++) {
                AbsoluteDate t = date.shiftedBy(period * k / 100);
                double right = numerical.propagate(t).getOrbit().getA();
                error += FastMath.pow(right - ephemeris.propagate(t).getOrbit().getA(), 2);
                size += FastMath.pow(right - a, 2);
            }
            System.out.printf("F94  short-period terms of DSST for %s, e = %.2f: error of the semi-major axis %.1e of its variation%n", light ? "sunlight" : "J3", e, FastMath.sqrt(error / size));
        }
    }

    /** A perfect measurement for a filter that starts from the true orbit, and is told to leave out what is more than five standard deviations off. */
    static void outlier() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var truth = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var covariance = org.hipparchus.linear.MatrixUtils.createRealDiagonalMatrix(new double[] {1e4, 1e4, 1e4, 0.01, 0.01, 0.01});
        for (boolean unscented : new boolean[] {false, true}) {
            var builder = new KeplerianPropagatorBuilder(new CartesianOrbitFactory(truth, 1));
            var noise = new ConstantProcessNoise(covariance);
            var seen = new PVMeasurement(start, truth.getPosition(), truth.getVelocity(), 1, 0.01, 1, new ObservableSatellite(0));
            seen.addModifier(new org.orekit.estimation.measurements.modifiers.OutlierFilter<>(0, 5));
            KalmanEstimation[] last = new KalmanEstimation[1];
            if (unscented) {
                var filter = new UnscentedKalmanEstimatorBuilder().addPropagationConfiguration(builder, noise).unscentedTransformProvider(new org.hipparchus.util.JulierUnscentedTransform(6)).build();
                filter.setObserver(e -> last[0] = e);
                filter.estimationStep(seen);
            } else {
                var filter = new KalmanEstimatorBuilder().addPropagationConfiguration(builder, noise).build();
                filter.setObserver(e -> last[0] = e);
                filter.estimationStep(seen);
            }
            var predicted = last[0].getPredictedMeasurement();
            System.out.printf("F96 %s Kalman filter: vz %.4f measured, %.4f predicted, %.4f in the predicted state; the measurement is %s%n", unscented ? "unscented" : "extended", truth.getVelocity().getZ(),
                predicted.getEstimatedValue()[5], last[0].getPredictedSpacecraftStates()[0].getVelocity().getZ(), predicted.getStatus());
        }
    }

    /** Corrections of a range and a range rate for the troposphere: the second should be the rate of change of the first. */
    static void delayRate() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        GeodeticPoint below = earth.transform(orbit.getPosition(), orbit.getFrame(), start);
        var station = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(below.getLatitude() - 0.15, below.getLongitude(), 0), "station"));
        var satellite = new ObservableSatellite(0);
        var model = org.orekit.models.earth.troposphere.ModifiedSaastamoinenModel.getStandardModel();
        for (boolean twoWay : new boolean[] {false, true}) {
            double[] range = new double[2];
            for (int i = 0; i < 2; i++) {
                AbsoluteDate date = start.shiftedBy(10 * i);
                var m = new Range(station, twoWay, date, 0, 1, 1, satellite);
                m.addModifier(new org.orekit.estimation.measurements.modifiers.RangeTroposphericDelayModifier(model));
                for (var d : m.getParametersDrivers()) d.setReferenceDate(start);
                var e = m.estimateWithoutDerivatives(0, 0, new SpacecraftState[] {new SpacecraftState(orbit.shiftedBy(10 * i))});
                range[i] = e.getEstimatedValue()[0] - e.getOriginalEstimatedValue()[0];
            }
            var m = new RangeRate(station, start, 0, 1, 1, twoWay, satellite);
            m.addModifier(new org.orekit.estimation.measurements.modifiers.RangeRateTroposphericDelayModifier(model, twoWay));
            for (var d : m.getParametersDrivers()) d.setReferenceDate(start);
            var e = m.estimateWithoutDerivatives(0, 0, new SpacecraftState[] {new SpacecraftState(orbit)});
            System.out.printf("F97 %s way: the correction of the range changes by %.4f mm/s, that of the range rate is %.4f mm/s%n", twoWay ? "two" : "one", (range[1] - range[0]) * 100,
                (e.getEstimatedValue()[0] - e.getOriginalEstimatedValue()[0]) * 1000);
        }
    }

    /** Measurements with two stations, each estimated without and with derivatives. */
    static void twoStations() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        GeodeticPoint below = earth.transform(orbit.getPosition(), orbit.getFrame(), start);
        GroundStation[] stations = new GroundStation[2];
        for (int i = 0; i < 2; i++) stations[i] = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(below.getLatitude() - 0.05 * (i + 1), below.getLongitude(), 0), "station " + i));
        var satellite = new ObservableSatellite(0);
        SpacecraftState[] state = {new SpacecraftState(orbit)};
        for (int i = 0; i < 2; i++) {
            var m = new FDOA(stations[i], stations[1 - i], 1e9, start, 0, 1, 1, satellite);
            for (var d : m.getParametersDrivers()) d.setReferenceDate(start);
            System.out.printf("F188 frequency at the %s station less that at the other one: %.3f Hz without derivatives, %.3f Hz with them%n", i == 0 ? "nearer" : "farther",
                m.estimateWithoutDerivatives(0, 0, state).getEstimatedValue()[0], m.estimate(0, 0, state).getEstimatedValue()[0]);
        }
        for (double dt : new double[] {0, 10, 60}) {
            var m = new TurnAroundRange(stations[0], stations[1], start.shiftedBy(dt), 0, 1, 1, satellite);
            for (var d : m.getParametersDrivers()) d.setReferenceDate(start);
            System.out.printf("F189 turn-around range %2.0f s after the state: %.3f m without derivatives, %.3f m with them%n", dt,
                m.estimateWithoutDerivatives(0, 0, state).getEstimatedValue()[0], m.estimate(0, 0, state).getEstimatedValue()[0]);
        }
    }

    /** Modifiers that need the ends of the signal, in an estimate without derivatives and in one with them. */
    static void modifiersWithoutDerivatives() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        GeodeticPoint below = earth.transform(orbit.getPosition(), orbit.getFrame(), start);
        var station = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(below.getLatitude() - 0.05, below.getLongitude(), 0), "station"));
        var satellite = new ObservableSatellite(0);
        SpacecraftState[] state = {new SpacecraftState(orbit)};
        var phase = new org.orekit.estimation.measurements.gnss.Phase(station, start, 0, 0.19, 1, 1, satellite, new org.orekit.estimation.measurements.gnss.AmbiguityCache());
        phase.addModifier(new org.orekit.estimation.measurements.gnss.WindUpFactory().getWindUp(org.orekit.gnss.SatelliteSystem.GPS, 1, org.orekit.estimation.measurements.gnss.Dipole.CANONICAL_I_J, "x"));
        var range = new Range(station, false, start, 0, 1, 1, satellite);
        range.addModifier(new org.orekit.estimation.measurements.modifiers.RelativisticClockRangeModifier());
        for (var m : List.of(phase, range)) {
            for (var d : m.getParametersDrivers()) d.setReferenceDate(start);
            String plain;
            try { plain = String.valueOf(m.estimateWithoutDerivatives(0, 0, state).getEstimatedValue()[0]); } catch (RuntimeException e) { plain = e.toString(); }
            System.out.printf("F190 %s with %s: %s with derivatives; without: %s%n", m.getMeasurementType(), m.getModifiers().get(0).getEffectName(), m.estimate(0, 0, state).getEstimatedValue()[0], plain);
        }
        // the same way up and down, as half of it and as a whole
        var there = new Range(station, true, start, 0, 1, 1, satellite);
        there.addModifier(new org.orekit.estimation.measurements.modifiers.ShapiroRangeModifier(orbit.getMu()));
        var whole = new BistaticRange(station, station, start, 0, 1, 1, satellite);
        whole.addModifier(new org.orekit.estimation.measurements.modifiers.ShapiroBistaticRangeModifier(orbit.getMu()));
        for (var m : List.of(there, whole)) {
            for (var d : m.getParametersDrivers()) d.setReferenceDate(start);
            var e = m.estimateWithoutDerivatives(0, 0, state);
            System.out.printf("F191 %s %.3f m, Shapiro effect %.4f mm%n", m.getMeasurementType(), e.getOriginalEstimatedValue()[0], (e.getEstimatedValue()[0] - e.getOriginalEstimatedValue()[0]) * 1000);
        }
    }

    /** Measurements by stations whose clocks are ahead, without and with derivatives, and a clock model that is changed. */
    static void clocks() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        GeodeticPoint below = earth.transform(orbit.getPosition(), orbit.getFrame(), start);
        var stations = new GroundStation[2];
        for (int i = 0; i < 2; i++) stations[i] = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(below.getLatitude() - 0.05 - 0.1 * i, below.getLongitude(), 0), "station " + i));
        var satellite = new ObservableSatellite(0);
        SpacecraftState[] state = {new SpacecraftState(orbit)};
        var around = new TurnAroundRange(stations[0], stations[1], start, 0, 1, 1, satellite);
        var arrival = new TDOA(stations[0], stations[1], start, 0, 1, 1, satellite);
        for (double[] terms : new double[][] {{0, 0}, {1e-3, 0}, {0, 1e-6}}) for (var m : List.of(around, arrival)) {
            for (var d : m.getParametersDrivers()) d.setReferenceDate(start);
            for (int i = 0; i < 2; i++) stations[0].getParametersDrivers().get(i).setValue(terms[i]);
            double plain = m.estimateWithoutDerivatives(0, 0, state).getEstimatedValue()[0], full = m.estimate(0, 0, state).getEstimatedValue()[0];
            System.out.printf("%s %s, clock of the first station ahead by %s s, faster by %s: %.12g, with derivatives %.12g, less by %.3g%n", m == around ? "F192" : "F193", m.getMeasurementType(), terms[0], terms[1], plain, full, plain - full);
        }
        var clock = new org.orekit.time.clocks.PolynomialClockModel(start, "clock", 1.0);
        var date = new org.orekit.time.FieldAbsoluteDate<>(org.hipparchus.util.Binary64Field.getInstance(), start);
        double before = clock.toField(org.hipparchus.util.Binary64::new).getOffset(date).getBias().getReal();
        clock.getParametersDrivers().get(0).setValue(2.0);
        System.out.println("F194 a clock ahead by 1 s, as a field model: " + before + "; after a change to 2 s: " + clock.getOffset(start).getBias() + ", as a field model "
            + clock.toField(org.hipparchus.util.Binary64::new).getOffset(date).getBias().getReal());
        for (boolean positions : new boolean[] {false, true}) {
            var builder = new NumericalPropagatorBuilder(new org.orekit.orbits.CartesianOrbitFactory(orbit, 1), new org.orekit.propagation.conversion.DormandPrince853IntegratorBuilder(1e-3, 300, 1));
            var estimator = new org.orekit.estimation.leastsquares.BatchLSEstimator(new org.hipparchus.optim.nonlinear.vector.leastsquares.GaussNewtonOptimizer(), builder);
            estimator.setMaxIterations(20);
            estimator.setMaxEvaluations(20);
            estimator.setParametersConvergenceThreshold(1e-3);
            var seen = new ObservableSatellite(0);
            var bias = seen.getParametersDrivers().get(0);
            bias.setSelected(true);
            for (var s : stations) for (var d : s.getParametersDrivers()) d.setValue(0);
            for (int i = 0; i < 30; i++) {
                var s = new SpacecraftState(orbit.shiftedBy(20 * i));
                // what a satellite whose clock is 1 microsecond ahead should give
                estimator.addMeasurement(new Range(stations[i % 2], false, s.getDate(), new Range(stations[i % 2], false, s.getDate(), 0, 1, 1, satellite).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {s}).getEstimatedValue()[0]
                    - 1e-6 * Constants.SPEED_OF_LIGHT, 1, 1, seen));
                if (positions) estimator.addMeasurement(new PositionMeasurement(s.getDate(), s.getPosition(), 1, 1, seen));
            }
            String result;
            try { estimator.estimate(); result = "%.3g s".formatted(bias.getValue()); } catch (RuntimeException e) { result = e.getClass().getSimpleName() + ": " + e.getMessage(); }
            System.out.println("F195 clock of a satellite found from ranges" + (positions ? " and positions: " : ": ") + result);
        }
    }

    private static NumericalPropagator twoBody(AbsoluteDate start, double y, double longest) {
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, y, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, longest, 1e-3, 1e-9));
        p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
        p.setInitialState(new SpacecraftState(orbit));
        return p;
    }

    /** Simulated measurements. */
    static void generation() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        for (int form = 0; form < 3; form++) {
            var g = new Generator();
            var one = g.addPropagator(twoBody(start, 1e5, 300));
            var two = g.addPropagator(twoBody(start, 2e5, 300));
            var seen = new GatheringSubscriber();
            g.addSubscriber(seen);
            var first = new PositionBuilder(1, 1, one);
            var second = new PositionBuilder(1, 1, two);
            var range = new InterSatellitesRangeBuilder(two, one, true, 1, 1);
            List<MeasurementBuilder<?>> parts = form == 0 ? List.of(first, first) : form == 1 ? List.of(first, second) : List.of(first, range, second);
            g.addScheduler(new ContinuousScheduler<>(new MultiplexedMeasurementBuilder(parts), new FixedStepSelector(60, null)));
            String result;
            try {
                g.generate(start, start.shiftedBy(30));
                var made = seen.getGeneratedMeasurements().first();
                result = Arrays.toString(made.getEstimatedValue()) + ", observed " + Arrays.toString(made.getObservedValue());
            } catch (RuntimeException e) { result = e.toString(); }
            System.out.println("F208 multiplexed " + new String[] {"positions of one satellite, twice", "positions of satellites 0 and 1", "position of satellite 0, range from 1 to 0, position of 1"}[form] + ": " + result);
        }
        try { Thread.sleep(2000); } catch (InterruptedException e) { throw new IllegalStateException(e); }
        System.out.println("F212 threads that still wait 2 s after the one that failed, and keep Java from ending: "
            + Thread.getAllStackTraces().entrySet().stream().filter(x -> !x.getKey().isDaemon() && Arrays.stream(x.getValue()).anyMatch(at -> at.getClassName().contains("PropagatorsParallelizer"))).count());
        for (double[] ends : new double[][] {{0, 200}, {0, 100, 200}, {0, 100, 100, 200}}) {
            var bursts = new BurstSelector(3, 1, 40, null);
            List<Double> all = new ArrayList<>();
            for (int i = 1; i < ends.length; i++) for (var d : bursts.selectDates(start.shiftedBy(ends[i - 1]), start.shiftedBy(ends[i]))) all.add(d.durationFrom(start));
            System.out.println("F209 bursts of 3 dates 1 s apart, every 40 s, for steps that end at " + Arrays.toString(ends) + ": " + all);
        }
        for (boolean forward : new boolean[] {true, false}) {
            int[] asked = {0};
            var utc = TimeScalesFactory.getUTC();
            var limited = new TimeScale() {
                @Override public TimeOffset offsetFromTAI(AbsoluteDate d) { if (++asked[0] > 100000) throw new IllegalStateException("still choosing dates after 100000 bursts"); return utc.offsetFromTAI(d); }
                @Override public <T extends org.hipparchus.CalculusFieldElement<T>> T offsetFromTAI(org.orekit.time.FieldAbsoluteDate<T> d) { return utc.offsetFromTAI(d); }
                @Override public String getName() { return "UTC"; }
            };
            String result;
            try { result = new BurstSelector(5, 10, 60, limited).selectDates(start.shiftedBy(600), start.shiftedBy(forward ? 1200 : 0)).size() + " dates"; } catch (IllegalStateException e) { result = e.getMessage(); }
            System.out.println("F210 bursts of 5 dates 10 s apart, every 60 s, aligned with UTC, over 10 minutes " + (forward ? "forwards" : "backwards") + ": " + result);
        }
        for (double longest : new double[] {300, 20}) {
            var g = new Generator();
            var one = g.addPropagator(twoBody(start, 1e5, longest));
            var watched = twoBody(start, 2e5, 300);
            g.addPropagator(watched);
            var seen = new GatheringSubscriber();
            g.addSubscriber(seen);
            g.addScheduler(new EventBasedScheduler<>(new PositionBuilder(1, 1, one), new FixedStepSelector(10, null), watched,
                new DateDetector(start.shiftedBy(100)).withHandler(new ContinueOnEvent()), SignSemantic.FEASIBLE_MEASUREMENT_WHEN_NEGATIVE));
            g.generate(start, start.shiftedBy(600));
            System.out.println("F211 positions of a satellite every 10 s that are possible for 100 s, by a detector on the propagator of another satellite, with steps up to " + longest + " s: " + seen.getGeneratedMeasurements().size()
                + ", the last after " + (seen.getGeneratedMeasurements().isEmpty() ? "-" : seen.getGeneratedMeasurements().last().getDate().durationFrom(start)) + " s");
        }
    }

    /** A file of laser ranges of a pass over the leap second at the end of 2016, from a station and with a comment in which words start with "na". */
    static void laserRanges() throws java.io.IOException {
        String text = """
            00 the name of the station
            H1 CRD 2 2017 1 1 1
            H2 nagoya 7000 1 1 4 ILRS
            H3 lageos1 7603901 1155 8820 0 1 1
            H4 0 2016 12 31 23 50 0 2017 1 1 0 10 0 0 0 0 0 0 0 2 0
            C0 0 532.0 std
            10 85800.0 0.05 std 2 0 0 0 -1 -1
            10 60.0 0.05 std 2 0 0 0 -1 -1
            H8
            H9
            """;
        var crd = new org.orekit.files.ilrs.CRDParser(TimeScalesFactory.getUTC()).parse(new DataSource("pass", () -> new java.io.StringReader(text)));
        var pass = crd.getDataBlocks().get(0);
        System.out.println("F98 the station nagoya is read as " + pass.getHeader().getStationName() + ", and the comment as: " + crd.getComments().get(0));
        System.out.println("F99 a range at 60 s after midnight, after a leap second, gets the date " + pass.getRangeData().get(1).getDate().toString(TimeScalesFactory.getUTC()));
    }

    /** Messages with the history of an attitude, and messages that hold others. */
    static void attitudeHistories() throws Exception {
        String start = "CCSDS_ACM_VERS = 2.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nMETA_START\nOBJECT_NAME = A\nTIME_SYSTEM = UTC\nEPOCH_TZERO = 2020-01-01T00:00:00\nMETA_STOP\n";
        String spin = "ATT_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nNUMBER_STATES = %d\nATT_TYPE = EULER_ANGLES\n%sEULER_ROT_SEQ = ZYX\n%sATT_STOP\n";
        String without = start + spin.formatted(3, "", "0 0 0 0\n10 20 0 0\n"), with = start + spin.formatted(6, "RATE_TYPE = ANGVEL\n", "0 0 0 0 0 0 1\n10 20 0 0 0 0 1\n");
        Reading angle = s -> {
            var history = parsers().buildAcmParser().parseMessage(text(s)).getData().getAttitudeBlocks().get(0);
            var provider = history.getAttitudeProvider();
            AbsoluteDate zero = new AbsoluteDate(2020, 1, 1, TimeScalesFactory.getUTC());
            StringBuilder b = new StringBuilder("interpolation with " + history.getInterpolationSamples() + " sample, angles in degrees at 0, 5, 9.999, 10 s:");
            for (double t : new double[] {0, 5, 9.999, 10}) b.append(String.format(" %.3f", Math.toDegrees(provider.getAttitude(null, zero.shiftedBy(t), FramesFactory.getEME2000()).getRotation().getAngle())));
            return b;
        };
        show("F126  ACM, from 0 to 20 degrees in 10 s, without rates", angle, without);
        show("F126  ACM, the same with a rate of 1 degree/s", angle, with);

        String burn = "MAN_START\nMAN_PURPOSE = MOM_DESAT\n%sMAN_DURATION = 10\nACTUATOR_USED = T\nMAN_STOP\n";
        Reading begin = s -> parsers().buildAcmParser().parseMessage(text(s)).getData().getManeuverBlocks().get(0).getBeginTime();
        show("F127  ACM, begin of a manoeuvre with MAN_BEGIN_TIME = 60", begin, start + burn.formatted("MAN_BEGIN_TIME = 60\n"));
        show("F127  the same without the mandatory MAN_BEGIN_TIME", begin, start + burn.formatted(""));
        String body = "PHYS_START\nINERTIA_REF_FRAME = SC_BODY_1\nIXX = 10\nPHYS_STOP\n";
        show("F127  ACM with IXX only, moments of inertia", s -> parsers().buildAcmParser().parseMessage(text(s)).getData().getPhysicBlock().get().getInertiaMatrix(), start + body);
        show("F128  ACM with two blocks of physical properties, IXX", s -> parsers().buildAcmParser().parseMessage(text(s)).getData().getPhysicBlock().get().getInertiaMatrix().get().getEntry(0, 0), start + body + body.replace("10", "20"));
        show("F128  ACM without the last ATT_STOP, attitude blocks", s -> parsers().buildAcmParser().parseMessage(text(s)).getData().getAttitudeBlocks(), without.replace("ATT_STOP\n", ""));
        show("F128  ACM with a line of 5 angles instead of 3, numbers read", s -> parsers().buildAcmParser().parseMessage(text(s)).getData().getAttitudeBlocks().get(0).getAttitudeStates().get(1).getElements().length, without.replace("10 20 0 0", "10 20 0 0 7 7"));
        show("F128  ACM with a line of 2 angles", s -> parsers().buildAcmParser().parseMessage(text(s)), without.replace("10 20 0 0", "10 20 0"));

        String ndm = "<?xml version=\"1.0\"?>\n<ndm>" + ccsds("cdm/CDMExample1.xml").replaceAll("(?s)^.*?<cdm", "<cdm") + "</ndm>";
        show("F129  NDM with a CDM, messages read", s -> parsers().buildNdmParser().parseMessage(text(s)).getConstituents().size(), ndm);
        show("F129  the same, written again", s -> {
            StringBuilder b = new StringBuilder();
            new WriterBuilder().buildNdmWriter().writeMessage(new org.orekit.files.ccsds.utils.generation.XmlGenerator(b, 2, "x", 0, true, null), parsers().buildNdmParser().parseMessage(text(s)));
            return b.length() + " characters";
        }, ndm);
    }

    /** Messages that are not the same once they were written and read again. */
    static void writtenMessages() throws Exception {
        WriterBuilder writers = new WriterBuilder();
        String head = "CREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\n";
        String turning = "CCSDS_AEM_VERS = 1.0\n" + head + "META_START\nOBJECT_NAME = X\nOBJECT_ID = 2021-001A\nCENTER_NAME = EARTH\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nATTITUDE_DIR = A2B\nTIME_SYSTEM = UTC\n"
            + "START_TIME = 2021-04-13T00:00:00\nSTOP_TIME = 2021-04-13T00:01:00\nATTITUDE_TYPE = QUATERNION/ANGVEL\nQUATERNION_TYPE = FIRST\nANGVEL_FRAME = SC_BODY_1\nMETA_STOP\nDATA_START\n2021-04-13T00:00:00 0.8 0.6 0 0 0 0 0\n2021-04-13T00:01:00 0.8 0.6 0 0 0 0 0\nDATA_STOP\n";
        Reading quaternion = s -> {
            var r = parsers().buildAemParser().parseMessage(text(s)).getSegments().get(0).getData().getAngularCoordinates().get(0).getRotation();
            return r.getQ0() + " " + r.getQ1() + " " + r.getQ2() + " " + r.getQ3();
        };
        show("F130  AEM of type QUATERNION/ANGVEL with the scalar component first", quaternion, turning);
        show("F130  the same, written as XML and read again", s -> quaternion.read(xml(g -> writers.buildAemWriter().writeMessage(g, parsers().buildAemParser().parseMessage(text(s))))), turning);

        Reading ocm = s -> {
            StringBuilder b = new StringBuilder();
            writers.buildOcmWriter().writeMessage(new KvnGenerator(b, 1, "x", 0, 0), parsers().buildOcmParser().parseMessage(text(s)));
            return lines(b, "TRAJ_UNITS") + ", the first state read again: " + parsers().buildOcmParser().parseMessage(text(b.toString())).getData().getTrajectoryBlocks().get(0).getTrajectoryStates().get(0).getElements()[0] + " m";
        };
        for (String unit : new String[] {"km", "1000m", "1000*m", "km/2*2"})
            show("F276 OCM with x in " + unit + ", written", ocm, ccsds("odm/ocm/OCMExample1.txt").replace("[km,", "[" + unit + ","));

        String opm = ccsds("odm/opm/OPMExample1.txt").replaceAll("(?m)^(OBJECT_NAME *= ).*$", "$1A & B");
        show("F131  OPM of the object A & B, written as XML and read again",
            s -> parsers().buildOpmParser().parseMessage(text(xml(g -> writers.buildOpmWriter().writeMessage(g, parsers().buildOpmParser().parseMessage(text(s)))))).getMetadata().getObjectName(), opm);

        Cdm cdm = parsers().buildCdmParser().parseMessage(text(ccsds("cdm/CDMExample1.txt")));
        var writer = writers.buildCdmWriter();
        for (String time : List.of("first", "second")) show("F132  a CDM written the " + time + " time with one writer, characters and miss distance read again", s -> {
            String written = xml(g -> writer.writeMessage(g, cdm));
            return written.length() + " " + parsers().buildCdmParser().parseMessage(text(written)).getRelativeMetadata().getMissDistance();
        }, "");

        String burn = "CCSDS_OCM_VERS = 3.0\n" + head + "META_START\nTIME_SYSTEM = UTC\nEPOCH_TZERO = 2021-04-13T00:00:00\nMETA_STOP\nMAN_START\nMAN_ID = A\nMAN_DEVICE_ID = B\nMAN_PURPOSE = OTHER\nMAN_REF_FRAME = RTN\n"
            + "MAN_COMPOSITION = TIME_ABSOLUTE,MAN_DURA\nMAN_UNITS = [s]\n2021-04-13T00:00:40.123456789012345678 1\nMAN_STOP\n";
        show("F133  OCM with a manoeuvre at 40.123456789012345678 s, written", s -> xml(g -> writers.buildOcmWriter().writeMessage(g, parsers().buildOcmParser().parseMessage(text(s)))).replaceAll("(?s).*<manLine>|</manLine>.*", ""), burn);
    }

    static void writtenFiles() throws Exception {
        String repo = System.getProperty("orekit.repo") + "/src/test/resources/";
        UTCScale utc = TimeScalesFactory.getUTC();
        String orbits = Files.readString(Path.of(repo, "sp3/example-a-1.sp3")).replaceFirst("(?m)^(P.{45}).{14}", "$1 999999.999999");
        show("F134  SP3 file whose first clock is not known, and that line written by SP3Writer", s -> {
            StringBuilder out = new StringBuilder();
            new org.orekit.files.sp3.SP3Writer(out, "x", TimeScalesFactory.getTimeScales()).write(new org.orekit.files.sp3.SP3Parser().parse(text(s)));
            return java.util.stream.Stream.of(s, out.toString()).map(t -> t.lines().filter(l -> l.startsWith("P")).findFirst().get()).toList();
        }, orbits);

        AbsoluteDate late = new AbsoluteDate(2024, 3, 1, 23, 59, 59.9996, utc);
        var builder = new org.orekit.files.iirv.IIRVBuilder(utc);
        var made = builder.buildEphemerisFile(List.of(new TimeStampedPVCoordinates(late, new Vector3D(7e6, 0, 0), new Vector3D(0, 7500, 0))));
        String vector = iirv(made.getIIRV());
        show("F135 IIRV of a state at " + late.toString(utc) + ", read again", s -> new org.orekit.files.iirv.IIRVParser(2024, utc).parse(text(s)).getIIRVEphemeris().getStart().toString(utc), vector);

        String zero = vector.replace("-000000000000", " 000000000000");
        String[] lines = zero.split("\\R", -1);
        for (int i = 0; i < lines.length; i++) if (lines[i].contains(" 000000000000") && i == 6) {
            String line = lines[i].substring(0, lines[i].length() - 3);
            lines[i] = line + String.format("%03d", line.chars().map(c -> c == '-' ? 1 : Character.isDigit(c) ? c - '0' : 0).sum());
        }
        show("F136 IIRV with a coordinate of 0 without a minus sign, read and written", s -> iirv(new org.orekit.files.iirv.IIRVParser(2024, utc).parse(text(s)).getIIRV()).length(), String.join("\n", lines));

        String day = Files.readString(Path.of(repo, "iirv/Test-IIRV-Metadata-All-Vectors.iirv"));
        Reading states = s -> new org.orekit.files.iirv.IIRVParser(2024, utc).parse(text(s)).getIIRV().getVectors().size();
        show("F137 Vectors of an IIRV", states, day);
        String last = day.stripTrailing();
        show("F137 the same without its last line", states, last.substring(0, last.lastIndexOf('\n') + 1));

        String speeds = Files.readString(Path.of(repo, "sinex/orbex/pos-vel-clk-crt-att.obx"));
        Reading speed = s -> new org.orekit.files.sinex.orbex.OrbexParser(IGSUtils::guessFrame, PredefinedTimeSystem::parseTimeSystem, TimeScalesFactory.getTimeScales()).parse(text(s))
            .getData().entrySet().stream().filter(e -> e.getKey().toString().equals("L06")).findFirst().get().getValue().orbit().get(0).getVelocity();
        show("F138 first velocity in an ORBEX file", speed, speeds);
        show("F138 the same with an exponent in one of its numbers", speed, speeds.replaceFirst("-816\\.9472", "-8.169472E2"));
        show("F138 the same with the flag P for a predicted velocity", speed, speeds.replaceFirst("VEL L06 {10,}3 ", "VEL L06     P        3 "));
    }

    static void orientationFiles() throws Exception {
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        byte[] versions = Files.readAllBytes(Setup.orekitData().resolve("itrf-versions.conf"));
        double arcsecond = Math.toRadians(1.0 / 3600);
        interface Loading { List<EOPEntry> load(RustEarthFrames.EopFormat format, String file, String text) throws Exception; }
        Loading loading = (format, file, text) -> EopFilesParity.orekit(versions, IERSConventions.IERS_2010, format, Map.of(file, text.getBytes(java.nio.charset.StandardCharsets.UTF_8)));
        for (String file : List.of("eop-xml/bulletinb-421.xml", "eop-csv/bulletinb-423.csv", "eop-xml/eopc04_20.2022-now.xml", "eop-csv/eopc04_20.2022-now.csv")) {
            EOPEntry e = loading.load(file.endsWith("xml") ? RustEarthFrames.EopFormat.XML : RustEarthFrames.EopFormat.CSV, Path.of(file).getFileName().toString(), Files.readString(folder.resolve(file))).getFirst();
            System.out.printf(Locale.US, "F139 %s, MJD %d: UT1-UTC %.7f s, length of day %.3e s, pole %.6f %.6f and offsets %.3e %.3e arcseconds%n",
                file, e.getMjd(), e.getUT1MinusUTC(), e.getLOD(), e.getX() / arcsecond, e.getY() / arcsecond, e.getDx() / arcsecond, e.getDy() / arcsecond);
            if (file.contains("c04")) System.out.printf(Locale.US, "F140 %s: rates of the pole %.6f %.6f arcseconds per day%n", file, e.getXRate() / arcsecond * 86400, e.getYRate() / arcsecond * 86400);
        }
        String bulletin = Files.readString(folder.resolve("bulletinA/bulletina-xix-001.txt"));
        for (String text : List.of(bulletin, bulletin.replaceFirst("(?:[ \\t]*\\R)+([ \\t]*IERS Final Values)", "\n$1")))
            System.out.println("F141 bulletina-xix-001.txt" + (text.equals(bulletin) ? "" : " without the lines before \"IERS Final Values\"") + ": UT1-UTC on MJD 53680 "
                + loading.load(RustEarthFrames.EopFormat.BULLETIN_A, "bulletina-xix-001.txt", text).stream().filter(e -> e.getMjd() == 53680).map(e -> e.getUT1MinusUTC() + " s").toList());
    }

    static void units() {
        for (String text : List.of("2.5m", "10.5 km", "4294967297 m"))
            System.out.println("F196 Unit.parse(\"" + text + "\") is " + org.orekit.utils.units.Unit.parse(text).getScale() + " m");
        var parsed = org.orekit.utils.units.Unit.parse("deg/yr");
        var divided = org.orekit.utils.units.Unit.DEGREE.divide("deg/yr", org.orekit.utils.units.Unit.YEAR);
        System.out.println("F197 deg/yr parsed and divided: equal " + parsed.equals(divided) + ", same hash code " + (parsed.hashCode() == divided.hashCode()) + ", in a set of both " + new HashSet<>(List.of(parsed, divided)).size());
        System.out.println("F203 5 ER are " + new org.orekit.utils.units.UnitsConverter(org.orekit.utils.units.Unit.parse("ER"), org.orekit.utils.units.Unit.parse("A")).convert(5) + " A");
    }

    static String outcome(java.util.concurrent.Callable<?> what) {
        try { return String.valueOf(what.call()); }
        catch (Exception | OutOfMemoryError e) { return e.getClass().getSimpleName() + ": " + String.valueOf(e.getMessage()).lines().findFirst().orElse(""); }
    }

    /** What {@code gzip}, which also reads .Z files, makes of a file. */
    static byte[] gunzip(byte[] file) throws Exception {
        Process p = new ProcessBuilder("gzip", "-dc").start();
        Thread.startVirtualThread(() -> { try (var out = p.getOutputStream()) { out.write(file); } catch (java.io.IOException e) { throw new java.io.UncheckedIOException(e); } });
        return p.getInputStream().readAllBytes();
    }

    static void timeFiles() throws Exception {
        TimeScale utc = TimeScalesFactory.getUTC();
        System.out.println("F198 calendar segmented code 20 24 12 31 23 59 58 is " + outcome(() -> AbsoluteDate.parseCCSDSCalendarSegmentedTimeCode((byte) 0x50, new byte[] {0x20, 0x24, 0x12, 0x31, 0x23, 0x59, 0x58}, utc))
            + ", 07 E8 0C 1F 17 3B 3A is " + AbsoluteDate.parseCCSDSCalendarSegmentedTimeCode((byte) 0x50, new byte[] {0x07, (byte) 0xE8, 0x0C, 0x1F, 0x17, 0x3B, 0x3A}, utc));
        System.out.println("F199 unsegmented code with 8 bytes of a fraction: " + outcome(() -> AbsoluteDate.parseCCSDSUnsegmentedTimeCode((byte) 0x9F, (byte) 0x14, new byte[12], null)));
        byte[] content = new byte[200_000];
        SplittableRandom r = new SplittableRandom(1);
        for (int i = 0; i < content.length; i++) content[i] = (byte) (i > 20 && r.nextInt(3) > 0 ? content[i - r.nextInt(1, 20)] : 'a' + r.nextInt(26));
        for (int longest : new int[] {12, 14, 16}) for (int first : new int[] {257, 256}) {
            byte[] file = TimeFilesParity.compressed(content, longest, new SplittableRandom(1), Integer.MAX_VALUE, first);
            System.out.println("F200 .Z file with codes of up to " + longest + " bits" + (first == 256 ? ", not in block mode" : "") + ": gzip reads it " + Arrays.equals(gunzip(file), content)
                + ", UnixCompressFilter " + outcome(() -> Arrays.equals(TimeFilesParity.orekitContent(file), content)));
        }
        byte[] accents = TimeFilesParity.compressed("a\u00e9b".getBytes(java.nio.charset.StandardCharsets.ISO_8859_1), 16, r, Integer.MAX_VALUE);
        try (java.io.InputStream in = new UnixCompressFilter().filter(new DataSource("a.Z", () -> new java.io.ByteArrayInputStream(accents))).getOpener().openStreamOnce()) { System.out.println("F201 the bytes 97 233 98 by read(): " + in.read() + " " + in.read() + " " + in.read()); }
        var small = new java.io.ByteArrayOutputStream();
        try (var out = new java.util.zip.GZIPOutputStream(small)) { out.write("text".getBytes()); }
        byte[] packed = TimeFilesParity.compressed(small.toByteArray(), 16, r, Integer.MAX_VALUE);
        for (String name : List.of("file.Z", "file.gz.Z")) System.out.println("F201 bytes of a gzip file in " + name + ": " + attempt(() -> {
            var source = new org.orekit.data.GzipFilter().filter(new UnixCompressFilter().filter(new DataSource(name, () -> new java.io.ByteArrayInputStream(packed))));
            return source.getName() + ", " + source.getOpener().openStreamOnce().readAllBytes().length;
        }));
        String history = Files.readString(Path.of(System.getProperty("orekit.repo"), "src/test/resources/regular-data/UTC-TAI.history"));
        AbsoluteDate date = new AbsoluteDate(2024, 1, 1, TimeScalesFactory.getTAI());
        for (String text : List.of(history, history.replace("37s", "37 s"))) {
            var offsets = new UTCTAIHistoryFilesLoader.Parser().parse(new java.io.ByteArrayInputStream(text.getBytes()), "UTC-TAI.history");
            System.out.println("F202 UTC-TAI.history" + (text.equals(history) ? "" : " with \"37 s\" in its last line") + ": TAI-UTC in 2024 is " + -TimeScales.of(offsets, (c, s) -> List.of()).getUTC().offsetFromTAI(date).toDouble() + " s");
        }
    }

    /** How much memory an empty {@code .Z} file takes, by its third and last byte. */
    static void hugeTables() {
        var memory = (com.sun.management.ThreadMXBean) java.lang.management.ManagementFactory.getThreadMXBean();
        for (int bits : new int[] {16, 24, 26, 30, 31}) {
            byte[] file = {0x1F, (byte) 0x9D, (byte) (0x80 | bits)};
            long before = memory.getCurrentThreadAllocatedBytes();
            System.out.println("NEW-1 .Z file of 3 bytes for codes of up to " + bits + " bits: " + outcome(() -> TimeFilesParity.orekitContent(file).length + " bytes of content") + ", " + (memory.getCurrentThreadAllocatedBytes() - before) / 1_000_000 + " MB taken");
        }
    }

    /** It uses up all memory, so {@link #main} runs it in a Java of its own. */
    static void damagedArrays() throws Exception {
        hugeTables();
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        byte[] file = Files.readAllBytes(folder.resolve("spice/binary/daf/spkw09_ex.bsp"));
        ByteBuffer numbers = ByteBuffer.wrap(file).order(file[88] == 'L' ? ByteOrder.LITTLE_ENDIAN : ByteOrder.BIG_ENDIAN);
        int summaries = numbers.getInt(76);
        numbers.putDouble(1024 * (summaries - 1) + 16, 50_000_000);
        var memory = (com.sun.management.ThreadMXBean) java.lang.management.ManagementFactory.getThreadMXBean();
        long before = memory.getCurrentThreadAllocatedBytes();
        System.out.println("F206 " + file.length + " bytes with a number of summaries of 50 million: " + outcome(() -> DafParity.read(file).getArrays().size() + " arrays")
            + ", " + (memory.getCurrentThreadAllocatedBytes() - before) / 1_000_000 + " MB taken");
        numbers.putDouble(1024 * (summaries - 1) + 16, 1).putDouble(1024 * (summaries - 1), summaries);
        // when the memory is full, even a text cannot be made: so all is ready before, and printed after the memory is free again
        String[] result = {"something else"}, all = {"is read", "java.lang.OutOfMemoryError"};
        Thread run = new Thread(() -> { try { DafParity.read(file); result[0] = all[0]; } catch (OutOfMemoryError e) { result[0] = all[1]; } });
        run.start();
        run.join();
        System.gc();
        System.out.println("F206 the same with a summary record that names itself as the next one: " + result[0]);
    }

    /** One of the methods here in another Java with the same options. */
    static void separately(String part) throws Exception {
        List<String> command = new ArrayList<>(List.of(ProcessHandle.current().info().command().orElseThrow()));
        command.addAll(java.lang.management.ManagementFactory.getRuntimeMXBean().getInputArguments());
        command.addAll(List.of("-cp", System.getProperty("java.class.path"), UpstreamFindings.class.getName(), part));
        int exit = new ProcessBuilder(command).inheritIO().start().waitFor();
        if (exit != 0) throw new IllegalStateException(part + " ended with " + exit);
    }

    static void filesOfArraysAndStations() throws Exception {
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        String comments = DafParity.read(Files.readAllBytes(folder.resolve("spice/binary/daf/spkw09_ex.bsp"))).getComments();
        System.out.println("F204 spkw09_ex.bsp has comments with " + comments.length() + " characters, " + (comments.length() - comments.stripTrailing().length()) + " of them line ends after the last text");
        TimeScales scales = DataContext.getDefault().getTimeScales();
        double mas = Math.toRadians(1.0 / 3_600_000);
        String text = Files.readString(folder.resolve("sinex/cod20842-small.snx"));
        List<EOPEntry> days = new ArrayList<>();
        new SinexParser(scales).parse(GnssFilesParity.source("x", text)).getEopLoader(ITRFVersion.ITRF_2014).fillHistory(IERSConventions.IERS_2010.getNutationCorrectionConverter(scales), days);
        EOPHistory history = new EOPHistory(IERSConventions.IERS_2010, 3, days, true, scales);
        AbsoluteDate end = new AbsoluteDate(2019, 12, 19, scales.getUTC());
        for (EOPEntry e : history.getEntries()) System.out.printf(Locale.US, "F205 entry %.0f s before the end of cod20842-small.snx: x of the pole %.3f mas%n", end.durationFrom(e.getDate()), e.getX() / mas);
        System.out.printf(Locale.US, "F205 x of the pole 12 h before the end: %.3f mas%n", history.getPoleCorrection(end.shiftedBy(-43200)).getXp() / mas);
    }

    /** The history that the default loaders find in some files. */
    static EOPHistory history(Map<String, byte[]> files) {
        LazyLoadedDataContext context = new LazyLoadedDataContext();
        context.getDataProvidersManager().addProvider((supported, visitor, manager) -> {
            boolean loaded = false;
            for (var file : files.entrySet()) if (visitor.stillAcceptsData() && supported.matcher(file.getKey()).matches()) {
                try { visitor.loadData(new ByteArrayInputStream(file.getValue()), file.getKey()); loaded = true; } catch (IOException | java.text.ParseException e) { throw new IllegalStateException(e); }
            }
            return loaded;
        });
        return context.getFrames().getEOPHistory(IERSConventions.IERS_2010, true);
    }

    static void filesTogether() throws Exception {
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources"), data = folder.resolve("regular-data"), days = data.resolve("Earth-orientation-parameters");
        List<String> lines = Files.readAllLines(folder.resolve("gnss/clock/part-1.clk"));
        var clocks = Stream.of(lines.subList(0, lines.size() - 30), lines).map(l -> GnssFilesParity.Clocks.java(String.join("\n", l) + "\n")).toList();
        System.out.println("F220 lines of part-1.clk without the last 30: " + clocks.get(0).getTotalNumberOfDataLines() + ", with them: " + clocks.get(1).getTotalNumberOfDataLines()
            + ", of both files joined: " + org.orekit.files.rinex.clock.RinexClock.splice(clocks, 1e6).getTotalNumberOfDataLines());
        // two files with some lines in common
        int body = lines.indexOf(lines.stream().filter(l -> l.contains("END OF HEADER")).findFirst().orElseThrow()) + 1, many = lines.size() - body;
        var parts = Stream.of(lines.subList(body, body + many * 2 / 3), lines.subList(body + many / 3, lines.size()))
            .map(l -> GnssFilesParity.Clocks.java(String.join("\n", lines.subList(0, body)) + "\n" + String.join("\n", l) + "\n")).toList();
        var both = org.orekit.files.rinex.clock.RinexClock.splice(parts, 1e6);
        String clock = both.getClockData().keySet().stream().sorted().findFirst().orElseThrow();
        System.out.println("F220 lines of " + clock + " in two files that overlap: " + parts.get(0).getClockData().get(clock).size() + " and " + parts.get(1).getClockData().get(clock).size()
            + ", joined: " + both.getClockData().get(clock).size() + ", at " + both.getClockData().get(clock).stream().map(l -> l.getDate()).distinct().count() + " dates; interpolated at one of those that come twice: "
            + attempt(() -> both.extractClockModel(clock, 4).getOffset(parts.get(1).getEarliestEpoch().shiftedBy(1)).getBias()));
        Map<String, byte[]> files = new LinkedHashMap<>(Map.of("UTC-TAI.history", Files.readAllBytes(data.resolve("UTC-TAI.history"))));
        byte[] xml = Files.readAllBytes(days.resolve("yearly/finals2000A.2002.xml"));
        for (String name : List.of("finals2000A.2002.xml", ":finals2000A.2002.xml")) {
            Map<String, byte[]> one = new LinkedHashMap<>(files);
            one.put(name, xml);
            System.out.println("F221 days in " + name + ": " + attempt(() -> history(one).getEntries().size()));
        }
        for (String year : List.of("03", "04", "05")) files.put("eopc04_08_IAU2000." + year, Files.readAllBytes(days.resolve("yearly/eopc04_08_IAU2000." + year)));
        String bulletin = "bulletinb_IAU2000-216.txt";
        byte[] all = Files.readAllBytes(days.resolve("monthly/" + bulletin));
        for (int size : new int[] {all.length, all.length / 4}) {
            files.put(bulletin, Arrays.copyOf(all, size));
            System.out.println("F222 last day with C04 files of 2003 to 2005 and " + size + " bytes of " + bulletin + ": " + attempt(() -> history(files).getEndDate().toString()));
        }
        Map<String, byte[]> versions = new LinkedHashMap<>(files);
        versions.put(bulletin, all);
        for (String line : List.of("bulletinb ---------- ---------- ITRF-2005\n", "bulletinb ---------- ---------- ITRF-2088\n")) {
            versions.put("itrf-versions.conf", line.getBytes(StandardCharsets.US_ASCII));
            System.out.print("F222 last day with the whole bulletin and " + line.strip() + " in itrf-versions.conf: " + attempt(() -> history(versions).getEndDate().toString()) + "\n");
        }
        files.keySet().removeIf(name -> name.startsWith("eopc04"));
        System.out.println("F222 the latter without the C04 files: " + attempt(() -> history(files).getEndDate().toString()));
    }

    static String iirv(org.orekit.files.iirv.IIRVMessage message) throws Exception {
        StringBuilder out = new StringBuilder();
        new org.orekit.files.iirv.StreamingIIRVFileWriter(out, org.orekit.files.iirv.IIRVMessage.IncludeMessageMetadata.ALL_VECTORS).writeIIRVMessage(message);
        return out.toString();
    }

    interface Writing { void write(org.orekit.files.ccsds.utils.generation.Generator g) throws Exception; }

    static String xml(Writing writing) throws Exception {
        StringBuilder out = new StringBuilder();
        writing.write(new org.orekit.files.ccsds.utils.generation.XmlGenerator(out, 2, "x", 0, false, null));
        return out.toString();
    }

    /** The mass after a burn that needs 10 kg, by a propagator and by two filters that see a measurement before and one after it. */
    static void propellant() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var truth = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        double isp = 300, thrust = 10 * isp * Constants.G0_STANDARD_GRAVITY / 100;
        java.util.function.Supplier<org.orekit.propagation.conversion.NumericalPropagatorBuilder> builder = () -> {
            var b = new NumericalPropagatorBuilder(new CartesianOrbitFactory(truth, 1), new org.orekit.propagation.conversion.DormandPrince853IntegratorBuilder(0.001, 300, 0.01));
            b.setMass(1000);
            b.addForceModel(new org.orekit.forces.maneuvers.ConstantThrustManeuver(start.shiftedBy(200), 100, thrust, isp, new FrameAlignedProvider(FramesFactory.getGCRF()), Vector3D.PLUS_J));
            return b;
        };
        var noise = new ConstantProcessNoise(org.hipparchus.linear.MatrixUtils.createRealDiagonalMatrix(new double[] {1e4, 1e4, 1e4, 0.01, 0.01, 0.01}));
        var extended = new KalmanEstimatorBuilder().addPropagationConfiguration(builder.get(), noise).build();
        var unscented = new UnscentedKalmanEstimatorBuilder().addPropagationConfiguration(builder.get(), noise).unscentedTransformProvider(new org.hipparchus.util.JulierUnscentedTransform(6)).build();
        double[] mass = new double[3];
        for (double t : new double[] {100, 400}) {
            var s = builder.get().buildPropagator().propagate(start.shiftedBy(t));
            var seen = new PVMeasurement(s.getDate(), s.getPosition(), s.getVelocity(), 1, 0.01, 1, new ObservableSatellite(0));
            mass = new double[] {s.getMass(), extended.estimationStep(seen)[0].getInitialState().getMass(), unscented.estimationStep(seen)[0].getInitialState().getMass()};
        }
        System.out.printf("F100 mass after a burn that needs 10 of 1000 kg: %.1f kg by a propagator, %.1f kg by the extended Kalman filter, %.1f kg by the unscented one%n", mass[0], mass[1], mass[2]);
    }

    /** Fits from 12 noisy pairs of angles of one station with a bias of both, until one ends after a step that the optimizer rejects. */
    static void rejectedStep() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        var truth = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), gcrf, start, Constants.EIGEN5C_EARTH_MU);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        var satellite = new ObservableSatellite(0);
        for (var d : satellite.getParametersDrivers()) d.setReferenceDate(start);
        double[] one = {1, 1}, sigma = {1e-3, 1e-3}, zero = {0, 0}, scale = {1e-3, 1e-3}, least = {-1, -1};
        for (int seed = 0; seed < 100; seed++) {
            var r = new SplittableRandom(seed);
            var first = new PVCoordinates(truth.getPosition().add(new Vector3D(3e5 * r.nextDouble(), 3e5 * r.nextDouble(), 3e5 * r.nextDouble())), truth.getVelocity());
            var builder = new KeplerianPropagatorBuilder(new CartesianOrbitFactory(new CartesianOrbit(first, gcrf, start, truth.getMu()), 1));
            var estimator = new BatchLSEstimator(new org.hipparchus.optim.nonlinear.vector.leastsquares.LevenbergMarquardtOptimizer(), builder);
            estimator.setMaxIterations(100);
            estimator.setMaxEvaluations(100);
            estimator.setParametersConvergenceThreshold(0);
            for (int i = 0; i < 12; i++) {
                var station = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(0.5, i % 3, 100), "station " + i % 3));
                AbsoluteDate date = start.shiftedBy(60 * i);
                for (var d : station.getParametersDrivers()) d.setReferenceDate(start);
                double[] value = new AngularAzEl(station, date, zero, sigma, one, satellite)
                    .estimateWithoutDerivatives(0, 0, new SpacecraftState[] {new SpacecraftState(truth.shiftedBy(60 * i))}).getEstimatedValue();
                var seen = new AngularAzEl(station, date, new double[] {value[0] + 2e-3 * r.nextDouble(), value[1] + 2e-3 * r.nextDouble()}, sigma, one, satellite);
                var bias = new Bias<AngularAzEl>(new String[] {"azimuth bias", "elevation bias"}, zero, scale, least, one);
                for (var d : bias.getParametersDrivers()) d.setSelected(true);
                seen.addModifier(bias);
                estimator.addMeasurement(seen);
            }
            try { estimator.estimate(); } catch (OrekitException e) { continue; }
            double found = estimator.getOptimum().getPoint().getEntry(6) * scale[0], told = estimator.getMeasurementsParametersDrivers(true).getDrivers().get(0).getValue();
            if (found == told) continue;
            System.out.printf("F95  fit %d: azimuth bias in the optimum %.17g, by its driver %.17g%n", seed, found, told);
            return;
        }
        System.out.println("F95  no fit ended after a rejected step");
    }

    /** What a Kalman filter over mean elements finds from some measurements, with the central attraction only: the change of the semi-major axis and of ex. */
    static double[] meanFilter(boolean unscented, EquinoctialOrbit guess, double[] sigma, List<? extends ObservedMeasurement<?>> seen, ParameterDriver... parameters) {
        var builder = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory(guess, 1, PositionAngleType.MEAN), new DormandPrince853IntegratorBuilder(0.001, 86400, 1), PropagationType.MEAN, PropagationType.MEAN);
        var noise = new ConstantProcessNoise(MatrixUtils.createRealDiagonalMatrix(Arrays.stream(sigma).limit(6).map(s -> s * s).toArray()), MatrixUtils.createRealMatrix(6, 6));
        var list = new ParameterDriversList();
        for (var d : parameters) list.add(d);
        var others = parameters.length == 0 ? null : new ConstantProcessNoise(MatrixUtils.createRealDiagonalMatrix(Arrays.stream(sigma).skip(6).map(s -> s * s).toArray()), MatrixUtils.createRealMatrix(sigma.length - 6, sigma.length - 6));
        List<ObservedMeasurement<?>> all = new ArrayList<>(seen);
        var found = unscented
            ? new SemiAnalyticalUnscentedKalmanEstimatorBuilder().addPropagationConfiguration(builder, noise).estimatedMeasurementsParameters(list, others).unscentedTransformProvider(new JulierUnscentedTransform(sigma.length)).build().processMeasurements(all)
            : new SemiAnalyticalKalmanEstimatorBuilder().addPropagationConfiguration(builder, noise).estimatedMeasurementsParameters(list, others).build().processMeasurements(all);
        var orbit = (EquinoctialOrbit) OrbitParamsType.EQUINOCTIAL.convertType(found.getInitialState().getOrbit());
        return new double[] {orbit.getA() - guess.getA(), orbit.getEquinoctialEx() - guess.getEquinoctialEx()};
    }

    /** Kalman filters over mean elements that look for a parameter of the forces too, with a perfect first orbit and 50 perfect positions in 12 hours. */
    static void meanParameters() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, gcrf);
        var truth = new EquinoctialOrbit(4.2e7, 1e-3, 1e-3, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, mu);
        var satellite = new ObservableSatellite(0);
        for (var d : satellite.getParametersDrivers()) d.setReferenceDate(start);
        for (double step : new double[] {86400, 10800, 3600}) {
            var builder = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory(truth, 1, PositionAngleType.MEAN), new ClassicalRungeKuttaIntegratorBuilder(step), PropagationType.MEAN, PropagationType.MEAN);
            var driver = builder.getPropagationParametersDrivers().findByName("central attraction coefficient");
            driver.setValue(mu * (1 + 1e-6));
            System.out.printf("F283 the attraction of the Earth is 1e-6 too large, extended filter over mean elements with steps of %.0f s: it is %.3g too large after that%n", step,
                found(builder, driver, t -> truth.shiftedBy(t).getPosition(), satellite, start, 1e9, false) / mu - 1);
        }
        java.util.function.DoubleFunction<DSSTSolarRadiationPressure> light = c -> new DSSTSolarRadiationPressure(c, 20, CelestialBodyFactory.getSun(), earth, mu);
        for (boolean unscented : new boolean[] {false, true}) for (double guess : unscented ? new double[] {1.5} : new double[] {1.5, 1.2}) {
            var real = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(86400), PropagationType.OSCULATING);
            real.addForceModel(light.apply(1.5));
            real.setInitialState(new SpacecraftState(truth), PropagationType.MEAN);
            var generator = real.getEphemerisGenerator();
            real.propagate(start.shiftedBy(43201));
            var way = generator.getGeneratedEphemeris();
            var builder = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory(truth, 1, PositionAngleType.MEAN), new ClassicalRungeKuttaIntegratorBuilder(86400), PropagationType.MEAN, PropagationType.MEAN);
            builder.addForceModel(light.apply(guess));
            var driver = builder.getPropagationParametersDrivers().findByName("reflection coefficient");
            try {
                double value = found(builder, driver, t -> way.getPosition(start.shiftedBy(t), gcrf), satellite, start, 0.1, unscented);
                System.out.printf("F285 the reflection coefficient is 1.5 and guessed as %.1f, extended filter over mean elements with one step: finds %.3f%n", guess, value);
            } catch (OrekitException e) { System.out.println("F284 a reflection coefficient, unscented filter over mean elements: " + e.getMessage()); }
        }
        var low = new EquinoctialOrbit(7e6, 1e-3, 1e-3, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, mu);
        for (boolean unscented : new boolean[] {false, true}) {
            var right = new PositionMeasurement(start, low.getPosition(), 1e7, 1, satellite);
            var wrong = new PositionMeasurement(start.shiftedBy(60), low.shiftedBy(60).getPosition().scalarMultiply(-1), 20, 1, satellite);
            double change = meanFilter(unscented, low, new double[] {1e7, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6}, List.of(right, wrong))[0];
            System.out.printf("F289 a low orbit and a position on the other side of the Earth, %s filter over mean elements: returns an orbit with a semi-major axis of %.2g m%n", unscented ? "unscented" : "extended", low.getA() + change);
        }
        var other = new EquinoctialOrbit(truth.getA(), 1e-3, 1e-3, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, Constants.EGM96_EARTH_MU);
        var builder = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory(other, 1, PositionAngleType.MEAN), new ClassicalRungeKuttaIntegratorBuilder(86400), PropagationType.MEAN, PropagationType.MEAN);
        double before = builder.buildPropagator().getInitialState().getOrbit().getMu();
        builder.addForceModel(new DSSTZonal(gcrf, GravityFieldFactory.getUnnormalizedProvider(6378137, 3.986e14, TideSystem.UNKNOWN, new double[][] {{1}, {0}, {-1.0826e-3}}, new double[][] {{0}, {0}, {0}})));
        System.out.printf("F286 an orbit about an attraction of %.10g, from DSSTPropagatorBuilder: %.10g, and after a force with a field of 3.986e14 was added: %.10g%n",
            other.getMu(), before, builder.buildPropagator().getInitialState().getOrbit().getMu());
    }

    /** Derivatives of a position one hour after the start, of batch least squares with mean elements. */
    static void meanBatch() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        var orbit = new EquinoctialOrbit(7e6, 1e-3, 1e-3, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, Constants.EIGEN5C_EARTH_MU);
        var satellite = new ObservableSatellite(0);
        for (var d : satellite.getParametersDrivers()) d.setReferenceDate(start);
        for (PropagationType type : PropagationType.values()) {
            var builder = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory(orbit, 1, PositionAngleType.MEAN), new ClassicalRungeKuttaIntegratorBuilder(3600), type, PropagationType.MEAN);
            builder.addForceModel(new DSSTZonal(gcrf, GravityFieldFactory.getUnnormalizedProvider(6378137, Constants.EIGEN5C_EARTH_MU, TideSystem.UNKNOWN, new double[][] {{1}, {0}, {-1.0826e-3}}, new double[][] {{0}, {0}, {0}})));
            var model = builder.buildLeastSquaresModel(new PropagatorBuilder[] {builder}, new ArrayList<>(List.of(new PositionMeasurement(start.shiftedBy(3600), Vector3D.ZERO, 1, 1, satellite))), new ParameterDriversList(), (o, e) -> { });
            model.setIterationsCounter(new Incrementor(1000));
            model.setEvaluationsCounter(new Incrementor(1000));
            RealMatrix told = model.value(new ArrayRealVector(6)).getSecond().copy();
            double worst = 0;
            for (int k = 0; k < 6; k++) {
                var point = new ArrayRealVector(6);
                point.setEntry(k, 1);
                RealVector change = model.value(point).getFirst().copy();
                change = change.subtract(model.value(point.mapMultiply(-1)).getFirst()).mapDivide(2);
                worst = Math.max(worst, change.subtract(told.getColumnVector(k)).getNorm() / change.getNorm());
            }
            System.out.printf("F287 batch least squares with DSST and %s elements: derivatives of a position after an hour differ by up to %.2g from differences%n", type, worst);
        }
    }

    /** A fit that ends after it tried an orbit that leaves out another number of measurements than the one it returns. */
    static void rmsOfRejected() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var truth = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        for (int seed = 0; seed < 10_000; seed++) {
            var r = new SplittableRandom(seed);
            var estimator = new BatchLSEstimator(new LevenbergMarquardtOptimizer(), new KeplerianPropagatorBuilder(new CartesianOrbitFactory(truth, 1)));
            estimator.setParametersConvergenceThreshold(1e-12);
            estimator.setMaxIterations(1000);
            estimator.setMaxEvaluations(1000);
            for (int i = 0; i < 20; i++) {
                double t = 300 * i;
                var seen = new PositionMeasurement(start.shiftedBy(t), truth.shiftedBy(t).getPosition().add(new Vector3D(2 * r.nextDouble() - 1, 2 * r.nextDouble() - 1, 2 * r.nextDouble() - 1)), 1, 1, new ObservableSatellite(0));
                seen.addModifier(new org.orekit.estimation.measurements.modifiers.OutlierFilter<>(0, 0.9));
                estimator.addMeasurement(seen);
            }
            try { estimator.estimate(); } catch (OrekitException e) { continue; }
            double[] residuals = estimator.getOptimum().getResiduals().toArray();
            double sum = Arrays.stream(residuals).map(x -> x * x).sum();
            long used = Arrays.stream(residuals).filter(x -> x != 0).count();
            if (Math.abs(estimator.getOptimum().getRMS() / Math.sqrt(sum / used) - 1) < 1e-6 || used < 30) continue;
            System.out.printf("F288 batch least squares, fit %d: the optimum has %d residuals of measurements that were not rejected, with a root mean square of %.4f, but getRMS() is %.4f%n", seed, used, Math.sqrt(sum / used), estimator.getOptimum().getRMS());
            return;
        }
        System.out.println("F288 no fit ended like this");
    }

    /** What a filter over mean elements finds for a parameter with a standard deviation of {@code sigma} from 50 positions in 12 hours, given with 1 m. */
    static double found(DSSTPropagatorBuilder builder, ParameterDriver driver, java.util.function.DoubleFunction<Vector3D> position, ObservableSatellite satellite, AbsoluteDate start, double sigma, boolean unscented) {
        driver.setSelected(true);
        List<ObservedMeasurement<?>> seen = new ArrayList<>();
        for (int i = 0; i < 50; i++) seen.add(new PositionMeasurement(start.shiftedBy(43200 / 49. * i), position.apply(43200 / 49. * i), 1, 1, satellite));
        var noise = new ConstantProcessNoise(MatrixUtils.createRealDiagonalMatrix(new double[] {100, 1e-12, 1e-12, 1e-12, 1e-12, 1e-12, sigma * sigma}), MatrixUtils.createRealMatrix(7, 7));
        if (unscented) new SemiAnalyticalUnscentedKalmanEstimatorBuilder().addPropagationConfiguration(builder, noise).unscentedTransformProvider(new JulierUnscentedTransform(7)).build().processMeasurements(seen);
            else new SemiAnalyticalKalmanEstimatorBuilder().addPropagationConfiguration(builder, noise).build().processMeasurements(seen);
        return driver.getValue();
    }

    /** Kalman filters over mean elements, about an orbit that they know from the start or that is a little off. */
    static void meanFilters() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var truth = new EquinoctialOrbit(7e6, 1e-3, 1e-3, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, mu);
        var satellite = new ObservableSatellite(0);
        for (var d : satellite.getParametersDrivers()) d.setReferenceDate(start);
        double[] wide = {10, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6};
        java.util.function.BiFunction<Double, Double, PositionMeasurement> position = (t, off) ->
            new PositionMeasurement(start.shiftedBy(t), truth.shiftedBy(t).getPosition().add(new Vector3D(off, 0, 0)), 10, 1, satellite);
        for (int filter = 0; filter < 3; filter++) for (boolean unscented : new boolean[] {false, true}) {
            var seen = List.of(position.apply(60., 600.), position.apply(120., 0.));
            if (filter == 1) seen.get(0).addModifier(new org.orekit.estimation.measurements.modifiers.OutlierFilter<>(0, 5));
            if (filter == 2) seen.get(0).addModifier(new org.orekit.estimation.measurements.modifiers.DynamicOutlierFilter<>(0, 5));
            System.out.printf("F213 a perfect orbit, a position 600 m off with a standard deviation of 10 m and a perfect one, %s, %s filter over mean elements: the semi-major axis changes by %.3f m%n",
                new String[] {"no limit", "OutlierFilter of 5 standard deviations", "DynamicOutlierFilter of 5"}[filter], unscented ? "unscented" : "extended", meanFilter(unscented, truth, wide, seen)[0]);
        }
        for (int n = 1; n < 4; n++) for (boolean unscented : new boolean[] {false, true}) {
            List<PositionMeasurement> seen = new ArrayList<>();
            for (int i = 0; i < n; i++) seen.add(position.apply(n < 3 || i == 0 ? 60. : 120., 100.));
            System.out.printf("F214 %s, 100 m off, %s filter over mean elements: the semi-major axis changes by %.3f m%n",
                new String[] {"one position", "two positions at the same date", "a position and two at a later date"}[n - 1], unscented ? "unscented" : "extended", meanFilter(unscented, truth, wide, seen)[0]);
        }
        var near = new EquinoctialOrbit(7e6, 1e-3 + 1e-8, 1e-3, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, mu);
        for (double s : new double[] {1e-8, 2e-8}) for (boolean unscented : new boolean[] {false, true}) {
            List<PositionMeasurement> seen = new ArrayList<>();
            for (int i = 0; i < 50; i++) seen.add(new PositionMeasurement(start.shiftedBy(60 * i), truth.shiftedBy(60 * i).getPosition(), 0.01, 1, satellite));
            double[] sigma = {1, s, s, s, s, s};
            System.out.printf("F215 ex is 1e-8 too large and has a standard deviation of %.0e, 50 perfect positions, %s filter over mean elements: ex changes by %.3g%n", s, unscented ? "unscented" : "extended", meanFilter(unscented, near, sigma, seen)[1]);
        }
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        for (boolean unscented : new boolean[] {false, true}) {
            var bias = new Bias<Range>(new String[] {"range bias"}, new double[] {0}, new double[] {1}, new double[] {Double.NEGATIVE_INFINITY}, new double[] {Double.POSITIVE_INFINITY});
            var driver = bias.getParametersDrivers().get(0);
            driver.setSelected(true);
            driver.setReferenceDate(start);
            List<Range> seen = new ArrayList<>();
            for (int i = 0; i < 50; i++) {
                var station = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(0.5, i % 5, 100), "station " + i % 5));
                for (var d : station.getParametersDrivers()) d.setReferenceDate(start);
                AbsoluteDate date = start.shiftedBy(60 * i);
                double value = new Range(station, true, date, 0, 1, 1, satellite).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {new SpacecraftState(truth.shiftedBy(60 * i))}).getEstimatedValue()[0];
                var range = new Range(station, true, date, value + 50, 1, 1, satellite);
                range.addModifier(bias);
                seen.add(range);
            }
            double[] sigma = Arrays.copyOf(wide, 7);
            sigma[6] = 100;
            double change;
            try { change = meanFilter(unscented, truth, sigma, seen, driver)[0]; } catch (OrekitException e) {
                System.out.println("F216 the same with the unscented filter over mean elements: " + e.getMessage());
                continue;
            }
            System.out.printf("F216 a perfect orbit and 50 ranges with a bias of 50 m, extended filter over mean elements: finds a bias of %.3f m and changes the semi-major axis by %.3f m%n", driver.getValue(), change);
        }
        AbsoluteDate later = start.shiftedBy(3600);
        var station = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(0.5, 1, 100), "station"));
        for (var d : station.getParametersDrivers()) d.setReferenceDate(start);
        var high = new EquinoctialOrbit(4.2e7, 0.1, 0.2, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, mu);
        var range = new Range(station, true, later, 0, 1, 1, satellite);
        java.util.function.ToDoubleFunction<Orbit> measured = o -> range.estimateWithoutDerivatives(0, 0, new SpacecraftState[] {new SpacecraftState(o)}).getEstimatedValue()[0];
        double[] by = new double[1];
        var builder = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory(high, 1, PositionAngleType.MEAN), new DormandPrince853IntegratorBuilder(1, 1000, 0.001), PropagationType.MEAN, PropagationType.MEAN);
        var filter = new SemiAnalyticalKalmanEstimatorBuilder().addPropagationConfiguration(builder, new ConstantProcessNoise(MatrixUtils.createRealIdentityMatrix(6).scalarMultiply(1e-20))).build();
        filter.setObserver(e -> { if (e.getCurrentMeasurementNumber() == 1) by[0] = e.getPhysicalMeasurementJacobian().getEntry(0, 1); });
        filter.processMeasurements(new ArrayList<>(List.of(range, new Range(station, true, start.shiftedBy(7200), 0, 1, 1, satellite))));
        double[] around = new double[2];
        for (int k = 0; k < 2; k++) around[k] = measured.applyAsDouble(new EquinoctialOrbit(4.2e7, 0.1 + (k - 0.5) * 2e-6, 0.2, 0.3, 0.2, 0, PositionAngleType.MEAN, PositionAngleType.MEAN, gcrf, start, mu).shiftedBy(3600));
        System.out.printf("F218 derivative of a range to a high satellite with respect to ex at that date: %.0f m in the extended filter over mean elements, %.0f m by finite differences%n", by[0], (around[1] - around[0]) / 2e-6);
        var zonal = new org.orekit.propagation.semianalytical.dsst.forces.DSSTZonal(gcrf, GravityFieldFactory.getUnnormalizedProvider(2, 0));
        var dsst = new org.orekit.propagation.semianalytical.dsst.DSSTPropagator(new DormandPrince853Integrator(1, 86400, 1e-6, 1e-12), PropagationType.MEAN);
        dsst.addForceModel(zonal);
        dsst.setInitialState(new SpacecraftState(truth), PropagationType.MEAN);
        SpacecraftState[] mean = {new SpacecraftState(truth), dsst.propagate(start.shiftedBy(43200)), dsst.propagate(start.shiftedBy(86400))};
        var numbers = Binary64Field.getInstance();
        Binary64[] fieldParameters = zonal.getParameters(numbers);
        double[][] ix = new double[2][];
        for (int k = 0; k < 2; k++) {
            // terms for the beginning and the end of a step, or only for the date itself
            int[] dates = k == 0 ? new int[] {0, 2} : new int[] {1};
            var plain = zonal.initializeShortPeriodTerms(new org.orekit.propagation.semianalytical.dsst.utilities.AuxiliaryElements(mean[1].getOrbit(), 1), PropagationType.OSCULATING, zonal.getParameters());
            var derived = zonal.initializeShortPeriodTerms(new org.orekit.propagation.semianalytical.dsst.utilities.FieldAuxiliaryElements<>(new FieldEquinoctialOrbit<>(numbers, mean[1].getOrbit()), 1), PropagationType.OSCULATING, fieldParameters);
            for (int d : dates) {
                zonal.updateShortPeriodTerms(zonal.getParameters(), mean[d]);
                zonal.updateShortPeriodTerms(fieldParameters, new FieldSpacecraftState<>(numbers, mean[d]));
            }
            ix[k] = new double[] {plain.get(0).value(mean[1].getOrbit())[3], derived.get(0).value(new FieldEquinoctialOrbit<>(numbers, mean[1].getOrbit()))[3].getReal()};
        }
        System.out.printf("F219 short-period term of hx by J2 in the middle of a step of a day: %.4e for plain numbers, %.4e for those of a field, %.4e and %.4e with terms made for that date%n", ix[0][0], ix[0][1], ix[1][0], ix[1][1]);
        var r = new SplittableRandom(1);
        for (int i = 0; i < 100_000; i++) {
            double t = 60 + Math.pow(10, 1 + 4 * r.nextDouble());
            double[][] change = new double[2][2];
            for (int k = 0; k < 2; k++) for (int f = 0; f < 2; f++) change[k][f] = meanFilter(f == 1, truth, wide, List.of(position.apply(60., 0.), position.apply(t + k, 100.)))[0];
            if (Math.abs(change[0][0] - change[1][0]) < 0.1 * Math.abs(change[0][0])) continue;
            System.out.printf("F217 attempt %d, a perfect position and one %.9f s later that is 100 m off: the extended filter over mean elements changes the semi-major axis by %.3f m, the unscented one by %.3f m; if the second is 1 s later, by %.3f m and %.3f m%n",
                i + 1, t - 60, change[0][0], change[0][1], change[1][0], change[1][1]);
            return;
        }
        System.out.println("F217 no correction is applied twice");
    }

    static String text(IntegerLeastSquareSolution[] found) { return Arrays.stream(found).map(s -> Arrays.toString(s.getSolution()) + " at " + s.getSquaredDistance()).toList().toString(); }

    static List<ParameterDriver> ambiguityDrivers(double... values) {
        List<ParameterDriver> drivers = new ArrayList<>();
        for (double v : values) {
            drivers.add(new AmbiguityDriver("G0" + drivers.size(), "station", 0.19));
            drivers.getLast().setValue(v);
            drivers.getLast().setSelected(true);
        }
        return drivers;
    }

    /** Integer ambiguities. */
    static void ambiguities() throws InterruptedException {
        RealMatrix one = MatrixUtils.createRealIdentityMatrix(1).scalarMultiply(0.01);
        System.out.println("F101  candidates for 0.5: LambdaMethod " + text(new LambdaMethod().solveILS(2, new double[] {0.5}, new int[] {0}, one)));
        List<ParameterDriver> half = ambiguityDrivers(0.5);
        System.out.println("F101  AmbiguitySolver with a ratio of 0.2 fixes it at " + new AmbiguitySolver(half, new LambdaMethod(), new SimpleRatioAmbiguityAcceptance(0.2)).fixIntegerAmbiguities(0, half, one).getFirst().getValue());

        // covariances of a few common unknowns and small noise
        SplittableRandom r = new SplittableRandom(1);
        int wrong = 0, accepted = 0, n = 10000;
        String first = null;
        for (int i = 0; i < n; i++) {
            RealMatrix a = MatrixUtils.createRealMatrix(6, 9);
            for (int j = 0; j < 6; j++) for (int k = 0; k < 9; k++) a.setEntry(j, k, k < 3 ? 2 * r.nextDouble() - 1 : k == j + 3 ? 0.05 : 0);
            RealMatrix c = a.multiplyTransposed(a);
            double[] x = r.doubles(6, -10, 10).toArray();
            int[] places = {0, 1, 2, 3, 4, 5};
            var lambda = new LambdaMethod().solveILS(2, x, places, c);
            var modified = new ModifiedLambdaMethod().solveILS(2, x, places, c);
            if (!Arrays.equals(lambda[0].getSolution(), modified[0].getSolution())) System.out.println("F102  other best candidate");
            if (lambda[1].getSquaredDistance() < 1.000001 * modified[1].getSquaredDistance()) continue;
            wrong++;
            var acceptance = new SimpleRatioAmbiguityAcceptance(0.5);
            if (acceptance.accept(lambda) != null && acceptance.accept(modified) == null) {
                accepted++;
                if (first == null) first = "squared distances of the best two " + lambda[0].getSquaredDistance() + " and " + lambda[1].getSquaredDistance() + " by LambdaMethod, "
                    + modified[0].getSquaredDistance() + " and " + modified[1].getSquaredDistance() + " by ModifiedLambdaMethod";
            }
        }
        System.out.println("F102  LambdaMethod misses the second best candidate of " + wrong + " of " + n + " problems; the ratio test (1/2) accepts " + accepted + " of them for that reason only");
        System.out.println("F102  the first of these: " + first);

        double[] near = {3.001, -1.999, 7.0005};
        for (double sigma : new double[] {0.01, 10}) {
            RealMatrix c = MatrixUtils.createRealIdentityMatrix(3).scalarMultiply(sigma * sigma);
            System.out.println("F103  IntegerBootstrapping(0.9) for " + Arrays.toString(near) + " with standard deviations of " + sigma + " cycles: " + text(new IntegerBootstrapping(0.9).solveILS(1, near, new int[] {0, 1, 2}, c)));
        }

        Map<String, double[][]> bad = new LinkedHashMap<>();
        bad.put("not positive definite", new double[][] {{1, 2}, {2, 1}});
        bad.put("not a number", new double[][] {{1, Double.NaN}, {Double.NaN, 1}});
        for (IntegerLeastSquareSolver solver : new IntegerLeastSquareSolver[] {new LambdaMethod(), new ModifiedLambdaMethod()}) for (var c : bad.entrySet()) {
            String[] result = {"still running after 3 s"};
            Thread run = new Thread(() -> { try { result[0] = text(solver.solveILS(2, new double[] {0.2, 0.7}, new int[] {0, 1}, MatrixUtils.createRealMatrix(c.getValue()))); } catch (RuntimeException e) { result[0] = e.toString(); } });
            run.setDaemon(true);
            run.start();
            run.join(3000);
            System.out.println("F104  " + solver.getClass().getSimpleName() + ", covariance " + c.getKey() + ": " + result[0]);
        }

        List<ParameterDriver> two = ambiguityDrivers(3.01, 5.02), more = new ArrayList<>(two);
        more.add(new ParameterDriver("clock", 0, 1, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, TimeInterval.UNLIMITED));
        String[] names = {"two ambiguities alone", "with a clock offset as third parameter", "with the second ambiguity not selected"};
        for (int i = 0; i < 3; i++) {
            two.forEach(d -> { d.setMinValue(Double.NEGATIVE_INFINITY); d.setMaxValue(Double.POSITIVE_INFINITY); });
            two.get(0).setValue(3.01);
            two.get(1).setValue(5.02);
            two.get(1).setSelected(i < 2);
            String result;
            try {
                result = "fixed at " + new AmbiguitySolver(two, new LambdaMethod(), new SimpleRatioAmbiguityAcceptance(0.5)).fixIntegerAmbiguities(0, i == 1 ? more : two, MatrixUtils.createRealIdentityMatrix(i == 1 ? 3 : 2).scalarMultiply(0.01))
                    .stream().map(ParameterDriver::getValue).toList();
            } catch (RuntimeException e) { result = e.toString(); }
            System.out.println("F105  AmbiguitySolver, " + names[i] + ": " + result);
        }
    }

    static ObservationDataSet signals(int prn, AbsoluteDate date, Object... typesAndValues) {
        List<ObservationData> data = new ArrayList<>();
        for (int i = 0; i < typesAndValues.length; i += 2) data.add(new ObservationData((ObservationType) typesAndValues[i], (Double) typesAndValues[i + 1], 0, 0));
        return new ObservationDataSet(new SatInSystem(SatelliteSystem.GPS, prn), date, 0, 0, data);
    }

    /** Combinations on one signal, cycle slips, smoothed ranges. */
    static void processing() throws Exception {
        double l1 = PredefinedGnssSignal.G01.getWavelength(), l2 = PredefinedGnssSignal.G02.getWavelength(), l5 = PredefinedGnssSignal.G05.getWavelength();
        AbsoluteDate t0 = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getGPS());
        double range = 2.2e7;
        ObservationDataSet same = signals(1, t0, PredefinedObservationType.C1C, range, PredefinedObservationType.L1C, range / l1);
        System.out.println("F106  range " + range + " m and phase " + range / l1 + " cycles of L1, which is the same length: phase minus code "
            + MeasurementCombinationFactory.getPhaseMinusCodeCombination(SatelliteSystem.GPS).combine(same).getObservationData().getFirst().getValue()
            + ", GRAPHIC " + MeasurementCombinationFactory.getGRAPHICCombination(SatelliteSystem.GPS).combine(same).getObservationData().getFirst().getValue());

        // perfect phases without slips, on two or three signals whose cycles do not start at the same place
        for (boolean third : new boolean[] {false, true}) {
            List<ObservationDataSet> sets = new ArrayList<>();
            for (int i = 0; i < 40; i++) {
                double p = range + 500.0 * i;
                AbsoluteDate t = t0.shiftedBy(30.0 * i);
                sets.add(third ? signals(1, t, PredefinedObservationType.L1X, p / l1, PredefinedObservationType.L2X, p / l2 + 100, PredefinedObservationType.L5X, p / l5 + 200)
                    : signals(1, t, PredefinedObservationType.L1X, p / l1, PredefinedObservationType.L2X, p / l2 + 100));
            }
            var found = new GeometryFreeCycleSlipDetector(31, 0.5, 5).detect(sets).getFirst();
            System.out.println("F107  slips on L1 in 40 epochs of perfect phases on " + (third ? "L1, L2 and L5: " : "L1 and L2: ") + found.getCycleSlipMap().get(PredefinedGnssSignal.G01).size());
        }

        // ranges that are wrong by 1 m to either side, and one epoch without phase
        for (int gap : new int[] {-1, 100}) {
            List<ObservationDataSet> sets = new ArrayList<>();
            for (int i = 0; i < 300; i++) sets.add(signals(1, t0.shiftedBy(i), PredefinedObservationType.C1C, range + (i % 2 == 0 ? 1 : -1), PredefinedObservationType.L1C, i == gap ? Double.NaN : range / l1));
            SingleFrequencySmoother s = new SingleFrequencySmoother(MeasurementType.CARRIER_PHASE, 10, 100, 1);
            s.filterDataSet(sets, SatelliteSystem.GPS, 1, "L1C");
            double worst = 0;
            for (var x : s.getFilteredDataMap().get("C1C")) if (x.getDataSet().getDate().durationFrom(t0) >= 250) worst = Math.max(worst, Math.abs(x.getSmoothedData().getValue() - range));
            System.out.println("F108  ranges with errors of 1 m, " + (gap < 0 ? "all phases there" : "phase missing after 100 s") + ": largest error after 250 s " + worst + " m");
        }

        // which sign Doppler shifts have in a file
        Path file = Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss/filtering/AGGO00ARG_S_20190250000_15M_01S_MO.crx");
        List<ObservationDataSet> all = new RinexObservationParser().parse(new HatanakaCompressFilter().filter(new DataSource(file.toFile()))).getObservationDataSets();
        SatInSystem satellite = null;
        double interval = 1, minus = 0, plus = 0, last = Double.NaN, lastDoppler = 0;
        AbsoluteDate before = null;
        int n = 0;
        for (ObservationDataSet o : all) {
            double c = value(o, "C1C"), d = value(o, "D1C");
            if (o.getSatellite().getSystem() != SatelliteSystem.GPS || Double.isNaN(c + d)) continue;
            if (satellite == null) satellite = o.getSatellite();
            if (!satellite.equals(o.getSatellite())) continue;
            if (before != null && o.getDate().durationFrom(before) == interval) {
                double step = 0.5 * interval * l1 * (d + lastDoppler);
                minus += Math.abs(c - last + step); plus += Math.abs(c - last - step); n++;
            }
            before = o.getDate(); last = c; lastDoppler = d;
        }
        System.out.printf(Locale.ROOT, "F109  %s of %s, %d steps of 1 s: C1C changes by minus the wavelength times D1C within %.2f m, by plus that within %.0f m%n", satellite, file.getFileName(), n, minus / n, plus / n);
        SingleFrequencySmoother s = new SingleFrequencySmoother(MeasurementType.DOPPLER, 1e9, 100, interval);
        s.filterDataSet(all, satellite.getSystem(), satellite.getPRN(), "D1C");
        double worst = 0;
        for (var x : s.getFilteredDataMap().get("C1C")) worst = Math.max(worst, Math.abs(x.getSmoothedData().getValue() - value(x.getDataSet(), "C1C")));
        System.out.printf(Locale.ROOT, "F109  smoothed with D1C, C1C is up to %.0f m from the measured one%n", worst);
    }

    static double value(ObservationDataSet o, String type) { return o.getObservationData().stream().filter(d -> d.getObservationType().getName().equals(type)).mapToDouble(ObservationData::getValue).findFirst().orElse(Double.NaN); }

    /** Attitudes of navigation satellites while they turn. */
    static void turns() throws Exception {
        CelestialBody sun = CelestialBodyFactory.getSun();
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate noon = new AbsoluteDate(2024, 1, 10, TimeScalesFactory.getUTC());
        java.util.function.Function<SatelliteType, GNSSAttitudeProvider> provider = type -> type.buildAttitudeProvider(AbsoluteDate.PAST_INFINITY, AbsoluteDate.FUTURE_INFINITY, sun, gcrf, 1);
        for (double elevation : new double[] {0.02, 0.5}) for (SatelliteType type : new SatelliteType[] {SatelliteType.BLOCK_IIR_M, SatelliteType.BLOCK_IIF}) {
            CartesianOrbit orbit = nextToSun(noon, elevation);
            GNSSAttitudeProvider forward = provider.apply(type), backward = provider.apply(type);
            int n = 3600;
            Rotation[] f = new Rotation[2 * n + 1], b = new Rotation[2 * n + 1];
            for (int i = 0; i <= 2 * n; i++) f[i] = forward.getAttitude(orbit, noon.shiftedBy(i - n), gcrf).getRotation();
            for (int i = 2 * n; i >= 0; i--) b[i] = backward.getAttitude(orbit, noon.shiftedBy(i - n), gcrf).getRotation();
            int far = 0, jump = 1;
            for (int i = 1; i <= 2 * n; i++) {
                if (Rotation.distance(f[i], b[i]) > Rotation.distance(f[far], b[far])) far = i;
                if (Rotation.distance(f[i], f[i - 1]) > Rotation.distance(f[jump], f[jump - 1])) jump = i;
            }
            System.out.printf("F110 %s, Sun %.2f deg above the orbit: %d s after noon the attitudes asked for in forward and backward order are %.1f deg apart%n", type.getName(), elevation, far - n,
                FastMath.toDegrees(Rotation.distance(f[far], b[far])));
            if (elevation == 0.5 && type == SatelliteType.BLOCK_IIR_M) System.out.printf("F111 %s, Sun %.2f deg above the orbit: in forward order it turns by %.1f deg from %d s to %d s after noon%n", type.getName(), elevation,
                FastMath.toDegrees(Rotation.distance(f[jump], f[jump - 1])), jump - 1 - n, jump - n);
        }
        java.lang.reflect.Field field = Class.forName("org.orekit.gnss.attitude.AbstractGNSSAttitudeProvider").getDeclaredField("turns");
        field.setAccessible(true);
        CartesianOrbit orbit = nextToSun(noon, 0.5);
        GNSSAttitudeProvider law = provider.apply(SatelliteType.BLOCK_IIF);
        List<Integer> seconds = new ArrayList<>();
        for (int i = -3600; i <= 3600; i += 60) seconds.add(i);
        Collections.shuffle(seconds, new Random(1));
        for (int s : seconds) law.getAttitude(orbit, noon.shiftedBy(s), gcrf);
        @SuppressWarnings("unchecked") SortedSet<TimeStamped> known = (SortedSet<TimeStamped>) field.get(law);
        int lost = 0;
        for (TimeStamped t : known) if (!known.contains(t)) lost++;
        System.out.println("F112 BLOCK IIF, one noon at 121 dates in random order: " + known.size() + " turns are kept, and the set does not find " + lost + " of them");
    }

    /** A circular orbit of GPS at its noon, with the Sun some degrees above its plane. */
    private static CartesianOrbit nextToSun(AbsoluteDate noon, double elevation) {
        double beta = FastMath.toRadians(elevation), a = 26560e3, mu = Constants.EIGEN5C_EARTH_MU;
        Vector3D s = CelestialBodyFactory.getSun().getPosition(noon, FramesFactory.getGCRF()).normalize(), w = new Vector3D(FastMath.sin(beta), s, FastMath.cos(beta), s.orthogonal());
        Vector3D up = new Vector3D(1, s, -Vector3D.dotProduct(s, w), w).normalize();
        return new CartesianOrbit(new TimeStampedPVCoordinates(noon, new Vector3D(a, up), new Vector3D(FastMath.sqrt(mu / a), Vector3D.crossProduct(w, up))), FramesFactory.getGCRF(), mu);
    }

    /** RTCM message of bits, a number for each width. */
    static byte[] bits(long... widthsAndValues) {
        StringBuilder bits = new StringBuilder();
        for (int i = 0; i < widthsAndValues.length; i += 2)
            for (int k = (int) widthsAndValues[i] - 1; k >= 0; k--) bits.append(widthsAndValues[i + 1] >>> k & 1);
        byte[] bytes = new byte[bits.length() / 8 + 1];
        for (int i = 0; i < bits.length(); i++) if (bits.charAt(i) == '1') bytes[i / 8] |= (byte) (0x80 >> i % 8);
        return bytes;
    }

    static org.orekit.gnss.metric.messages.ParsedMessage rtcm(byte[] bytes) {
        var message = new org.orekit.gnss.metric.parser.ByteArrayEncodedMessage(bytes);
        message.start();
        return new org.orekit.gnss.metric.parser.RtcmMessagesParser(List.of(0), DataContext.getDefault().getTimeScales(), FramesFactory.getGCRF(), FramesFactory.getGCRF()).parse(message, false);
    }

    /** Observations of two satellites on one signal, with rough ranges of 70 and 80 ms. */
    static List<org.orekit.gnss.metric.messages.rtcm.msm.RtcmMsmCellData> two(int number, int first, int second, long fineRate) {
        return ((org.orekit.gnss.metric.messages.rtcm.msm.RtcmMsmMessage<?>) rtcm(encoded(number, first, second, fineRate))).getData();
    }

    static byte[] encoded(int number, int first, int second, long fineRate) {
        // the header, masks, whole milliseconds, the rest of the satellites' fields, and those of the signals
        return bits(12, number, 12, 1, 30, 0, 1, 0, 3, 0, 7, 0, 2, 0, 2, 0, 1, 0, 3, 0, 64, 1L << 64 - first | 1L << 64 - second, 32, 1L << 30, 2, 3,
            8, 70, 8, 80, 8, 0, 20, 0, 28, 0, 40, 0, 48, 0, 20, 0, 2, 0, 20, 0, 15, fineRate, 15, 0);
    }

    /** Three frames for Orekit's reader of streams, the second one a frame without a message or with a field without data. The bytes come from this program, not from a caster. */
    static void streams() {
        byte[] whole = GnssMessageParity.frame(encoded(1077, 1, 2, 0));
        Map<String, byte[]> middle = new LinkedHashMap<>();
        middle.put("a third one like them", whole);
        middle.put("a frame of length 0 (D3 00 00 47 EA 4B)", GnssMessageParity.frame(new byte[0]));
        middle.put("one without a fine rate (DF404 = 100000000000000)", GnssMessageParity.frame(encoded(1077, 1, 2, 1 << 14)));
        middle.forEach((what, frame) -> {
            var all = new java.io.ByteArrayOutputStream();
            for (byte[] f : List.of(whole, frame, whole)) all.writeBytes(f);
            int[] n = {0};
            var monitor = CannedStream.monitor(all.toByteArray(), most -> most, org.orekit.gnss.metric.ntrip.Type.RTCM, true);
            monitor.addObserver(0, (mountPoint, message) -> n[0]++);
            String end = "ends without an exception";
            try { monitor.run(); } catch (RuntimeException e) { end = "ends with a " + e.getClass().getSimpleName() + " of its thread"; }
            System.out.println("F304 stream with two RTCM frames and between them " + what + ": " + n[0] + " messages, StreamMonitor.run " + end + ", getException: " + (monitor.getException() == null ? null : monitor.getException().getMessage()));
        });
    }

    static void casters() {
        for (String format : List.of("CMR", "CMR +", "CMR  ")) {
            String found;
            try { found = new org.orekit.gnss.metric.ntrip.DataStreamRecord("STR;MOUNT;Place;" + format + ";0(1);2;GPS;NET;FRA;48.0;2.0;0;0;gen;none;B;N;9600;misc").getFormat().toString(); } catch (org.orekit.errors.OrekitException e) { found = e.getMessage(); }
            System.out.println("F468 record of a stream with the format \"" + format + "\": " + found);
        }
        // two messages of the same type, then one of another type, and an observer for the latter that is added as soon as the first message is there
        byte[] first = GnssMessageParity.frame(encoded(1077, 1, 2, 1)), other = GnssMessageParity.frame(encoded(1097, 1, 2, 1));
        var stream = new java.io.ByteArrayOutputStream();
        for (byte[] f : List.of(first, first, other, other)) stream.writeBytes(f);
        for (boolean before : new boolean[] {true, false}) {
            int[] n = new int[2];
            var monitor = CannedStream.monitor(stream.toByteArray(), most -> most, org.orekit.gnss.metric.ntrip.Type.RTCM, true);
            monitor.addObserver(1077, (mount, message) -> { if (n[0]++ == 0 && !before) monitor.addObserver(1097, (m, x) -> n[1]++); });
            if (before) monitor.addObserver(1097, (m, x) -> n[1]++);
            monitor.run();
            System.out.println("F469 stream of two messages 1077 and two messages 1097, observer for the latter added " + (before ? "before the start" : "at the first message") + ": it hears " + n[1] + " messages; that for 1077 hears " + n[0]);
        }
    }

    static void navigationClocks() throws Exception {
        var file = new File(System.getProperty("orekit.repo"), "src/test/resources/gnss/navigation/Example_Beidou_Rinex400.n");
        var beidou = new org.orekit.files.rinex.navigation.RinexNavigationParser().parse(new org.orekit.data.DataSource(file));
        var cnv3 = beidou.getBeidouCivilianNavigationMessages().values().stream().flatMap(List::stream).filter(m -> m.getBeidouType() == org.orekit.propagation.analytical.gnss.data.BeidouCivilianType.CNV3).findFirst().orElseThrow();
        List<String> lines = java.nio.file.Files.readAllLines(file.toPath());
        int at = 0;
        while (!lines.get(at).endsWith("CNV3")) at++;
        System.out.println("F471 seventh line of the orbit in a message CNV3: \"" + lines.get(at + 8).strip() + "\"; read: getIODC() = " + cnv3.getIODC() + ", getTgdB2bI() = " + cnv3.getTgdB2bI());
        // a message whose clock has another reference date than its orbit
        var t = DataContext.getDefault().getTimeScales();
        var system = org.orekit.gnss.SatelliteSystem.GPS;
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, t.getUTC());
        var toe = new GNSSDate(date, system, t);
        var toc = new GNSSDate(date.shiftedBy(3600), system, t);
        var orbit = new KeplerianOrbit(2.656e7, 0.01, 0.96, 0.1, 0.2, 0.3, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, 3.986005e14);
        var message = new org.orekit.propagation.analytical.gnss.data.GPSAlmanac(t, 1, toe, orbit, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1e-4, 1e-11, 0, 0, toc, "", 1, 0, 0, 0);
        var state = new SpacecraftState(orbit);
        var field = org.hipparchus.util.Binary64Field.getInstance();
        System.out.println("F470 clock of a satellite with an offset of 1e-4 s and a rate of 1e-11 at 1 h after the reference date of its orbit, asked for at the latter: ClockCorrectionsProvider "
            + new org.orekit.propagation.analytical.gnss.ClockCorrectionsProvider(message, message.getCycleDuration()).getAdditionalData(state)[0] + " s, FieldClockCorrectionsProvider "
            + new org.orekit.propagation.analytical.gnss.FieldClockCorrectionsProvider<>(message.toField(field), message.getCycleDuration()).getAdditionalData(new FieldSpacecraftState<>(field, state))[0].getReal() + " s");
    }

    static void knownOrbit() {
        var truth = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 7500, 1000)), FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU);
        var known = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6 + 100, 0, 0), new Vector3D(0, 7500, 1000)), FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU);
        for (double sigma : new double[] {0.1, 1, 1e4}) {
            // the known orbit is good to 10 cm, 1 m or 10 km, its velocity to a thousandth of that per second; each position measured without error has a standard deviation of 1 m
            double[] scaled = new double[6];
            var builder = new KeplerianPropagatorBuilder(new CartesianOrbitFactory(known, 1));
            var drivers = builder.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers();
            for (int i = 0; i < 6; i++) scaled[i] = Math.pow((i < 3 ? sigma : sigma / 1000) / drivers.get(i).getScale(), 2);
            var optimizer = new org.hipparchus.optim.nonlinear.vector.leastsquares.SequentialGaussNewtonOptimizer(new org.hipparchus.linear.QRDecomposer(1e-30), false, null)
                .withAPrioriData(new org.hipparchus.linear.ArrayRealVector(6), new org.hipparchus.linear.DiagonalMatrix(scaled), 1e-15, 1e-30);
            var estimator = new org.orekit.estimation.leastsquares.SequentialBatchLSEstimator(optimizer, builder);
            estimator.setParametersConvergenceThreshold(1e-6);
            estimator.setMaxIterations(1000);
            estimator.setMaxEvaluations(1000);
            for (int i = 0; i < 20; i++) estimator.addMeasurement(new org.orekit.estimation.measurements.PositionMeasurement(truth.getDate().shiftedBy(60 * i), truth.shiftedBy(60 * i).getPosition(), 1, 1, new org.orekit.estimation.measurements.ObservableSatellite(0)));
            String what;
            try {
                var found = estimator.estimate()[0].getInitialState();
                what = String.format("%.6f m from the known one, %.6f m from the true one", found.getPosition().distance(known.getPosition()), found.getPosition().distance(truth.getPosition()));
            } catch (RuntimeException e) { what = e.getMessage(); }
            System.out.printf("F480 an orbit known to %.0e m that is 100 m off, then 20 perfect positions with 1 m: found %s after %d iterations%n", sigma, what, estimator.getIterationsCount());
        }
    }

    /** Orbits from perfect positions with a builder for two-body motion, by its different kinds of elements. */
    static void builtElements() {
        var truth = new KeplerianOrbit(7e6, 0.01, 1.0, 0.5, 0.7, 0.2, PositionAngleType.MEAN, FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, 3.986004415e14);
        var model = new BrouwerLyddanePropagator(truth, 1000, 6378137, truth.getMu(), -1.08e-3, 2.5e-6, 1.6e-6, 0, 0);
        var guess = new CartesianOrbit(new PVCoordinates(truth.getPosition().add(new Vector3D(60, -50, 60)), truth.getVelocity().add(new Vector3D(0.05, 0.05, -0.05))), truth.getFrame(), truth.getDate(), truth.getMu());
        for (java.util.function.Supplier<OrbitalStateFactory<? extends Orbit>> make : List.<java.util.function.Supplier<OrbitalStateFactory<? extends Orbit>>>of(() -> new CartesianOrbitFactory(guess, 10), () -> new KeplerianOrbitFactory(new KeplerianOrbit(guess), 10, PositionAngleType.MEAN),
            () -> new CircularOrbitFactory(new CircularOrbit(guess), 10, PositionAngleType.MEAN), () -> new EquinoctialOrbitFactory(new EquinoctialOrbit(guess), 10, PositionAngleType.MEAN)))
            for (boolean lyddane : new boolean[] {false, true}) for (var optimizer : List.of(new org.hipparchus.optim.nonlinear.vector.leastsquares.GaussNewtonOptimizer(), new org.hipparchus.optim.nonlinear.vector.leastsquares.LevenbergMarquardtOptimizer())) {
                var factory = make.get();
                var estimator = new org.orekit.estimation.leastsquares.BatchLSEstimator(optimizer, lyddane ? new org.orekit.propagation.conversion.BrouwerLyddanePropagatorBuilder((AbstractOrbitFactory<? extends Orbit>) factory, 6378137, truth.getMu(), org.orekit.forces.gravity.potential.TideSystem.UNKNOWN, -1.08e-3, 2.5e-6, 1.6e-6, 0, 0) : new KeplerianPropagatorBuilder(factory));
                estimator.setParametersConvergenceThreshold(1e-3);
                estimator.setMaxIterations(50);
                estimator.setMaxEvaluations(60);
                for (int i = 0; i < 20; i++) estimator.addMeasurement(new org.orekit.estimation.measurements.PositionMeasurement(truth.getDate().shiftedBy(300 * i), (lyddane ? model.propagate(truth.getDate().shiftedBy(300 * i)) : new SpacecraftState(truth.shiftedBy(300 * i))).getPosition(), 1, 1, new org.orekit.estimation.measurements.ObservableSatellite(0)));
                String what;
                try { what = String.format("%.1e m from the true one after %d iterations", estimator.estimate()[0].getInitialState().getPosition().distance(truth.getPosition()), estimator.getIterationsCount()); } catch (RuntimeException e) { what = e.getMessage(); }
                System.out.printf("F481 %s from 20 perfect positions with %s elements, first guess %.0f m off, %s: %s%n", lyddane ? "Brouwer-Lyddane" : "two-body motion", factory.getOrbitParamsType(), guess.getPosition().distance(truth.getPosition()), optimizer.getClass().getSimpleName(), what);
            }
    }

    /** Two satellites with two-line elements in one fit, of which only the orbits are looked for. */
    static void sharedDrag() {
        var builders = new org.orekit.propagation.conversion.TLEPropagatorBuilder[2];
        var truth = new org.orekit.propagation.analytical.tle.TLEPropagator[2];
        String[][] lines = {{"1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927", "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537"},
            {"1 27421U 02021A   02124.48976499 -.00021470  00000-0 -89879-2 0    20", "2 27421  98.7490 199.5121 0001333 133.9522 226.1918 14.26113993    62"}};
        for (int k = 0; k < 2; k++) {
            var tle = new org.orekit.propagation.analytical.tle.TLE(lines[k][0], lines[k][1]);
            builders[k] = new org.orekit.propagation.conversion.TLEPropagatorBuilder(new org.orekit.propagation.analytical.tle.generation.FixedPointTleGenerationAlgorithm(tle));
            truth[k] = org.orekit.propagation.analytical.tle.TLEPropagator.selectExtrapolator(tle);
        }
        var estimator = new org.orekit.estimation.leastsquares.BatchLSEstimator(new org.hipparchus.optim.nonlinear.vector.leastsquares.GaussNewtonOptimizer(), builders);
        estimator.setParametersConvergenceThreshold(1e-3);
        estimator.setMaxIterations(20);
        estimator.setMaxEvaluations(20);
        for (int k = 0; k < 2; k++) for (int i = 0; i < 20; i++) {
            AbsoluteDate date = truth[k].getTLE().getDate().shiftedBy(600 * i);
            estimator.addMeasurement(new org.orekit.estimation.measurements.PositionMeasurement(date, truth[k].propagate(date).getPosition(), 1, 1, new org.orekit.estimation.measurements.ObservableSatellite(k)));
        }
        try {
            var found = estimator.estimate();
            for (int k = 0; k < 2; k++) System.out.printf("F482 satellite %d with B* = %.4e, which nobody looks for, has B* = %.4e after a fit for both; rms of the fit to exact positions %.1f m%n", k, truth[k].getTLE().getBStar(),
                ((org.orekit.propagation.analytical.tle.TLEPropagator) found[k]).getTLE().getBStar(), estimator.getOptimum().getRMS());
        } catch (RuntimeException e) { System.out.println("F482 " + e.getMessage()); }
    }

    static void calendars() {
        TimeScale utc = TimeScalesFactory.getUTC();
        for (long ms : new long[] {-86400000L, -1L}) {
            String date;
            try { date = new AbsoluteDate(new java.util.Date(ms), utc).toString(); } catch (org.orekit.errors.OrekitIllegalArgumentException e) { date = e.getMessage(); }
            System.out.println("F472 new AbsoluteDate(new Date(" + ms + "), utc): " + date);
        }
        var noon = new DateTimeComponents(2024, 5, 10, 0, 0, 0.0);
        System.out.println("F473 one day before " + noon + ": with -86400.0 s " + new DateTimeComponents(noon, -86400.0) + ", with -1 TimeUnit.DAYS " + new DateTimeComponents(noon, -1, java.util.concurrent.TimeUnit.DAYS));
        var made = new org.orekit.files.general.OrekitEphemerisFile();
        var itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        var states = java.util.stream.IntStream.range(0, 3).mapToObj(i -> new SpacecraftState(new AbsolutePVCoordinates(itrf, new TimeStampedPVCoordinates(AbsoluteDate.J2000_EPOCH.shiftedBy(60 * i), new Vector3D(7e6 - i, 0, 0), Vector3D.PLUS_J)))).toList();
        String propagator;
        try { propagator = "a propagator"; made.addSatellite("one").addNewSegment(states).getPropagator(); } catch (RuntimeException e) { propagator = e.getMessage(); }
        System.out.println("F474 OrekitEphemerisSegment.getPropagator() for states in " + itrf + ": " + propagator);
        var file = new org.orekit.files.rinex.observation.RinexObservation();
        file.getHeader().setTFirstObs(AbsoluteDate.J2000_EPOCH);
        file.getHeader().setTLastObs(AbsoluteDate.J2000_EPOCH.shiftedBy(60));
        file.addObservationDataSet(new org.orekit.files.rinex.observation.ObservationDataSet(new org.orekit.gnss.SatInSystem(org.orekit.gnss.SatelliteSystem.GPS, 1), AbsoluteDate.J2000_EPOCH, 0, 0, List.of()));
        int bundles = 0, sets = 0;
        for (var bundle : file.bundleByDates()) { sets += bundle.size(); if (++bundles == 1000) break; }
        System.out.println("F475 bundles of a file with one set of observations and without INTERVAL: at least " + bundles + ", with " + sets + " sets");
        var before = new AbsoluteDate(1582, 10, 4, 12, 0, 0.0, utc);
        var after = new AbsoluteDate(1582, 10, 15, 12, 0, 0.0, utc);
        System.out.println("F476 toInstant of " + before + ": " + before.toInstant() + ", and of the day after: " + after.toInstant() + "; toDate: " + (after.toDate(utc).getTime() - before.toDate(utc).getTime()) / 86400000.0 + " days between them");
        var never = new DateTimeComponents(2024, 5, 10, 0, 0, Double.NaN);
        System.out.println("F479 TimeOffset.parse(\"1e4294967297\"): " + TimeOffset.parse("1e4294967297"));
        System.out.println("F477 " + never + " with three decimals: " + never.toStringWithoutUtcOffset(60, 3));
        try {
            String whole = Files.readString(Path.of(System.getProperty("orekit.repo"), "src/test/resources/ccsds/ndm/NDM-ocm-apm.xml"));
            String alone = "<?xml version=\"1.0\"?>" + whole.substring(whole.indexOf("<ocm"), whole.indexOf("</ocm>") + 6);
            var twice = parsers().withFilter(t -> t.getName().equals("COMMENT") ? List.of(t, t) : List.of(t));
            var within = (org.orekit.files.ccsds.ndm.odm.ocm.Ocm) twice.buildNdmParser().parseMessage(text(whole)).getConstituents().getFirst();
            System.out.println("F478 comments of a trajectory with one, if a filter gives each of them twice: " + twice.buildOcmParser().parse(text(alone)).getData().getTrajectoryBlocks().getFirst().getMetadata().getComments().size()
                + " in an OCM alone, " + within.getData().getTrajectoryBlocks().getFirst().getMetadata().getComments().size() + " in an NDM");
        } catch (java.io.IOException e) { throw new java.io.UncheckedIOException(e); }
    }

    static void messages() {
        String none;
        try { none = shown(two(1077, 1, 2, 1 << 14)); } catch (NullPointerException e) { none = "NullPointerException"; }
        System.out.println("F113 RTCM 1077 with GPS satellites 1 and 2: " + shown(two(1077, 1, 2, 0)) + "; the same without a fine rate for the first (DF404 = 100000000000000): " + none);
        System.out.println("F114 RTCM 1097 with rough ranges of 0.07 s and 0.08 s, for bits 1 and 2 of the satellite mask: " + shown(two(1097, 1, 2, 0)) + "; for bits 53 and 54: " + shown(two(1097, 53, 54, 0)));
    }

    static String shown(List<org.orekit.gnss.metric.messages.rtcm.msm.RtcmMsmCellData> cells) {
        return cells.stream().map(c -> c.getSatelliteData().getSatellite().getPRN() + ": " + c.getSatelliteData().getIntMillisRoughRange() + " s").toList().toString();
    }

    /** GPS subframe with the given number, and bits from the third word on as pairs of a width and a value, with the parity of each word. */
    static org.orekit.gnss.rflink.gps.SubFrame subFrame(int number, long... widthsAndValues) {
        StringBuilder data = new StringBuilder();
        for (int i = 0; i < widthsAndValues.length; i += 2)
            for (int k = (int) widthsAndValues[i] - 1; k >= 0; k--) data.append(widthsAndValues[i + 1] >>> k & 1);
        while (data.length() < 192) data.append('0');
        byte[] bytes = new byte[38];
        for (int i = 0, previous = 0; i < 10; i++) {
            int word = i == 0 ? 0x8b << 22 : i == 1 ? number << 8 : Integer.parseInt(data.substring(24 * i - 48, 24 * i - 24), 2) << 6;
            for (int parity = 0; parity < 64; parity++) if (org.orekit.gnss.rflink.gps.SubFrame.checkParity(previous, word | parity)) { word |= parity; break; }
            for (int k = 0; k < 30; k++) if ((word >>> 29 - k & 1) != 0) bytes[(30 * i + k) / 8] |= (byte) (0x80 >> (30 * i + k) % 8);
            previous = word;
        }
        return org.orekit.gnss.rflink.gps.SubFrame.parse(new org.orekit.gnss.metric.parser.ByteArrayEncodedMessage(bytes));
    }

    static void subFrames() {
        // IODE, Crs, delta n, M0, Cuc, e, Cus, square root of a
        var shape = (org.orekit.gnss.rflink.gps.SubFrame2) subFrame(2, 8, 0, 16, Math.round(-20 * 0x1p5), 16, 0, 32, 0, 16, Math.round(1e-6 * 0x1p29), 32, 0, 16, 0, 32, Math.round(5153.6 * 0x1p19));
        // Cic, Omega0, Cis, i0, Crc, omega, rate of Omega
        var plane = (org.orekit.gnss.rflink.gps.SubFrame3) subFrame(3, 16, 0, 32, 0, 16, 0, 32, 0, 16, 0, 32, 0, 24, Math.round(-8e-9 / Math.PI * 0x1p43));
        System.out.println("F115 GPS subframes with a square root of a of 5153.6, Crs of -20 m and a rate of the node of -8e-9 rad/s: SubFrame2.getSqrtA = " + shape.getSqrtA()
            + ", getCrs = " + shape.getCrs() + ", SubFrame3.getOmegaDot = " + plane.getOmegaDot());
        System.out.println("F116 the first one with Cuc of 1e-6 rad: SubFrame2.getCuc = " + shape.getCuc());
        long[] ranges = new long[66];
        ranges[0] = 2; ranges[1] = 1; ranges[2] = 6; ranges[3] = 52; ranges[4] = 2;
        for (int i = 1; i <= 30; i++) { ranges[2 * i + 4] = 6; ranges[2 * i + 5] = i; }
        var corrections = (org.orekit.gnss.rflink.gps.SubFrame4C) subFrame(4, ranges);
        System.out.println("F117 page 13 of subframe 4 with range corrections 1 to 30: getERD(1..30) = " + java.util.stream.IntStream.rangeClosed(1, 30).mapToObj(i -> "" + corrections.getERD(i)).collect(java.util.stream.Collectors.joining(" ")));
        long[] health = new long[26];
        health[0] = 2; health[1] = 1; health[2] = 6; health[3] = 63; health[4] = 64; health[6] = 64; health[8] = 2;
        for (int i = 1; i <= 8; i++) { health[2 * i + 8] = 6; health[2 * i + 9] = 24 + i; }
        var configuration = (org.orekit.gnss.rflink.gps.SubFrame4E) subFrame(4, health);
        System.out.println("F118 page 25 of subframe 4 with health fields 25 to 32: getSvHealth(1..8) = " + java.util.stream.IntStream.rangeClosed(1, 8).mapToObj(i -> "" + configuration.getSvHealth(i)).collect(java.util.stream.Collectors.joining(" "))
            + ", getReserved8 = " + configuration.getReserved8());
    }

    /** De Sitter's acceleration for a satellite along two frames around the Sun, and the empirical model of sunlight in the shadow. */
    static void lessCommonForces() {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        CelestialBody sun = CelestialBodyFactory.getSun(), body = CelestialBodyFactory.getEarth();
        double c2 = Constants.SPEED_OF_LIGHT * Constants.SPEED_OF_LIGHT;
        Vector3D across = sun.getPosition(date, gcrf).orthogonal().normalize();
        SpacecraftState s = new SpacecraftState(new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 5e3, 5.6e3)), gcrf, date, Constants.EIGEN5C_EARTH_MU));
        var force = new DeSitterRelativity(body, sun);
        Vector3D given = force.acceleration(s, force.getParameters());
        Vector3D[] terms = Stream.of(sun.getInertiallyOrientedFrame(), sun.getIcrfAlignedFrame()).map(f -> {
            var pv = body.getPVCoordinates(date, f);
            return pv.getVelocity().crossProduct(pv.getPosition()).crossProduct(s.getVelocity()).scalarMultiply(-3 * sun.getGM() / (c2 * FastMath.pow(pv.getPosition().getNorm(), 3)));
        }).toArray(Vector3D[]::new);
        java.util.function.Function<Vector3D, String> text = v -> String.format("(%.3e, %.3e, %.3e)", v.getX(), v.getY(), v.getZ());
        System.out.printf("F119 de Sitter's acceleration %s m/s2; computed with the Earth's motion along the axes of the Sun's equator %s, along those of GCRF, as the velocity is, %s: %.1f degrees apart%n",
            text.apply(given), text.apply(terms[0]), text.apply(terms[1]), FastMath.toDegrees(Vector3D.angle(given, terms[1])));

        var ecom = new ECOM2(0, 0, 0, sun, Constants.WGS84_EARTH_EQUATORIAL_RADIUS);
        ecom.getParametersDrivers().get(1).setValue(-1e-7);
        Vector3D behind = sun.getPosition(date, gcrf).normalize().scalarMultiply(-2.656e7);
        double[] sizes = Stream.of(behind, across.scalarMultiply(2.656e7)).mapToDouble(p -> {
            var state = new SpacecraftState(new CartesianOrbit(new PVCoordinates(p, new Vector3D(0, 0, 3.8e3)), gcrf, date, Constants.EIGEN5C_EARTH_MU));
            return ecom.acceleration(state, ecom.getParameters()).getNorm();
        }).toArray();
        System.out.printf("F120 ECOM2 with D0 = -1e-7 m/s2: %.3g m/s2 in the middle of the Earth's shadow, %.3g in sunlight; it has %d event detectors for the shadow%n", sizes[0], sizes[1], ecom.getEventDetectors().count());
    }

    /** Empirical accelerations: a polynomial of the time, and one that follows another. */
    static void empiricalAccelerations() {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var model = new org.orekit.forces.empirical.PolynomialAccelerationModel("a", date, 2);
        double[] p = {0, 0, 1e-12};
        java.util.function.DoubleUnaryOperator given = dt -> model.signedAmplitude(new SpacecraftState(new CartesianOrbit(
            new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 5e3, 5.6e3)), FramesFactory.getGCRF(), date.shiftedBy(dt), Constants.EIGEN5C_EARTH_MU)), p);
        System.out.printf("F122 PolynomialAccelerationModel with the parameters 0, 0 and 1e-12: %.3e m/s2 at the reference date, %.3e after 10 s, where 1e-12 t^2 is 0 and 1.000e-10; after 1 s and 11 s that is 1.000e-12 and 1.210e-10%n",
            given.applyAsDouble(0), given.applyAsDouble(10));
        var spans = new org.orekit.forces.empirical.TimeSpanParametricAcceleration(Vector3D.PLUS_I, true, model);
        spans.addAccelerationModelValidAfter(new org.orekit.forces.empirical.PolynomialAccelerationModel("b", date, 2), date.shiftedBy(3600));
        var drag = new org.orekit.forces.drag.TimeSpanDragForce(null, new org.orekit.forces.drag.IsotropicDragBuilder(1).addDragCoeff(2).build());
        drag.addDragSensitiveValidAfter(new org.orekit.forces.drag.IsotropicDragBuilder(1).addDragCoeff(3).build(), date.shiftedBy(3600));
        System.out.printf("F123 event detectors for a change after an hour: %d in TimeSpanParametricAcceleration, %d in TimeSpanDragForce%n",
            spans.getEventDetectors().count(), drag.getEventDetectors().count());
    }

    /** Solar indices for JB2008 from one table, for dates in several threads and in one. */
    static void sharedSolarIndices() {
        var files = Setup.orekitData().resolve("Space-Environment-Data");
        var utc = TimeScalesFactory.getUTC();
        var table = new org.orekit.models.earth.atmosphere.data.JB2008SpaceEnvironmentData(new org.orekit.data.DataSource(files.resolve("SOLFSMY.TXT").toFile()),
            new org.orekit.data.DataSource(files.resolve("DTCFILE.TXT").toFile()), utc);
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, utc);
        int n = 200000;
        java.util.function.IntToDoubleFunction f10 = i -> table.getF10(start.shiftedBy(3600.0 * (i * 7919L % 4000)));
        double[] one = java.util.stream.IntStream.range(0, n).mapToDouble(f10).toArray(), many = java.util.stream.IntStream.range(0, n).parallel().mapToDouble(f10).toArray();
        double[] off = java.util.stream.IntStream.range(0, n).mapToDouble(i -> Math.abs(many[i] - one[i])).filter(d -> d > 0).toArray();
        System.out.printf("F121 F10 from one JB2008SpaceEnvironmentData: %d of %d values are different in several threads (varies), by up to %.0f sfu%n", off.length, n, java.util.Arrays.stream(off).max().orElse(0));
    }

    static void torqueFree() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        org.orekit.frames.Frame gcrf = FramesFactory.getGCRF();
        var inertia = new org.orekit.attitudes.Inertia(new org.orekit.attitudes.InertiaAxis(1, Vector3D.PLUS_I), new org.orekit.attitudes.InertiaAxis(2, Vector3D.PLUS_J),
            new org.orekit.attitudes.InertiaAxis(3, Vector3D.PLUS_K));
        Vector3D w = new Vector3D(0.1, 0.2, 0.4);
        var law = new org.orekit.attitudes.TorqueFree(new org.orekit.attitudes.Attitude(start, gcrf, Rotation.IDENTITY, w, Vector3D.ZERO), inertia);
        // Euler's equations for these moments
        Vector3D euler = new Vector3D((2 - 3) * w.getY() * w.getZ() / 1, (3 - 1) * w.getZ() * w.getX() / 2, (1 - 2) * w.getX() * w.getY() / 3);
        Vector3D change = new Vector3D(1 / 0.002, law.getAttitude(null, start.shiftedBy(0.001), gcrf).getSpin().subtract(law.getAttitude(null, start.shiftedBy(-0.001), gcrf).getSpin()));
        Vector3D given = law.getAttitude(null, start, gcrf).getRotationAcceleration();
        System.out.println("F124 rotation acceleration of TorqueFree " + given + ", change of its rate per second " + change + ", by Euler's equations " + euler);
        var r = new java.util.SplittableRandom(1);
        for (int axis : new int[] {0, 2}) {
            int n = 2000, failed = 0, nothing = 0;
            java.util.Set<String> messages = new java.util.TreeSet<>();
            for (int k = 0; k < n; k++) {
                double[] m = r.doubles(3, 1, 3).sorted().toArray(), v = new double[3];
                v[axis] = r.nextDouble(0.01, 0.1);
                var body = new org.orekit.attitudes.Inertia(new org.orekit.attitudes.InertiaAxis(m[0], Vector3D.PLUS_I), new org.orekit.attitudes.InertiaAxis(m[1], Vector3D.PLUS_J),
                    new org.orekit.attitudes.InertiaAxis(m[2], Vector3D.PLUS_K));
                try {
                    var turning = new org.orekit.attitudes.TorqueFree(new org.orekit.attitudes.Attitude(start, gcrf, Rotation.IDENTITY, new Vector3D(v), Vector3D.ZERO), body);
                    if (Double.isNaN(turning.getAttitude(null, start.shiftedBy(10), gcrf).getRotation().getQ0())) nothing++;
                } catch (org.hipparchus.exception.MathRuntimeException e) { failed++; messages.add(e.getMessage()); }
            }
            System.out.printf("F125 TorqueFree for a spin exactly around the axis of the %s moment: %d of %d bodies fail, %d more have no attitude after 10 s; %s%n",
                axis == 0 ? "smallest" : "largest", failed, n, nothing, messages.stream().limit(3).toList());
        }
    }

    /** ParameterDrivenDateIntervalDetector after its drivers have moved, and starting values for EpochDerivativesEquations. */
    static void adjustableIntervals() {
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        var orbit = new KeplerianOrbit(7e6, 0.001, 1, 0, 0, 0, PositionAngleType.TRUE, FramesFactory.getGCRF(), date, mu);
        for (double shift : new double[] {0, 1000}) {
            var detector = new ParameterDrivenDateIntervalDetector("burn", date.shiftedBy(600), date.shiftedBy(700));
            detector.getMedianDriver().setSelected(true);
            detector.getMedianDriver().setValue(shift);
            List<Double> met = new ArrayList<>();
            var p = new KeplerianPropagator(orbit);
            p.addEventDetector(detector.withHandler((s, d, up) -> { met.add(s.getDate().durationFrom(date)); return Action.CONTINUE; }));
            p.propagate(date.shiftedBy(5000));
            System.out.println("F223 interval from " + detector.getStartDriver().getDate().durationFrom(date) + " to " + detector.getStopDriver().getDate().durationFrom(date) + " s, events at " + met);
        }
        var detector = new ParameterDrivenDateIntervalDetector("burn", date, date.shiftedBy(10));
        detector.getStartDriver().setSelected(true);
        for (double start : new double[] {20, 0}) {
            detector.getStartDriver().setValue(start);
            System.out.println("F224 start at " + start + " s, stop at " + detector.getStopDriver().getDate().durationFrom(date) + " s: duration " + detector.getDurationDriver().getValue() + " s");
        }
        double[] first = {1, 2, 3, 4, 5, 6};
        double[][] ends = new double[2][];
        for (int k = 0; k < 2; k++) {
            var p = new NumericalPropagator(new DormandPrince853Integrator(0.001, 100, 1e-6, 1e-9));
            p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            p.addForceModel(new org.orekit.forces.gravity.NewtonianAttraction(mu));
            p.getAllForceModels().getFirst().getParametersDrivers().getFirst().setSelected(true);
            var equations = new org.orekit.propagation.numerical.EpochDerivativesEquations("epoch", p);
            double[][] one = new double[6][6], columns = new double[6][1];
            for (int i = 0; i < 6; i++) { one[i][i] = 1; columns[i][0] = k * first[i]; }
            p.setInitialState(equations.setInitialJacobians(new SpacecraftState(orbit), one, columns));
            ends[k] = p.propagate(date.shiftedBy(1)).getAdditionalState("epoch");
        }
        double[] want = new double[6], got = new double[6];
        for (int i = 0; i < 6; i++) {
            got[i] = ends[1][36 + 2 * i];
            want[i] = ends[0][36 + 2 * i];
            for (int j = 0; j < 6; j++) want[i] += ends[0][6 * i + j] * first[j];
        }
        System.out.println("F225 derivatives by mu after 1 s that were 1 to 6 at the start: " + Arrays.toString(got) + ", by the matrix " + Arrays.toString(want) + "; by the date, from 0: "
            + Arrays.toString(java.util.stream.IntStream.range(0, 6).mapToDouble(i -> ends[1][37 + 2 * i]).toArray()));
    }

    /** F226: what matrices change when parameters are selected. */
    static void sharedParameters() {
        var date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        double mu = Constants.EIGEN5C_EARTH_MU;
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(6678000, 0, 0), new Vector3D(0, 5000, 5900)), FramesFactory.getGCRF(), date, mu);
        var sun = CelestialBodyFactory.getSun();
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        double[] derivatives = new double[5];
        // the last two with the mass among the states, as orbit determination has them
        for (int n = 0; n < 5; n++) {
            var hulls = new org.orekit.forces.drag.TimeSpanDragForce(new org.orekit.models.earth.atmosphere.HarrisPriester(sun, earth), new org.orekit.forces.drag.IsotropicDragBuilder(1000).addDragCoeff(2).build());
            hulls.addDragSensitiveValidAfter(new org.orekit.forces.drag.IsotropicDragBuilder(1000).addDragCoeff(2).build(), date.shiftedBy(1e6));
            for (int k = 0; k < 1 + n % 3; k++) hulls.getParametersDrivers().get(k).setSelected(true);
            var p = new NumericalPropagator(new DormandPrince853Integrator(0.001, 100, 1e-6, 1e-9));
            p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            p.addForceModel(new NewtonianAttraction(mu));
            p.addForceModel(hulls);
            p.setInitialState(new SpacecraftState(orbit));
            var harvester = p.setupMatricesComputation("stm", n < 3 ? null : org.hipparchus.linear.MatrixUtils.createRealIdentityMatrix(7), null);
            derivatives[n] = harvester.getStateTransitionMatrix(p.propagate(date.shiftedBy(6000))).getEntry(0, 0);
        }
        System.out.println("F226 derivative of x by x after 6000 s with 1, 2 and 3 parameters of the drag selected: " + derivatives[0] + ", " + derivatives[1] + ", " + derivatives[2] + "; in a 7x7 matrix with 1 and 2: " + derivatives[3] + ", " + derivatives[4]);
    }

    private static <T> String attempt(java.util.concurrent.Callable<T> c) { try { return String.valueOf(c.call()); } catch (Exception e) { return e.toString().replaceFirst("^[a-z.]*", ""); } }

    private static String rinexLine(String contents, String label) { return String.format("%-60s%s%n", contents, label); }

    /** One observation of G01 at the start of 2020. */
    private static String observationFile(double version, char system, String header, String epoch) {
        return rinexLine(String.format(java.util.Locale.US, "%9.2f           OBSERVATION DATA    %c", version, system), "RINEX VERSION / TYPE") + rinexLine(String.format("%-20s%-20s%s", "program", "user", "20200101 000000 UTC"), "PGM / RUN BY / DATE")
            + rinexLine("NAME", "MARKER NAME") + rinexLine("1", "MARKER NUMBER") + rinexLine("GEODETIC", "MARKER TYPE") + rinexLine("user", "OBSERVER / AGENCY") + rinexLine("1", "REC # / TYPE / VERS") + rinexLine("1", "ANT # / TYPE")
            + rinexLine("  1000.0000     1000.0000     1000.0000", "APPROX POSITION XYZ") + rinexLine("        0.0000        0.0000        0.0000", "ANTENNA: DELTA H/E/N") + header
            + rinexLine("  2020     1     1     0     0    0.0000000     GPS", "TIME OF FIRST OBS") + rinexLine("", "END OF HEADER") + epoch;
    }

    private static String written(RinexObservation file) throws IOException {
        StringBuilder out = new StringBuilder();
        try (var writer = new RinexObservationWriter(out, "file")) { writer.writeCompleteFile(file); }
        return out.toString();
    }

    private static String written(RinexNavigation file, double version) throws IOException {
        StringBuilder out = new StringBuilder();
        file.getHeader().setFormatVersion(version);
        try (var writer = new RinexNavigationWriter(out, "file")) { writer.writeCompleteFile(file); }
        return out.toString();
    }

    static void writers() throws IOException {
        for (var test : List.of(Map.entry(2.11, 'G'), Map.entry(2.20, 'M'))) {
            String file = observationFile(test.getKey(), test.getValue(), rinexLine("     1    C1", "# / TYPES OF OBSERV") + rinexLine("    10     1    C1", "OBS SCALE FACTOR"), " 20  1  1  0  0  0.0000000  0  1G01\n 200000000.000\n");
            var read = observations(file);
            System.out.println("F142 an observation file of version " + test.getKey() + ", system " + test.getValue() + ", with a scale factor of 10 has C1 = " + read.getObservationDataSets().getFirst().getObservationData().getFirst().getValue()
                + "; after writing and reading it is " + observations(written(read)).getObservationDataSets().getFirst().getObservationData().getFirst().getValue());
        }
        String late = observationFile(3.04, 'G', rinexLine("G    1 C1C", "SYS / # / OBS TYPES") + rinexLine("     0", "RCV CLOCK OFFS APPL"), "> 2020 01 01 00 00  0.0000000  0  1       0.001000000000\nG01  20000000.000\n");
        StringBuilder dates = new StringBuilder();
        for (int i = 0; i < 4; i++) {
            var read = observations(late);
            dates.append(i == 0 ? "" : ", ").append(read.getObservationDataSets().getFirst().getDate().getComponents(TimeScalesFactory.getGPS()).getTime());
            late = written(read);
        }
        System.out.println("F143 GPS time of an observation at 0h with a receiver clock 1 ms ahead, read, and read again after writing it 1, 2 and 3 times: " + dates);
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss/navigation");
        for (String name : List.of("Example_Galileo_Rinex302.n", "Example_Beidou_Rinex302.n")) {
            String text = written(navigation(Files.readString(folder.resolve(name))), 4.0);
            System.out.println("F144 " + name + " written as version 4 has [" + text.lines().filter(l -> l.startsWith(">")).findFirst().orElse("") + "]; reading it: " + attempt(() -> navigation(text)));
        }
        String navic = Files.readString(folder.resolve("Example_NavIC_Rinex304.n")).replaceFirst("(?m)^     2\\.0{12}D\\+00", "     1.500000000000D+01");
        var satellite = navigation(navic);
        double accuracy = satellite.getNavICLegacyNavigationMessages().get("I02").getFirst().getSvAccuracy();
        String again = written(satellite, 3.04);
        System.out.println("F145 a NavIC satellite with URA index 15, no prediction: accuracy " + accuracy + "; after writing and reading " + navigation(again).getNavICLegacyNavigationMessages().get("I02").getFirst().getSvAccuracy() + " m");
        for (double x : new double[] {-9.99999999999e-9, -9.9999999999999e-9, 1e308})
            System.out.println("F146 FastScientificFormatter(19) of " + x + ": " + attempt(() -> { String s = new org.orekit.utils.formatting.FastScientificFormatter(19).toString(x); return s.length() + " characters " + s; }));
        String klobuchar = navic.replaceFirst("D\\+02 3\\.0[0-9]*D-09", "D+02-9.9999999999999D-09");
        System.out.println("F146 a navigation file with a rate of -9.9999999999999D-09 rad/s, written: " + attempt(() -> written(navigation(klobuchar), 3.04).length() + " characters"));
        String old = written(navigation(Files.readString(folder.resolve("brdc0130.22n"))), 3.04);
        System.out.println("F147 brdc0130.22n written as version 3.04: code of the character for the time in the lines with ionospheric corrections: " + old.lines().filter(l -> l.contains("IONOSPHERIC")).map(l -> "" + (int) l.charAt(53)).toList());
        String undated = observationFile(3.04, 'G', rinexLine("G    1 C1C", "SYS / # / OBS TYPES"), "").replace("20200101 000000 UTC", "1 Jan 2020 0h00    ");
        String shift = observationFile(3.04, 'G', rinexLine("G    1 C1C", "SYS / # / OBS TYPES") + rinexLine("G", "SYS / PHASE SHIFT"), "");
        System.out.println("F148 writing an observation file whose date of the program run was not recognized: " + attempt(() -> written(observations(undated)).length()));
        System.out.println("F148 writing one with a phase shift for no type: " + attempt(() -> written(observations(shift)).length()));
        TimeScale moscow = TimeScalesFactory.getGLONASS();
        AbsoluteDate leap = new AbsoluteDate(2016, 12, 31, 23, 59, 60.5, TimeScalesFactory.getUTC());
        System.out.println("F149 2016-12-31T23:59:60.5 UTC is " + leap.getComponents(moscow) + " in the GLONASS scale; built from that it is " + new AbsoluteDate(leap.getComponents(moscow), moscow).durationFrom(leap) + " s later");
    }

    static void earthModels() throws Exception {
        var layer = new org.orekit.gnss.metric.messages.ssr.subtype.SsrIm201Data();
        layer.setHeightIonosphericLayer(450000);
        layer.setSphericalHarmonicsDegree(2);
        layer.setSphericalHarmonicsOrder(0);
        layer.setCnm(new double[][] {{10}, {0}, {5}});
        layer.setSnm(new double[][] {{0}, {0}, {0}});
        var header = new org.orekit.gnss.metric.messages.ssr.subtype.SsrIm201Header();
        header.setSsrEpoch1s(0);
        var model = new org.orekit.models.earth.ionosphere.SsrVtecIonosphericModel(null, new org.orekit.gnss.metric.messages.ssr.subtype.SsrIm201(201, header, List.of(layer)));
        var pole = new TopocentricFrame(new OneAxisEllipsoid(6378137, 1 / 298.257223563, FramesFactory.getGCRF()), new GeodeticPoint(FastMath.PI / 2, 0, 0), "pole");
        double f = 1575.42e6, content = model.pathDelay(Vector3D.ZERO, new Vector3D(0, 0, 2e7), pole, AbsoluteDate.J2000_EPOCH, f, new double[0]) * f * f / 40.3e16;
        System.out.printf("F150 SSR ionosphere with C00 = 10 and C20 = 5 TECU: %.2f TECU above the pole; with fully normalized functions, as the format has them, %.2f%n", content, 10 + 5 * FastMath.sqrt(5));

        Path atmosphere = Path.of(System.getProperty("orekit.repo"), "src/test/resources/atmosphere");
        String table = Files.readString(atmosphere.resolve("tropospheric-delay.txt")).replaceFirst("(?m)^( 1500 .*) \\|  2\\.0$", "$1");
        DataProvidersManager manager = new DataProvidersManager();
        manager.addProvider((supported, visitor, m) -> {
            try { visitor.loadData(new java.io.ByteArrayInputStream(table.getBytes()), "table"); } catch (Exception e) { throw new IllegalStateException(e); }
            return true;
        });
        var fixed = new FixedTroposphericDelay("table", manager);
        System.out.println("F151 a table of delays without its last value for 1500 m is read; the delay at 1000 m: "
            + attempt(() -> fixed.pathDelay(new org.orekit.utils.TrackingCoordinates(0, 0.5, 1e7), new GeodeticPoint(0, 0, 1000), new double[0], AbsoluteDate.J2000_EPOCH).getDelay()));

        var activity = new MarshallSolarActivityFutureEstimation(new DataSource(atmosphere.resolve("Jan2011F10.txt").toFile()), MarshallSolarActivityFutureEstimation.StrengthLevel.STRONG);
        AbsoluteDate last = activity.getMaxDate().shiftedBy(-40 * 86400);
        String first = attempt(() -> activity.getAverageFlux(last));
        activity.getAverageFlux(last.shiftedBy(-3600));
        System.out.println("F152 mean flux 40 days before the last month: " + first + "; the same again after asking for an hour earlier: " + attempt(() -> activity.getAverageFlux(last)));
    }
    static void relativeMotion() {
        Frame frame = FramesFactory.getGCRF();
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        KeplerianOrbit target = new KeplerianOrbit(1e7, 0, 0.9, 1, 2, 0.5, PositionAngleType.TRUE, frame, date, mu);
        Orbit chaser = new CWNaturalCircumnavigation(target, date, 200, 0).getChaserOrbit();
        Orbit same = new CartesianOrbit(new PVCoordinates(chaser.getPosition(), chaser.getVelocity()), frame, date, mu);
        double revolution = target.getKeplerianPeriod();
        Vector3D there = target.shiftedBy(revolution).getPosition();
        System.out.printf("F153 chaser on a closed way 200 m behind its target; one revolution later, by shiftedBy: %.0f m; from the same position and velocity: %.0f m%n",
            chaser.shiftedBy(revolution).getPosition().distance(there), same.shiftedBy(revolution).getPosition().distance(there));

        for (double[] c : new double[][] {{0.9, 1000}, {0.1, 1000}, {0.01, 1000}, {0, 10}, {0, 0}}) {
            KeplerianOrbit t = new KeplerianOrbit(4.2164e7, 0.001, c[0], 1, 2, 0.5, PositionAngleType.TRUE, frame, date, mu);
            Orbit around = new CoEllipticNaturalCircumnavigation(t, 100, c[1], 0, 0, 1).getChaserOrbit();
            double high = 0;
            for (int i = 0; i < 360; i++) {
                PVCoordinates pv = t.shiftedBy(i * t.getKeplerianPeriod() / 360).getPVCoordinates();
                double x = LOFType.QSW.transformFromInertial(date, pv).transformPosition(around.shiftedBy(i * t.getKeplerianPeriod() / 360).getPosition()).getX();
                high = Double.isNaN(x) ? x : FastMath.max(high, FastMath.abs(x));
            }
            System.out.printf("F154 way around a target with inclination %.2f rad, radial extent 100 m and %.0f m across: radial extent %.0f m%n", c[0], c[1], high);
        }
    }
    /** Optimal control: the Hamiltonian, two costs and the search by shooting. */
    static void optimalControl() {
        Frame frame = FramesFactory.getGCRF();
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        CartesianOrbit orbit = new CartesianOrbit(new KeplerianOrbit(1e7, 0.1, 0.9, 1, 2, 0.5, PositionAngleType.TRUE, frame, date, mu));
        var attraction = new CartesianAdjointKeplerianTerm(mu);

        // the thrust that costs least energy: the Hamiltonian must stay the same along the path
        var energy = new CartesianAdjointDerivativesProvider(new UnboundedCartesianEnergyNeglectingMass("adjoint"), attraction);
        var fieldEnergy = new FieldCartesianAdjointDerivativesProvider<>(new FieldUnboundedCartesianEnergyNeglectingMass<>("adjoint", Binary64Field.getInstance()), attraction);
        double[] adjoint = {1e-6, -2e-6, 1e-6, 1e-3, 2e-3, -1e-3};
        NumericalPropagator p = new NumericalPropagator(new DormandPrince853Integrator(0.001, 100, 1e-9, 1e-12));
        p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
        p.setInitialState(new SpacecraftState(orbit).addAdditionalData("adjoint", adjoint));
        p.addAdditionalDerivativesProvider(energy);
        for (double t : new double[] {0, 1000, 2000}) {
            SpacecraftState s = p.propagate(date.shiftedBy(t));
            FieldSpacecraftState<Binary64> f = new FieldSpacecraftState<>(Binary64Field.getInstance(), s);
            double h = fieldEnergy.evaluateHamiltonian(f).getReal();
            double[] a = s.getAdditionalState("adjoint");
            // the acceleration by the thrust is that of the last three
            double thrust = a[3] * a[3] + a[4] * a[4] + a[5] * a[5];
            System.out.printf("F155 Hamiltonian after %.0f s: %.6e from the provider, %.6e from its Field version%n", t, energy.evaluateHamiltonian(s), h);
            System.out.printf("F156 the latter %.12e, with the acceleration by the thrust times its adjoint variables %.12e%n", h, h + thrust);
        }

        double[] along = {0, 0, 0, 2000, 0, 0, 0};
        System.out.printf("F157 acceleration of 1000 kg by at most 1 N: %.3f m/s2 with CartesianFlightDurationCost, %.3f m/s2 with CartesianFuelCost%n",
            new CartesianFlightDurationCost("adjoint", 0, 1).getThrustAccelerationVector(along, 1000).getNorm(), new CartesianFuelCost("adjoint", 0, 1).getThrustAccelerationVector(along, 1000).getNorm());

        for (double epsilon : new double[] {1, 0.1, 0.001}) for (double size : new double[] {500, 2000}) {
            double[] a = {0, 0, 0, size, 0, 0, 0};
            System.out.printf("F158 thrust of at most 1 N where that of least fuel is %.0f N, with a penalty of weight %.3f: %.4f N logarithmic, %.4f N quadratic%n",
                1000 * new CartesianFuelCost("adjoint", 0, 1).getThrustAccelerationVector(a, 1000).getNorm(), epsilon,
                1000 * new LogarithmicBarrierCartesianFuel("adjoint", 0, 1, epsilon).getThrustAccelerationVector(a, 1000).getNorm(),
                1000 * new QuadraticPenaltyCartesianFuel("adjoint", 0, 1, epsilon).getThrustAccelerationVector(a, 1000).getNorm());
        }

        // a search with a limit of two iterations returns the guess
        var integration = ShootingIntegrationSettingsFactory.getDormandPrince853IntegratorSettings(0.001, 1000, ToleranceProvider.getDefaultToleranceProvider(1e-3));
        var settings = new ShootingPropagationSettings(List.of(new NewtonianAttraction(mu)),
            CartesianAdjointDynamicsProviderFactory.buildUnboundedEnergyProviderNeglectingMass("adjoint", attraction), frame, integration, new FrameAlignedProvider(frame));
        PVCoordinates wanted = orbit.shiftedBy(3000).getPVCoordinates();
        var boundary = new FixedTimeBoundaryOrbits(orbit, new CartesianOrbit(new TimeStampedPVCoordinates(date.shiftedBy(3000), wanted.getPosition().add(new Vector3D(1000, 0, 0)), wanted.getVelocity()), frame, mu));
        for (int most = 1; most < 5; most++) {
            var shot = new NewtonFixedBoundaryCartesianSingleShooting(settings, boundary, new NormBasedCartesianConditionChecker(most, 1e-3, 1e-6)).solve(1000, new double[6]);
            System.out.printf("F159 search with at most %d iterations: %d counted, first adjoint variable %.3e, %.3f m from the target%n", most, shot.getIterationCount(),
                shot.getInitialState().getAdditionalState("adjoint")[0], shot.getTerminalState().getPosition().distance(boundary.getTerminalOrbit().getPosition()));
        }

        // derivatives of the end with respect to the adjoint variables at the start, if the thrust starts or stops on the way:
        // number of the finding, direction, two adjoint variables, and accuracy of the time at which it does
        for (double[] c : new double[][] {{160, 1, -1, 999.99, 1e-6}, {160, -1, -0.02, 990, 1e-6}, {161, 1, -0.02, 990, 1e-6}, {162, 1, 0.02, 1010, 1e-6}, {162, 1, 0.02, 1010, 1e-9}}) {
            var events = new EventDetectionSettings(10, c[4], 100);
            var fuel = new ShootingPropagationSettings(List.of(new NewtonianAttraction(mu)),
                CartesianAdjointDynamicsProviderFactory.buildBoundedFuelCostProvider("adjoint", 0, 10, events, attraction), frame, integration, new FrameAlignedProvider(frame));
            AbsoluteDate end = date.shiftedBy(c[1] * 3000);
            var target = new FixedTimeBoundaryOrbits(orbit, new CartesianOrbit(orbit.shiftedBy(c[1] * 3000).getPVCoordinates(), frame, mu));
            double[] start = {c[1] * c[2], 0, 0, c[3], 0, 0}, derivative = new double[1];
            var shooting = new NewtonFixedBoundaryCartesianSingleShooting(fuel, target, new NormBasedCartesianConditionChecker(2, 1e-3, 1e-6)) {
                @Override protected double[] updateShootingVariables(double[] variables, FieldSpacecraftState<Gradient> state) {
                    derivative[0] = state.getPosition().getX().getGradient()[3];
                    return variables;
                }
            };
            shooting.solve(1000, start);
            double[] x = new double[2];
            // small enough to keep the change of the control after the start
            double step = c[3] == 999.99 ? 1e-3 : 1e-1;
            EventsLogger logger = new EventsLogger();
            for (int k = 0; k < 2; k++) {
                double[] changed = start.clone();
                changed[3] += k == 0 ? step : -step;
                NumericalPropagator q = shooting.buildPropagator(changed, 1000);
                logger.clearLoggedEvents();
                new CartesianFuelCost("adjoint", 0, 10, events).getEventDetectors().forEach(d -> q.addEventDetector(logger.monitorDetector(d)));
                x[k] = q.propagate(end).getPosition().getX();
            }
            System.out.printf("F%.0f %s, control changes after %s s, found to %.0e s: the end moves by %.1f m along x for each unit of the fourth adjoint variable, by %.1f m according to the search%n", c[0],
                c[1] > 0 ? "forward" : "backward", String.join(" and ", logger.getLoggedEvents().stream().map(e -> String.format("%.2f", FastMath.abs(e.getDate().durationFrom(date)))).toList()), c[4], (x[0] - x[1]) / 2 / step, derivative[0]);
        }
    }

    /** Lines of constant azimuth on the ellipsoid. */
    static void loxodromes() {
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getGCRF());
        for (double[] d : new double[][] {{10, 0, 40, 0}, {10, 0, 40, 60}, {0, 0, 60, 90}}) {
            GeodeticPoint from = new GeodeticPoint(Math.toRadians(d[0]), Math.toRadians(d[1]), 0), to = new GeodeticPoint(Math.toRadians(d[2]), Math.toRadians(d[3]), 0);
            LoxodromeArc arc = new LoxodromeArc(from, to, earth);
            double length = 0, step = (to.getLatitude() - from.getLatitude()) / 100000, e2 = earth.getEccentricitySquared();
            for (int i = 0; i < 100000; i++) {
                double s = Math.sin(from.getLatitude() + (i + 0.5) * step);
                length += step * earth.getEquatorialRadius() * (1 - e2) / Math.pow(1 - e2 * s * s, 1.5) / Math.cos(arc.getAzimuth());
            }
            double miss = earth.transform(arc.pointAtDistance(arc.getDistance())).distance(earth.transform(to));
            System.out.printf("F163 line of constant azimuth from (%.0f, %.0f) to (%.0f, %.0f): getDistance %.3f km, integrated %.3f km; the point at getDistance is %.3f m from the end%n",
                d[0], d[1], d[2], d[3], arc.getDistance() / 1000, length / 1000, miss);
        }
        Loxodrome line = new Loxodrome(new GeodeticPoint(0.5, 0, 0), 1, earth, 1000);
        System.out.println("F164 altitudes of the points at 0 m and 1 m of a line at 1000 m that starts from a point at 0 m: " + line.pointAtDistance(0).getAltitude() + " and " + line.pointAtDistance(1).getAltitude());
    }

    /** The rotating frame of two bodies: its velocities, and its static version for dates with derivatives. */
    static void rotatingFrame() {
        CelestialBody earth = CelestialBodyFactory.getEarth(), moon = CelestialBodyFactory.getMoon(), sun = CelestialBodyFactory.getSun(), jupiter = CelestialBodyFactory.getJupiter();
        AbsoluteDate date = new AbsoluteDate(2020, 1, 10, TimeScalesFactory.getTDB());
        for (CelestialBody[] c : new CelestialBody[][] {{earth, moon}, {sun, jupiter}}) {
            Frame inertial = c[0].getInertiallyOrientedFrame(), rotating = new CR3BPRotatingFrame(c[1].getGM() / (c[0].getGM() + c[1].getGM()), c[0], c[1]);
            double h = 10;
            // a point at rest in the inertial frame, as far away as the second body
            Vector3D p = new Vector3D(c[1].getPosition(date, inertial).getNorm(), new Vector3D(0.6, 0.48, 0.64));
            Vector3D velocity = inertial.getTransformTo(rotating, date).transformPVCoordinates(new PVCoordinates(p)).getVelocity();
            Vector3D later = inertial.getStaticTransformTo(rotating, date.shiftedBy(h)).transformPosition(p), earlier = inertial.getStaticTransformTo(rotating, date.shiftedBy(-h)).transformPosition(p);
            Vector3D difference = later.subtract(earlier).scalarMultiply(1 / (2 * h));
            System.out.printf("F165 %s-%s rotating frame: a point at rest in the inertial frame moves with %s m/s, by differences of its positions with %s m/s; apart by %.3f of %.3f m/s%n",
                c[0].getName(), c[1].getName(), velocity, difference, velocity.distance(difference), difference.getNorm());
            Rotation plain = rotating.getTransformProvider().getStaticTransform(date).getRotation();
            Rotation field = rotating.getTransformProvider().getStaticTransform(new FieldAbsoluteDate<>(Binary64Field.getInstance(), date)).getRotation().toRotation();
            System.out.printf("F166 %s-%s rotating frame, static change for a date with derivatives: turned by %.3f degrees from the plain one%n",
                c[0].getName(), c[1].getName(), Math.toDegrees(Rotation.distance(plain, field)));
        }
    }

    /** The axes along the magnetic field, compared with the field itself. */
    static void magneticFrame() throws Exception {
        Frame body = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        DataProvidersManager files = new DataProvidersManager();
        files.addProvider(new DirectoryCrawler(java.nio.file.Path.of(System.getProperty("orekit.repo"), "src/test/resources/earth").toFile()));
        GeoMagneticField field = new LazyLoadedGeoMagneticFields(files).getIGRF(2012.5);
        var earth = ReferenceEllipsoid.getWgs84(body);
        AbsoluteDate date = new AbsoluteDate(2012, 7, 1, TimeScalesFactory.getUTC());
        for (double[] d : new double[][] {{0, 0}, {45, 0}, {-30, 120}, {89, 0}}) {
            GeodeticPoint g = new GeodeticPoint(Math.toRadians(d[0]), Math.toRadians(d[1]), 7e5);
            Vector3D b = field.calculateField(g.getLatitude(), g.getLongitude(), g.getAltitude()).getFieldVector();
            Vector3D along = new Vector3D(b.getX(), g.getNorth(), b.getY(), g.getEast(), b.getZ(), g.getNadir());
            // the frame of the body stands for the inertial one, so that no other change of frame takes part
            Rotation r = new LocalMagneticFieldFrame(body, field, body).rotationFromInertial(date, new PVCoordinates(earth.transform(g), new Vector3D(7000, g.getEast(), 1000, g.getNorth())));
            System.out.printf("F167 at %.0f, %.0f degrees the x axis of LocalMagneticFieldFrame is %.1f degrees away from the magnetic field%n",
                d[0], d[1], Math.toDegrees(Vector3D.angle(r.applyInverseTo(Vector3D.PLUS_I), along)));
        }
    }

    /** Interpolated frames and the rate of the frame along the magnetic field. */
    static void movingFrames() throws Exception {
        AbsoluteDate date = new AbsoluteDate(2012, 7, 1, TimeScalesFactory.getUTC());
        TransformProvider still = new TransformProvider() {
            public Transform getTransform(AbsoluteDate d) { return new Transform(d, Vector3D.PLUS_I); }
            public <T extends org.hipparchus.CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> d) { throw new UnsupportedOperationException(); }
        };
        for (double span : new double[] {4.5 * 3600, 6 * 3600}) {
            var provider = new InterpolatingTransformProvider(still, CartesianDerivativesFilter.USE_P, AngularDerivativesFilter.USE_R, 6, 3600, 10, span, 30 * 86400);
            Thread t = new Thread(() -> provider.getTransform(date));
            t.setDaemon(true);
            t.start();
            t.join(3000);
            System.out.println("F229 6 points an hour apart that may span " + span / 3600 + " hours: the first transform is " + (t.isAlive() ? "not done after 3 s" : "done"));
        }

        var cache = new GenericTimeStampedCache<Transform>(2, 2, 7200, 7200, new TransformGenerator(2, still, 3600));
        AbsoluteDate[] days = {date, date.shiftedBy(86400), date.shiftedBy(2 * 86400)};
        for (int i : new int[] {0, 1, 0, 0, 2}) { cache.getNeighbors(days[i]); Thread.sleep(3); }
        int before = cache.getGenerateCalls();
        cache.getNeighbors(days[0]);
        System.out.println("F231 a cache with two slots, asked for days 1, 2, 1, 1, 3 and then 1 again: " + (cache.getGenerateCalls() - before) + " new computation(s) for day 1, "
            + "though day 2 was not used for longer");

        Frame body = FramesFactory.getITRF(IERSConventions.IERS_2010, true), inertial = FramesFactory.getGCRF();
        DataProvidersManager files = new DataProvidersManager();
        files.addProvider(new DirectoryCrawler(java.nio.file.Path.of(System.getProperty("orekit.repo"), "src/test/resources/earth").toFile()));
        var frame = new LocalMagneticFieldFrame(inertial, new LazyLoadedGeoMagneticFields(files).getIGRF(2012.5), body);
        var orbit = new CircularOrbit(7078137, 0, 0, 1, 0.5, 0.3, PositionAngleType.TRUE, inertial, date, Constants.WGS84_EARTH_MU);
        PVCoordinates pv = orbit.getPVCoordinates();
        double dt = 1;
        Rotation a = frame.rotationFromInertial(date.shiftedBy(-dt), orbit.shiftedBy(-dt).getPVCoordinates()), b = frame.rotationFromInertial(date.shiftedBy(dt), orbit.shiftedBy(dt).getPVCoordinates());
        System.out.printf("F230 rate of LocalMagneticFieldFrame on a circular orbit: %.3e rad/s, without the acceleration of the satellite %.3e rad/s, from rotations 2 s apart %.3e rad/s%n",
            frame.transformFromInertial(date, pv).getRotationRate().getNorm(), frame.transformFromInertial(date, new PVCoordinates(pv.getPosition(), pv.getVelocity())).getRotationRate().getNorm(),
            Rotation.distance(a, b) / (2 * dt));
    }

    /** Motion around the Earth-Moon system without a central body, with the Sun as given. */
    private static NumericalPropagator withoutCenter(Frame frame, org.orekit.forces.ForceModel... forces) {
        double[] absolute = {1e-3, 1e-3, 1e-3, 1e-9, 1e-9, 1e-9, 1e-3};
        var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 1e5, absolute, new double[7]), new FrameAlignedProvider(frame));
        p.setOrbitParamsType(null);
        p.setIgnoreCentralAttraction(true);
        for (var f : forces) p.addForceModel(f);
        return p;
    }

    /** F272 and F273. */
    static void freeMotionWithDetectorsAndForces() throws Exception {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        CelestialBody earth = CelestialBodyFactory.getEarth(), moon = CelestialBodyFactory.getMoon();
        Frame around = moon.getInertiallyOrientedFrame();
        var state = new SpacecraftState(new AbsolutePVCoordinates(around, date, new PVCoordinates(new Vector3D(3e6, 1e5, 2e5), new Vector3D(-50, 1200, 300))));
        var flat = new SpacecraftState(new AbsolutePVCoordinates(around, date, new PVCoordinates(new Vector3D(3e6, 1e5, 0), new Vector3D(-50, 1200, 0))));
        var detectors = new LinkedHashMap<String, EventDetector>();
        detectors.put("an AlignmentDetector for the Earth", new org.orekit.propagation.events.AlignmentDetector(60, 1e-6, earth, 0.5).withHandler(new ContinueOnEvent()));
        detectors.put("an AlignmentDetector for the Moon", new org.orekit.propagation.events.AlignmentDetector(60, 1e-6, moon, 0.5).withHandler(new ContinueOnEvent()));
        detectors.put("a NodeDetector in the plane of the motion", new org.orekit.propagation.events.NodeDetector(around).withHandler(new ContinueOnEvent()));
        for (var detector : detectors.entrySet()) {
            var p = withoutCenter(around, new SingleBodyAbsoluteAttraction(moon));
            p.setInitialState(detector.getKey().startsWith("a Node") ? flat : state);
            p.addEventDetector(detector.getValue());
            Thread run = new Thread(() -> p.propagate(date.shiftedBy(600)));
            run.setDaemon(true);
            run.start();
            run.join(5000);
            System.out.println("F272 600 s around the Moon with " + detector.getKey() + ": " + (run.isAlive() ? "still running after 5 s" : "finished"));
        }

        for (boolean own : new boolean[] {false, true}) for (boolean derivatives : new boolean[] {false, true}) {
            var law = own ? new FrameAlignedProvider(around) : null;
            var push = new org.orekit.forces.empirical.ParametricAcceleration(Vector3D.PLUS_I, law, new org.orekit.forces.empirical.PolynomialAccelerationModel("push", date, 0));
            var p = withoutCenter(around, new SingleBodyAbsoluteAttraction(moon), push);
            p.setInitialState(derivatives ? new EpochDerivativesEquations("derivatives", p).setInitialJacobians(state) : state);
            String said = "works";
            try { p.propagate(date.shiftedBy(600)); }
            catch (org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalStateException e) { said = e.getMessage(); }
            System.out.println("F273 ParametricAcceleration " + (own ? "with an attitude of its own" : "in the attitude of the spacecraft") + ", " + (derivatives ? "with" : "without") + " derivatives: " + said);
        }
    }

    static void geometry() {
        Vector3D x = Vector3D.PLUS_I, y = Vector3D.PLUS_J, z = Vector3D.PLUS_K;
        var trigger = org.orekit.propagation.events.VisibilityTrigger.VISIBLE_ONLY_WHEN_FULLY_IN_FOV;
        double[][] looks = {{0.4, 0.2, 0, 0}, {0.4, 0.2, 0.1, 0}, {0.4, 0.2, 0.1, 1e-9}, {0.2, 0.4, 0, 0.35}, {0.2, 0.4, 1e-9, 0.35}, {0.3, 0.3, 0, 0.1}, {0.3, 0.3, 0.1, 0.1}};
        for (double[] l : looks) {
            Vector3D sight = new Vector3D(l[2], x, l[3], y, 1, z);
            var fov = new org.orekit.geometry.fov.EllipticalFieldOfView(z, x, l[0], l[1], 0);
            // the boundary is searched in steps of its angle
            double nearest = IntStream.range(0, 100000).mapToDouble(i -> { double a = i * 2e-5 * Math.PI; Vector3D b = edge(l[0], l[1], a); return Vector3D.angle(b, sight); }).min().getAsDouble();
            System.out.printf("F237 half apertures %.1f and %.1f, direction (%s, %s, 1): offset %.4f rad, distance from the nearest point of the boundary %.4f rad%n", l[0], l[1], l[2], l[3],
                fov.offsetFromBoundary(sight, 0, trigger), nearest);
        }
        var wgs84 = org.orekit.models.earth.ReferenceEllipsoid.getWgs84(FramesFactory.getGCRF());
        double a = wgs84.getEquatorialRadius(), b = wgs84.getPolarRadius(), gm = wgs84.getGM(), w = wgs84.getSpin(), e = FastMath.sqrt(a * a - b * b), u = e / b, m = w * w * a * a * b / gm;
        // closed formulas of Heiskanen and Moritz, Physical Geodesy, 2-73 and 2-74
        double q0 = 0.5 * ((1 + 3 / (u * u)) * FastMath.atan(u) - 3 / u), q1 = 3 * (1 + 1 / (u * u)) * (1 - FastMath.atan(u) / u) - 1;
        double equator = gm / (a * b) * (1 - m - m * u * q1 / (6 * q0)), pole = gm / (a * a) * (1 + m * u * q1 / (3 * q0));
        System.out.printf("F238 normal gravity of WGS84 on the equator %.6f m/s^2, at a pole %.6f; from the closed formulas %.6f and %.6f%n", wgs84.getNormalGravity(0), wgs84.getNormalGravity(FastMath.PI / 2), equator, pole);
        var factory = new RegionFactory<Sphere2D, S2Point, Circle, SubCircle>();
        for (boolean first : new boolean[] {false, true}) {
            var two = factory.union(square(z, 0.3), square(new Vector3D(1, z, 0.2, x), 0.3));
            if (first) two.getSize();
            String said;
            try { said = String.format("%.4f", factory.getComplement(two).getSize()); } catch (NullPointerException n) { said = "NullPointerException"; }
            System.out.println("F239 area outside two squares that overlap, " + (first ? "after" : "without") + " a call of getSize(): " + said);
        }
        for (double size : new double[] {0.3, 1.5}) {
            String cap;
            try { cap = String.format("radius %.4f rad", ((SphericalPolygonsSet) factory.union(square(z, size), square(new Vector3D(1, z, 0.7 * size, x), size))).getEnclosingCap().getRadius()); }
            catch (NullPointerException n) { cap = "NullPointerException"; }
            System.out.println("F239 smallest cap around two such squares with corners " + size + " rad from their centers: " + cap);
        }
    }
    static void clockWithoutTerms() {
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        var clock = new org.orekit.time.clocks.PolynomialClockModel(date, "clock", new double[0]);
        System.out.println("F243 clock model without terms: bias " + clock.getOffset(date).getBias());
        java.util.concurrent.Callable<?>[] calls = {clock::getValidityStart, () -> clock.toGradient(1, Map.of()).getOffset(new FieldAbsoluteDate<>(field, date)).getBias()};
        String[] names = {"start of its validity", "bias with derivatives"};
        for (int i = 0; i < calls.length; i++) {
            Object result;
            try { result = calls[i].call(); } catch (Exception e) { result = e; }
            System.out.println("F243 " + names[i] + ": " + result);
        }
    }

    /** An SP3 file with a row for each satellite every 15 minutes, but for "satellite number" in {@code lost}. */
    private static org.orekit.files.sp3.SP3 orbits(int from, int to, List<String> satellites, java.util.function.BiPredicate<String, Integer> lost) {
        String time = "2019  2  2 %2d %2d  0.00000000";
        StringBuilder text = new StringBuilder("#dP" + time.formatted(from / 4, from % 4 * 15) + " %7d ORBIT IGS14 FIT  IGS%n".formatted(to - from));
        text.append("## 2038 518400.00000000   900.00000000 58516 0.0000000000000%n".formatted());
        for (int i = 0; i < 5; i++) text.append(i == 0 ? "+  %3d   %s%s%n".formatted(satellites.size(), String.join("", satellites), "  0".repeat(17 - satellites.size())) : "+        " + "  0".repeat(17) + "\n");
        for (int i = 0; i < 5; i++) text.append("++       ").append("  2".repeat(i == 0 ? 17 : 0)).append("  0".repeat(i == 0 ? 0 : 17)).append("\n");
        text.append("%c G  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n%c cc cc ccc ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n");
        text.append("%f  1.2500000  1.025000000  0.00000000000  0.000000000000000\n%f  0.0000000  0.000000000  0.00000000000  0.000000000000000\n");
        text.append("%i    0    0    0    0      0      0      0      0         0\n%i    0    0    0    0      0      0      0      0         0\n");
        text.append("/* made for this test\n".repeat(4));
        for (int i = from; i < to; i++) {
            text.append("*  ").append(time.formatted(i / 4, i % 4 * 15)).append("\n");
            for (String s : satellites) text.append(lost.test(s, i) ? "P%s      0.000000      0.000000      0.000000 999999.999999%n".formatted(s) : String.format(Locale.US, "P%s%14.6f%14.6f%14.6f%14.6f%n", s, 26000.0 - i, 100.0 * i, 7.0, 1.0));
        }
        return new org.orekit.files.sp3.SP3Parser().parse(new org.orekit.data.DataSource("made", () -> new java.io.ByteArrayInputStream((text + "EOF\n").getBytes(java.nio.charset.StandardCharsets.UTF_8))));
    }

    private static String joined(org.orekit.files.sp3.SP3... files) {
        try {
            var all = org.orekit.files.sp3.SP3.splice(List.of(files));
            StringBuilder s = new StringBuilder(all.getHeader().getNumberOfEpochs() + " dates in the header");
            all.getSatellites().forEach((name, e) -> s.append(", ").append(name).append(" (accuracy ").append(all.getHeader().getAccuracy(name)).append(" m):").append(e.getSegments().stream()
                .map(g -> g.getCoordinates().stream().map(c -> c.getDate().toString(org.orekit.time.TimeScalesFactory.getGPS()).substring(11, 16)).toList().toString()).reduce("", (a, b) -> a + " " + b)));
            return s.toString();
        } catch (RuntimeException e) { return e.toString(); }
    }

    static void splicedOrbits() {
        java.util.function.BiPredicate<String, Integer> none = (s, i) -> false;
        var three = List.of("G01", "G02", "G03");
        System.out.println("F244 G02 and G03 missing from the second file: " + joined(orbits(0, 3, three, none), orbits(2, 5, List.of("G01"), none)));
        System.out.println("F245 one date in both files, a gap of G01 in the first one: " + joined(orbits(0, 5, List.of("G01", "G02"), (s, i) -> s.equals("G01") && i == 2), orbits(4, 6, List.of("G01", "G02"), none)));
        System.out.println("F246 one date in both files, G02 without data there in the second one: " + joined(orbits(0, 3, List.of("G01", "G02"), none), orbits(2, 5, List.of("G01", "G02"), (s, i) -> s.equals("G02") && i == 2)));
        System.out.println("F246 two dates in both files: " + joined(orbits(0, 4, List.of("G01"), none), orbits(2, 5, List.of("G01"), none)));
        System.out.println("F247 G02 without any data in the second file: " + joined(orbits(0, 3, List.of("G01", "G02"), none), orbits(2, 5, List.of("G01", "G02"), (s, i) -> s.equals("G02"))));
    }

    /** Reads a message made by hand. */
    private static Object message(String text) {
        var source = new org.orekit.data.DataSource("made", () -> new java.io.ByteArrayInputStream(text.getBytes(java.nio.charset.StandardCharsets.UTF_8)));
        var parsers = new org.orekit.files.ccsds.ndm.ParserBuilder().withMu(Constants.EIGEN5C_EARTH_MU);
        return text.contains("_OEM_") || text.contains("<oem") ? parsers.buildOemParser().parse(source) : text.contains("_OCM_") || text.contains("<ocm") ? parsers.buildOcmParser().parse(source) : parsers.buildAemParser().parse(source);
    }

    static void messageStreams() throws Exception {
        String made = " = 1.0\nCREATION_DATE = 2024-01-01T00:00:00\nORIGINATOR = X\nMETA_START\n", span = "START_TIME = 2024-01-01T00:00:00\nSTOP_TIME = 2024-01-01T01:00:00\n";
        String ocm = "CCSDS_OCM_VERS" + made.replace("1.0", "3.0") + "OBJECT_NAME = SAT\nINTERNATIONAL_DESIGNATOR = 2024-001A\nTIME_SYSTEM = TAI\nEPOCH_TZERO = 2024-01-01T00:00:00\nMETA_STOP\nTRAJ_START\nTRAJ_ID = t1\nCENTER_NAME = EARTH\n"
            + "TRAJ_REF_FRAME = EME2000\nTRAJ_TYPE = CARTPV\n2024-01-01T00:00:00 7000 0 0 0 7.5 0\nTRAJ_STOP\n";
        var oemTemplate = (org.orekit.files.ccsds.ndm.odm.oem.Oem) message("CCSDS_OEM_VERS" + made.replace("1.0", "2.0") + "OBJECT_NAME = SAT\nOBJECT_ID = 2024-001A\nCENTER_NAME = EARTH\nREF_FRAME = EME2000\nTIME_SYSTEM = UTC\n" + span + "META_STOP\n2024-01-01T00:00:00 7000 0 0 0 7.5 0\n");
        var ocmTemplate = (org.orekit.files.ccsds.ndm.odm.ocm.Ocm) message(ocm);
        var builder = new org.orekit.files.ccsds.ndm.WriterBuilder();
        AbsoluteDate date = new AbsoluteDate(2024, 1, 1, TimeScalesFactory.getUTC());
        var state = new SpacecraftState(new CartesianOrbit(new TimeStampedPVCoordinates(date, new Vector3D(7e6, 0, 0), new Vector3D(0, 7500, 0)), FramesFactory.getEME2000(), Constants.EIGEN5C_EARTH_MU));

        var text = new StringBuilder();
        try (var generator = new org.orekit.files.ccsds.utils.generation.XmlGenerator(text, 2, "", 0, false, null);
             var writer = new org.orekit.files.ccsds.ndm.odm.oem.StreamingOemWriter(generator, builder.buildOemWriter(), oemTemplate.getHeader(), oemTemplate.getSegments().getFirst().getMetadata())) {
            var segment = writer.newSegment();
            segment.init(state, date, 1);
            segment.finish(state);
        }
        String oem = text.toString();
        System.out.println("F248 XML by StreamingOemWriter has <segment>: " + oem.contains("<segment>") + ", by OemWriter: "
            + outcome(() -> { var s = new StringBuilder(); builder.buildOemWriter().writeMessage(new org.orekit.files.ccsds.utils.generation.XmlGenerator(s, 2, "", 0, false, null), oemTemplate); return s.toString().contains("<segment>"); }));

        interface Ocm { String write(String template, boolean xml) throws Exception; }
        Ocm streamed = (template, xml) -> {
            var t = (org.orekit.files.ccsds.ndm.odm.ocm.Ocm) message(template);
            var s = new StringBuilder();
            try (org.orekit.files.ccsds.utils.generation.Generator generator = xml ? new org.orekit.files.ccsds.utils.generation.XmlGenerator(s, 2, "", 0, false, null) : new org.orekit.files.ccsds.utils.generation.KvnGenerator(s, 24, "", 0, 0);
                 var writer = new org.orekit.files.ccsds.ndm.odm.ocm.StreamingOcmWriter(generator, builder.buildOcmWriter(), t.getHeader(), t.getMetadata(), t.getData().getTrajectoryBlocks().getFirst().getMetadata())) {
                var block = writer.newBlock();
                block.init(state, date, 1);
                block.handleStep(state);
                block.finish(state);
            }
            return s.toString();
        };
        String xml = streamed.write(ocm, true);
        System.out.println("F249 last lines of an OCM in XML by StreamingOcmWriter: " + xml.lines().skip(xml.lines().count() - 5).map(String::strip).toList() + "; read again: " + outcome(() -> message(xml)));
        String kvn = streamed.write(ocm, false);
        System.out.println("F250 state for " + date.toString(TimeScalesFactory.getTAI()) + " TAI by StreamingOcmWriter: " + kvn.lines().filter(l -> l.startsWith("TIME_SYSTEM") || l.contains(" 7000")).map(l -> l.replaceAll(" +", " ")).toList()
            + "; the same date read again is off by " + outcome(() -> ((org.orekit.files.ccsds.ndm.odm.ocm.Ocm) message(kvn)).getData().getTrajectoryBlocks().getFirst().getTrajectoryStates().getFirst().getDate().durationFrom(date) + " s"));

        var file = new org.orekit.files.general.OrekitEphemerisFile();
        Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        List<SpacecraftState> states = List.of(state, state.shiftedBy(60));
        file.addSatellite("2024-001A").addNewSegment(states.stream().map(s -> new SpacecraftState(new AbsolutePVCoordinates(itrf, s.getPVCoordinates(itrf)))).toList(), CelestialBodyFactory.getEarth(), 2);
        var whole = new StringBuilder();
        String failed = outcome(() -> { new org.orekit.files.ccsds.ndm.odm.ocm.EphemerisOcmWriter(builder.buildOcmWriter(), ocmTemplate.getHeader(), ocmTemplate.getMetadata(), ocmTemplate.getData().getTrajectoryBlocks().getFirst().getMetadata(),
            org.orekit.files.ccsds.utils.FileFormat.KVN, "", 0, 0).write(whole, file); return "written"; });
        System.out.println("F251 EphemerisOcmWriter, states in ITRF, template in EME2000 (" + failed + "): " + whole.toString().lines().filter(l -> l.startsWith("TRAJ_REF_FRAME") || l.startsWith("2024")).map(l -> l.replaceAll(" +", " ")).toList()
            + "; first position " + states.getFirst().getPosition(itrf) + " in ITRF, " + state.getPosition() + " in EME2000; OBJECT_NAME written: " + whole.toString().contains("OBJECT_NAME"));

        String aem = "CCSDS_AEM_VERS" + made.replace("1.0", "2.0") + "OBJECT_NAME = SAT\nOBJECT_ID = 2024-001A\nCENTER_NAME = EARTH\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nTIME_SYSTEM = UTC\n" + span + "ATTITUDE_TYPE = QUATERNION/ANGVEL\nANGVEL_FRAME = SC_BODY_1\nMETA_STOP\nDATA_START\n2024-01-01T00:00:00 0 0 0 1 0 0 0.1\nDATA_STOP\n";
        var aemTemplate = (org.orekit.files.ccsds.ndm.adm.aem.Aem) message(aem);
        System.out.println("F252 AEM with angular velocities by AemWriter: " + outcome(() -> { var s = new StringBuilder(); builder.buildAemWriter().writeMessage(new org.orekit.files.ccsds.utils.generation.KvnGenerator(s, 24, "", 0, 0), aemTemplate); return "written"; })
            + "; by AttitudeWriter: " + outcome(() -> { new org.orekit.files.ccsds.ndm.adm.aem.AttitudeWriter(builder.buildAemWriter(), aemTemplate.getHeader(), aemTemplate.getSegments().getFirst().getMetadata(), org.orekit.files.ccsds.utils.FileFormat.KVN, "", 0, 0).write(new StringBuilder(), aemTemplate); return "written"; }));
        for (String id : List.of("t1", "orbit", "20240101001")) System.out.println("F253 StreamingOcmWriter with TRAJ_ID = " + id + ": " + outcome(() -> { streamed.write(ocm.replace("= t1", "= " + id), false); return "written"; }));
    }

    static void polygonalFootprints() {
        Frame gcrf = FramesFactory.getGCRF();
        var body = org.orekit.models.earth.ReferenceEllipsoid.getWgs84(gcrf);
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        var type = org.orekit.geometry.fov.PolygonalFieldOfView.DefiningConeType.OUTSIDE_CONE_TOUCHING_POLYGON_AT_VERTICES;
        Vector3D x = Vector3D.PLUS_I, y = Vector3D.PLUS_J, z = Vector3D.PLUS_K, position = new Vector3D(3e7, x);
        // all look from the same place towards the center of the Earth, which is in different directions in the axes of the satellite
        for (Vector3D center : List.of(x.negate(), y, new Vector3D(-0.1, x, 1, y), new Vector3D(-1, x, 1, y))) {
            Rotation turn = new Rotation(center, center.orthogonal(), position.negate(), z);
            var toBody = new org.orekit.frames.Transform(date, new org.orekit.frames.Transform(date, turn), new org.orekit.frames.Transform(date, position));
            for (var fov : List.of(new org.orekit.geometry.fov.PolygonalFieldOfView(center, type, center.orthogonal(), 1.0, 4, 0), new org.orekit.geometry.fov.CircularFieldOfView(center, 1.0, 0))) {
                String found;
                try {
                    var loops = fov.getFootprint(toBody, body, 0.02);
                    double[] around = loops.getFirst().stream().map(body::transform).mapToDouble(p -> FastMath.atan2(p.getZ(), p.getY())).sorted().toArray();
                    double gap = IntStream.range(0, around.length).mapToDouble(i -> i == 0 ? around[0] + 2 * FastMath.PI - around[around.length - 1] : around[i] - around[i - 1]).max().orElse(Double.NaN);
                    found = around.length + " points, the largest gap between them around the limb is " + String.format("%.1f", FastMath.toDegrees(gap)) + " degrees";
                } catch (RuntimeException e) { found = e.toString(); }
                System.out.println("F254 " + fov.getClass().getSimpleName() + " around the whole Earth, whose center is towards " + center + ": " + found);
            }
        }
        var identity = new org.orekit.frames.Transform(date, position);
        for (double step : new double[] {0.4, 0.5}) System.out.println("F255 the Earth takes 0.43 rad, footprint for steps of " + step + " rad: "
            + new org.orekit.geometry.fov.PolygonalFieldOfView(x.negate(), type, z, 1.0, 4, 0).getFootprint(identity, body, step).stream().map(l -> l.size() + " points").toList());
        for (double half : new double[] {0.5, FastMath.PI / 2}) {
            String made;
            try { new org.orekit.geometry.fov.DoubleDihedraFieldOfView(z, x, half, y, 0.1, 0); made = "works"; } catch (RuntimeException e) { made = e.toString().lines().findFirst().orElse(""); }
            System.out.println("F256 DoubleDihedraFieldOfView with half apertures of " + half + " and 0.1: " + made);
        }
    }

    static void densityDerivatives() {
        var utc = TimeScalesFactory.getUTC();
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        var sun = CelestialBodyFactory.getSun();
        var activity = new org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData(org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES);
        Map<String, org.orekit.models.earth.atmosphere.Atmosphere> models = new LinkedHashMap<>();
        models.put("Harris-Priester", new org.orekit.models.earth.atmosphere.HarrisPriester(sun, earth));
        models.put("DTM2000", new org.orekit.models.earth.atmosphere.DTM2000(activity, sun, earth, utc));
        models.put("NRLMSISE-00", new org.orekit.models.earth.atmosphere.NRLMSISE00(activity, sun, earth));
        models.put("JB2008", new org.orekit.models.earth.atmosphere.JB2008(new org.orekit.models.earth.atmosphere.data.JB2008SpaceEnvironmentData(
            org.orekit.models.earth.atmosphere.data.JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_SOLFSMY, org.orekit.models.earth.atmosphere.data.JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_DTC), sun, earth, utc));
        models.put("exponential", new org.orekit.models.earth.atmosphere.SimpleExponentialAtmosphere(earth, 0.0004, 42000, 7500));
        AbsoluteDate date = new AbsoluteDate(2015, 4, 10, 3, 0, 0, utc);
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(4);
        Vector3D far = new Vector3D(6778e3, new Vector3D(2.5, 0.4)), axis = new Vector3D(0, 0, 6778e3);
        models.forEach((name, model) -> {
            var moving = new FieldAbsoluteDate<>(field, date).shiftedBy(org.hipparchus.analysis.differentiation.Gradient.variable(4, 3, 0));
            java.util.function.BiFunction<Vector3D, Frame, org.hipparchus.analysis.differentiation.Gradient> rho = (p, frame) -> model.getDensity(moving, new FieldVector3D<>(
                org.hipparchus.analysis.differentiation.Gradient.variable(4, 0, p.getX()), org.hipparchus.analysis.differentiation.Gradient.variable(4, 1, p.getY()),
                org.hipparchus.analysis.differentiation.Gradient.variable(4, 2, p.getZ())), frame);
            java.util.function.BiFunction<Vector3D, Frame, Double> slope = (p, frame) -> (model.getDensity(date.shiftedBy(10), p, frame) - model.getDensity(date.shiftedBy(-10), p, frame)) / 20;
            System.out.printf("F240, F241 %s, change of the density at a fixed position with time (kg/m^3/s): in GCRF %.4e, from differences %.4e; in ITRF %.4e, from differences %.4e%n", name,
                rho.apply(far, gcrf).getPartialDerivative(3), slope.apply(far, gcrf), rho.apply(far, itrf).getPartialDerivative(3), slope.apply(far, itrf));
            var pole = rho.apply(axis, itrf);
            System.out.println("F242 " + name + " on the axis of the Earth: density " + pole.getValue() + ", derivatives by position and date " + Arrays.toString(pole.getGradient()));
        });
    }
    /** A direction whose angles from the foci (or, for circles, from the center) add up to the larger aperture, for half apertures along x and y. */
    static Vector3D edge(double alongX, double alongY, double angle) {
        double large = Math.max(alongX, alongY), small = Math.min(alongX, alongY), focus = FastMath.acos(FastMath.cos(large) / FastMath.cos(small));
        Vector3D axis = alongX >= alongY ? Vector3D.PLUS_I : Vector3D.PLUS_J, to = new Vector3D(Math.cos(angle), Vector3D.PLUS_I, Math.sin(angle), Vector3D.PLUS_J);
        Vector3D f1 = new Vector3D(Math.cos(focus), Vector3D.PLUS_K, Math.sin(focus), axis), f2 = new Vector3D(Math.cos(focus), Vector3D.PLUS_K, -Math.sin(focus), axis);
        double low = 0, high = 1.5;
        for (int i = 0; i < 50; i++) {
            double r = 0.5 * (low + high);
            Vector3D p = new Vector3D(Math.cos(r), Vector3D.PLUS_K, Math.sin(r), to);
            if (Vector3D.angle(p, f1) + Vector3D.angle(p, f2) < 2 * large) low = r; else high = r;
        }
        return new Vector3D(Math.cos(low), Vector3D.PLUS_K, Math.sin(low), to);
    }
    static SphericalPolygonsSet square(Vector3D center, double size) { return new SphericalPolygonsSet(center, center.orthogonal(), size, 4, 1e-10); }

    static void freeMotion() throws Exception {
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        CelestialBody earth = CelestialBodyFactory.getEarth(), moon = CelestialBodyFactory.getMoon(), sun = CelestialBodyFactory.getSun();

        var far = new AbsolutePVCoordinates(gcrf, date, new PVCoordinates(new Vector3D(1.5e8, 2e7, 1e7), new Vector3D(-200, 1500, 300)));
        List<SpacecraftState> patches = new ArrayList<>(List.of(new SpacecraftState(far).withMass(500)));
        var first = withoutCenter(gcrf, new SingleBodyAbsoluteAttraction(earth), new ThirdBodyAttractionEpoch(moon));
        first.setInitialState(patches.getFirst());
        SpacecraftState end = first.propagate(date.shiftedBy(86400));
        patches.add(new SpacecraftState(new AbsolutePVCoordinates(gcrf, end.getDate(), new PVCoordinates(end.getPosition().add(new Vector3D(1000, 0, 0)), end.getVelocity()))).withMass(500));
        var arc = withoutCenter(gcrf, new SingleBodyAbsoluteAttraction(earth), new ThirdBodyAttractionEpoch(moon));
        var shooter = new MultipleShooter(patches, List.of(arc), List.of(new EpochDerivativesEquations("derivatives", arc)), 1e-9, 5);
        System.out.println("F232 masses of the patch points before MultipleShooter.compute(): 500 kg, after it: " + shooter.compute().stream().map(x -> x.getMass() + " kg").toList());

        var low = new AbsolutePVCoordinates(gcrf, date, new PVCoordinates(new Vector3D(7e6, 1e5, 2e5), new Vector3D(100, 5000, 5500)));
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        var lowField = new FieldAbsolutePVCoordinates<>(field, low);
        System.out.printf("F233 Earth-fixed position: %s from AbsolutePVCoordinates, %s from FieldAbsolutePVCoordinates%n", low.getPosition(date, itrf), lowField.getPosition(lowField.getDate(), itrf).toVector3D());

        var one = new SingleBodyAbsoluteAttraction(earth);
        var withParameter = withoutCenter(gcrf, one);
        one.getParametersDrivers().getFirst().setSelected(true);
        withParameter.setInitialState(new SpacecraftState(far));
        withParameter.setupMatricesComputation("stm", null, null);
        try { withParameter.propagate(date.shiftedBy(3600)); System.out.println("F234 derivatives by a parameter without an orbit work"); }
        catch (org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalStateException e) { System.out.println("F234 derivatives by a parameter without an orbit: " + e.getMessage()); }

        for (boolean selected : new boolean[] {false, true}) {
            var attraction = new SingleBodyAbsoluteAttraction(earth);
            var p = withoutCenter(gcrf, attraction, new ThirdBodyAttractionEpoch(moon));
            attraction.getParametersDrivers().getFirst().setSelected(selected);
            var equations = new EpochDerivativesEquations("derivatives", p);
            p.setInitialState(equations.setInitialJacobians(new SpacecraftState(far)));
            double[] d = p.propagate(date.shiftedBy(86400)).getAdditionalState("derivatives");
            System.out.printf("F235 %s parameter selected: the last six numbers, which MultipleShooter takes for the derivatives by the epoch: %s%n", selected ? "one" : "no",
                java.util.Arrays.toString(java.util.Arrays.copyOfRange(d, d.length - 6, d.length)));
        }

        for (var force : List.of(new ThirdBodyAttractionEpoch(moon), new ThirdBodyAttraction(moon), new SingleBodyAbsoluteAttraction(moon))) {
            Vector3D[] ends = new Vector3D[3];
            double[] derivatives = null;
            for (int i = 0; i < 3; i++) {
                AbsoluteDate start = date.shiftedBy(600 * (i - 1));
                var p = withoutCenter(gcrf, new SingleBodyAbsoluteAttraction(earth), force);
                var equations = new EpochDerivativesEquations("derivatives", p);
                p.setInitialState(equations.setInitialJacobians(new SpacecraftState(new AbsolutePVCoordinates(gcrf, start, far.getPVCoordinates()))));
                SpacecraftState last = p.propagate(start.shiftedBy(86400));
                ends[i] = last.getPosition();
                if (i == 1) derivatives = last.getAdditionalState("derivatives");
            }
            System.out.printf("F236 change of the position after a day by the epoch with %s: %s m/s from the equations, %s m/s from differences%n", force.getClass().getSimpleName(),
                new Vector3D(derivatives[36], derivatives[37], derivatives[38]), ends[2].subtract(ends[0]).scalarMultiply(1.0 / 1200));
        }
    }

    private static NumericalPropagator inRotatingFrame(CR3BPSystem system, double tolerance) {
        var p = new NumericalPropagator(new DormandPrince853Integrator(1e-14, 0.1, tolerance, tolerance), new FrameAlignedProvider(system.getRotatingFrame()));
        p.setOrbitParamsType(null);
        p.setIgnoreCentralAttraction(true);
        p.addForceModel(new CR3BPForceModel(system));
        return p;
    }
    private static SpacecraftState inRotatingFrame(CR3BPSystem system, PVCoordinates pv, double time) {
        return new SpacecraftState(new AbsolutePVCoordinates(system.getRotatingFrame(), AbsoluteDate.ARBITRARY_EPOCH.shiftedBy(time), pv));
    }
    /** State with its derivatives after a time, or where it crosses the plane y = 0. */
    private static SpacecraftState follow(CR3BPSystem system, STMEquations stm, PVCoordinates pv, double time, boolean stop) {
        var p = inRotatingFrame(system, 1e-13);
        p.addAdditionalDerivativesProvider(stm);
        if (stop) p.addEventDetector(new PlaneCrossingDetector(new EventDetectionSettings(0.05, 1e-12, 100), (s, d, up) -> Action.STOP, new PlaneCrossingFunction(Vector3D.PLUS_J, system.getRotatingFrame())));
        p.setInitialState(stm.setInitialPhi(inRotatingFrame(system, pv, 0)));
        return p.propagate(AbsoluteDate.ARBITRARY_EPOCH.shiftedBy(time));
    }

    /** Orbits near the Lagrange points of Earth and Moon: systems, first guesses, corrections and manifolds. */
    static void lagrangeOrbits() throws Exception {
        CelestialBody sun = CelestialBodyFactory.getSun(), jupiter = CelestialBodyFactory.getJupiter();
        for (double mu : new double[] {0.0121, 0.022, 0.023, 0.1085}) {
            String result;
            try { result = "L1 at x = " + new CR3BPSystem(sun, jupiter, 1e9, mu).getLPosition(LagrangianPoints.L1).getX(); } catch (MathRuntimeException e) { result = e.getMessage(); }
            System.out.println("F170 system with a mass ratio of " + mu + ": " + result);
        }
        CR3BPSystem system = CR3BPFactory.getEarthMoonCR3BP();
        var series = new RichardsonExpansion(system, LagrangianPoints.L1);

        // the third harmonic of x on a small orbit in the plane is a31 times the third power of the first one
        var small = new LyapunovOrbit(series, 1e6);
        small.applyDifferentialCorrection();
        int n = 64;
        double first = 0, third = 0;
        for (int i = 0; i < n; i++) {
            double x = i == 0 ? small.getInitialPV().getPosition().getX() : follow(system, new STMEquations(system), small.getInitialPV(), small.getOrbitalPeriod() * i / n, false).getPosition().getX();
            first += 2.0 / n * x * Math.cos(2 * Math.PI * i / n);
            third += 2.0 / n * x * Math.cos(6 * Math.PI * i / n);
        }
        var a31 = RichardsonExpansion.class.getDeclaredField("a31");
        a31.setAccessible(true);
        double gamma = system.getGamma(LagrangianPoints.L1);
        System.out.printf("F171 Richardson's coefficient a31 around L1: %.5f in Orekit, %.5f from a small orbit found by integration%n", a31.getDouble(series), third / gamma / Math.pow(-first / gamma, 3));

        for (double width : new double[] {1e6, 1e7, 5e7}) {
            var orbit = new LyapunovOrbit(series, width);
            double guess = orbit.getOrbitalPeriod();
            orbit.applyDifferentialCorrection();
            System.out.printf("F172 Lyapunov orbit around L1, %.0f km: period %.4f by the series, %.4f after the correction%n", width / 1000, guess, orbit.getOrbitalPeriod());
        }
        double quarter = series.getLyapunovOrbitalPeriod(1e6) / 4;
        PVCoordinates later = series.computeLyapunovFirstGuess(1e6, quarter, 0), integrated = follow(system, new STMEquations(system), small.getInitialPV(), small.getOrbitalPeriod() / 4, false).getPVCoordinates();
        System.out.printf("F173 Lyapunov orbit of 1000 km a quarter of a period after the start: y = %.1f km by the series, %.1f km by integration%n",
            later.getPosition().getY() * system.getDdim() / 1000, integrated.getPosition().getY() * system.getDdim() / 1000);

        for (double width : new double[] {1e7, 2e7}) for (int axis = 1; axis >= 0; axis--) {
            PVCoordinates pv = series.computeLyapunovFirstGuess(width, 0, 0);
            StringBuilder history = new StringBuilder();
            for (int i = 0; i < 8; i++) {
                var stm = new STMEquations(system);
                SpacecraftState end = follow(system, stm, pv, series.getLyapunovOrbitalPeriod(width), true);
                RealMatrix phi = stm.getStateTransitionMatrix(end);
                double vx = end.getVelocity().getX(), a = end.getPVCoordinates().getAcceleration().toArray()[axis];
                history.append(String.format(" %.0e", Math.abs(vx)));
                pv = new PVCoordinates(pv.getPosition(), new Vector3D(0, pv.getVelocity().getY() - vx / (phi.getEntry(3, 4) - a * phi.getEntry(1, 4) / end.getVelocity().getY()), 0));
            }
            System.out.printf("F168 Lyapunov orbit of %.0f km, velocity along x at the crossing after each correction with the acceleration along %s:%s%n", width / 1000, axis == 0 ? "x" : "y (Orekit)", history);
        }
        var lost = new LyapunovOrbit(series, 2e7);
        lost.applyDifferentialCorrection();
        System.out.printf("F168 Lyapunov orbit of 20000 km from applyDifferentialCorrection: after one period it is %.0f km away from its start%n",
            follow(system, new STMEquations(system), lost.getInitialPV(), lost.getOrbitalPeriod(), false).getPosition().distance(lost.getInitialPV().getPosition()) * system.getDdim() / 1000);

        for (double height : new double[] {8e6, 3e7}) {
            var halo = new HaloOrbit(new RichardsonExpansion(system, LagrangianPoints.L2), height, LibrationOrbitFamily.NORTHERN);
            halo.applyDifferentialCorrection();
            var stm = new STMEquations(system);
            SpacecraftState end = follow(system, stm, halo.getInitialPV(), halo.getOrbitalPeriod(), false);
            System.out.println("F174 eigenvalues for a halo orbit of " + height / 1000 + " km around L2, of which getManifolds takes the first as unstable and the second as stable: "
                + Arrays.toString(new EigenDecompositionNonSymmetric(stm.getStateTransitionMatrix(end)).getEigenvalues()));
        }
    }

    /** What is missing after 20 iterations of the multiple shooting, for the same orbit in two arcs. */
    static void multipleShooting() {
        CR3BPSystem system = CR3BPFactory.getEarthMoonCR3BP();
        var halo = new HaloOrbit(new RichardsonExpansion(system, LagrangianPoints.L2), 3e7, LibrationOrbitFamily.SOUTHERN);
        halo.applyDifferentialCorrection();
        PVCoordinates start = halo.getInitialPV();
        double x = follow(system, new STMEquations(system), start, halo.getOrbitalPeriod() / 2, false).getPosition().getX();
        record Case(String name, int[][] fixed, boolean wanted, boolean closed) { }
        for (Case c : List.of(new Case("nothing fixed, x of patch 1 wanted", new int[0][], true, false), new Case("y of patch 0 fixed, x of patch 1 wanted", new int[][] {{0, 1}}, true, false),
                new Case("closed, y of patch 0 fixed", new int[][] {{0, 1}}, false, true), new Case("closed, y of patch 2 fixed", new int[][] {{2, 1}}, false, true))) {
            List<SpacecraftState> guess = new ArrayList<>();
            for (int i = 0; i < 3; i++) {
                PVCoordinates pv = i == 0 ? start : follow(system, new STMEquations(system), start, halo.getOrbitalPeriod() * i / 2, false).getPVCoordinates();
                guess.add(inRotatingFrame(system, new PVCoordinates(pv.getPosition(), pv.getVelocity().add(new Vector3D(0, 1e-3 * i, 0))), halo.getOrbitalPeriod() * i / 2));
            }
            List<NumericalPropagator> propagators = List.of(inRotatingFrame(system, 1e-13), inRotatingFrame(system, 1e-13));
            List<STMEquations> stms = List.of(new STMEquations(system), new STMEquations(system));
            for (int i = 0; i < 2; i++) propagators.get(i).addAdditionalDerivativesProvider(stms.get(i));
            var shooter = new CR3BPMultipleShooter(guess, propagators, stms, 1e-11, 20);
            shooter.setClosedOrbitConstraint(c.closed);
            for (int[] f : c.fixed) shooter.setPatchPointComponentFreedom(f[0], f[1], false);
            if (c.wanted) shooter.addConstraint(1, 0, x + 1e-3);
            String result;
            try {
                List<SpacecraftState> s = shooter.compute();
                double missing = c.wanted ? Math.abs(s.get(1).getPosition().getX() - x - 1e-3) : 0;
                for (int i = 0; i < 2; i++) {
                    SpacecraftState end = follow(system, new STMEquations(system), s.get(i).getPVCoordinates(), s.get(i + 1).getDate().durationFrom(s.get(i).getDate()), false);
                    missing = Math.max(missing, Math.max(end.getPosition().distance(s.get(i + 1).getPosition()), end.getVelocity().distance(s.get(i + 1).getVelocity())));
                }
                if (c.closed) missing = Math.max(missing, Math.max(s.get(0).getPosition().distance(s.get(2).getPosition()), s.get(0).getVelocity().distance(s.get(2).getVelocity())));
                result = String.format("%.1e missing after at most 20 iterations", missing);
            } catch (RuntimeException e) { result = e.toString(); }
            System.out.println("F169 multiple shooting with " + c.name + ": " + result);
        }
    }

    /** Derivatives of the motion in the rotating frame by the propagator, by the equations for them, and by differences. */
    static void rotatingPartials() {
        CR3BPSystem system = CR3BPFactory.getEarthMoonCR3BP();
        PVCoordinates start = new HaloOrbit(new RichardsonExpansion(system, LagrangianPoints.L2), 3e7, LibrationOrbitFamily.SOUTHERN).getInitialPV();
        var p = inRotatingFrame(system, 1e-13);
        var harvester = p.setupMatricesComputation("stm", null, null);
        p.setInitialState(inRotatingFrame(system, start, 0));
        RealMatrix byPropagator = harvester.getStateTransitionMatrix(p.propagate(AbsoluteDate.ARBITRARY_EPOCH.shiftedBy(1)));
        var stm = new STMEquations(system);
        RealMatrix byEquations = stm.getStateTransitionMatrix(follow(system, stm, start, 1, false));
        double h = 1e-5;
        double[] x = new double[2];
        for (int i = 0; i < 2; i++) x[i] = follow(system, new STMEquations(system), new PVCoordinates(start.getPosition(), start.getVelocity().add(new Vector3D(0, i == 0 ? -h : h, 0))), 1, false).getPosition().getX();
        System.out.printf("F175 derivative of x after 1 unit of time by vy at the start: %.5f by the matrices of NumericalPropagator, %.5f by STMEquations, %.5f by differences%n",
            byPropagator.getEntry(0, 4), byEquations.getEntry(0, 4), (x[1] - x[0]) / (2 * h));
    }

    /** A polygon with its corners around a center (degrees). */
    private static SphericalPolygonsSet around(double latitude, double longitude, double radius, int n) {
        Vector3D c = new Vector3D(Math.toRadians(longitude), Math.toRadians(latitude)), x = c.orthogonal(), y = c.crossProduct(x);
        double a = Math.toRadians(radius);
        return EllipsoidTessellator.buildSimpleZone(1e-10, IntStream.range(0, n).mapToObj(i -> 2 * Math.PI * i / n).map(t -> new Vector3D(Math.cos(a), c, Math.sin(a) * Math.cos(t), x, Math.sin(a) * Math.sin(t), y))
            .map(v -> new GeodeticPoint(v.getDelta(), v.getAlpha(), 0)).toArray(GeodeticPoint[]::new));
    }

    /** Tiles that change from call to call, corners moved in the wrong direction, and a mesh without end near a pole. */
    static void tiles() {
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        TileAiming north = new ConstantAzimuthAiming(earth, 0);
        var factory = new RegionFactory<Sphere2D, S2Point, Circle, SubCircle>();
        org.hipparchus.geometry.partitioning.Region<Sphere2D, S2Point, Circle, SubCircle> four = around(10, 0, 3, 8);
        for (int k = 1; k < 4; k++) four = factory.union(four, around(10, 30 * k, 3, 8));
        var orders = new TreeMap<String, Integer>();
        for (int k = 0; k < 100; k++) {
            var lists = new EllipsoidTessellator(earth, north, 2).tessellate((SphericalPolygonsSet) four.copySelf(), 3e5, 3e5, 0, 0, false, false);
            orders.merge(lists.stream().map(l -> Math.round(Math.toDegrees(l.get(0).getCenter().getLongitude()) / 30) * 30 + "").collect(Collectors.joining(" ")), 1, Integer::sum);
        }
        System.out.println("F176 zones around 0, 30, 60 and 90 degrees of longitude, orders of the lists of tiles in 100 equal calls: " + orders.size() + " different ones, among them " + orders.keySet().stream().limit(4).toList());
        // three parts whose meshes merge
        org.hipparchus.geometry.partitioning.Region<Sphere2D, S2Point, Circle, SubCircle> near = around(10, 0, 1.2, 5);
        for (double angle : new double[] {34.5, 36}) near = factory.union(near, around(10 + 3.65 * Math.cos(angle), 3.65 * Math.sin(angle), 1.2, 4));
        Map<String, List<GeodeticPoint>> results = new TreeMap<>();
        Map<String, Integer> counts = new TreeMap<>();
        for (int k = 0; k < 200; k++) {
            List<GeodeticPoint> centers = new EllipsoidTessellator(earth, north, 2).tessellate((SphericalPolygonsSet) near.copySelf(), 2.4e5, 2.4e5, 0, 0, false, false).stream().flatMap(List::stream).map(Tile::getCenter)
                .sorted(Comparator.comparingDouble(GeodeticPoint::getLatitude).thenComparingDouble(GeodeticPoint::getLongitude)).toList();
            String key = centers.stream().map(g -> g.getLatitude() + " " + g.getLongitude()).toList().toString();
            results.putIfAbsent(key, centers);
            counts.merge(key, 1, Integer::sum);
        }
        var all = new ArrayList<>(results.values());
        double apart = 0;
        for (GeodeticPoint g : all.get(0)) apart = Math.max(apart, all.get(all.size() - 1).stream().mapToDouble(o -> Vector3D.distance(earth.transform(g), earth.transform(o))).min().orElseThrow());
        System.out.printf("F176 one zone of three parts close to each other, tiles of 240 km, 200 equal calls, sorted: %d different results, seen %s times, with %s tiles; a tile of one is up to %.4g m from the nearest one of another%n",
            all.size(), counts.values(), all.stream().map(List::size).toList(), apart);

        // the same mesh with and without overlap
        SphericalPolygonsSet zone = around(60, 0, 8, 12);
        List<Tile> plain = new EllipsoidTessellator(earth, north, 1).tessellate(zone, 4e5, 4e5, 0, 0, false, false).get(0), wider = new EllipsoidTessellator(earth, north, 1).tessellate(zone, 5e5, 5e5, 1e5, 1e5, false, false).get(0);
        double[] worst = new double[4];
        for (Tile p : plain) for (Tile t : wider) for (int k = 0; k < 4; k++) {
            if (Vector3D.distance(earth.transform(p.getCenter()), earth.transform(t.getCenter())) > 5e4) continue;
            GeodeticPoint corner = p.getVertices()[k];
            Vector3D moved = earth.transform(t.getVertices()[k]).subtract(earth.transform(corner));
            worst[k] = Math.max(worst[k], Math.hypot(moved.dotProduct(corner.getNorth()) - (k == 0 || k == 3 ? -5e4 : 5e4), moved.dotProduct(corner.getEast()) - (k < 2 ? 5e4 : -5e4)));
        }
        System.out.printf("F177 tiles towards north around 60 degrees of latitude with 100 km of overlap, corners not 50 km further along and across: off by up to %.0f, %.0f, %.0f and %.0f m%n", worst[0], worst[1], worst[2], worst[3]);

        StringBuilder text = new StringBuilder();
        for (double latitude : new double[] {40, 60, 65, 68}) {
            int[] nodes = {0};
            TileAiming counted = new TileAiming() {
                @Override public List<GeodeticPoint> getSingularPoints() { return north.getSingularPoints(); }
                @Override public Vector3D alongTileDirection(Vector3D point, GeodeticPoint g) { if (++nodes[0] == 1_000_000) throw new UnsupportedOperationException(); return north.alongTileDirection(point, g); }
            };
            try {
                new EllipsoidTessellator(earth, counted, 1).tessellate(around(latitude, 0, 20, 12), 1e6, 1e6, 0, 0, false, false);
                text.append(", " + nodes[0] + " at " + latitude);
            } catch (UnsupportedOperationException e) { text.append(", stopped after 1000000 at " + latitude); }
        }
        System.out.println("F178 nodes for tiles of 1000 km towards north on a zone of 20 degrees around it by latitude of its center" + text);
    }

    /** Two detectors of the same event that both let the propagation start again. */
    static void sameEventTwice() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        var orbit = new KeplerianOrbit(1.4e7, 0.1, 1, 2, 3, FastMath.toRadians(220), PositionAngleType.TRUE, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        for (int detectors = 1; detectors <= 2; detectors++) {
            var p = new KeplerianPropagator(orbit);
            int[] events = {0};
            AbsoluteDate[] at = new AbsoluteDate[2];
            for (int i = 0; i < detectors; i++) p.addEventDetector(new ApsideDetector(orbit).withMaxCheck(300).withThreshold(1e-6).withHandler((s, d, increasing) -> {
                if (events[0]++ == 0) at[0] = s.getDate();
                at[1] = s.getDate();
                return events[0] == 100_000 ? Action.STOP : Action.RESET_DERIVATIVES;
            }));
            double end = p.propagate(start.shiftedBy(orbit.getKeplerianPeriod())).getDate().durationFrom(start);
            System.out.println("F351 one period of " + orbit.getKeplerianPeriod() + " s with " + detectors + " apside detector(s) that reset the derivatives: " + events[0] + " events within " + at[1].durationFrom(at[0]) + " s, "
                + (events[0] == 100_000 ? "stopped then, " : "") + "ends after " + end + " s");
        }
    }

    /** Tiles along the track of eccentric orbits. */
    static void trackOfEccentricOrbit() {
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        for (double e : new double[] {0.3, 0.55}) {
            int failed = 0;
            String error = "";
            for (int anomaly = 0; anomaly < 360; anomaly++) try {
                new AlongTrackAiming(earth, new KeplerianOrbit(2e7, e, FastMath.toRadians(60), FastMath.toRadians(160), 0, FastMath.toRadians(anomaly), PositionAngleType.TRUE, FramesFactory.getGCRF(),
                    AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU), true);
            } catch (NullPointerException x) { failed++; error = ", " + x.getClass().getSimpleName() + " in " + x.getStackTrace()[0].getMethodName(); }
            System.out.println("F352 AlongTrackAiming for an eccentricity of " + e + ": fails for " + failed + " of 360 places of the satellite" + error);
        }
    }

    /** The ephemeris of a propagation that ends at once. */
    static void ephemerisWithoutLength() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        var orbit = new CartesianOrbit(new KeplerianOrbit(1.4e7, 0.1, 1, 2, 3, 1, PositionAngleType.TRUE, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        for (double length : new double[] {1e-9, 0}) {
            var p = new NumericalPropagator(new org.hipparchus.ode.nonstiff.DormandPrince853Integrator(0.001, 1000, 1e-3, 1e-9));
            p.setInitialState(new SpacecraftState(orbit));
            var generator = p.getEphemerisGenerator();
            var end = p.propagate(start.shiftedBy(length));
            System.out.println("F353 ephemeris of a propagation over " + length + " s, which ends after " + end.getDate().durationFrom(start) + " s: "
                + outcome(() -> "from " + generator.getGeneratedEphemeris().getMinDate()));
        }
        var mean = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(43200), PropagationType.MEAN);
        mean.setInitialState(new SpacecraftState(orbit), PropagationType.MEAN);
        for (org.orekit.propagation.Propagator p : List.of(mean, new KeplerianPropagator(orbit))) {
            var generator = p.getEphemerisGenerator();
            p.propagate(start);
            System.out.println("F353 ephemeris of a " + p.getClass().getSimpleName() + " after a propagation over 0 s: " + outcome(() -> "from " + generator.getGeneratedEphemeris().getMinDate() + " to " + generator.getGeneratedEphemeris().getMaxDate()));
        }
    }

    /** Sunlight on a satellite that is nowhere. */
    static void sunlightNowhere() {
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        var light = new SolarRadiationPressure(CelestialBodyFactory.getSun(), earth, new IsotropicRadiationSingleCoefficient(1, 1));
        for (double x : new double[] {7e6, 1e100, Double.NaN}) {
            var state = new SpacecraftState(new CartesianOrbit(new PVCoordinates(new Vector3D(x, 1000, 1000), new Vector3D(0, 7000, 100)), FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU));
            System.out.println("F354 sunlight at x = " + x + ": " + outcome(() -> light.acceleration(state, light.getParameters())));
        }
    }

    /** Mean elements propagated over no time, and over almost none. */
    static void meanElementsOverNoTime() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        var orbit = new EquinoctialOrbit(new KeplerianOrbit(7.2e6, 0.01, 1, 2, 3, 1, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        for (var given : PropagationType.values()) for (var wanted : PropagationType.values()) for (double length : new double[] {1e-3, 0}) {
            var p = new org.orekit.propagation.semianalytical.dsst.DSSTPropagator(new DormandPrince853Integrator(1e-6, 86400, 1, 1e-9), wanted);
            p.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTZonal(GravityFieldFactory.getUnnormalizedProvider(2, 0)));
            p.setInitialState(new SpacecraftState(orbit), given);
            System.out.println("F355 DSST from " + given + " to " + wanted + " over " + length + " s changes the semi-major axis by " + (p.propagate(start.shiftedBy(length)).getOrbit().getA() - orbit.getA()) + " m");
        }
    }

    /** State transition matrices of propagations over no time, and over almost none. */
    static void matricesOverNoTime() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        var elements = new KeplerianOrbit(7.2e6, 0.01, 1, 2, 3, 1, PositionAngleType.TRUE, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        for (Orbit orbit : new Orbit[] {elements, new CartesianOrbit(elements)}) for (double length : new double[] {1e-3, 0}) {
            var p = new NumericalPropagator(new DormandPrince853Integrator(1e-6, 1000, 1e-3, 1e-9));
            p.setOrbitParamsType(OrbitParamsType.KEPLERIAN);
            p.setInitialState(new SpacecraftState(orbit));
            MatricesHarvester harvester = p.setupMatricesComputation("stm", null, null);
            var matrix = harvester.getStateTransitionMatrix(p.propagate(start.shiftedBy(length)));
            System.out.println("F356 " + orbit.getType() + " orbit propagated in Keplerian elements over " + length + " s: derivative of a by a " + matrix.getEntry(0, 0) + ", of e by e " + matrix.getEntry(1, 1));
        }
    }

    /** Almanacs of GLONASS for which the semi-major axis is never found. */
    static void longGlonassOrbits() throws InterruptedException {
        for (double e : new double[] {0.01, 0.9, 0.95, 0.96, 1}) {
            String[] result = {"still running after 3 s"};
            Thread run = new Thread(() -> {
                try {
                    var almanac = new GLONASSAlmanac(1, 0, 1, 1, 2024, 20000, 1, 0, 0, e, 0, 0, 0, 0, 0);
                    result[0] = "a = " + new GLONASSAnalyticalPropagatorBuilder(almanac).build().getInitialState().getOrbit().getA() + " m";
                } catch (RuntimeException x) { result[0] = x.toString(); }
            });
            run.setDaemon(true);
            run.start();
            run.join(3000);
            System.out.println("F357 GLONASS almanac with an eccentricity of " + e + ": " + result[0]);
        }
    }

    /** A last step that goes back by a rounding error, after which the ephemeris takes its short-period terms for the whole step before. */
    static void stepsBack() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC()).shiftedBy(0.123456789);
        var orbit = new EquinoctialOrbit(new KeplerianOrbit(8e6, 0.05, 1, 0.5, 1.5, 0.3, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(orbit, OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
        var r = new SplittableRandom(1);
        int shown = 0;
        for (int k = 0; shown < 2 && k < 3000; k++) {
            var p = new org.orekit.propagation.semianalytical.dsst.DSSTPropagator(new DormandPrince853Integrator(100 / 3.0, 432000, tolerances[0], tolerances[1]), PropagationType.OSCULATING);
            p.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTZonal(GravityFieldFactory.getUnnormalizedProvider(2, 0)));
            p.setInitialState(new SpacecraftState(orbit), PropagationType.MEAN);
            var middle = new ArrayList<SpacecraftState>();
            double[] length = {0};
            p.setStepHandler(step -> {
                length[0] = step.getCurrentState().durationFrom(step.getPreviousState());
                middle.add(step.getInterpolatedState(step.getPreviousState().getDate().shiftedBy(length[0] / 2)));
            });
            var generator = p.getEphemerisGenerator();
            p.propagate(start.shiftedBy(200000 * r.nextDouble()));
            boolean back = length[0] < 0;
            if (!back && k > 0) continue;
            if (back) shown++;
            // the middle of the last step that is not tiny
            SpacecraftState there = middle.get(middle.size() - (back ? 2 : 1));
            System.out.println("F358 propagation " + k + ", last step of " + length[0] + " s: in the middle of the " + (back ? "one before" : "last one") + ", the ephemeris is " +
                Vector3D.distance(there.getPosition(), generator.getGeneratedEphemeris().propagate(there.getDate()).getPosition()) + " m from the step interpolator");
        }
        // the terms of the Moon are larger; forwards and backwards
        AbsoluteDate j2000 = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        shown = 0;
        for (int k = 0; k < 4000 && shown < 3; k++) {
            double days = (k % 2 == 0 ? 1 : -1) * (2 + 0.001 * k), first = 100 + Math.PI * k / 100;
            var p = new DSSTPropagator(new DormandPrince853Integrator(first, 5 * 86400, new double[] {10, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-3}, new double[7]), PropagationType.OSCULATING);
            p.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTThirdBody(CelestialBodyFactory.getMoon(), mu));
            p.setInitialState(new SpacecraftState(new EquinoctialOrbit(4.2164e7, 1e-3, 0, 1e-3, 0, 1, PositionAngleType.MEAN, FramesFactory.getGCRF(), j2000, mu)), PropagationType.MEAN);
            // from there to the end of each step, and the state in the middle
            List<double[]> steps = new ArrayList<>();
            List<SpacecraftState> middles = new ArrayList<>();
            p.getMultiplexer().add((org.orekit.propagation.sampling.OrekitStepHandler) (step -> {
                double from = step.getPreviousState().getDate().durationFrom(j2000), to = step.getCurrentState().getDate().durationFrom(j2000);
                steps.add(new double[] {from, to});
                middles.add(step.getInterpolatedState(j2000.shiftedBy((from + to) / 2)));
            }));
            var generator = p.getEphemerisGenerator();
            p.propagate(j2000.shiftedBy(days * 86400));
            double[] end = steps.getLast();
            if (steps.size() < 2 || end[0] == end[1] || end[1] > end[0] == days > 0) continue;
            var on = middles.get(steps.size() - 2);
            System.out.printf("F358 geostationary satellite and Moon in DSST, osculating, %.3f days, last step of %.2g s after one of %.3g days: in the middle of that one the ephemeris is %.3g m from where the propagator was%n", days, end[1] - end[0],
                (steps.get(steps.size() - 2)[1] - steps.get(steps.size() - 2)[0]) / 86400, generator.getGeneratedEphemeris().propagate(on.getDate()).getPosition().distance(on.getPosition()));
            shown++;
        }
    }

    /** Regions that reach over more than half of the Earth. */
    static void wideRegions() {
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        var factory = new RegionFactory<Sphere2D, S2Point, Circle, SubCircle>();
        for (int longitude = 60; longitude <= 180; longitude += 30) {
            var both = (SphericalPolygonsSet) factory.union(around(10, 0, 40, 5), around(-30, longitude, 30, 5));
            String result = both.getSize() + " sr";
            try { new GeographicZoneDetector(earth, both, 0); result += ", detector made"; } catch (NullPointerException e) { result += ", " + e.getClass().getSimpleName() + " in " + e.getStackTrace()[0].getMethodName(); }
            System.out.println("F228 pentagons of 40 deg around (10, 0) and of 30 deg around (-30, " + longitude + "): " + result);
        }
        int[] failed = new int[2], all = new int[2];
        for (int n = 4; n <= 6; n++) for (int one = 10; one <= 50; one += 10) for (int two = 10; two <= one; two += 10) for (int latitude = -60; latitude <= 60; latitude += 30) for (int longitude = 5; longitude <= 180; longitude += 25) {
            var both = (SphericalPolygonsSet) factory.union(around(10, 0, one, n), around(latitude, longitude, two, n));
            double apart = Math.toDegrees(Vector3D.angle(new Vector3D(0, Math.toRadians(10)), new Vector3D(Math.toRadians(longitude), Math.toRadians(latitude))));
            int wide = apart + one + two > 180 ? 1 : 0;
            all[wide]++;
            try { new GeographicZoneDetector(earth, both, 0); } catch (NullPointerException e) { failed[wide]++; }
        }
        System.out.println("F228 " + failed[1] + " of " + all[1] + " pairs that reach over more than 180 deg fail, and " + failed[0] + " of " + all[0] + " others");
    }

    /** F179 to F182: covariances along a trajectory and between dates. */
    static void covariancesBetweenDates() {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        KeplerianOrbit first = new KeplerianOrbit(7.2e6, 0.01, 1, 0.5, 1.5, 0.3, PositionAngleType.TRUE, gcrf, date, Constants.EIGEN5C_EARTH_MU);
        KeplerianOrbit next = first.shiftedBy(60.0);
        // 100 m in position, 0.1 m/s in velocity
        RealMatrix m = MatrixUtils.createRealDiagonalMatrix(new double[] {1e4, 1e4, 1e4, 1e-2, 1e-2, 1e-2});
        StateCovariance cartesian = new StateCovariance(m, date, gcrf, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
        StateCovariance elements = cartesian.changeCovarianceType(first, OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE);
        try {
            mapped(new CartesianOrbit(first), new CartesianOrbit(next), elements);
        } catch (RuntimeException e) { System.out.println("F179 LinearKeplerianCovarianceHandler, covariance of Keplerian elements, Cartesian orbits: " + e); }
        for (Orbit to : List.of(next, new CartesianOrbit(next), new EquinoctialOrbit(next)))
            System.out.printf("F180 LinearKeplerianCovarianceHandler from a Keplerian orbit to a %s one: sigma of x %.6g m%n", to.getType(), Math.sqrt(mapped(first, to, cartesian).getMatrix().getEntry(0, 0)));
        for (int k = 1; k <= 5; k++)
            System.out.printf("F181 SmoothStepFactory.getGeneralOrder(%d): %s at 0.5, %s at 1%n", k, SmoothStepFactory.getGeneralOrder(k).value(0.5), SmoothStepFactory.getGeneralOrder(k).value(1));
        List<TimeStampedPair<Orbit, StateCovariance>> samples = new ArrayList<>();
        for (int i = 0; i < 10; i++) samples.add(new TimeStampedPair<>(first.shiftedBy(60.0 * i), new StateCovariance(m, date.shiftedBy(60.0 * i), gcrf, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE)));
        for (int points = 2; points <= 4; points++) try {
            var found = new StateCovarianceKeplerianHermiteInterpolator(points, new OrbitHermiteInterpolator(2, gcrf), gcrf, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE).interpolate(date.shiftedBy(200), samples);
            System.out.printf("F182 10 covariances, %d points for covariances and 2 for orbits: sigma of x %.6g m%n", points, Math.sqrt(found.getSecond().getMatrix().getEntry(0, 0)));
        } catch (RuntimeException e) { System.out.println("F182 10 covariances, " + points + " points for covariances and 2 for orbits: " + e.getMessage()); }
    }

    /** F442 to F445: covariances along propagated orbits, and in frames that turn or that differ. */
    static void covariancesInOtherFrames() {
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame turned = new Frame(gcrf, new Transform(date, new Rotation(Vector3D.PLUS_K, Math.PI / 2, RotationConvention.FRAME_TRANSFORM)), "turned by 90 deg", true);
        KeplerianOrbit orbit = new KeplerianOrbit(7.2e6, 0.01, 1, 0.5, 1.5, 0.3, PositionAngleType.TRUE, gcrf, date, Constants.EIGEN5C_EARTH_MU);
        // 100 m in x, 1 m in y and z, 0.1 mm/s in velocity
        RealMatrix m = MatrixUtils.createRealDiagonalMatrix(new double[] {1e4, 1, 1, 1e-8, 1e-8, 1e-8});
        java.util.function.Function<StateCovariance, String> shown = c -> String.format("%.4g, %.4g and %.4g m in %s, %s", Math.sqrt(c.getMatrix().getEntry(0, 0)), Math.sqrt(c.getMatrix().getEntry(1, 1)),
            Math.sqrt(c.getMatrix().getEntry(2, 2)), c.getFrame(), c.getOrbitParamsType());
        for (double late : new double[] {0, 60}) {
            var propagator = new KeplerianPropagator(orbit);
            var provider = new StateCovarianceMatrixProvider("covariance", "stm", propagator.setupMatricesComputation("stm", null, null),
                new StateCovariance(m, date.shiftedBy(late), gcrf, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE));
            propagator.addAdditionalDataProvider(provider);
            String result;
            try { result = shown.apply(provider.getStateCovariance(propagator.propagate(date.shiftedBy(120)))); } catch (RuntimeException e) { result = e.getClass().getSimpleName(); }
            System.out.printf("F442 reference covariance %.0f s after the start of the propagation, 120 s after it: %s%n", late, result);
        }

        var propagator = new KeplerianPropagator(orbit);
        var reference = new StateCovariance(m, date, turned, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
        var provider = new StateCovarianceMatrixProvider("covariance", "stm", propagator.setupMatricesComputation("stm", null, null), reference);
        propagator.addAdditionalDataProvider(provider);
        System.out.println("F443 deviations of the reference: " + shown.apply(reference) + "; from getStateCovariance at the same date: " + shown.apply(provider.getStateCovariance(propagator.propagate(date))));

        List<TimeStampedPair<Orbit, StateCovariance>> samples = new ArrayList<>();
        for (int i = 0; i < 2; i++) samples.add(new TimeStampedPair<>(orbit.shiftedBy(60.0 * i), new StateCovariance(m, date.shiftedBy(60.0 * i), gcrf, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE)));
        for (Frame out : List.of(gcrf, itrf)) {
            var found = new StateCovarianceBlender(SmoothStepFactory.getQuadratic(), new OrbitHermiteInterpolator(2, gcrf), out, OrbitParamsType.KEPLERIAN, PositionAngleType.MEAN).interpolate(date.shiftedBy(30), samples).getSecond();
            System.out.println("F444 StateCovarianceBlender asked for Keplerian elements in " + out + " gives " + found.getOrbitParamsType() + " in " + found.getFrame());
        }

        CartesianOrbit here = new CartesianOrbit(orbit), later = here.shiftedBy(1e-3);
        for (Orbit to : List.of(later, later.inFrame(turned))) {
            var found = mapped(here, to, new StateCovariance(m, date, gcrf, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE));
            System.out.println("F445 LinearKeplerianCovarianceHandler, 100, 1 and 1 m in GCRF and the next orbit 1 ms later in " + to.getFrame() + ": " + shown.apply(found));
        }
    }

    /** F183 and F184: ephemerides. */
    static void storedOrbits() throws Exception {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC()), end = date.shiftedBy(600);
        CartesianOrbit orbit = new CartesianOrbit(new KeplerianOrbit(7.2e6, 0.01, 1, 0.5, 1.5, 0.3, PositionAngleType.TRUE, gcrf, date, Constants.EIGEN5C_EARTH_MU));
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(orbit, OrbitParamsType.CARTESIAN);
        for (AbsoluteDate at : List.of(end.shiftedBy(-300), end)) {
            var p = new org.orekit.propagation.numerical.NumericalPropagator(new DormandPrince853Integrator(0.001, 300, tol[0], tol[1]));
            p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            p.setInitialState(new SpacecraftState(orbit));
            p.addEventDetector(new ImpulseManeuver(new DateDetector(at), new Vector3D(1, 0, 0), 300));
            var generator = p.getEphemerisGenerator();
            p.propagate(end);
            BoundedPropagator ephemeris = generator.getGeneratedEphemeris();
            for (double late : new double[] {-0.5, 0, 0.5}) {
                Thread run = Thread.ofPlatform().daemon().start(() -> ephemeris.propagate(end.shiftedBy(late)));
                run.join(5000);
                System.out.printf("F183 impulse %.0f s before the end, ephemeris asked %.1f s after the end: %s%n", end.durationFrom(at), late, run.isAlive() ? "no answer within 5 s" : "answers");
            }
        }
        // a last step that has a length, but is not longer than the rounding of its time
        AbsoluteDate late = date.shiftedBy(1000);
        for (double before : new double[] {1e-13, 1e-9}) {
            var n = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 300, 1e-3, 1e-9));
            n.setInitialState(new SpacecraftState(orbit));
            n.addEventDetector(new DateDetector(late.shiftedBy(-before)).withThreshold(1e-14).withHandler(new org.orekit.propagation.events.handlers.ResetDerivativesOnEvent()));
            var generator = n.getEphemerisGenerator();
            n.propagate(late);
            var ephemeris = generator.getGeneratedEphemeris();
            int[] steps = {0};
            ephemeris.getMultiplexer().add(i -> { if (++steps[0] == 100_000) throw new IllegalStateException(); });
            String what;
            try { what = "ends after " + ephemeris.propagate(late.shiftedBy(0.5)).getDate().durationFrom(date) + " s"; } catch (IllegalStateException e) { what = "has not ended after 100,000 steps"; }
            System.out.println("F183 an ephemeris with a last step of " + before + " s, asked 0.5 s after its end, " + what);
            var last = generator.getGeneratedEphemeris();
            int[] told = {0};
            last.addEventDetector(new DateDetector(late).withHandler((x, d, increasing) -> { told[0]++; return org.hipparchus.ode.events.Action.CONTINUE; }));
            last.propagate(late);
            System.out.println("F183 a date detector for the end of the same ephemeris is told " + told[0] + " times on the way there");
        }
        List<SpacecraftState> states = new ArrayList<>();
        for (double t : new double[] {120, 0, 180, 60}) states.add(new SpacecraftState(orbit.shiftedBy(t)));
        Ephemeris ephemeris = new Ephemeris(states, 2);
        System.out.printf("F184 Ephemeris of states at 120, 0, 180 and 60 s: dates from %.0f to %.0f s, state at 150 s found at %.0f s%n", ephemeris.getMinDate().durationFrom(date),
            ephemeris.getMaxDate().durationFrom(date), ephemeris.propagate(date.shiftedBy(150)).getDate().durationFrom(date));
    }

    private static org.orekit.propagation.analytical.gnss.GLONASSAnalyticalPropagator glonass(int day, double pa) {
        return new org.orekit.propagation.analytical.gnss.GLONASSAnalyticalPropagatorBuilder(
            new org.orekit.propagation.analytical.gnss.data.GLONASSAlmanac(1, 0, day, 1, 2024, 20000, 1, 0, pa, 0.01, 0, 0, 0, 0, 0)).eci(FramesFactory.getGCRF()).ecef(FramesFactory.getGCRF()).build();
    }

    /** F185 and F186: GLONASS satellites from almanacs. */
    static void glonassAlmanacs() {
        java.util.function.DoubleFunction<Vector3D> position = pa -> {
            var propagator = glonass(1, pa);
            return propagator.propagateInEcef(propagator.getGLONASSOrbitalElements().getDate().shiftedBy(5000)).getPosition();
        };
        // the corrections by J2 move the perigee, so the almanac's own is searched for
        double at = java.util.stream.IntStream.range(0, 4_000_000).parallel().mapToObj(i -> -0.02 + i * 1e-8)
            .map(pa -> new double[] {pa, position.apply(pa).distance(position.apply(pa - 1e-8))}).max(Comparator.comparingDouble(x -> x[1])).orElseThrow()[0];
        System.out.printf("F185 GLONASS almanac with eccentricity 0.01, 5000 s after the node:%n");
        for (double pa : new double[] {at - 1e-6, at - 1e-9, at, at + 1e-9, at + 1e-6})
            System.out.printf("F185   perigee %.17g rad: %.3f km from the position for %.17g rad%n", pa, position.apply(pa).distance(position.apply(at - 2e-6)) / 1000, at - 2e-6);
        for (int day : new int[] {26, 27, 28}) {
            var propagator = glonass(day, 1);
            var node = propagator.getGLONASSOrbitalElements().getDate();
            System.out.printf("F186 GLONASS almanac of %d January 2024, Earth-fixed position (km) after 700 days: %s, after 800 days: %s%n", day,
                kilometres(propagator.propagateInEcef(node.shiftedBy(700 * 86400.0)).getPosition()), kilometres(propagator.propagateInEcef(node.shiftedBy(800 * 86400.0)).getPosition()));
        }
    }

    private static String kilometres(Vector3D p) { return "%.0f %.0f %.0f".formatted(p.getX() / 1000, p.getY() / 1000, p.getZ() / 1000); }

    private static StateCovariance mapped(Orbit from, Orbit to, StateCovariance covariance) {
        var handler = new LinearKeplerianCovarianceHandler(covariance);
        handler.init(new SpacecraftState(from), to.getDate(), 60);
        handler.handleStep(new SpacecraftState(to));
        return handler.getStatesCovariances().getLast();
    }


    /** The delay of a satellite above a point of the equator, moved to the side, with derivatives with respect to its position and the content of the layer. */
    static void delayAtZenith() {
        var body = FramesFactory.getGCRF();
        var earth = new OneAxisEllipsoid(6378137, 1 / 298.257223563, body);
        var place = earth.transform(new GeodeticPoint(0, 0, 0));
        PVCoordinatesProvider station = new PVCoordinatesProvider() {
            @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate date, Frame frame) { return new TimeStampedPVCoordinates(date, place, Vector3D.ZERO, Vector3D.ZERO); }
        };
        var model = new org.orekit.models.earth.ionosphere.EstimatedIonosphericModel(earth, new org.orekit.models.earth.ionosphere.SingleLayerModelMappingFunction(450e3), 10);
        var field = GradientField.getField(4);
        for (double aside : new double[] {0, 1000}) {
            var p = new FieldVector3D<>(Gradient.variable(4, 0, 2.6e7), Gradient.variable(4, 1, aside), Gradient.variable(4, 2, 0));
            var state = new FieldSpacecraftState<>(new FieldAbsolutePVCoordinates<>(body, new FieldAbsoluteDate<>(field, AbsoluteDate.J2000_EPOCH), new FieldPVCoordinates<>(p, FieldVector3D.getZero(field))));
            var delay = model.pathDelay(state, station, 1575.42e6, new Gradient[] {Gradient.variable(4, 3, 10)});
            System.out.println("F207  ionospheric delay of a satellite " + aside + " m beside the zenith: " + delay.getValue() + " m, derivatives by position and content " + Arrays.toString(delay.getGradient()));
        }
    }

    /** Where a satellite is ten seconds later, by its state and by the one that modifiers of measurements make from it, with and without a number to be found. */
    static void stateOfModifiers() {
        var p = new Vector3D(7e6, 0, 0);
        double mu = Constants.EIGEN5C_EARTH_MU;
        var orbit = new CartesianOrbit(new TimeStampedPVCoordinates(AbsoluteDate.J2000_EPOCH, p, new Vector3D(0, 5000, 5600), new Vector3D(-mu / 49e12 - 0.01, 0, 0)), FramesFactory.getGCRF(), mu);
        var state = new SpacecraftState(orbit);
        var law = new FrameAlignedProvider(FramesFactory.getGCRF());
        for (boolean wanted : new boolean[] {false, true}) {
            var model = new EstimatedModel(new NiellMappingFunctionModel(), 2.3);
            model.getParametersDrivers().getFirst().setSelected(wanted);
            var made = new org.orekit.estimation.measurements.modifiers.ModifierGradientConverter(state, 6, law).getState(model);
            System.out.println("F264 ten seconds after a state with 0.01 m/s^2 besides the central attraction, the state for derivatives " + (wanted ? "with" : "without") + " the zenith delay is off by "
                + Vector3D.distance(state.shiftedBy(10).getPosition(), made.shiftedBy(10).getPosition().toVector3D()) + " m");
        }
    }

    /** Two stations with their own frames of the Earth, whose drivers have the same names. */
    static void sharedEarth() throws Exception {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(8e6, 1e6, 2e6), new Vector3D(-1e3, 6e3, 3e3)), FramesFactory.getGCRF(), date, Constants.EIGEN5C_EARTH_MU);
        var state = new SpacecraftState[] {new SpacecraftState(orbit)};
        var below = earth.transform(orbit.getPosition(), orbit.getFrame(), date);
        java.util.function.Supplier<List<EarthBasedStation>> stations = () -> {
            var all = List.of(new EarthBasedStation(new TopocentricFrame(earth, new GeodeticPoint(below.getLatitude() + 0.1, below.getLongitude(), 0), "a")),
                new EarthBasedStation(new TopocentricFrame(earth, new GeodeticPoint(below.getLatitude() - 0.1, below.getLongitude() + 0.1, 0), "b")));
            for (var s : all) for (var d : s.getParametersDrivers()) d.setReferenceDate(date);
            return all;
        };
        for (String kind : List.of("TurnAroundRange", "TurnAroundRange with ionospheric delay", "BistaticRange", "BistaticRangeRate", "TDOA", "FDOA")) {
            var s = stations.get();
            var satellite = new ObservableSatellite(0);
            for (var d : satellite.getParametersDrivers()) d.setReferenceDate(date);
            for (var x : s) x.getPrimeMeridianOffsetDriver().setSelected(true);
            var one = s.getFirst();
            var two = s.getLast();
            ObservedMeasurement<?> m = switch (kind) {
                case "BistaticRange" -> new BistaticRange(two, one, date, 0, 1, 1, satellite);
                case "BistaticRangeRate" -> new BistaticRangeRate(two, one, date, 0, 1, 1, satellite);
                case "TDOA" -> new TDOA(one, two, date, 0, 1, 1, satellite);
                case "FDOA" -> new FDOA(one, two, 1e9, date, 0, 1, 1, satellite);
                default -> new TurnAroundRange(one, two, date, 0, 1, 1, satellite);
            };
            if (m instanceof TurnAroundRange t && kind.contains("delay")) t.addModifier(new org.orekit.estimation.measurements.modifiers.TurnAroundRangeIonosphericDelayModifier(
                new org.orekit.models.earth.ionosphere.KlobucharIonoModel(earth, new double[] {1e-7, 0, 0, 0}, new double[] {1e5, 0, 0, 0}), 1e6));
            String result;
            try {
                var e = m.estimate(0, 0, state);
                result = "derivatives by the prime meridian offset " + e.getParameterDerivatives(one.getPrimeMeridianOffsetDriver())[0] + " with the driver of the first station and " + e.getParameterDerivatives(two.getPrimeMeridianOffsetDriver())[0] + " with that of the second";
            } catch (RuntimeException e) { result = e.toString(); }
            System.out.println((m instanceof TurnAroundRange ? "F279 " : "F278 ") + kind + " with two stations whose prime meridian is to be found: " + result);
        }
        var different = new TreeSet<Double>();
        for (int k = 0; k < 1000; k++) {
            var s = stations.get();
            var satellite = new ObservableSatellite(0);
            for (var d : satellite.getParametersDrivers()) d.setReferenceDate(date);
            for (var x : s) x.getPrimeMeridianOffsetDriver().setSelected(true);
            var t = new TurnAroundRange(s.getFirst(), s.getLast(), date, 0, 1, 1, satellite);
            t.addModifier(new org.orekit.estimation.measurements.modifiers.TurnAroundRangeIonosphericDelayModifier(
                new org.orekit.models.earth.ionosphere.KlobucharIonoModel(earth, new double[] {1e-7, 0, 0, 0}, new double[] {1e5, 0, 0, 0}), 1e6));
            var m = new MultiplexedMeasurement(List.of(t));
            var driver = m.getParametersDrivers().stream().filter(d -> d.getName().equals(s.getFirst().getPrimeMeridianOffsetDriver().getName())).findFirst().get();
            different.add(m.estimate(0, 0, state).getParameterDerivatives(driver)[0]);
        }
        System.out.println("F319 the same as the only part of a MultiplexedMeasurement, made 1000 times: derivatives by the prime meridian offset " + different);
        var provider = new EstimatedEarthFrameProvider(TimeScalesFactory.getUT1(IERSConventions.IERS_2010, true));
        for (var d : List.of(provider.getPrimeMeridianOffsetDriver(), provider.getPolarOffsetXDriver(), provider.getPolarOffsetYDriver())) d.setReferenceDate(date);
        provider.getPrimeMeridianDriftDriver().setValue(1e-3);
        provider.getPolarDriftXDriver().setValue(2e-3);
        provider.getPolarDriftYDriver().setValue(3e-3);
        var still = new FieldAbsoluteDate<>(GradientField.getField(1), date);
        System.out.println("F280 drifts of 0.001, 0.002 and 0.003 rad/s: EstimatedEarthFrameProvider.getStaticTransform moves the origin by " + provider.getStaticTransform(date).getTranslation() + ", with a field by "
            + provider.getStaticTransform(still).getTranslation().toVector3D() + ", with a field and indices by " + provider.getStaticTransform(still, 1, new HashMap<>()).getTranslation().toVector3D());

        var loading = new org.orekit.models.earth.displacement.OceanLoading(earth, new org.orekit.models.earth.displacement.OceanLoadingCoefficientsBlqParser()
            .parse(new org.orekit.data.DataSource(java.nio.file.Path.of(System.getProperty("orekit.repo"), "src/test/resources/oso-blq/hardisp.blq").toFile())).getFirst());
        var elements = IERSConventions.IERS_2010.getNutationArguments(TimeScalesFactory.getUT1(IERSConventions.IERS_2010, true)).evaluateAll(date);
        var place = new Vector3D(6378137, 0, 0);
        for (double angle : new double[] {0, 1e-6, FastMath.PI / 2}) {
            var turned = new Frame(itrf, new Transform(date, new Rotation(Vector3D.PLUS_K, angle, RotationConvention.FRAME_TRANSFORM)), "turned");
            System.out.println("F281 ocean loading, with the same elements, of the point (6378137, 0, 0) of a frame of the Earth that is turned by " + angle + " rad: " + loading.displacement(elements, turned, place));
        }

        var s = stations.get();
        s.getFirst().getPrimeMeridianOffsetDriver().setValue(1e-5);
        s.getLast().getPrimeMeridianOffsetDriver().setValue(-1e-5);
        var satellite = new ObservableSatellite(0);
        for (var d : satellite.getParametersDrivers()) d.setReferenceDate(date);
        List<ObservedMeasurement<?>> ranges = List.of(new Range(s.getFirst(), false, date, 0, 1, 1, satellite), new Range(s.getLast(), false, date, 0, 1, 1, satellite));
        double before = ranges.getFirst().estimateWithoutDerivatives(0, 0, state).getEstimatedValue()[0];
        new MultiplexedMeasurement(ranges);
        System.out.println("F282 range of a station with a prime meridian offset of 1e-5 rad: " + before + " m; after a MultiplexedMeasurement was made of it and one with a station with -1e-5 rad: "
            + ranges.getFirst().estimateWithoutDerivatives(0, 0, state).getEstimatedValue()[0] + " m, and the offset is " + s.getFirst().getPrimeMeridianOffsetDriver().getValue());
    }

    static void ambiguityCache() {
        int same = 0;
        for (int i = 0; i < 1000; i++) {
            AmbiguityCache cache = new AmbiguityCache();
            double wavelength = 0.19 * (1 + i * 1e-3);
            if (cache.getAmbiguity("G01", "S", wavelength) == cache.getAmbiguity("G01", "S", Math.nextUp(wavelength))) same++;
        }
        System.out.println("F187  AmbiguityCache gives the same ambiguity for wavelengths one ulp apart in " + same + " of 1000 cases, though its keys are equal within one ulp");
    }

    static void tleMatrices() {
        TimeScale utc = TimeScalesFactory.getUTC();
        List<TLE> tles;
        try { tles = Satellites.bundled(utc); } catch (IOException e) { throw new IllegalStateException(e); }
        for (TLE tle : tles) {
            TLEPropagator p = TLEPropagator.selectExtrapolator(tle);
            AbsoluteDate later = tle.getDate().shiftedBy(6000);
            double height;
            try { height = p.propagate(later).getPosition().getNorm() / 1000 - 6378; } catch (OrekitException e) { continue; }
            p.setupMatricesComputation("stm", null, null);
            try { p.propagate(later); }
            catch (OrekitException e) { System.out.printf("F260 satellite %d, %.1f revolutions per day, e = %.4f: %.0f km high after 6,000 s, with matrices: %s%n",
                tle.getSatelliteNumber(), tle.getMeanMotion() * 43200 / Math.PI, tle.getE(), height, e.getMessage()); }
        }
        for (double i : new double[] {1e-4, 0}) {
            TLE tle = new TLE(1, 'U', 2000, 1, "A", 0, 1, AbsoluteDate.J2000_EPOCH, 14.5 * Math.PI / 43200, 0, 0, 2e-3, i, 1, 1, 1, 1, 0, utc);
            TLEPropagator p = TLEPropagator.selectExtrapolator(tle);
            MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
            SpacecraftState s = p.propagate(tle.getDate().shiftedBy(6000));
            System.out.printf("F261 element set with an inclination of %.4f rad: x after 6,000 s %.0f m, dx/dx0 = %f%n", i, s.getPosition().getX(), h.getStateTransitionMatrix(s).getEntry(0, 0));
        }
    }

    static void gnssMatrices() {
        TimeScales scales = DataContext.getDefault().getTimeScales();
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        GNSSDate toe = new GNSSDate(2200, 302400.0, SatelliteSystem.GPS, scales);
        java.util.function.DoubleFunction<GNSSPropagator<GPSLegacyNavigationMessage>> gps = crs -> {
            KeplerianOrbit o = new KeplerianOrbit(2.656e7, 0.01, 0.96, 1, 2, 3, PositionAngleType.MEAN, gcrf, toe.getDate(), 3.986005e14);
            return new GNSSPropagator<>(new GPSLegacyNavigationMessage(scales, "LNAV", 1, toe, o, 0, 0, 0, 0, -8e-9, 0, 0, 200, crs, 0, 0, 0, 0, 0, 0, toe, toe, 1, 1, 2, 0, 4, 0, 0),
                gcrf, itrf, FrameAlignedProvider.of(gcrf), 1000);
        };
        GNSSPropagator<GPSLegacyNavigationMessage> p = gps.apply(50);
        p.getParametersDrivers().stream().filter(d -> d.getName().equals(NonKeplerianDriversFactory.RADIUS_SINE)).forEach(d -> d.setSelected(true));
        MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
        for (double dt : new double[] {0, 1e-3, 3600}) {
            AbsoluteDate date = toe.getDate().shiftedBy(dt);
            RealMatrix byCrs = h.getParametersJacobian(p.propagate(date));
            double sameElements = (gps.apply(51).propagate(date).getPosition().getX() - gps.apply(49).propagate(date).getPosition().getX()) / 2;
            double[] sameStart = {0, 0};
            for (int k = 0; k < 2; k++) sameStart[k] = new GNSSPropagator<>(p.getInitialState(), gps.apply(k == 0 ? 49 : 51).getOrbitalElements(), itrf, FrameAlignedProvider.of(gcrf), 1000).propagate(date).getPosition().getX();
            System.out.printf("F262 after %.3f s, dx/dCrs: harvester %.6f; from two orbits with the same elements %.6f, with the same start %.6f%n", dt, byCrs.getEntry(0, 0), sameElements, (sameStart[1] - sameStart[0]) / 2);
        }
    }

    /** Of an analytical propagator, which only subclasses and handlers of events can call. */
    static void reset(org.orekit.propagation.analytical.AbstractAnalyticalPropagator p, SpacecraftState s) {
        try {
            var m = org.orekit.propagation.analytical.AbstractAnalyticalPropagator.class.getDeclaredMethod("resetIntermediateState", SpacecraftState.class, boolean.class);
            m.setAccessible(true);
            m.invoke(p, s, true);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    static void changedStates() {
        String one = "1 27421U 02021A   02124.48976499 -.00021470  00000-0 -89879-2 0    20", two = "2 27421  98.7490 199.5121 0001333 133.9522 226.1918 14.26113993    62";
        TLEPropagator tle = TLEPropagator.selectExtrapolator(new TLE(one, two));
        AbsoluteDate at = tle.getInitialState().getDate().shiftedBy(3000), later = at.shiftedBy(3000);
        SpacecraftState old = tle.propagate(at);
        PVCoordinates pv = old.getPVCoordinates();
        SpacecraftState changed = new SpacecraftState(new CartesianOrbit(new PVCoordinates(pv.getPosition(), pv.getVelocity().add(new Vector3D(100, pv.getVelocity().normalize()))), old.getFrame(), at, old.getOrbit().getMu())).withMass(500);
        Vector3D before = tle.propagateOrbit(later).getPosition();
        tle.resetInitialState(changed);
        System.out.printf("F265 two-line elements, 100 m/s faster by resetInitialState: at that date the velocity is changed by %.6f m/s, 3,000 s later the position by %.6f m, and the mass is %.1f kg%n",
            tle.propagateOrbit(at).getVelocity().subtract(pv.getVelocity()).getNorm(), tle.propagateOrbit(later).getPosition().subtract(before).getNorm(), tle.propagate(later).getMass());
        TLEPropagator burning = TLEPropagator.selectExtrapolator(new TLE(one, two));
        burning.addEventDetector(new org.orekit.forces.maneuvers.ImpulseManeuver(new org.orekit.propagation.events.DateDetector(at), new Vector3D(100, 0, 0), 300));
        SpacecraftState end = burning.propagate(later);
        System.out.printf("F265 an ImpulseManeuver of 100 m/s: 3,000 s later the position is changed by %.6f m, the mass is %.3f kg%n", end.getPosition(old.getFrame()).subtract(before).getNorm(), end.getMass());

        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        var toe = new GNSSDate(2200, 100000, SatelliteSystem.GPS);
        KeplerianOrbit k = new KeplerianOrbit(26560e3, 0.01, 0.96, 0.4, 1.0, 0.3, PositionAngleType.MEAN, gcrf, toe.getDate(), GNSSConstants.GPS_MU);
        for (double dt : new double[] {0, 60, 3600}) {
            var message = new GPSLegacyNavigationMessage(DataContext.getDefault().getTimeScales(), "LNAV", 1, toe, k, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, toe, 0, 0, 0, 0, 0, 0, 0);
            var gps = new org.orekit.propagation.analytical.gnss.GNSSPropagator<>(message, gcrf, itrf, org.orekit.attitudes.FrameAlignedProvider.of(gcrf), 1000);
            SpacecraftState s = gps.propagate(toe.getDate().shiftedBy(dt));
            reset(gps, s);
            System.out.printf("F266 a GPS satellite gets its own state %.0f s after the reference date of its message: it is then %.3f m away from there, and at that place %.3f s earlier (%.6f m away)%n", dt,
                gps.propagateOrbit(s.getDate()).getPosition().subtract(s.getPosition()).getNorm(), dt, gps.propagateOrbit(toe.getDate()).getPosition().subtract(s.getPosition()).getNorm());
        }
    }

    /** A satellite in two-body motion with an impulse on the way. */
    static KeplerianPropagator kicked(Vector3D p, Vector3D v, AbsoluteDate start, double at, double kick) {
        var out = new KeplerianPropagator(new CartesianOrbit(new PVCoordinates(p, v), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        out.addEventDetector(new org.orekit.forces.maneuvers.ImpulseManeuver(new org.orekit.propagation.events.DateDetector(start.shiftedBy(at)), new Vector3D(kick, 0, 0), 300));
        return out;
    }

    /** A satellite of 1000 kg on an orbit about 7000 km high with one or two burns; `date` and `length` are the start (s) and the duration of the first. */
    private static NumericalPropagator burning(double date, double length, double drag, boolean later) {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 2e5), new Vector3D(100, 5000, 5600)), gcrf, start, mu);
        double[][] tolerance = ToleranceProvider.getDefaultToleranceProvider(1e-4).getTolerances(orbit, OrbitParamsType.CARTESIAN);
        var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 60, tolerance[0], tolerance[1]), new FrameAlignedProvider(gcrf));
        p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
        p.setInitialState(new SpacecraftState(orbit).withMass(1000));
        p.addForceModel(new NewtonianAttraction(mu));
        p.addForceModel(new org.orekit.forces.maneuvers.Maneuver(null, new org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers("burn", start.shiftedBy(date), length),
            new org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel(400, 300, Vector3D.PLUS_J, "burn")));
        if (later) p.addForceModel(new org.orekit.forces.maneuvers.Maneuver(null, new org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers("later", start.shiftedBy(3000), 600),
            new org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel(400, 300, Vector3D.PLUS_J, "later")));
        if (drag > 0) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, gcrf);
            // the same density everywhere
            p.addForceModel(new org.orekit.forces.drag.DragForce(new org.orekit.models.earth.atmosphere.SimpleExponentialAtmosphere(earth, drag, 0, 1e30), new org.orekit.forces.drag.IsotropicDragBuilder(10).addDragCoeff(2).build()));
        }
        return p;
    }

    private static NumericalPropagator selected(NumericalPropagator p, String... names) {
        for (var force : p.getAllForceModels()) for (var driver : force.getParametersDrivers()) if (List.of(names).contains(driver.getName())) driver.setSelected(true);
        return p;
    }

    /** Where data come from, and sets of data that are loaded when they are needed. */
    static void dataSets() throws IOException, ParseException {
        Path tests = Setup.orekitData().resolveSibling("orekit/src/test/resources"), root = Files.createTempDirectory("sets");
        class Lost extends RuntimeException { }
        // the same filter is applied to its own result again and again
        int[] times = {0};
        FiltersManager filters = new FiltersManager();
        TruncatingFilter truncating = new TruncatingFilter(3);
        filters.addFilter(original -> { if (++times[0] > 1000) throw new Lost(); return truncating.filter(original); });
        String told = "ends";
        try { filters.applyRelevantFilters(new DataSource("a.txt", () -> new StringReader("text"))); } catch (Lost e) { told = "goes on after 1000 filters around each other"; }
        System.out.println("F432 a TruncatingFilter in a FiltersManager: " + told);

        // two files, of degree 2 and 4
        Path fields = Files.createDirectories(root.resolve("fields"));
        Files.writeString(fields.resolve("a.gfc"), field(2, 1e-3));
        Files.writeString(fields.resolve("b.gfc"), field(4, 2e-3));
        LazyLoadedDataContext context = new LazyLoadedDataContext();
        context.getDataProvidersManager().addProvider(new DirectoryCrawler(fields.toFile()));
        StringBuilder values = new StringBuilder();
        for (int degree : new int[] {2, 4, 2}) values.append(String.format(" degree %d: C20 = %.0e;", degree, context.getGravityFields().getNormalizedProvider(degree, 0).onDate(AbsoluteDate.J2000_EPOCH).getNormalizedCnm(2, 0)));
        System.out.println("F433 one after the other from the same files:" + values);

        // a path with a good place and one that does not exist
        String before = System.getProperty(DataProvidersManager.OREKIT_DATA_PATH);
        System.setProperty(DataProvidersManager.OREKIT_DATA_PATH, fields + File.pathSeparator + root.resolve("missing"));
        DataProvidersManager manager = new DataProvidersManager();
        for (int k = 0; k < 2; k++) {
            String said;
            try { said = "found: " + manager.feed("a\\.gfc", new Taking()); } catch (OrekitException e) { said = e.getClass().getSimpleName() + ": " + e.getMessage().replace(root.toString(), ""); }
            System.out.println("F434 a path whose second folder is missing, question " + (k + 1) + ": " + said);
        }
        if (before == null) System.clearProperty(DataProvidersManager.OREKIT_DATA_PATH); else System.setProperty(DataProvidersManager.OREKIT_DATA_PATH, before);

        // heights of ocean tides with a damaged file of amplitudes, which is then put right
        Path tides = Files.createDirectories(root.resolve("tides"));
        Files.copy(tests.resolve("tides/fes2004-7x7.dat"), tides.resolve("fes2004.dat"));
        Files.copy(tests.resolve("tides/empty-hf-fes2005.dat"), tides.resolve("hf-fes2004.dat"));
        LazyLoadedDataContext ocean = new LazyLoadedDataContext();
        ocean.getDataProvidersManager().addProvider(new DirectoryCrawler(tides.toFile()));
        for (int k = 0; k < 2; k++) {
            String said;
            try { said = ocean.getGravityFields().getOceanTidesWaves(4, 4).size() + " waves"; } catch (OrekitException e) { said = e.getMessage().replace(root.toString(), ""); }
            System.out.println("F435 ocean tides with " + (k == 0 ? "a damaged file of amplitudes: " : "a good one in its place, same set: ") + said);
            Files.copy(tests.resolve("tides/hf-fes2004.dat"), tides.resolve("hf-fes2004.dat"), StandardCopyOption.REPLACE_EXISTING);
        }

        for (String folder : List.of("usual", "zerotide-models")) {
            Path at = Files.createDirectories(root.resolve(folder));
            Files.copy(tests.resolve("potential/egm-format/EGM96-truncated-21x21"), at.resolve("EGM96_to21"));
            LazyLoadedDataContext egm = new LazyLoadedDataContext();
            egm.getDataProvidersManager().addProvider(new DirectoryCrawler(at.toFile()));
            System.out.println("F436 the same file of EGM96 in the folder " + folder + ": " + egm.getGravityFields().getNormalizedProvider(5, 5).getTideSystem());
        }

        try (InputStream bytes = new DataSource("a", () -> new StringReader("\u00e9")).getOpener().openStreamOnce()) { System.out.println("F437 the first byte of an e with accent from a DataSource made of text: " + bytes.read()); }

        ephemerisFiles(tests);

        // a file of the GRGS that cannot be read before a good one
        for (String name : List.of("GRIM_broken", "eigen_broken_coef")) {
            Path at = Files.createDirectories(root.resolve(name));
            boolean grgs = name.startsWith("GRIM");
            Files.writeString(at.resolve(grgs ? "grim_a" : "eigen_a_coef"), "not a gravity field\n");
            Path good = tests.resolve(grgs ? "potential/grgs-format/grim5_C1.dat" : "potential/shm-format/eigen_cg03c_coef");
            Files.copy(good, at.resolve(grgs ? "grim_b" : "eigen_b_coef"));
            LazyLoadedDataContext two = new LazyLoadedDataContext();
            two.getDataProvidersManager().addProvider(new DirectoryCrawler(at.toFile()));
            two.getGravityFields().addPotentialCoefficientsReader(grgs ? new GRGSFormatReader("grim_.*", true, two.getTimeScales().getTT()) : new SHMFormatReader("eigen_.*", true, two.getTimeScales().getTT()));
            String said;
            try { said = "read up to degree " + two.getGravityFields().getNormalizedProvider(2, 2).getMaxDegree(); } catch (OrekitException e) { said = e.getMessage().lines().findFirst().orElse("").replace(root.toString(), ""); }
            System.out.println("F440 a broken file before a good one, format of the " + (grgs ? "GRGS: " : "GFZ: ") + said);
        }
        // the same with one wrong date in the format of the ICGEM, which is no number or no month
        for (String date : List.of("2005xx01", "20051301")) {
            Path at = Files.createDirectories(root.resolve("dates" + date));
            Files.writeString(at.resolve("a.gfc"), field(2, 0.001).replaceFirst("gfc 2 0 (.*)", "gfct 2 0 $1 " + date));
            Files.writeString(at.resolve("b.gfc"), field(2, 0.002));
            LazyLoadedDataContext two = new LazyLoadedDataContext();
            two.getDataProvidersManager().addProvider(new DirectoryCrawler(at.toFile()));
            two.getGravityFields().addPotentialCoefficientsReader(new ICGEMFormatReader(".*gfc", true, two.getTimeScales().getTT()));
            String said;
            try { said = "read up to degree " + two.getGravityFields().getNormalizedProvider(2, 2).getMaxDegree(); } catch (RuntimeException e) { said = e.getClass().getSimpleName() + ", " + e.getMessage().lines().findFirst().orElse("").replace(root.toString(), ""); }
            System.out.println("F440 a file with the date " + date + " before a good one, format of the ICGEM: " + said);
        }
        try (Stream<Path> all = Files.walk(root)) { for (Path p : all.sorted(Comparator.reverseOrder()).toList()) Files.delete(p); }
    }

    /** A gravity field in the ICGEM format with only C20 that is not zero. */
    static String field(int degree, double c20) {
        StringBuilder text = new StringBuilder("product_type gravity_field\nmodelname test\nearth_gravity_constant 0.3986004415E+15\nradius 0.6378136460E+07\nmax_degree " + degree + "\nerrors no\nnorm fully_normalized\ntide_system tide_free\nend_of_head\n");
        for (int n = 0; n <= degree; n++) for (int m = 0; m <= n; m++) text.append("gfc ").append(n).append(' ').append(m).append(' ').append(n == 0 ? 1.0 : n == 2 && m == 0 ? c20 : 0.0).append(" 0.0\n");
        return text.toString();
    }

    static final class Taking implements DataLoader {
        boolean done;
        @Override public boolean stillAcceptsData() { return !done; }
        @Override public void loadData(InputStream input, String name) { done = true; }
    }

    static void ephemerisFiles(Path tests) {
        Frame gcrf = FramesFactory.getGCRF();
        TimeScale tdb = TimeScalesFactory.getTDB();
        Supplier<CelestialBody> moon = () -> {
            LazyLoadedDataContext context = new LazyLoadedDataContext();
            context.getDataProvidersManager().addProvider(new DirectoryCrawler(tests.resolve("regular-data/de405-ephemerides").toFile()));
            return new LazyLoadedCelestialBodies(context.getDataProvidersManager(), TimeScalesFactory.getTimeScales(), gcrf).getMoon();
        };
        // the first file ends at 2440496.5, others begin later
        AbsoluteDate end = AbsoluteDate.createJDDate(2440495, 43200, tdb), later = AbsoluteDate.createJDDate(2452700, 0, tdb);
        for (boolean first : new boolean[] {false, true}) {
            CelestialBody body = moon.get();
            if (first) body.getPosition(later, gcrf);
            String said;
            try { said = String.format("%.3f km", body.getPosition(end, gcrf).getNorm() / 1000); } catch (OrekitException e) { said = e.getClass().getSimpleName() + ": " + e.getMessage(); }
            System.out.println("F438 distance of the Moon within the last piece of a file" + (first ? ", after a date in a later file: " : ": ") + said);
        }
        // from 2440688.5 to 2440752.5 there is no file
        for (double day : new double[] {2440688, 2440692, 2440700, 2440720}) {
            String said;
            try { said = String.format("%.0f km", moon.get().getPosition(AbsoluteDate.createJDDate((int) day, 0, tdb), gcrf).getNorm() / 1000); } catch (OrekitException e) { said = e.getClass().getSimpleName(); }
            System.out.println("F439 distance of the Moon at the Julian day " + (int) day + ", where files end at 2440688.5 and begin at 2440752.5: " + said);
        }
        // where a record begins
        AbsoluteDate start = new AbsoluteDate(new DateComponents(2003, 4, 23), tdb);
        for (boolean first : new boolean[] {false, true}) {
            var de440 = new DataProvidersManager();
            de440.addProvider(new DirectoryCrawler(Setup.orekitData().resolve("DE-440-ephemerides").toFile()));
            CelestialBody mars = new LazyLoadedCelestialBodies(de440, TimeScalesFactory.getTimeScales(), gcrf).getMars();
            if (first) mars.getPosition(new AbsoluteDate(new DateComponents(2003, 4, 1), tdb), gcrf);
            System.out.println("F441 x of Mars on 23 April 2003" + (first ? ", after a question for 1 April: " : ": ") + mars.getPosition(start, gcrf).getX());
        }
    }

    static void burnDates() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH, end = start.shiftedBy(6000);
        double h = 0.01;
        // the derivative of the position by the start of a burn 1000 s after the start, whose stop stays
        for (double t : new double[] {500, 1300, 4000, 6000}) {
            var p = selected(burning(1000, 600, 0, false), "burn_START");
            var harvester = p.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(7), null);
            var generator = p.getEphemerisGenerator();
            p.propagate(end);
            double from = harvester.getParametersJacobian(generator.getGeneratedEphemeris().propagate(start.shiftedBy(t))).getEntry(0, 0);
            var direct = selected(burning(1000, 600, 0, false), "burn_START");
            var other = direct.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(7), null);
            double straight = other.getParametersJacobian(direct.propagate(start.shiftedBy(t))).getEntry(0, 0);
            double difference = (burning(1000 + h, 600 - h, 0, false).propagate(start.shiftedBy(t)).getPosition().getX() - burning(1000 - h, 600 + h, 0, false).propagate(start.shiftedBy(t)).getPosition().getX()) / (2 * h);
            System.out.printf("F344 x after %.0f s by the start of a burn after 1000 s: %.6f m/s from the generated ephemeris, %.6f m/s by propagating to that date, %.6f m/s by differences%n", t, from, straight, difference);
        }
        // after one burn alone, with air, and with a second one
        for (int kind = 0; kind < 3; kind++) for (int size = 6; size < 8; size++) {
            double drag = kind == 1 ? 1e-10 : 0;
            boolean later = kind == 2;
            var p = selected(burning(1000, 600, drag, later), "burn_START");
            var harvester = p.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(size), null);
            double found = harvester.getParametersJacobian(p.propagate(end)).getEntry(0, 0);
            double difference = (burning(1000 + h, 600 - h, drag, later).propagate(end).getPosition().getX() - burning(1000 - h, 600 + h, drag, later).propagate(end).getPosition().getX()) / (2 * h);
            System.out.printf("F345 x after 6000 s by the start of a burn%s: %.6f m/s with a matrix of %d rows, %.6f m/s by differences%n", kind == 1 ? ", with drag" : later ? ", with a second burn after 3000 s" : "", found, size, difference);
        }
        // a stop: the propellant counts from the start of the propagation
        for (int size = 6; size < 8; size++) {
            var p = selected(burning(1000, 600, 0, false), "burn_STOP");
            var harvester = p.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(size), null);
            double found = harvester.getParametersJacobian(p.propagate(end)).getEntry(0, 0);
            double difference = (burning(1000, 600 + h, 0, false).propagate(end).getPosition().getX() - burning(1000, 600 - h, 0, false).propagate(end).getPosition().getX()) / (2 * h);
            System.out.printf("F345 x after 6000 s by the stop of a burn: %.6f m/s with a matrix of %d rows, %.6f m/s by differences%n", found, size, difference);
        }
        for (double date : new double[] {0, 1e-6}) {
            var p = selected(burning(date, 600, 0, false), "burn_START");
            var harvester = p.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(7), null);
            System.out.printf("F346 x after 6000 s by the start of a burn %.0e s after the start of the propagation: %.6f m/s, %.6f m/s by a difference forward%n", date, harvester.getParametersJacobian(p.propagate(end)).getEntry(0, 0),
                (burning(date + h, 600 - h, 0, false).propagate(end).getPosition().getX() - burning(date, 600, 0, false).propagate(end).getPosition().getX()) / h);
        }
        for (String chosen : new String[] {"burnthrust", "burn_START"}) {
            var p = selected(burning(1000, 600, 0, false), chosen);
            var columns = new DoubleArrayDictionary();
            columns.put(chosen, new double[] {1, 0, 0, 0, 0, 0, 0});
            var harvester = p.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(7), columns);
            System.out.printf("F347 x after 1 s by %s, which is 1 at the start by the dictionary given: %.6f%n", chosen, harvester.getParametersJacobian(p.propagate(start.shiftedBy(1))).getEntry(0, 0));
        }
        // the maneuver keeps what matrices need
        var p = selected(burning(1000, 600, 0, false), "burn_START");
        p.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(7), null);
        p.propagate(end);
        var next = burning(1000, 600, 0, false);
        next.removeForceModels();
        for (var force : p.getAllForceModels()) next.addForceModel(force);
        String result = "goes on";
        try { next.propagate(end); } catch (RuntimeException e) { result = "ends in " + e; }
        System.out.println("F348 a propagator without matrices, with a Maneuver that was in one with them: " + result);
        var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory((CartesianOrbit) burning(1000, 600, 0, false).getInitialState().getOrbit(), 1), new DormandPrince853IntegratorBuilder(1e-3, 60, 0.01));
        builder.setMass(1000);
        for (var force : burning(1000, 600, 0, false).getAllForceModels()) builder.addForceModel(force);
        for (var driver : builder.getPropagationParametersDrivers().getDrivers()) driver.setSelected(driver.getName().equals("burn_START"));
        var estimator = new BatchLSEstimator(new GaussNewtonOptimizer(), builder);
        estimator.setParametersConvergenceThreshold(1e-3);
        estimator.setMaxIterations(20);
        estimator.setMaxEvaluations(20);
        for (int i = 1; i < 30; i++) estimator.addMeasurement(new PositionMeasurement(start.shiftedBy(200 * i), burning(1002, 598, 0, false).propagate(start.shiftedBy(200 * i)).getPosition(), 1, 1, new ObservableSatellite(0)));
        var found = estimator.estimate()[0];
        double shift = estimator.getPropagationParametersDrivers(true).getDrivers().get(0).getValue();
        result = "goes on";
        try { found.propagate(end); } catch (RuntimeException e) { result = "ends in " + e; }
        System.out.printf("F348 BatchLSEstimator finds that a burn starts %.6f s later; the propagator it returns %s%n", shift, result);
        // an engine by its magnitude and two angles
        for (double thrust : new double[] {0, 1e-9}) for (int size = 6; size < 8; size++) {
            var idle = burning(1000, 600, 0, false);
            idle.removeForceModels();
            var engine = new org.orekit.forces.maneuvers.propulsion.SphericalConstantThrustPropulsionModel(300, thrust, Vector3D.PLUS_J, "engine ");
            idle.addForceModel(new org.orekit.forces.maneuvers.Maneuver(null, new org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers("burn", start.shiftedBy(1000), 600), engine));
            var magnitude = engine.getParametersDrivers().getFirst();
            magnitude.setSelected(true);
            var harvester = idle.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(size), null);
            System.out.printf("F349 y after 6000 s by the magnitude %s of a thrust, whose lowest value is %s: %f m/N with a matrix of %d rows%n", magnitude.getValue(), magnitude.getMinValue(), harvester.getParametersJacobian(idle.propagate(end)).getEntry(1, 0), size);
        }
        // two satellites with the same burn, which lasts 10 s longer than thought
        for (String name : new String[] {"burn", "other"}) for (var way : new Object[] {new GaussNewtonOptimizer(), new LevenbergMarquardtOptimizer(), "KalmanEstimator"}) {
            var builders = new org.orekit.propagation.conversion.NumericalPropagatorBuilder[2];
            var triggers = new org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers[2];
            for (int k = 0; k < 2; k++) {
                builders[k] = new NumericalPropagatorBuilder(new CartesianOrbitFactory((CartesianOrbit) burning(1000, 600, 0, false).getInitialState().getOrbit(), 1), new DormandPrince853IntegratorBuilder(1e-3, 60, 1e-3));
                builders[k].setMass(1000);
                triggers[k] = new org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers(k == 0 ? "burn" : name, start.shiftedBy(1000), 600);
                builders[k].addForceModel(new org.orekit.forces.maneuvers.Maneuver(null, triggers[k], new org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel(400, 300, Vector3D.PLUS_J, "thrust " + k)));
                for (var driver : builders[k].getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers()) driver.setSelected(false);
                for (var driver : builders[k].getPropagationParametersDrivers().getDrivers()) driver.setSelected(driver.getName().endsWith("_DURATION"));
            }
            List<ObservedMeasurement<?>> seen = new ArrayList<>();
            for (int i = 1; i < 30; i++) for (int k = 0; k < 2; k++) seen.add(new PositionMeasurement(start.shiftedBy(200 * i), burning(995, 610, 0, false).propagate(start.shiftedBy(200 * i)).getPosition(), 1, 1, new ObservableSatellite(k)));
            String result7 = "finds";
            if (!(way instanceof LeastSquaresOptimizer optimizer)) {
                // the orbits belong to what a filter looks for
                var all = new org.orekit.estimation.sequential.KalmanEstimatorBuilder();
                for (var b : builders) {
                    for (var driver : b.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers()) driver.setSelected(true);
                    var spread = MatrixUtils.createRealDiagonalMatrix(new double[] {1e-6, 1e-6, 1e-6, 1e-12, 1e-12, 1e-12, 100});
                    all.addPropagationConfiguration(b, new org.orekit.estimation.sequential.ConstantProcessNoise(spread, MatrixUtils.createRealMatrix(7, 7)));
                }
                all.build().processMeasurements(seen);
            } else {
                var both = new BatchLSEstimator(optimizer, builders);
                both.setParametersConvergenceThreshold(1e-3);
                both.setMaxIterations(50);
                both.setMaxEvaluations(50);
                seen.forEach(both::addMeasurement);
                try { both.estimate(); } catch (OrekitException e) { result7 = "ends with \"" + e.getMessage() + "\" at"; }
            }
            var interval = triggers[1].getFiringIntervalDetector();
            System.out.printf("F350 burns of two satellites that last 610 s, named %s: %s %s a duration of %.3f s and burns %.3f s%n", name.equals("burn") ? "the same" : "differently", way instanceof String ? way : way.getClass().getSimpleName(), result7, interval.getDurationDriver().getValue(), interval.getStopDriver().getDate().durationFrom(interval.getStartDriver().getDate()));
        }
    }

    static void matricesOfChangedStates() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH, end = start.shiftedBy(6000);
        Vector3D p = new Vector3D(7e6, 1e5, 2e5), v = new Vector3D(100, 5000, 5600), dv = new Vector3D(0, 0.01, 0);
        for (double kick : new double[] {0, 100}) {
            var satellite = kicked(p, v, start, 3000, kick);
            var harvester = satellite.setupMatricesComputation("stm", null, null);
            SpacecraftState last = satellite.propagate(end);
            double difference = (kicked(p, v.add(dv), start, 3000, kick).propagate(end).getPosition().getY() - kicked(p, v.subtract(dv), start, 3000, kick).propagate(end).getPosition().getY()) / 0.02;
            System.out.printf("F267 y after 6,000 s by the velocity along y at the start, with an ImpulseManeuver of %.0f m/s after 3,000 s: %.3f s by KeplerianPropagator, %.3f s by differences%n",
                kick, harvester.getStateTransitionMatrix(last).getEntry(1, 4), difference);
        }

        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        var toe = new GNSSDate(2200, 100000, SatelliteSystem.GPS);
        KeplerianOrbit k = new KeplerianOrbit(26560e3, 0.01, 0.96, 0.4, 1.0, 0.3, PositionAngleType.MEAN, gcrf, toe.getDate(), GNSSConstants.GPS_MU);
        for (boolean selected : new boolean[] {false, true}) {
            var message = new GPSLegacyNavigationMessage(DataContext.getDefault().getTimeScales(), "LNAV", 1, toe, k, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, toe, 0, 0, 0, 0, 0, 0, 0);
            var gps = new org.orekit.propagation.analytical.gnss.GNSSPropagator<>(message, gcrf, itrf, org.orekit.attitudes.FrameAlignedProvider.of(gcrf), 1000);
            gps.getParametersDrivers().get(0).setSelected(selected);
            String result = "is accepted";
            try { gps.resetInitialState(gps.getInitialState()); } catch (RuntimeException e) { result = "ends in " + e; }
            System.out.printf("F268 GNSSPropagator with %s selected: a new state %s%n", selected ? gps.getParametersDrivers().get(0).getName() : "no parameter", result);
        }
        // states that go almost straight up
        int none = 0;
        var random = new java.util.SplittableRandom(1);
        for (int i = 0; i < 1000; i++) {
            var message = new GPSLegacyNavigationMessage(DataContext.getDefault().getTimeScales(), "LNAV", 1, toe, k, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, toe, 0, 0, 0, 0, 0, 0, 0);
            var gps = new org.orekit.propagation.analytical.gnss.GNSSPropagator<>(message, gcrf, itrf, org.orekit.attitudes.FrameAlignedProvider.of(gcrf), 1000);
            SpacecraftState now = gps.getInitialState();
            Vector3D up = now.getPosition().normalize(), aside = new Vector3D(random.nextDouble() - 0.5, random.nextDouble() - 0.5, random.nextDouble() - 0.5);
            Vector3D speed = new Vector3D(3000 * (random.nextDouble() - 0.5), up, 2 * Math.pow(10, -6 + 6 * random.nextDouble()), aside);
            try {
                gps.resetInitialState(new SpacecraftState(new CartesianOrbit(new PVCoordinates(now.getPosition(), speed), gcrf, now.getDate(), now.getOrbit().getMu())));
                if (Double.isNaN(gps.propagateOrbit(now.getDate()).getPVCoordinates().getPosition().getX())) none++;
            } catch (OrekitException | org.orekit.errors.OrekitIllegalArgumentException | org.hipparchus.exception.MathRuntimeException e) { }
        }
        System.out.printf("F266 a GPS satellite gets 1,000 states that go almost straight up or down: after %d of them its position is not a number, without an error%n", none);

        double[] c = {-1.0826e-3, 2.532e-6, 1.619e-6, 2.27e-7, -5.4e-7};
        KeplerianOrbit first = new KeplerianOrbit(7.2e6, 0.01, 1, 0, 0, 0, PositionAngleType.MEAN, gcrf, start, Constants.EIGEN5C_EARTH_MU), wide = new KeplerianOrbit(4e7, 0.5, 1, 0, 0, 0, PositionAngleType.MEAN, gcrf, start, Constants.EIGEN5C_EARTH_MU);
        for (boolean lyddane : new boolean[] {false, true}) for (boolean matrices : new boolean[] {false, true}) {
            var refusing = lyddane ? new org.orekit.propagation.analytical.BrouwerLyddanePropagator(first, 6378136.46, Constants.EIGEN5C_EARTH_MU, c[0], c[1], c[2], c[3], 0)
                : new org.orekit.propagation.analytical.EcksteinHechlerPropagator(first, 6378136.46, Constants.EIGEN5C_EARTH_MU, c[0], c[1], c[2], c[3], c[4]);
            if (matrices) refusing.setupMatricesComputation("stm", null, null);
            String error = "none", further = "goes on";
            KeplerianOrbit open = new KeplerianOrbit(-1e7, 1.7, 1, 0, 0, 0, PositionAngleType.MEAN, gcrf, start, Constants.EIGEN5C_EARTH_MU);
            try { refusing.resetInitialState(new SpacecraftState(lyddane ? open : wide)); } catch (OrekitException e) { error = e.getMessage(); }
            try { refusing.propagate(start.shiftedBy(100)); } catch (RuntimeException e) { further = "ends in " + e; }
            System.out.printf("F271 %s refuses a new state (%s): then getInitialState() has a = %.0f km, and propagateOrbit a = %.0f km; a propagation %s matrices %s%n", refusing.getClass().getSimpleName(), error,
                refusing.getInitialState().getOrbit().getA() / 1000, refusing.propagateOrbit(start).getA() / 1000, matrices ? "with" : "without", further);
        }
    }

    static void effectsAndParts() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        Vector3D p = new Vector3D(7e6, 1e5, 2e5), v = new Vector3D(100, 5000, 5600);
        java.util.function.Supplier<KeplerianPropagator> make = () -> new KeplerianPropagator(new CartesianOrbit(new PVCoordinates(p, v), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        KeplerianPropagator low = make.get(), high = new KeplerianPropagator(new CartesianOrbit(new PVCoordinates(p.scalarMultiply(2), v), FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        var parts = new java.util.TreeMap<AbsoluteDate, org.orekit.propagation.BoundedPropagator>();
        for (KeplerianPropagator k : List.of(low, high)) {
            k.propagate(start, start.shiftedBy(6000));
            parts.put(start.shiftedBy(k == low ? 0 : 3000), k.getEphemerisGenerator().getGeneratedEphemeris());
        }
        var all = new org.orekit.propagation.analytical.AggregateBoundedPropagator(parts, start, start.shiftedBy(6000));
        System.out.printf("F269 AggregateBoundedPropagator from a map with a low orbit from 0 s and a high one from 3,000 s, which both know 0 s to 6,000 s: at 1,000 s it is %.0f km from the low one and %.0f km from the high one%n",
            all.propagate(start.shiftedBy(1000)).getPosition().subtract(low.propagateOrbit(start.shiftedBy(1000)).getPosition()).getNorm() / 1000,
            all.getPosition(start.shiftedBy(1000), FramesFactory.getGCRF()).subtract(high.propagateOrbit(start.shiftedBy(1000)).getPosition()).getNorm() / 1000);

        SpacecraftState at = make.get().propagate(start.shiftedBy(1000));
        for (double kick : new double[] {Double.NaN, 0}) {
            var adapter = new org.orekit.propagation.analytical.AdapterPropagator(make.get());
            adapter.addEffect(new org.orekit.forces.maneuvers.SmallManeuverAnalyticalModel(at, FramesFactory.getGCRF(), new Vector3D(0.1, at.getVelocity().normalize()), 300));
            if (kick == 0) adapter.addEventDetector(new org.orekit.forces.maneuvers.ImpulseManeuver(new org.orekit.propagation.events.DateDetector(start.shiftedBy(3000)), Vector3D.ZERO, 300));
            SpacecraftState end = adapter.propagate(start.shiftedBy(6000)), plain = make.get().propagate(start.shiftedBy(6000));
            System.out.printf("F270 AdapterPropagator with the effect of a small impulse of 0.1 m/s%s: after 6,000 s it is %.1f m from the orbit without effect, with a = %+.1f m and a mass of %.6f kg%n",
                kick == 0 ? ", and an ImpulseManeuver of 0 m/s after 3,000 s" : "", end.getPosition().subtract(plain.getPosition()).getNorm(), end.getOrbit().getA() - plain.getOrbit().getA(), end.getMass());
        }
    }

    static void encounterFrames() {
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        Frame gcrf = FramesFactory.getGCRF();
        Vector3D p = new Vector3D(7e6, 1e5, 2e5), v = new Vector3D(100, 5000, 5600);
        CartesianOrbit first = new CartesianOrbit(new PVCoordinates(p, v), gcrf, date, Constants.EIGEN5C_EARTH_MU);
        CartesianOrbit second = new CartesianOrbit(new PVCoordinates(p.add(new Vector3D(20, 10, 5)), new Vector3D(-300, 5200, -5300)), gcrf, date, Constants.EIGEN5C_EARTH_MU);
        var covariance = new org.orekit.propagation.covariance.StateCovariance(MatrixUtils.createRealDiagonalMatrix(new double[] {100, 10000, 400, 1e-4, 1e-4, 1e-4}), date, LOFType.QSW_INERTIAL);
        for (Frame frame : List.of(gcrf, FramesFactory.getEME2000(), FramesFactory.getTOD(IERSConventions.IERS_2010, true), FramesFactory.getEcliptic(IERSConventions.IERS_2010))) {
            CartesianOrbit same = new CartesianOrbit(second.getPVCoordinates(frame), frame, date, second.getMu());
            var encounter = new org.orekit.ssa.collision.shorttermencounter.probability.twod.ShortTermEncounter2DDefinition(first, covariance, same, covariance, 5);
            System.out.printf("F263 second orbit in %s: distance %.6f m, in the plane %.6f m; duration %.9f s; probability %.9e%n", frame, encounter.computeMissDistance(),
                encounter.computeOtherPositionInCollisionPlane().getNorm(), encounter.computeCoppolaEncounterDuration(),
                new org.orekit.ssa.collision.shorttermencounter.probability.twod.Patera2005().compute(encounter).getValue());
        }
    }

    static void modelMatrices() {
        KeplerianOrbit k = orbit(0.02, 1.1, 1, 0.7);
        CartesianOrbit o = new CartesianOrbit(k);
        AbsoluteDate end = o.getDate().shiftedBy(6000);
        RealMatrix twice = MatrixUtils.createRealIdentityMatrix(6).scalarMultiply(2);
        for (RealMatrix first : new RealMatrix[] {null, twice}) {
            NumericalPropagator num = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 100, 1e-6, 1e-9));
            num.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            num.setInitialState(new SpacecraftState(o));
            for (AbstractPropagator p : new AbstractPropagator[] {num, new KeplerianPropagator(o)}) {
                MatricesHarvester h = p.setupMatricesComputation("stm", first, null);
                System.out.printf("F257 matrix at the start %s, %s: dx/dx0 after 6,000 s is %.6f%n", first == null ? "not given" : "given as twice the identity", p.getClass().getSimpleName(),
                    h.getStateTransitionMatrix(p.propagate(end)).getEntry(0, 0));
            }
        }
        for (PropagationType type : PropagationType.values()) for (boolean circular : new boolean[] {false, true}) {
            java.util.function.Function<Orbit, AbstractPropagator> model = x -> circular ? eckstein(x, type, 1) : brouwer(x, type, 1, 1e-13);
            AbstractPropagator p = model.apply(o);
            RealMatrix m = p.setupMatricesComputation("stm", null, null).getStateTransitionMatrix(p.propagate(end));
            double worst = 0;
            for (int j = 0; j < 6; j++) {
                double h = j < 3 ? 10 : 0.01;
                double[][] y = new double[2][];
                for (int side = 0; side < 2; side++) {
                    double[] x = KeplerParity.state(o.getPVCoordinates());
                    x[j] += side == 0 ? h : -h;
                    y[side] = KeplerParity.state(model.apply(new CartesianOrbit(new PVCoordinates(new Vector3D(x[0], x[1], x[2]), new Vector3D(x[3], x[4], x[5])),
                        o.getFrame(), o.getDate(), o.getMu())).propagate(end).getPVCoordinates());
                }
                double size = 0, off = 0;
                for (int i = 0; i < 3; i++) {
                    size = Math.max(size, Math.abs(m.getEntry(i, j)));
                    off = Math.max(off, Math.abs(m.getEntry(i, j) - (y[0][i] - y[1][i]) / (2 * h)));
                }
                worst = Math.max(worst, off / size);
            }
            System.out.printf("F258 %s from %s elements: derivatives of the position after 6,000 s differ from differences by up to %.1g of the largest%n",
                p.getClass().getSimpleName(), type.toString().toLowerCase(), worst);
        }
        SplittableRandom r = new SplittableRandom(1);
        int plain = 0, failed = 0;
        for (int i = 0; i < 200; i++) {
            BrouwerLyddanePropagator p = brouwer(orbit(0.8 * r.nextDouble(), Math.toRadians(0.5 * r.nextDouble()), 6 * r.nextDouble(), 6 * r.nextDouble()), PropagationType.MEAN, 1, 1e-13);
            p.propagateOrbit(end).getPosition();
            plain++;
            MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
            AbsoluteDate start = p.getInitialState().getDate();
            double before = h.getStateTransitionMatrix(p.propagate(start)).getEntry(0, 0);
            try { p.propagate(end); }
            catch (OrekitException e) {
                if (failed++ == 0) System.out.println("F259 dx/dx0 at the start " + before + "; 6,000 s later: " + e.getMessage() + "; at the start again " + h.getStateTransitionMatrix(p.propagate(start)).getEntry(0, 0));
            }
        }
        System.out.printf("F258 Brouwer-Lyddane from mean elements, inclination below 0.5 degrees: %d orbits propagated without matrices, %d of them fail with matrices%n", plain, failed);
    }

    /** F291 to F293: memories of a frame, interpolated frames below fixed ones, and velocities at another date. */
    static void treeOfFrames() throws Exception {
        AbsoluteDate date = new AbsoluteDate(2012, 7, 1, 3, 4, 5.678, TimeScalesFactory.getUTC());
        Frame gcrf = FramesFactory.getGCRF();
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 5300, 5300)), gcrf, date, Constants.EIGEN5C_EARTH_MU);
        Frame mod = FramesFactory.getMOD(IERSConventions.IERS_2010);
        int differ = 0;
        for (int i = 0; i < 1000; i++) {
            Frame copy = new Frame(gcrf, mod.getTransformProvider(), "copy");
            AbsoluteDate t = date.shiftedBy(17.3 * i);
            Rotation without = copy.getStaticTransformTo(gcrf, t).getRotation();
            copy.setPeerCaching(gcrf, 10);
            Rotation with = copy.getStaticTransformTo(gcrf, t).getRotation();
            if (without.getQ0() != with.getQ0() || without.getQ1() != with.getQ1() || without.getQ2() != with.getQ2() || without.getQ3() != with.getQ3()) differ++;
        }
        System.out.println("F291 with its parent as peer, the static transform from MOD has other bits at " + differ + " of 1000 dates");

        var updatable = new UpdatableFrame(gcrf, new Transform(date, new Vector3D(1, 0, 0)), "updatable");
        var below = new Frame(updatable, Transform.IDENTITY, "below");
        below.setPeerCaching(gcrf, 10);
        Vector3D before = below.getTransformTo(gcrf, date).getTranslation();
        updatable.updateTransform(gcrf, updatable, new Transform(date, new Vector3D(5, 0, 0)), date);
        System.out.println("F291 origin of a frame with a peer: " + before + "; after its parent was moved: " + below.getTransformTo(gcrf, date).getTranslation() + ", one second later "
            + below.getTransformTo(gcrf, date.shiftedBy(1)).getTranslation() + ", in the other direction " + gcrf.getTransformTo(below, date).getTranslation());

        for (boolean shifting : new boolean[] {false, true}) {
            TransformProvider raw = new FixedTransformProvider(new Transform(date, new Vector3D(1, 0, 0)));
            TransformProvider around = shifting ? new ShiftingTransformProvider(raw, CartesianDerivativesFilter.USE_PVA, AngularDerivativesFilter.USE_RRA, 4, 60, 10, 1e6, 1e5)
                : new InterpolatingTransformProvider(raw, CartesianDerivativesFilter.USE_PVA, AngularDerivativesFilter.USE_RRA, 4, 60, 10, 1e6, 1e5);
            String result;
            try { result = around.getTransform(date.shiftedBy(1000)).getTranslation().toString(); } catch (org.orekit.errors.OrekitException e) { result = e.getClass().getSimpleName() + ": " + e.getMessage(); }
            System.out.println("F292 " + around.getClass().getSimpleName() + " around a FixedTransformProvider, 1000 s after the date of its transform: " + result);
        }

        Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        for (double dt : new double[] {0, 60, 3000}) {
            AbsoluteDate t = date.shiftedBy(dt);
            System.out.println("F293 velocity in ITRF " + dt + " s after the date of an orbit: Orbit.getVelocity differs from Orbit.getPVCoordinates by "
                + Vector3D.distance(orbit.getVelocity(t, itrf), orbit.getPVCoordinates(t, itrf).getVelocity()) + " m/s");
        }
    }

    /** F294 to F298: dates with derivatives. */
    static void fieldDates() {
        TimeScales ts = DataContext.getDefault().getTimeScales();
        UTCScale utc = ts.getUTC();
        // a date that depends on a parameter
        AbsoluteDate start = new AbsoluteDate(2020, 1, 1, 0, 0, 0.0, utc);
        FieldAbsoluteDate<Gradient> date = new FieldAbsoluteDate<>(GradientField.getField(1), start).shiftedBy(Gradient.variable(1, 0, 0.0));
        System.out.println("F294 a date later by a parameter: derivative of durationFrom " + date.durationFrom(start).getPartialDerivative(0) + "; after toFUD1Field "
            + date.toFUD1Field().durationFrom(start).getValue().getPartialDerivative(0) + ", after toFUD2Field " + date.toFUD2Field().durationFrom(start).getValue().getPartialDerivative(0));
        System.out.println("F295 the same date 10 s later: with shiftedBy(10) " + date.shiftedBy(10.0).durationFrom(start).getPartialDerivative(0)
            + ", with new FieldAbsoluteDate<>(date, 10, utc) " + new FieldAbsoluteDate<>(date, 10.0, utc).durationFrom(start).getPartialDerivative(0));
        DateTimeComponents evening = new DateTimeComponents(new DateComponents(2020, 1, 1), new TimeComponents(23, 59, new TimeOffset(59L, 999_999_999_999_999_999L)));
        for (double offset : new double[] {-1e-9, 0, 1}) {
            try { System.out.println("F296 " + evening + " and " + offset + " s: " + new DateTimeComponents(evening, offset)); }
            catch (OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) { System.out.println("F296 one attosecond before midnight and " + offset + " s: " + e.getMessage()); }
        }
        // UTC ran slower than TAI until 1972
        for (int year : new int[] {1967, 1980}) {
            AbsoluteDate d = new AbsoluteDate(year, 7, 1, 0, 0, 0.0, utc);
            FieldAbsoluteDate<UnivariateDerivative1> moving = new FieldAbsoluteDate<>(UnivariateDerivative1Field.getInstance(), d).shiftedBy(new UnivariateDerivative1(0, 1));
            for (TimeScale scale : new TimeScale[] {utc, ts.getUT1(IERSConventions.IERS_2010, true)}) {
                double h = 43200, change = scale.offsetFromTAI(d.shiftedBy(h)).subtract(scale.offsetFromTAI(d.shiftedBy(-h))).toDouble() / (2 * h);
                System.out.printf("F297 %d-07-01, %s: derivative of the offset from TAI %.4g, by differences over a day %.4g%n", year, scale.getName(), scale.offsetFromTAI(moving).getFirstDerivative(), change);
            }
        }
        for (FieldAbsoluteDate<Binary64> end : List.of(FieldAbsoluteDate.getFutureInfinity(Binary64Field.getInstance()), FieldAbsoluteDate.getPastInfinity(Binary64Field.getInstance()))) {
            try { System.out.println("F298 day of the year of " + end + ": " + end.getDayOfYear(utc)); }
            catch (org.orekit.errors.OrekitIllegalArgumentException e) { System.out.println("F298 day of the year of " + end + ": " + e.getMessage()); }
        }
    }

    /** Frames at dates with derivatives. */
    static void fieldFrames() {
        // a shift by 10 m/s, sampled every 10 s at dates that come later by a parameter
        GradientField one = GradientField.getField(1);
        FieldAbsoluteDate<Gradient> start = new FieldAbsoluteDate<>(one, AbsoluteDate.J2000_EPOCH).shiftedBy(Gradient.variable(1, 0, 0.0)), wanted = new FieldAbsoluteDate<>(one, AbsoluteDate.J2000_EPOCH.shiftedBy(15.0));
        List<FieldTransform<Gradient>> samples = new ArrayList<>();
        for (int k = 0; k < 4; k++) samples.add(new FieldTransform<>(start.shiftedBy(10.0 * k), new FieldVector3D<>(one, new Vector3D(100.0 * k, 0, 0)), new FieldVector3D<>(one, new Vector3D(10, 0, 0))));
        List<TimeStampedFieldPVCoordinates<Gradient>> places = samples.stream().map(t -> new TimeStampedFieldPVCoordinates<>(t.getFieldDate(), t.getCartesian())).toList();
        System.out.println("F360 a shift by 10 m/s from samples whose dates come later by a parameter, derivative by it: with FieldTransform.interpolate "
            + FieldTransform.interpolate(wanted, CartesianDerivativesFilter.USE_PV, AngularDerivativesFilter.USE_R, samples).getTranslation().getX().getPartialDerivative(0) + ", with TimeStampedFieldPVCoordinatesHermiteInterpolator "
            + new TimeStampedFieldPVCoordinatesHermiteInterpolator<Gradient>(4, CartesianDerivativesFilter.USE_PV).interpolate(wanted, places).getPosition().getX().getPartialDerivative(0));
        // zeros with a sign in the motion of a satellite
        Binary64Field real = Binary64Field.getInstance();
        for (double zero : new double[] {0.0, -0.0}) {
            FieldVector3D<Binary64> still = new FieldVector3D<>(new Binary64(zero), new Binary64(0.0), new Binary64(0.0));
            FieldPVCoordinates<Binary64> climbing = new FieldPVCoordinates<>(new FieldVector3D<>(real, new Vector3D(7e6, 0, 0)), new FieldVector3D<>(real, new Vector3D(500, 7500, 0)), still);
            System.out.println("F361 QSW axes of a satellite with an acceleration of (" + zero + ", 0, 0): rotation acceleration " + LOFType.QSW.transformFromInertial(FieldAbsoluteDate.getJ2000Epoch(real), climbing).getRotationAcceleration().toVector3D().getZ());
            FieldPVCoordinates<Binary64> above = new FieldPVCoordinates<>(new FieldVector3D<>(new Binary64(zero), new Binary64(0.0), new Binary64(7e6)), new FieldVector3D<>(real, Vector3D.ZERO), new FieldVector3D<>(real, Vector3D.MINUS_K));
            String axes = "defined, ", change;
            try { LOFType.ENU.rotationFromInertial(real, above); } catch (MathRuntimeException e) { axes = e.getMessage() + ", "; }
            try { LOFType.ENU.transformFromInertial(FieldAbsoluteDate.getJ2000Epoch(real), above); change = "defined"; } catch (MathRuntimeException e) { change = e.getMessage(); }
            System.out.println("F361 ENU axes at (" + zero + ", 0, 7000 km): rotationFromInertial " + axes + "transformFromInertial " + change);
        }
        // the point beyond a heavy second body
        CelestialBody jupiter = CelestialBodyFactory.getJupiter();
        for (CelestialBody second : List.of(CelestialBodyFactory.getSaturn(), CelestialBodyFactory.getMars())) {
            TransformProvider beyond = new L2Frame(jupiter, second).getTransformProvider();
            String heavy = String.format("F363 L2 of Jupiter and %s, whose mass is %.4f of it: ", second.getName(), second.getGM() / jupiter.getGM());
            System.out.println(heavy + "distance " + beyond.getTransform(AbsoluteDate.J2000_EPOCH).getTranslation().getNorm() + " m");
            try { System.out.println(heavy + "with derivatives " + beyond.getTransform(FieldAbsoluteDate.getJ2000Epoch(real)).getTranslation().getNorm().getReal() + " m"); }
            catch (MathRuntimeException e) { System.out.println(heavy + "with derivatives " + e.getMessage()); }
        }
        // a root at 2 between 0.001 and a million
        double plain = new BracketingNthOrderBrentSolver(1e-6, 1e-15, 1e-30, 5).solve(1000, x -> Math.atan(x - 2), 1e-3, 1e6, org.hipparchus.analysis.solvers.AllowedSolution.ANY_SIDE);
        Binary64 field = new org.hipparchus.analysis.solvers.FieldBracketingNthOrderBrentSolver<>(new Binary64(1e-6), new Binary64(1e-15), new Binary64(1e-30), 5)
            .solve(1000, x -> x.subtract(2).atan(), new Binary64(1e-3), new Binary64(1e6), org.hipparchus.analysis.solvers.AllowedSolution.ANY_SIDE);
        System.out.println("F362 root of atan(x - 2) between 0.001 and 1e6 with a relative accuracy of 1e-6: " + plain + ", with derivatives " + field.getReal());
    }

    /** What the factories, builders and orbit determination make of the message of a GPS satellite. */
    static void navigationFactories() {
        Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        var toe = new GNSSDate(2200, 100000, SatelliteSystem.GPS);
        KeplerianOrbit k = new KeplerianOrbit(26560e3, 0.01, 0.96, 0.4, 1.0, 0.3, PositionAngleType.MEAN, gcrf, toe.getDate(), GNSSConstants.GPS_MU);
        var message = new GPSLegacyNavigationMessage(DataContext.getDefault().getTimeScales(), "LNAV", 1, toe, k, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, toe, 7, 8, 2.8, 1, 4, 0, 0);
        var again = message.factory(gcrf, itrf).createFromDrivers();
        System.out.printf("F299 a GPS message with issues %d and %d, accuracy %.1f m, health %d and transmission date %s is made again by its factory with issues %d and %d, accuracy %.1f m, health %d and transmission date %s%n",
            message.getIODE(), message.getIODC(), message.getSvAccuracy(), message.getSvHealth(), message.getTransmissionTime().getDate(), again.getIODE(), again.getIODC(), again.getSvAccuracy(), again.getSvHealth(),
            again.getTransmissionTime() == null ? "null" : again.getTransmissionTime().getDate());
        try { message.factory(gcrf, itrf).getJacobianWrtParameters(); }
        catch (NullPointerException e) { System.out.println("F299 getJacobianWrtParameters of this factory ends in: " + e); }
        // almanacs have no transmission date
        var almanac = new GPSAlmanac(DataContext.getDefault().getTimeScales(), 1, toe, k, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, "SEM", 1, 0, 0, 0);

        var satellite = new GNSSPropagator<>(message, gcrf, itrf, FrameAlignedProvider.of(gcrf), 1000);
        for (double dt : new double[] {0, 3600}) {
            Orbit orbit = satellite.propagateOrbit(toe.getDate().shiftedBy(dt));
            var gnss = new GNSSPropagatorBuilder<>(message.factory(gcrf, itrf));
            gnss.resetOrbit(orbit);
            var kepler = new KeplerianPropagatorBuilder(new CartesianOrbitFactory(new CartesianOrbit(satellite.propagateOrbit(toe.getDate())), 1));
            kepler.resetOrbit(orbit);
            System.out.printf("F300 after resetOrbit with the orbit of the satellite %.0f s after the reference date, the satellite is %.3f km from that orbit at its date with GNSSPropagatorBuilder, %.3f km with KeplerianPropagatorBuilder%n", dt,
                gnss.buildPropagator().propagateOrbit(orbit.getDate()).getPosition().distance(orbit.getPosition()) / 1e3, kepler.buildPropagator().propagateOrbit(orbit.getDate()).getPosition().distance(orbit.getPosition()) / 1e3);
        }

        for (boolean navigation : new boolean[] {true, false}) {
            var builder = navigation ? new GNSSPropagatorBuilder<>(message.factory(gcrf, itrf)) : new KeplerianPropagatorBuilder(new CartesianOrbitFactory(new CartesianOrbit(satellite.propagateOrbit(toe.getDate())), 1));
            Vector3D before = builder.buildPropagator().propagate(toe.getDate().shiftedBy(3600)).getPosition(gcrf);
            builder.addImpulseManeuver(new ImpulseManeuver(new DateDetector(toe.getDate().shiftedBy(600)), new Vector3D(100, 0, 0), 300));
            SpacecraftState after = builder.buildPropagator().propagate(toe.getDate().shiftedBy(3600));
            System.out.printf("F301 %s with an impulse of 100 m/s after 600 s: the position after 3,600 s changes by %.3f km, the mass is %.1f kg%n",
                builder.getClass().getSimpleName(), after.getPosition(gcrf).distance(before) / 1e3, after.getMass());
        }

        for (double e : new double[] {0.999999, 1, 2}) {
            var factory = almanac.factory(gcrf, itrf);
            var driver = factory.getOrbitalParametersDrivers().findByName(GNSSOrbitalElementsFactory.ECCENTRICITY);
            driver.setValue(e);
            var pv = new GNSSPropagatorBuilder<>(factory).buildPropagator().propagateInEcef(toe.getDate().shiftedBy(600));
            System.out.println("F303 the driver of the eccentricity set to " + e + " has the value " + driver.getValue() + "; 600 s later position " + pv.getPosition() + ", velocity " + pv.getVelocity());
        }

        for (int kind = 0; kind < 4; kind++) {
            String name = new String[] {"KeplerianPropagatorBuilder", "GNSSPropagatorBuilder of an almanac", "the same with GnssClock0 selected", "GNSSPropagatorBuilder of a message"}[kind];
            PropagatorBuilder builder = kind == 0 ? new KeplerianPropagatorBuilder(new CartesianOrbitFactory(new CartesianOrbit(satellite.propagateOrbit(toe.getDate())), 1)) : kind == 3 ? new GNSSPropagatorBuilder<>(message.factory(gcrf, itrf)) : new GNSSPropagatorBuilder<>(almanac.factory(gcrf, itrf));
            if (kind == 2) builder.getPropagationParametersDrivers().findByName("GnssClock0").setSelected(true);
            double[] worst = {0};
            var estimator = new BatchLSEstimator(problem -> {
                problem.getEvaluationCounter();
                problem.getIterationCounter();
                RealVector x = problem.getStart();
                RealMatrix j = problem.evaluate(x).getJacobian();
                for (int c = 0; c < 6; c++) {
                    RealVector up = x.copy(), down = x.copy();
                    up.addToEntry(c, 1);
                    down.addToEntry(c, -1);
                    RealVector difference = problem.evaluate(down).getResiduals().subtract(problem.evaluate(up).getResiduals()).mapDivide(2);
                    worst[0] = FastMath.max(worst[0], difference.subtract(j.getColumnVector(c)).getNorm() / difference.getNorm());
                }
                throw new IllegalStateException("enough");
            }, builder);
            estimator.setMaxIterations(50);
            estimator.setMaxEvaluations(50);
            for (int i = 1; i < 10; i++) {
                SpacecraftState s = satellite.propagate(toe.getDate().shiftedBy(600 * i));
                estimator.addMeasurement(new PVMeasurement(s.getDate(), s.getPosition(gcrf), s.getPVCoordinates(gcrf).getVelocity(), 1, 1e-3, 1, new ObservableSatellite(0)));
            }
            String end = "";
            try { estimator.estimate(); } catch (IllegalStateException e) { end = String.format("the derivatives of 9 positions and velocities by an orbital parameter differ from differences by up to %.1g of their size", worst[0]); }
            catch (RuntimeException e) { end = e.toString(); }
            System.out.println("F302 BatchLSEstimator with " + name + ": " + end);
        }
    }

    /** J2 alone in DSST from mean elements to osculating ones. */
    private static DSSTPropagator withJ2(double[] mean, AbsoluteDate start) {
        double mu = Constants.EIGEN5C_EARTH_MU;
        Frame gcrf = FramesFactory.getGCRF();
        var p = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(3600), PropagationType.OSCULATING);
        p.addForceModel(new DSSTZonal(gcrf, GravityFieldFactory.getUnnormalizedProvider(6378137, mu, TideSystem.UNKNOWN, new double[][] {{1}, {0}, {-1.0826e-3}}, new double[][] {{0}, {0}, {0}})));
        p.setInitialState(new SpacecraftState(new EquinoctialOrbit(mean[0], mean[1], mean[2], mean[3], mean[4], mean[5], PositionAngleType.MEAN, gcrf, start, mu)), PropagationType.MEAN);
        return p;
    }

    /** Derivatives of osculating elements in DSST, against differences. */
    static void osculatingDerivatives() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH, end = start.shiftedBy(86400);
        double[] mean = {7.8e6, 0.01, -0.02, 0.3, 0.4, 5.0};
        var p = withJ2(mean, start);
        var harvester = (org.orekit.propagation.semianalytical.dsst.DSSTHarvester) p.setupMatricesComputation("stm", null, null);
        SpacecraftState last = p.propagate(end);
        // the mean state at the end, whose terms the harvester needs
        SpacecraftState there = DSSTPropagator.computeMeanState(last, p.getAttitudeProvider(), p.getAllForceModels());
        harvester.initializeFieldShortPeriodTerms(there);
        harvester.updateFieldShortPeriodTerms(there);
        harvester.setReferenceState(there);
        RealMatrix given = harvester.getStateTransitionMatrix(last), whole = harvester.getB2(last).add(harvester.getB1().multiply(harvester.getB2(last)));
        double[] worst = new double[2];
        for (int k = 0; k < 6; k++) {
            double step = k == 0 ? 10 : 1e-6;
            double[][] moved = new double[2][6];
            for (int side = 0; side < 2; side++) {
                double[] other = mean.clone();
                other[k] += side == 0 ? -step : step;
                OrbitParamsType.EQUINOCTIAL.mapOrbitToArray(withJ2(other, start).propagate(end).getOrbit(), PositionAngleType.MEAN, moved[side], null);
            }
            for (int i = 0; i < 6; i++) {
                double real = (moved[1][i] - moved[0][i]) / (2 * step), size = (i == 0 ? mean[0] : 1) / (k == 0 ? mean[0] : 1);
                worst[0] = Math.max(worst[0], Math.abs(given.getEntry(i, k) - real) / size);
                worst[1] = Math.max(worst[1], Math.abs(whole.getEntry(i, k) - real) / size);
            }
        }
        System.out.printf("F341 osculating elements of DSST after a day: getStateTransitionMatrix is off by up to %.2g, B2 + B1 B2 by %.2g%n", worst[0], worst[1]);
    }

    /** Osculating states in DSST after an event that changes nothing. */
    static void termsAfterEvents() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        for (double days : new double[] {0.9, 2, 5, 8}) {
            Vector3D[] at = new Vector3D[2];
            for (int k = 0; k < 2; k++) {
                var p = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(43200), PropagationType.OSCULATING);
                p.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTThirdBody(CelestialBodyFactory.getMoon(), mu));
                p.setInitialState(new SpacecraftState(new EquinoctialOrbit(4.2164e7, 1e-3, 0, 1e-3, 0, 1, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, mu)), PropagationType.MEAN);
                if (k == 1) p.addEventDetector(new ImpulseManeuver(new DateDetector(start.shiftedBy(86400)), Vector3D.ZERO, 300));
                at[k] = p.propagate(start.shiftedBy(days * 86400)).getPosition();
            }
            System.out.printf("F342 geostationary satellite and Moon in DSST, osculating, impulse of 0 m/s after a day: %.1f days after the start it is %.3g m from where it is without%n", days, at[1].distance(at[0]));
        }
    }

    /** Mean orbits after 10 days with drag or light from an object that was used for a round orbit before, and with a new one. */
    static void pointsOfFirstOrbit() throws Exception {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        for (int kind = 0; kind < 2; kind++) for (double eccentricity : new double[] {0.1, 0.4, 0.7}) {
            Vector3D[] at = new Vector3D[2];
            for (int k = 0; k < 2; k++) {
                var force = kind == 0
                    ? new org.orekit.propagation.semianalytical.dsst.forces.DSSTAtmosphericDrag(new org.orekit.models.earth.atmosphere.SimpleExponentialAtmosphere(earth, 4e-13, 5e5, 6e4), 2.2, 10, mu)
                    : new org.orekit.propagation.semianalytical.dsst.forces.DSSTSolarRadiationPressure(1.5, 10, CelestialBodyFactory.getSun(), earth, mu);
                for (double e : k == 0 ? new double[] {eccentricity} : new double[] {1e-4, eccentricity}) {
                    var p = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(43200), PropagationType.MEAN);
                    p.addForceModel(force);
                    p.setInitialState(new SpacecraftState(new KeplerianOrbit(6.9e6 / (1 - e), e, 1, 0.5, 2, 0.3, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, mu)), PropagationType.MEAN);
                    at[k] = p.propagate(start.shiftedBy(10 * 86400)).getPosition();
                }
            }
            System.out.printf("F430 %s in DSST, eccentricity %.1f, after 10 days: with an object that was used for a round orbit before %.3g m from where it is with a new one%n", kind == 0 ? "drag" : "light", eccentricity, at[1].distance(at[0]));
        }
    }

    /** Fits of a numerical propagation with only the central attraction to exact states of a Keplerian orbit, with derivatives and with differences, and how many states the converters take from a propagator. */
    static void fitsToStates() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        var orbit = new KeplerianOrbit(7e6, 0.01, 1, 0.5, 2, 0.3, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, mu);
        var near = new org.orekit.orbits.CartesianOrbit(new PVCoordinates(orbit.getPosition().add(new Vector3D(100, -50, 80)), orbit.getVelocity()), orbit.getFrame(), start, mu);
        java.util.function.Supplier<PropagatorBuilder> builder = () -> new NumericalPropagatorBuilder(new org.orekit.orbits.CartesianOrbitFactory(near, 1), new DormandPrince853IntegratorBuilder(1e-3, 300, 1e-3));
        for (boolean derivatives : new boolean[] {true, false}) for (double[] c : new double[][] {{0, 300}, {-300, 300}, {-3000, 300}, {-300, -300}, {3000, -300}}) {
            List<SpacecraftState> states = new ArrayList<>();
            for (int i = 0; i <= 10; i++) states.add(new SpacecraftState(orbit.shiftedBy(c[0] + c[1] * i)));
            var converter = derivatives ? new org.orekit.propagation.conversion.JacobianPropagatorConverter(builder.get(), 1e-3, 50) : new org.orekit.propagation.conversion.FiniteDifferencePropagatorConverter(builder.get(), 1e-3, 50);
            String what;
            try {
                var fitted = converter.convert(states, false, List.of());
                what = String.format("%.3g m from the orbit, RMS %.3g", fitted.getInitialState().getPosition().distance(orbit.getPosition()), converter.getRMS());
            } catch (org.hipparchus.exception.MathRuntimeException | OrekitException e) { what = e.getMessage(); }
            System.out.printf("F446 states from %.0f s to %.0f s after the date of the builder in this order, %s: %s%n", c[0], c[0] + 10 * c[1], derivatives ? "JacobianPropagatorConverter" : "FiniteDifferencePropagatorConverter", what);
        }
        for (int n : new int[] {0, 2, 5, 8, 50, 100}) {
            List<Double> asked = new ArrayList<>();
            var source = new KeplerianPropagator(orbit) { @Override public SpacecraftState propagate(AbsoluteDate date) { asked.add(date.durationFrom(start)); if (asked.size() == 1000) throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.SIMPLE_MESSAGE, "stopped here"); return super.propagate(date); } };
            var converter = new org.orekit.propagation.conversion.FiniteDifferencePropagatorConverter(builder.get(), 1e-3, 50);
            try { converter.convert(source, 1000, n, List.of()); } catch (org.hipparchus.exception.MathRuntimeException | OrekitException e) { }
            System.out.printf("F447 %d points over 1000 s: %d states, the last one at %s s%n", n, asked.size(), asked.getLast());
        }
        // a satellite that is pushed 600 s after the date of the builder, with exact positions every 300 s
        for (double speed : new double[] {0, 10}) for (double first : new double[] {300, 900, 6000}) for (boolean filter : new boolean[] {false, true}) {
            java.util.function.Supplier<ImpulseManeuver> push = () -> new ImpulseManeuver(new DateDetector(start.shiftedBy(600)), new Vector3D(speed, 0, 0), 300);
            var truth = new KeplerianPropagator(orbit);
            truth.addEventDetector(push.get());
            var satellite = new org.orekit.estimation.measurements.ObservableSatellite(0);
            List<ObservedMeasurement<?>> seen = new ArrayList<>();
            for (int i = 0; i < 20; i++) seen.add(new org.orekit.estimation.measurements.PositionMeasurement(start.shiftedBy(first + 300 * i), truth.propagate(start.shiftedBy(first + 300 * i)).getPosition(), 1, 1, satellite));
            var pushed = (org.orekit.propagation.conversion.NumericalPropagatorBuilder) builder.get();
            pushed.addImpulseManeuver(push.get());
            String what;
            if (filter) {
                var noise = MatrixUtils.createRealDiagonalMatrix(new double[] {1e4, 1e4, 1e4, 1, 1, 1});
                var kalman = new org.orekit.estimation.sequential.KalmanEstimatorBuilder().addPropagationConfiguration(pushed, new org.orekit.estimation.sequential.ConstantProcessNoise(noise, MatrixUtils.createRealMatrix(6, 6))).build();
                var end = kalman.processMeasurements(seen)[0].getInitialState();
                what = String.format("KalmanEstimator is %.3g m from the satellite at the last position", end.getPosition().distance(truth.propagate(end.getDate()).getPosition()));
            } else {
                var estimator = new BatchLSEstimator(new GaussNewtonOptimizer(), pushed);
                estimator.setParametersConvergenceThreshold(1e-3);
                estimator.setMaxIterations(50);
                estimator.setMaxEvaluations(50);
                seen.forEach(estimator::addMeasurement);
                var end = estimator.estimate()[0].getInitialState();
                what = String.format("BatchLSEstimator is %.3g m from the orbit at the start, RMS %.3g", end.getPosition().distance(orbit.getPosition()), estimator.getOptimum().getRMS());
            }
            System.out.printf("F448 impulse of %.0f m/s after 600 s, positions from %.0f s on: %s%n", speed, first, what);
        }
        // a builder of mean elements with sunlight, of which nothing else is kept
        var known = new org.orekit.propagation.conversion.DSSTPropagatorBuilder(new org.orekit.orbits.EquinoctialOrbitFactory(new EquinoctialOrbit(orbit), 1, PositionAngleType.MEAN), new DormandPrince853IntegratorBuilder(100, 86400, 1),
            PropagationType.OSCULATING, PropagationType.OSCULATING);
        known.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTSolarRadiationPressure(1.3, 10, CelestialBodyFactory.getSun(), new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS,
            Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true)), mu));
        java.util.function.LongSupplier used = () -> { for (int i = 0; i < 5; i++) System.gc(); return Runtime.getRuntime().totalMemory() - Runtime.getRuntime().freeMemory(); };
        long before = 0;
        for (int built = 0; built <= 201; built++) {
            if (built == 1) before = used.getAsLong();
            if (built == 1 || built == 101 || built == 201) System.out.printf("F449 %d propagators built and used for 10 days: observers of the drivers %s, %.1f MB more than after the first%n", built,
                known.getPropagationParametersDrivers().getDrivers().stream().flatMap(d -> d.getRawDrivers().stream()).map(d -> d.getName() + " " + d.getObservers().size()).toList(), (used.getAsLong() - before) / 1e6);
            known.buildPropagator().propagate(start.shiftedBy(864000));
        }
    }

    /** An engine that burns while the function of a detector is positive, along fixed axes, for a satellite that starts some metres from a place. */
    private static NumericalPropagator switching(EventDetector detector, double away) {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6 + away, 1e5, 2e5), new Vector3D(100, 5000, 6500)), gcrf, start, mu);
        double[][] tolerance = ToleranceProvider.getDefaultToleranceProvider(1e-4).getTolerances(orbit, OrbitParamsType.CARTESIAN);
        var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 60, tolerance[0], tolerance[1]), new FrameAlignedProvider(gcrf));
        p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
        p.setInitialState(new SpacecraftState(orbit).withMass(1000));
        p.addForceModel(new NewtonianAttraction(mu));
        p.addForceModel(new org.orekit.forces.maneuvers.Maneuver(null, new org.orekit.forces.maneuvers.trigger.IntervalEventTrigger<>(detector),
            new org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel(100, 300, Vector3D.PLUS_J, "burn")));
        return p;
    }

    /** Matrices with engines that detectors start and stop, with the mass so that they are complete. */
    static void matricesWithDetectors() {
        AbsoluteDate end = AbsoluteDate.J2000_EPOCH.shiftedBy(6000);
        var identity = MatrixUtils.createRealIdentityMatrix(7);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        var stop = new org.orekit.propagation.events.handlers.StopOnEvent();
        // the same burns
        for (var detector : List.of(new LatitudeCrossingDetector(60, 1e-6, earth, 0.5).withHandler(stop), new LatitudeRangeCrossingDetector(60, 1e-6, earth, 0.5, 1.5).withHandler(stop))) {
            var p = switching(detector, 0);
            var harvester = p.setupMatricesComputation("stm", identity, null);
            SpacecraftState last = p.propagate(end);
            System.out.printf("F450 engine started and stopped by %s, after 6000 s: mass %.3f kg, x %.3f m, derivative of x by x %.6f%n", detector.getClass().getSimpleName(), last.getMass(), last.getPosition().getX(),
                harvester.getStateTransitionMatrix(last).getEntry(0, 0));
        }
        java.util.function.Supplier<EventDetector> height = () -> new AltitudeDetector(60, 1e-6, 1e6, earth).withHandler(stop);
        for (int i = 0; i < 6; i++) {
            var p = switching(height.get(), i);
            var harvester = p.setupMatricesComputation("stm", identity, null);
            double found = harvester.getStateTransitionMatrix(p.propagate(end)).getEntry(0, 0);
            double difference = (switching(height.get(), i + 1).propagate(end).getPosition().getX() - switching(height.get(), i - 1).propagate(end).getPosition().getX()) / 2;
            System.out.printf("F451 engine started and stopped at 1000 km, start moved by %d m: derivative of x after 6000 s by x %.4f, by differences %.4f%n", i, found, difference);
        }
        // the same motion without an orbit
        for (boolean matrices : new boolean[] {false, true}) {
            var p = switching(new LatitudeCrossingDetector(60, 1e-6, earth, 0.5).withHandler(stop), 0);
            SpacecraftState first = p.getInitialState();
            p.setOrbitParamsType(null);
            p.setIgnoreCentralAttraction(true);
            p.setInitialState(new SpacecraftState(new org.orekit.utils.AbsolutePVCoordinates(first.getFrame(), first.getPVCoordinates())).withMass(first.getMass()));
            if (matrices) p.setupMatricesComputation("stm", MatrixUtils.createRealIdentityMatrix(6), null);
            String found;
            try { found = "x " + p.propagate(end).getPosition().getX() + " m"; } catch (RuntimeException e) { found = e.toString(); }
            System.out.println("F452 absolute coordinates, NewtonianAttraction and an engine that a detector starts, " + (matrices ? "with" : "without") + " matrices: " + found);
        }
    }

    /** The three events that a propagation found at one perigee, the last one 0.9 ps before the one before it, with an interval between checks that goes by the anomaly. */
    static void engineStaysOff() {
        for (boolean ordered : new boolean[] {true, false}) {
            AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
            var settings = new org.orekit.propagation.events.EventDetectionSettings(org.orekit.propagation.events.intervals.ApsideDetectionAdaptableIntervalFactory.getPeriapsisDetectionAdaptableInterval(), 1e-6, 100);
            var trigger = new org.orekit.forces.maneuvers.trigger.IntervalEventTrigger<>(new ApsideDetector(settings, new org.orekit.propagation.events.handlers.StopOnEvent()));
            var orbit = new KeplerianOrbit(8e6, 0.1, 1, 0, 0, -1, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
            var state = new SpacecraftState(orbit);
            trigger.init(state, start.shiftedBy(7000));
            EventDetector detector = trigger.getEventDetectors().findFirst().orElseThrow();
            AbsoluteDate found = start.shiftedBy(2534);
            org.orekit.time.TimeOffset[] after = {new org.orekit.time.TimeOffset(0, 278963217000182304L), new org.orekit.time.TimeOffset(0, 278967641975668800L), new org.orekit.time.TimeOffset(0, ordered ? 278967641975668801L : 278967641974759296L)};
            for (int k = 0; k < 3; k++) detector.getHandler().eventOccurred(state.shiftedBy(new AbsoluteDate(found, after[k]).durationFrom(start)).withAdditionalData(null), detector, k != 1);
            System.out.printf("F453 engine that starts, stops and starts at one perigee, the last event %s the second one: a second later it is %s%n", ordered ? "after" : "0.9 ps before",
                trigger.isFiring(found.shiftedBy(1.3), new double[0]) ? "on" : "off");
        }
    }

    static void resonanceAfterEvent() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        double mu = Constants.EIGEN5C_EARTH_MU;
        for (PropagationType type : PropagationType.values()) for (double speed : new double[] {0, 50, 200}) {
            var p = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(43200), type);
            p.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTTesseral(FramesFactory.getITRF(IERSConventions.IERS_2010, true), Constants.WGS84_EARTH_ANGULAR_VELOCITY,
                GravityFieldFactory.getConstantUnnormalizedProvider(4, 4, start)));
            p.setAttitudeProvider(new LofOffset(FramesFactory.getGCRF(), LOFType.TNW));
            p.setInitialState(new SpacecraftState(new EquinoctialOrbit(4.2164e7, 1e-3, 0, 1e-3, 0, 1, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, mu)), PropagationType.MEAN);
            p.addEventDetector(new ImpulseManeuver(new DateDetector(start.shiftedBy(3600)), new Vector3D(speed, 0, 0), 300));
            String end;
            try { end = "semi-major axis after a day " + p.propagate(start.shiftedBy(86400)).getOrbit().getA() + " m"; } catch (RuntimeException e) { end = e.toString(); }
            System.out.printf("F343 geostationary satellite and gravity 4x4 in DSST, %s, impulse of %.0f m/s after an hour: %s%n", type, speed, end);
        }
    }

    /** Osculating elements in DSST with a detector that is zero at the start. */
    static void meanFromAnEvent() {
        var field = Binary64Field.getInstance();
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        double[] mean = {7.8e6, 0.01, -0.02, 0.3, 0.4, 5.0};
        for (double days : new double[] {1, -1}) {
            var p = withJ2(mean, start);
            p.addEventDetector(new DateDetector(start).withHandler(new org.orekit.propagation.events.handlers.ContinueOnEvent()));
            String plain, derived;
            try { plain = p.propagate(start.shiftedBy(days * 86400)).getOrbit().getA() + " m"; } catch (RuntimeException e) { plain = e.toString(); }
            var there = new FieldAbsoluteDate<>(field, start);
            var q = new org.orekit.propagation.semianalytical.dsst.FieldDSSTPropagator<>(new org.hipparchus.ode.nonstiff.ClassicalRungeKuttaFieldIntegrator<>(field, new Binary64(3600)), PropagationType.OSCULATING);
            q.addForceModel(p.getAllForceModels().getFirst());
            q.setInitialState(new org.orekit.propagation.FieldSpacecraftState<>(field, withJ2(mean, start).getInitialState()), PropagationType.MEAN);
            q.addEventDetector(new org.orekit.propagation.events.FieldDateDetector<>(there).withHandler(new org.orekit.propagation.events.handlers.FieldContinueOnEvent<>()));
            try { derived = q.propagate(there.shiftedBy(days * 86400)).getOrbit().getA() + " m"; } catch (RuntimeException e) { derived = e.toString(); }
            System.out.println("F429 semi-major axis in DSST after " + days + " days with a detector of the date of the start: " + plain + "; with derivatives " + derived);
        }
    }

    /** Coordinates and values that change at dates, with derivatives. */
    static void fieldOrbits() {
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        var date = new FieldAbsoluteDate<>(field, AbsoluteDate.J2000_EPOCH).shiftedBy(org.hipparchus.analysis.differentiation.Gradient.variable(1, 0, 0.0));
        var spin = new org.orekit.utils.FieldAngularCoordinates<>(field, new org.orekit.utils.AngularCoordinates(Rotation.IDENTITY, Vector3D.PLUS_K));
        var turn = new org.orekit.utils.TimeStampedFieldAngularCoordinates<>(date, spin.getRotation(), spin.getRotationRate(), spin.getRotationAcceleration());
        java.util.function.Function<FieldAbsoluteDate<org.hipparchus.analysis.differentiation.Gradient>, Double> slope = d -> d.durationFrom(AbsoluteDate.J2000_EPOCH).getPartialDerivative(0);
        System.out.println("F321 derivative of the date of angular coordinates by a parameter: " + slope.apply(turn.getDate()) + "; after addOffset " + slope.apply(turn.addOffset(spin).getDate())
            + ", shiftedBy(10) " + slope.apply(turn.shiftedBy(10.0).getDate()) + ", revert " + slope.apply(turn.revert().getDate()));
        // two directions that are parallel but for 1e-11 rad, seen in a frame that turns by 1e-3 rad/s; velocities with an error of 1e-13 m/s
        PVCoordinates u1 = new PVCoordinates(Vector3D.PLUS_I, Vector3D.ZERO), u2 = new PVCoordinates(new Vector3D(1, 1e-11, 0), Vector3D.ZERO);
        PVCoordinates v1 = new PVCoordinates(Vector3D.PLUS_I, new Vector3D(0, -1e-3, 0), new Vector3D(-1e-6, 0, 0)), v2 = new PVCoordinates(new Vector3D(1, 1e-11, 0), new Vector3D(1e-14, -1e-3, 1e-13), new Vector3D(-1e-6, -1e-17, 0));
        System.out.println("F322 rate from two nearly parallel directions, tolerance 1e-9: AngularCoordinates " + new org.orekit.utils.AngularCoordinates(u1, u2, v1, v2, 1e-9).getRotationRate());
        java.util.function.Function<PVCoordinates, org.orekit.utils.FieldPVCoordinates<org.hipparchus.analysis.differentiation.Gradient>> with = pv -> new org.orekit.utils.FieldPVCoordinates<>(field, pv);
        try { System.out.println("F322 the same with FieldAngularCoordinates " + new org.orekit.utils.FieldAngularCoordinates<>(with.apply(u1), with.apply(u2), with.apply(v1), with.apply(v2), 1e-9).getRotationRate().toVector3D()); }
        catch (org.hipparchus.exception.MathRuntimeException e) { System.out.println("F322 the same with FieldAngularCoordinates: " + e.getMessage()); }
        for (boolean same : new boolean[] {true, false}) {
            var map = new org.orekit.utils.FieldTimeSpanMap<>("first", field);
            map.addValidAfter("later", new FieldAbsoluteDate<>(field, AbsoluteDate.J2000_EPOCH), false);
            map.addValidBefore("before", same ? new FieldAbsoluteDate<>(field, AbsoluteDate.J2000_EPOCH) : date, false);
            System.out.println("F323 addValidBefore at the date of a change, " + (same ? "the same" : "other") + " derivatives: a second before it holds \"" + map.get(date.shiftedBy(-1.0)) + "\"");
        }
        var start = new FieldAbsoluteDate<>(field, AbsoluteDate.J2000_EPOCH);
        var last = new org.orekit.utils.FieldTimeSpanMap<>("a", field);
        last.addValidAfter("b", start.shiftedBy(100.0), false);
        last.addValidBetween("c", start, start.shiftedBy(10.0));
        System.out.println("F324 a change 10 s long before the last one of a FieldTimeSpanMap: getLastSpan gives \"" + last.getLastSpan().getData() + "\", which ends " + last.getLastSpan().getEnd().durationFrom(start).getReal()
            + " s after its start; the last one is \"" + last.get(FieldAbsoluteDate.getFutureInfinity(field)) + "\"");
        // the limits for old values count from it
        for (boolean between : new boolean[] {true, false}) {
            var limited = new org.orekit.utils.FieldTimeSpanMap<>("a", field);
            limited.addValidAfter("b", start.shiftedBy(100.0), false);
            limited.addValidAfter("c", start.shiftedBy(200.0), false);
            limited.configureExpunge(4, Double.POSITIVE_INFINITY, org.orekit.utils.ExpungePolicy.EXPUNGE_LATEST);
            if (between) limited.addValidBetween("d", start, start.shiftedBy(10.0));
            else { limited.addValidAfter("d", start, false); limited.addValidAfter("a", start.shiftedBy(10.0), false); }
            StringBuilder left = new StringBuilder();
            for (var span = limited.getFirstSpan(); span != null; span = span.next()) left.append(span.getData());
            System.out.println("F324 with at most four spans, without the latest ones, after " + (between ? "addValidBetween: " : "the same change by addValidAfter: ") + left);
        }
        var map = new org.orekit.utils.FieldTimeSpanMap<>("a", field);
        map.addValidAfter("b", start, false);
        map.addValidAfter("c", start.shiftedBy(1.0), false);
        map.addValidBetween("d", FieldAbsoluteDate.getPastInfinity(field), FieldAbsoluteDate.getFutureInfinity(field));
        System.out.println("F325 one value for ever in a FieldTimeSpanMap that had three: getSpansNumber " + map.getSpansNumber() + ", another one after the first " + map.getFirstSpan().next());
    }

    /** F326 to F329: ephemerides whose segments have several frames, covariances of elements in another frame than the orbit, and centers of frames. */
    static void framesOfMessages() {
        StringBuilder s = new StringBuilder("CCSDS_OEM_VERS = 3.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\n");
        String[][] segments = {{"EARTH", "EME2000"}, {"EARTH", "TOD"}, {"MARS", "TOD"}};
        for (int i = 0; i < 3; i++) {
            s.append("META_START\nOBJECT_NAME = A\nOBJECT_ID = 2100-017A\nCENTER_NAME = " + segments[i][0] + "\nREF_FRAME = " + segments[i][1] + "\nTIME_SYSTEM = UTC\nSTART_TIME = 2021-01-0" + (i + 1) + "T00:00:00\nSTOP_TIME = 2021-01-0" + (i + 1)
                + "T01:00:00\nMETA_STOP\n");
            for (int k = 0; k < 2; k++) s.append("2021-01-0" + (i + 1) + "T0" + k + ":00:00 7000 " + k + "00 0 0 5 5\n");
        }
        Oem oem = oem(s.toString());
        var satellite = oem.getSatellites().values().iterator().next().getPropagator();
        Frame gcrf = FramesFactory.getGCRF();
        for (int i = 0; i < 2; i++) {
            AbsoluteDate t = oem.getSegments().get(i).getStart().shiftedBy(600);
            System.out.println("F326 velocity in GCRF from segment " + (i + 1) + " in " + segments[i][1] + ": getVelocity differs from getPVCoordinates by "
                + Vector3D.distance(satellite.getVelocity(t, gcrf), satellite.getPVCoordinates(t, gcrf).getVelocity()) + " m/s");
        }

        Frame eme = FramesFactory.getEME2000();
        AbsoluteDate date = new AbsoluteDate(2021, 1, 1, TimeScalesFactory.getUTC());
        Frame turned = new Frame(eme, new Transform(date, new Rotation(Vector3D.PLUS_I, 0.5, RotationConvention.FRAME_TRANSFORM)), "turned", true);
        var orbit = new KeplerianOrbit(7e6, 0.01, 1, 0.5, 2, 1, PositionAngleType.TRUE, eme, date, Constants.EIGEN5C_EARTH_MU);
        // an uncertain node and nothing else, in the turned frame
        double[][] node = new double[6][6];
        node[4][4] = 1e-6;
        var elements = new StateCovariance(new org.hipparchus.linear.Array2DRowRealMatrix(node), date, turned, OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE);
        // the same with the orbit in the frame of the covariance
        var given = elements.changeCovarianceFrame(orbit, eme).changeCovarianceType(orbit, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
        var right = elements.changeCovarianceFrame(orbit.inFrame(turned), eme).changeCovarianceType(orbit, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
        System.out.println("F327 deviations of the position from a covariance of elements in a turned frame, with the orbit in EME2000: " + deviations(given.getMatrix()) + ", with it in the turned frame: " + deviations(right.getMatrix()));

        for (Frame f : List.of(FramesFactory.getITRF(IERSConventions.IERS_2010, true), FramesFactory.getITRF(ITRFVersion.ITRF_2014, IERSConventions.IERS_2010, true)))
            System.out.println("F328 center of " + f + ": " + org.orekit.files.ccsds.definitions.CenterName.guessCenter(f));

        var mars = oem.getSegments().get(2);
        AbsoluteDate t = mars.getStart();
        Vector3D p = mars.getCoordinates().getFirst().getPosition();
        System.out.println("F329 frame around Mars is the same when asked for again: " + (mars.getFrame() == mars.getFrame()) + "; a point in the one, seen from the other, is moved by "
            + Vector3D.distance(p, mars.getFrame().getStaticTransformTo(mars.getFrame(), t).transformPosition(p)) + " m");
    }

    /** F330 and F331: messages whose dates are those of the clock of a satellite, or count from an event. */
    static void clockOfASatellite() {
        String ocm = "CCSDS_OCM_VERS = 3.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nEPOCH_TZERO = 2021-01-01T00:00:00\nTIME_SYSTEM = SCLK\nSCLK_OFFSET_AT_EPOCH = 1000\nSCLK_SEC_PER_SI_SEC = 1\nMETA_STOP\n"
            + "TRAJ_START\nTRAJ_TYPE = CARTPV\n1060 7000 0 0 0 7 0\n1120 7000 420 0 0 7 0\nTRAJ_STOP\nMAN_START\nMAN_ID = M\nMAN_DEVICE_ID = T\nMAN_COMPOSITION = TIME_RELATIVE,DV_X,DV_Y,DV_Z\nMAN_UNITS = [km/s,km/s,km/s]\n60 0 0 1\nMAN_STOP\n";
        AbsoluteDate zero = new AbsoluteDate(2021, 1, 1, TimeScalesFactory.getUTC());
        var parser = parsers().buildOcmParser();
        Ocm m = parser.parseMessage(text(ocm));
        StringBuilder b = new StringBuilder();
        try { new WriterBuilder().buildOcmWriter().writeMessage(new KvnGenerator(b, 1, "x", 1e6, 0), m); } catch (IOException e) { throw new UncheckedIOException(e); }
        String again = b.toString();
        System.out.println("F330 the clock shows 1060 a minute after EPOCH_TZERO; read as " + m.getData().getTrajectoryBlocks().getFirst().getStart().durationFrom(zero) + " s after it, written as " + lines(b, "7000.0"));
        System.out.println("F330 a manoeuvre with TIME_RELATIVE = 60 s is read as " + m.getData().getManeuverBlocks().getFirst().getManeuvers().getFirst().getDate().durationFrom(zero) + " s after EPOCH_TZERO, and written as " + lines(b, " 1.0\n", "0.0 0.0 1.0"));
        show("F331 the same message as Orekit writes it, read again", s -> parsers().buildOcmParser().parseMessage(text(s)).getData().getTrajectoryBlocks().size() + " trajectories", again);
    }

    static void geodeticTrajectories() {
        String head = "CCSDS_OCM_VERS = 3.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nEPOCH_TZERO = 2021-01-01T00:00:00\nMETA_STOP\n";
        String geodetic = "TRAJ_START\nTRAJ_REF_FRAME = ITRF2014\nTRAJ_TYPE = GEODETIC\n0 10 20 0 90 500 7\nTRAJ_STOP\n", cartesian = "TRAJ_START\nTRAJ_TYPE = CARTPV\n0 7000 0 0 0 7 0\nTRAJ_STOP\n";
        for (boolean last : new boolean[] {true, false}) show("F332 an OCM whose geodetic trajectory comes " + (last ? "last" : "first") + ", its position", s -> {
            var blocks = parsers().withMu(Constants.EIGEN5C_EARTH_MU).withEquatorialRadius(Constants.WGS84_EARTH_EQUATORIAL_RADIUS).withFlattening(Constants.WGS84_EARTH_FLATTENING).buildOcmParser().parseMessage(text(s)).getData().getTrajectoryBlocks();
            return (last ? blocks.getLast() : blocks.getFirst()).getCoordinates().getFirst().getPosition().toString();
        }, head + (last ? cartesian + geodetic : geodetic + cartesian));
    }

    static void segmentWithoutData() {
        String part = "META_START\nOBJECT_NAME = A\nOBJECT_ID = 2020-001A\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nTIME_SYSTEM = UTC\nSTART_TIME = 2021-01-01T00:0%1$d:00\nSTOP_TIME = 2021-01-01T00:0%1$d:10\nATTITUDE_TYPE = QUATERNION\nMETA_STOP\n";
        String text = "CCSDS_AEM_VERS = 2.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\n" + part.formatted(0) + "DATA_START\n2021-01-01T00:00:00 0 0 0 1\n2021-01-01T00:00:10 0 0 1 0\nDATA_STOP\n" + part.formatted(5) + "DATA_STOP\n";
        show("F333 attitudes of two AEM segments, the second from 00:05:00 on with an end of data but no start and no lines", s -> parsers().buildAemParser().parseMessage(text(s)).getSegments().stream()
            .map(p -> p.getAngularCoordinates().stream().map(a -> a.getDate().toString().substring(11, 19)).toList().toString()).toList(), text);
    }

    /** Angles of the same rotation, NaN, before and after Java compiles the code. */
    static void signOfNoAngle() {
        var changes = new ArrayList<String>();
        double last = 0;
        for (int i = 0; i < 300000; i++) {
            double angle = new Rotation(RotationOrder.YZX, RotationConvention.FRAME_TRANSFORM, 0.1, Double.NaN, 0.3).getAngles(RotationOrder.YZX, RotationConvention.FRAME_TRANSFORM)[1];
            if (angle != last) changes.add(FastMath.toDegrees(angle) + " from call " + (i + 1) + " on");
            last = angle;
        }
        System.out.println("F334 second angle of one and the same rotation made from 0.1, NaN and 0.3: " + String.join(", ", changes));
    }

    private static String deviations(org.hipparchus.linear.RealMatrix c) { return String.format("%.0f, %.0f and %.0f m", Math.sqrt(c.getEntry(0, 0)), Math.sqrt(c.getEntry(1, 1)), Math.sqrt(c.getEntry(2, 2))); }

    /** F335. Stop after observing the same date four times. */
    static void zeroApsideInterval() {
        var date = AbsoluteDate.J2000_EPOCH;
        var orbit = new KeplerianOrbit(7e6, 0.01, 1, 0, 0.3, 0, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, 3.986004415e14);
        var p = new KeplerianPropagator(orbit);
        var interval = org.orekit.propagation.events.intervals.ApsideDetectionAdaptableIntervalFactory.getPeriapsisDetectionAdaptableInterval();
        class Observed extends RuntimeException { }
        int[] calls = {0};
        p.addEventDetector(new ApsideDetector(orbit).withThreshold(1e-13).withMaxCheck((s, forward) -> {
            double dt = interval.currentInterval(s, forward);
            System.out.println("F335 check " + ++calls[0] + " at " + s.getDate().durationFrom(date) + " s, interval " + dt);
            if (calls[0] == 4) throw new Observed();
            return dt;
        }));
        try { p.propagate(date.shiftedBy(-1e-10)); } catch (Observed e) { }
    }

    private static String shown(java.util.function.Supplier<Object> f) { try { return String.valueOf(f.get()); } catch (RuntimeException e) { return e.getClass().getSimpleName() + ": " + e.getMessage(); } }

    /** Patera's integral on the edge of the disk with the exact factor (last 0), or with the series that Orekit takes and the last term over `last`. */
    private static double paterasEdge(double miss, double sigma, double radius, double last) {
        org.hipparchus.analysis.UnivariateFunction f = t -> {
            double x = miss + radius * Math.cos(t), y = radius * Math.sin(t), q = (x * x + y * y) / (2 * sigma * sigma);
            double factor = last == 0 ? q == 0 ? 1 : -Math.expm1(-q) / q : 1 - q * (0.5 - q * (1.0 / 6 - q * (1.0 / 24 - q / last)));
            return radius * (miss * Math.cos(t) + radius) / (2 * sigma * sigma) * factor;
        };
        return new org.hipparchus.analysis.integration.IterativeLegendreGaussIntegrator(40, 1e-13, 1e-16).integrate(10_000_000, f, 0, 2 * Math.PI) / (2 * Math.PI);
    }

    static void fieldCollisionMethods() {
        var patera = new org.orekit.ssa.collision.shorttermencounter.probability.twod.Patera2005();
        var alfano = new org.orekit.ssa.collision.shorttermencounter.probability.twod.Alfano2005();
        var laas = new org.orekit.ssa.collision.shorttermencounter.probability.twod.Laas2015();
        var chan = new org.orekit.ssa.collision.shorttermencounter.probability.twod.Chan1997();

        for (double accuracy : new double[] {1e-3, 1e-30}) {
            var loose = new org.orekit.ssa.collision.shorttermencounter.probability.twod.Laas2015(accuracy, 37_000);
            var plain = loose.compute(50.0, 0.0, 100.0, 200.0, 10.0);
            var field = loose.compute(new Binary64(50.0), new Binary64(0.0), new Binary64(100.0), new Binary64(200.0), new Binary64(10.0));
            System.out.printf("F364 Laas2015 with an accuracy of %.0e: from %.6e to %.6e; with derivatives from %.6e to %.6e%n", accuracy, plain.getLowerLimit(), plain.getUpperLimit(), field.getLowerLimit().getReal(), field.getUpperLimit().getReal());
        }

        Binary64[] x = {new Binary64(40.0), new Binary64(15.0), new Binary64(1.0), new Binary64(1.0), new Binary64(39.0)};
        System.out.printf("F365 Patera2005: %.6e, with derivatives %.6e, with the integrator that it should take %.6e; finely %.6e%n", patera.compute(40.0, 15.0, 1.0, 1.0, 39.0).getValue(), patera.compute(x[0], x[1], x[2], x[3], x[4]).getValue().getReal(),
            patera.compute(x[0], x[1], x[2], x[3], x[4], new org.hipparchus.analysis.integration.FieldTrapezoidIntegrator<>(Binary64Field.getInstance(), 5, 64), 50_000).getValue().getReal(),
            patera.compute(40.0, 15.0, 1.0, 1.0, 39.0, new org.hipparchus.analysis.integration.TrapezoidIntegrator(1e-12, 1e-30, 10, 40), 10_000_000).getValue());

        for (double sigma : new double[] {15, 10, 8, 6})
            System.out.printf("F366 Patera2005 at a miss distance of 10 m, radius 10 m, errors %.0f m: %s; right is %.6f, the series gives %.6f with 720 and %.6f with 120%n", sigma, shown(() -> String.format("%.6f", patera.compute(10.0, 0.0, sigma, sigma, 10.0).getValue())),
                paterasEdge(10, sigma, 10, 0), paterasEdge(10, sigma, 10, 720), paterasEdge(10, sigma, 10, 120));

        // the density hardly changes where the disk is thinner, so that a normal distribution along y remains
        System.out.printf("F367 Alfano2005: %.10f, with derivatives %.10f; right is %.10f%n", alfano.compute(0.0, 0.0, 0.005, 50.0, 50.0).getValue(),
            alfano.compute(new Binary64(0.0), new Binary64(0.0), new Binary64(0.005), new Binary64(50.0), new Binary64(50.0)).getValue().getReal(),
            org.hipparchus.special.Erf.erf(Math.sqrt(0.5)) - 2 * Math.exp(-0.5) / Math.sqrt(2 * Math.PI) * 0.005 * 0.005 / (2 * 50.0 * 50.0));

        for (double at : new double[] {0, 1e-200, 1e-9}) System.out.printf("F368 slope of erf at %.0e: %.6f, of erfc %.6f%n", at, org.hipparchus.special.Erf.erf(Gradient.variable(1, 0, at)).getPartialDerivative(0), org.hipparchus.special.Erf.erfc(Gradient.variable(1, 0, at)).getPartialDerivative(0));
        for (double ym : new double[] {8 - 1e-6, 8, 8 + 1e-6}) System.out.printf("F368 derivative of Alfano2005 by ym at %.6f: %.6e, from differences %.6e%n", ym,
            alfano.compute(Gradient.constant(1, 10.0), Gradient.variable(1, 0, ym), Gradient.constant(1, 25.0), Gradient.constant(1, 35.0), Gradient.constant(1, 8.0)).getValue().getPartialDerivative(0),
            (alfano.compute(10.0, ym + 1e-3, 25.0, 35.0, 8.0).getValue() - alfano.compute(10.0, ym - 1e-3, 25.0, 35.0, 8.0).getValue()) / 2e-3);

        for (int minimum : new int[] {1, 2}) {
            var plain = new org.hipparchus.analysis.integration.SimpsonIntegrator(minimum, 64);
            var field = new org.hipparchus.analysis.integration.FieldSimpsonIntegrator<>(Binary64Field.getInstance(), minimum, 64);
            System.out.println("F369 Simpson with a minimum of " + minimum + ": x " + shown(() -> plain.integrate(100, t -> t, 0, 1)) + " after " + plain.getEvaluations() + ", x^3 + 1 " + shown(() -> plain.integrate(100, t -> t * t * t + 1, 0, 1))
                + "; with derivatives, x " + shown(() -> field.integrate(100, t -> t, Binary64.ZERO, Binary64.ONE)));
        }

        System.out.println("F370 36 m apart, radius 50 m: Laas2015 " + shown(() -> { var p = laas.compute(30.0, 20.0, 0.1, 0.2, 50.0); return p.getValue() + " from " + p.getLowerLimit() + " to " + p.getUpperLimit(); }) + ", Chan1997 " + shown(() -> chan.compute(30.0, 20.0, 0.1, 0.2, 50.0).getValue())
            + ", Alfano2005 " + shown(() -> alfano.compute(30.0, 20.0, 0.1, 0.2, 50.0).getValue()) + ", Patera2005 " + shown(() -> patera.compute(30.0, 20.0, 0.1, 0.2, 50.0).getValue()));
        System.out.println("F371 1 m apart, radius 90 m: Laas2015 " + shown(() -> laas.compute(1.0, 0.0, 1.0, 2.0, 90.0).getValue()) + ", Alfano2005 " + shown(() -> alfano.compute(1.0, 0.0, 1.0, 2.0, 90.0).getValue()) + ", Patera2005 " + shown(() -> patera.compute(1.0, 0.0, 1.0, 2.0, 90.0).getValue()));
    }

    static void fieldEncounter() {
        // F372: FieldShortTermEncounter2DDefinition.computeProjectedAndDiagonalizedCombinedPositionalCovarianceMatrix()
        // evaluates sqrt(((sx2 - sy2)/2)^2 + cross^2) at 0 for isotropic projected covariance, giving NaN derivatives.
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        FieldAbsoluteDate<Gradient> tca = FieldAbsoluteDate.getJ2000Epoch(field);
        var o1 = new FieldCartesianOrbit<>(new FieldPVCoordinates<>(
            new FieldVector3D<>(field, new Vector3D(0, -7.0e6, 0)),
            new FieldVector3D<>(field, new Vector3D(7500, 0, 0))), gcrf, tca, Gradient.constant(1, mu));
        var o2 = new FieldCartesianOrbit<>(new FieldPVCoordinates<>(
            new FieldVector3D<>(field, new Vector3D(20, -7.0e6, 0)),
            new FieldVector3D<>(field, new Vector3D(7500, 0, 7500))), gcrf, tca, Gradient.constant(1, mu));
        Gradient sigma = Gradient.variable(1, 0, 50.0);
        Gradient var = sigma.square();
        Gradient[][] mIso = MathArrays.buildArray(field, 6, 6);
        for (int i = 0; i < 3; i++) mIso[i][i] = var;
        for (int i = 3; i < 6; i++) mIso[i][i] = Gradient.constant(1, 1.0);
        var cIso = new FieldStateCovariance<>(new Array2DRowFieldMatrix<>(field, mIso, false), tca, gcrf,
            OrbitParamsType.CARTESIAN, PositionAngleType.MEAN);
        var defIso = new org.orekit.ssa.collision.shorttermencounter.probability.twod.FieldShortTermEncounter2DDefinition<>(
            o1, cIso, o2, cIso, Gradient.constant(1, 10.0), org.orekit.frames.encounter.EncounterLOFType.DEFAULT, 1e-6);
        var chan = new org.orekit.ssa.collision.shorttermencounter.probability.twod.Chan1997();
        var projIso = defIso.computeProjectedCombinedPositionalCovarianceMatrix();
        var diagIso = defIso.computeProjectedAndDiagonalizedCombinedPositionalCovarianceMatrix();
        var pIso = chan.compute(defIso, 1e-15).getValue();
        // Compare against finite difference with respect to sigma
        double h = 1e-3;
        var pPlus = chan.compute(20.0, 0.0, Math.sqrt(2) * (50.0 + h), Math.sqrt(2) * (50.0 + h), 10.0).getValue();
        var pMinus = chan.compute(20.0, 0.0, Math.sqrt(2) * (50.0 - h), Math.sqrt(2) * (50.0 - h), 10.0).getValue();
        double fd = (pPlus - pMinus) / (2 * h);
        System.out.printf("F372 isotropic covariance sigma=50 m (proj=[%.1f,%.1f;%.1f]): eigX=%.1f (d=%s), Chan1997 P=%.6e (dP/dsigma=%s, finite diff=%.6e)%n",
            projIso.getEntry(0, 0).getReal(), projIso.getEntry(1, 1).getReal(), projIso.getEntry(0, 1).getReal(),
            diagIso.getEntry(0, 0).getReal(), diagIso.getEntry(0, 0).getPartialDerivative(0),
            pIso.getReal(), pIso.getPartialDerivative(0), fd);

        // F373: FieldShortTermEncounter2DDefinition.toEncounter() hardcodes EncounterLOFType.DEFAULT and tcaTolerance=1e-6.
        var bField = Binary64Field.getInstance();
        FieldAbsoluteDate<Binary64> bTca = FieldAbsoluteDate.getJ2000Epoch(bField);
        var bo1 = new FieldCartesianOrbit<>(new FieldPVCoordinates<>(
            new FieldVector3D<>(bField, new Vector3D(7.0e6, 0, 0)),
            new FieldVector3D<>(bField, new Vector3D(0, 7500, 100))), gcrf, bTca, new Binary64(mu));
        var bo2 = new FieldCartesianOrbit<>(new FieldPVCoordinates<>(
            new FieldVector3D<>(bField, new Vector3D(7.0e6 + 20, 15, 0)),
            new FieldVector3D<>(bField, new Vector3D(0, -7500, 200))), gcrf, bTca, new Binary64(mu));
        var bc = Fieldifier.fieldify(bField, new StateCovariance(MatrixUtils.createRealIdentityMatrix(6).scalarMultiply(100.0), AbsoluteDate.J2000_EPOCH, LOFType.QSW_INERTIAL));
        var valDef = new org.orekit.ssa.collision.shorttermencounter.probability.twod.FieldShortTermEncounter2DDefinition<>(
            bo1, bc, bo2, bc, new Binary64(10.0), org.orekit.frames.encounter.EncounterLOFType.VALSECCHI, 1e-6);
        String beforeFrame = valDef.getEncounterFrame().getClass().getSimpleName();
        String afterFrame = valDef.toEncounter().getEncounterFrame().getClass().getSimpleName();

        var bo2Shift = new FieldCartesianOrbit<>(new FieldPVCoordinates<>(
            new FieldVector3D<>(bField, new Vector3D(7.0e6 + 20, 15, 0)),
            new FieldVector3D<>(bField, new Vector3D(0, -7500, 200))), gcrf, bTca.shiftedBy(5e-4), new Binary64(mu));
        var tolDef = new org.orekit.ssa.collision.shorttermencounter.probability.twod.FieldShortTermEncounter2DDefinition<>(
            bo1, bc, bo2Shift, bc, new Binary64(10.0), org.orekit.frames.encounter.EncounterLOFType.DEFAULT, 1e-3);
        String tolErr;
        try {
            tolDef.toEncounter();
            tolErr = "succeeded";
        } catch (RuntimeException e) {
            tolErr = e.getClass().getSimpleName() + ": " + e.getMessage();
        }
        System.out.printf("F373 toEncounter(): frame %s -> %s; dt=5e-4 s with tol=1e-3 -> %s%n", beforeFrame, afterFrame, tolErr);
    }

    /** Numerical propagation with derivatives. */
    private static org.orekit.propagation.numerical.FieldNumericalPropagator<Gradient> integrated(Gradient mu) {
        var field = mu.getField();
        var zero = field.getZero();
        var orbit = new org.orekit.orbits.FieldCartesianOrbit<>(new org.orekit.utils.FieldPVCoordinates<>(new FieldVector3D<>(zero.add(7.0e6), zero, zero), new FieldVector3D<>(zero, zero.add(7500.0), zero.add(100.0))),
            FramesFactory.getGCRF(), FieldAbsoluteDate.getJ2000Epoch(field), mu);
        var made = new org.orekit.propagation.numerical.FieldNumericalPropagator<>(new org.hipparchus.ode.nonstiff.ClassicalRungeKuttaFieldIntegrator<>(field, zero.add(10.0)));
        made.setOrbitParamsType(org.orekit.orbits.OrbitParamsType.CARTESIAN);
        made.setInitialState(new org.orekit.propagation.FieldSpacecraftState<>(orbit));
        return made;
    }

    static void fieldNumericalPropagation() {
        var field = GradientField.getField(1);
        var zero = field.getZero();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var start = FieldAbsoluteDate.getJ2000Epoch(field);
        var later = start.shiftedBy(60.0);
        java.util.function.ToDoubleFunction<org.orekit.propagation.FieldSpacecraftState<Gradient>> x = s -> s.getPosition().getX().getReal();
        double more = x.applyAsDouble(integrated(zero.add(mu * (1 + 1e-6))).propagate(later)), less = x.applyAsDouble(integrated(zero.add(mu * (1 - 1e-6))).propagate(later));
        System.out.println("F417 derivative of x by mu after 60 s: " + integrated(Gradient.variable(1, 0, mu)).propagate(later).getPosition().getX().getPartialDerivative(0) + ", from differences " + (more - less) / (2e-6 * mu));
        for (int count = 1; count < 3; count++) {
            int n = count;
            var numbers = new Gradient[n];
            java.util.Arrays.fill(numbers, field.getOne());
            var p = integrated(zero.add(mu));
            p.setInitialState(p.getInitialState().addAdditionalData("more", numbers));
            p.addAdditionalDerivativesProvider(new org.orekit.propagation.integration.FieldAdditionalDerivativesProvider<>() {
                @Override public String getName() { return "more"; }
                @Override public int getDimension() { return n; }
                @Override public org.orekit.propagation.integration.FieldCombinedDerivatives<Gradient> combinedDerivatives(org.orekit.propagation.FieldSpacecraftState<Gradient> s) {
                    return new org.orekit.propagation.integration.FieldCombinedDerivatives<>(numbers.clone(), null);
                }
            });
            p.addEventDetector(new org.orekit.propagation.events.FieldDateDetector<>(field, start.shiftedBy(30.0)).withHandler((s, d, up) -> org.hipparchus.ode.events.Action.RESET_STATE));
            String what;
            try { what = "arrives with " + p.propagate(later).getAdditionalState("more")[0].getReal(); } catch (RuntimeException e) { what = e.toString(); }
            System.out.println("F418 RESET_STATE with a provider of " + n + " derivative(s): " + what);
        }
        var turning = integrated(zero.add(mu));
        turning.setInitialState(turning.getInitialState().addAdditionalData("one", zero));
        turning.setAttitudeProvider(new org.orekit.attitudes.LofOffset(FramesFactory.getGCRF(), org.orekit.frames.LOFType.QSW));
        boolean[] seen = {false};
        turning.addEventDetector(new org.orekit.propagation.events.FieldFunctionalDetector<>(field).withFunction(s -> {
            if (!seen[0]) System.out.println("F419 the state of a detector has the data: " + s.hasAdditionalData("one") + ", spin " + s.getAttitude().getSpin().getNorm().getReal() + " rad/s");
            seen[0] = true;
            return zero.add(1.0);
        }));
        var stored = turning.getEphemerisGenerator();
        System.out.println("F419 the state at the end has them: " + turning.propagate(later).hasAdditionalData("one") + ", spin " + turning.getInitialState().getAttitude().getSpin().getNorm().getReal() + " rad/s");
        var ephemeris = stored.getGeneratedEphemeris();
        var before = ephemeris.propagate(start.shiftedBy(10.0)).getAttitude().getRotation().toRotation();
        ephemeris.setAttitudeProvider(new org.orekit.attitudes.FrameAlignedProvider(FramesFactory.getGCRF()));
        System.out.println("F420 another law turns the satellite of the ephemeris by " + Rotation.distance(before, ephemeris.propagate(start.shiftedBy(10.0)).getAttitude().getRotation().toRotation()) + " rad");
        var ignoring = integrated(zero.add(mu));
        ignoring.setIgnoreCentralAttraction(true);
        System.out.println("F421 after setIgnoreCentralAttraction(true) there is still " + ignoring.getAllForceModels().getFirst().getClass().getSimpleName() + ", x after 60 s " + x.applyAsDouble(ignoring.propagate(later)));
        var free = new org.orekit.propagation.numerical.FieldNumericalPropagator<>(new org.hipparchus.ode.nonstiff.ClassicalRungeKuttaFieldIntegrator<>(field, zero.add(10.0)));
        free.setIgnoreCentralAttraction(true);
        free.removeForceModels();
        free.setOrbitParamsType(null);
        String way;
        try {
            free.setInitialState(new org.orekit.propagation.FieldSpacecraftState<>(new org.orekit.utils.FieldAbsolutePVCoordinates<>(FramesFactory.getGCRF(), start, new FieldVector3D<>(zero.add(7.0e6), zero, zero), new FieldVector3D<>(zero, zero.add(7500.0), zero))));
            way = "is accepted";
        } catch (RuntimeException e) { way = e.toString(); }
        System.out.println("F422 a state without an orbit and without a central body: " + way);
        var growing = integrated(zero.add(mu));
        growing.setInitialState(growing.getInitialState().addAdditionalData("early", zero).addAdditionalData("late", zero));
        var generator = growing.getEphemerisGenerator();
        for (String name : new String[] {"early", "late"}) {
            growing.addAdditionalDerivativesProvider(new org.orekit.propagation.integration.FieldAdditionalDerivativesProvider<Gradient>() {
                @Override public String getName() { return name; }
                @Override public int getDimension() { return 1; }
                @Override public org.orekit.propagation.integration.FieldCombinedDerivatives<Gradient> combinedDerivatives(org.orekit.propagation.FieldSpacecraftState<Gradient> s) {
                    return new org.orekit.propagation.integration.FieldCombinedDerivatives<>(new Gradient[] {zero.add(1.0)}, null);
                }
            });
            if (name.equals("early")) growing.propagate(later);
        }
        System.out.println("F423 an ephemeris after another equation: \"late\" is " + java.util.Arrays.toString((Object[]) generator.getGeneratedEphemeris().propagate(start.shiftedBy(10.0)).getAdditionalData("late")));
        // a law that fails 25 s after the start, once
        boolean[] broken = {true};
        var law = new org.orekit.attitudes.LofOffset(FramesFactory.getGCRF(), org.orekit.frames.LOFType.QSW) {
            @Override public <T extends org.hipparchus.CalculusFieldElement<T>> org.hipparchus.geometry.euclidean.threed.FieldRotation<T> getAttitudeRotation(org.orekit.utils.FieldPVCoordinatesProvider<T> path, FieldAbsoluteDate<T> at, Frame frame) {
                if (broken[0] && at.toAbsoluteDate().durationFrom(AbsoluteDate.J2000_EPOCH) > 25) throw new org.orekit.errors.OrekitException(org.orekit.errors.OrekitMessages.INTERNAL_ERROR, "no attitude");
                return super.getAttitudeRotation(path, at, frame);
            }
        };
        var failing = integrated(zero.add(mu));
        failing.setInitialState(failing.getInitialState().addAdditionalData("more", zero));
        failing.setAttitudeProvider(law);
        List<Double> spins = new ArrayList<>();
        failing.addAdditionalDerivativesProvider(new org.orekit.propagation.integration.FieldAdditionalDerivativesProvider<>() {
            @Override public String getName() { return "more"; }
            @Override public int getDimension() { return 1; }
            @Override public void init(org.orekit.propagation.FieldSpacecraftState<Gradient> s, FieldAbsoluteDate<Gradient> target) { spins.add(s.getAttitude().getSpin().getNorm().getReal()); }
            @Override public org.orekit.propagation.integration.FieldCombinedDerivatives<Gradient> combinedDerivatives(org.orekit.propagation.FieldSpacecraftState<Gradient> s) {
                return new org.orekit.propagation.integration.FieldCombinedDerivatives<>(new Gradient[] {zero.add(1.0)}, null);
            }
        });
        var part = failing.getEphemerisGenerator();
        try { failing.propagate(later); } catch (org.orekit.errors.OrekitException e) { way = e.getMessage(); }
        double spin = part.getGeneratedEphemeris().propagate(start.shiftedBy(5.0)).getAttitude().getSpin().getNorm().getReal();
        broken[0] = false;
        failing.propagate(later);
        System.out.println("F424 spin that an equation is told at the start of a propagation that fails, and of the next one: " + spins + " rad/s; in the ephemeris of the first " + spin + " rad/s");
        // from 0 to 60 s, and then a propagation that fails at its start
        var early = integrated(zero.add(mu));
        early.setAttitudeProvider(law);
        var whole = early.getEphemerisGenerator();
        early.propagate(later);
        double right = whole.getGeneratedEphemeris().getMinDate().durationFrom(start).getReal(), there0 = whole.getGeneratedEphemeris().propagate(start).getPosition().getY().getReal();
        broken[0] = true;
        try { early.propagate(start.shiftedBy(200.0)); } catch (org.orekit.errors.OrekitException e) { way = e.getMessage(); }
        broken[0] = false;
        var moved = whole.getGeneratedEphemeris();
        double y0 = moved.propagate(moved.getMinDate()).getPosition().getY().getReal();
        System.out.println("F425 an ephemeris begins " + right + " s after the start of the propagation with y = " + there0 + " m, after another one that failed at once " + moved.getMinDate().durationFrom(start).getReal() + " s after it with y = " + y0 + " m");
    }

    static void fieldMessages() {
        Frame gcrf = FramesFactory.getGCRF();
        var utc = TimeScalesFactory.getUTC();
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        Gradient zero = field.getZero();
        double bstar = 1e-3, day = 86400;
        java.util.function.DoubleFunction<TLE> plain = b -> new TLE(1, 'U', 2000, 1, "A", 0, 1, AbsoluteDate.J2000_EPOCH, 15.5 * Math.PI / 43200, 0, 0, 1e-3, 0.9, 1, 1, 1, 1, b, utc);
        TLE t = plain.apply(bstar);
        var tle = new org.orekit.propagation.analytical.tle.FieldTLE<>(1, 'U', 2000, 1, "A", 0, 1, new FieldAbsoluteDate<>(field, t.getDate()), zero.add(t.getMeanMotion()), zero, zero, zero.add(t.getE()), zero.add(t.getI()),
            zero.add(t.getPerigeeArgument()), zero.add(t.getRaan()), zero.add(t.getMeanAnomaly()), 1, Gradient.variable(1, 0, bstar), utc);
        var satellite = org.orekit.propagation.analytical.tle.FieldTLEPropagator.selectExtrapolator(tle);
        java.util.function.DoubleFunction<Vector3D> after = b -> TLEPropagator.selectExtrapolator(plain.apply(b)).propagate(t.getDate().shiftedBy(day)).getPosition();
        Vector3D slope = after.apply(bstar + 1e-7).subtract(after.apply(bstar - 1e-7)).scalarMultiply(1 / 2e-7);
        var there = satellite.propagate(new FieldAbsoluteDate<>(field, t.getDate().shiftedBy(day))).getPosition();
        System.out.println("F426 derivative of x after a day by B*: " + there.getX().getPartialDerivative(0) + " m, from differences " + slope.getX() + " m");

        Frame teme = FramesFactory.getTEME();
        for (double a : new double[] {7.2e6, 2.0e7}) {
            var high = new org.orekit.propagation.FieldSpacecraftState<>(field, new SpacecraftState(new CartesianOrbit(new KeplerianOrbit(a, 0.01, 0.9, 1, 1, 1, PositionAngleType.MEAN, teme, t.getDate(), 3.986008e14))));
            var changed = org.orekit.propagation.analytical.tle.FieldTLEPropagator.selectExtrapolator(tle);
            changed.resetInitialState(high);
            System.out.println("F428 low satellite with a new state at " + a + " m: at the same date it is " + changed.propagate(high.getDate()).getPosition().subtract(high.getPosition()).getNorm().getReal() + " m away from there");
        }

        TimeScales scales = DataContext.getDefault().getTimeScales();
        GNSSDate toe = new GNSSDate(2253, 432000, SatelliteSystem.GPS, scales);
        var k = new KeplerianOrbit(2.656e7, 0.01, 0.96, 1, 1, 1, PositionAngleType.MEAN, gcrf, toe.getDate(), 3.986005e14);
        double hour = 3600, corrected = 4e-9;
        Frame earth = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        java.util.function.DoubleFunction<GPSLegacyNavigationMessage> message = dn -> new GPSLegacyNavigationMessage(scales, "LNAV", 1, toe, k, 0, dn, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, toe, 0, 0, 0, 0, 0, 0, 0);
        Gradient[] more = org.hipparchus.util.MathArrays.buildArray(field, org.orekit.propagation.analytical.gnss.data.NonKeplerianDriversFactory.SIZE);
        more[org.orekit.propagation.analytical.gnss.data.NonKeplerianDriversFactory.DELTA_N0_INDEX] = Gradient.variable(1, 0, corrected);
        var moving = new org.orekit.propagation.analytical.gnss.FieldGnssPropagator<>(message.apply(corrected).toField(new FieldKeplerianOrbit<>(field, k), more, zero::newInstance), gcrf, earth,
            org.orekit.attitudes.FrameAlignedProvider.of(gcrf), zero.add(1000));
        java.util.function.DoubleFunction<Vector3D> later = dn -> new GNSSPropagator<>(message.apply(dn), gcrf, earth, org.orekit.attitudes.FrameAlignedProvider.of(gcrf), 1000).propagate(toe.getDate().shiftedBy(hour)).getPosition();
        slope = later.apply(corrected + 1e-9).subtract(later.apply(corrected - 1e-9)).scalarMultiply(1 / 2e-9);
        System.out.println("F427 derivative of x after an hour by the correction of the mean motion: " + moving.propagate(new FieldAbsoluteDate<>(field, toe.getDate().shiftedBy(hour))).getPosition().getX().getPartialDerivative(0)
            + " m s, from differences " + slope.getX() + " m s; the elements have " + moving.getOrbitalElements().getDeltaN0().getPartialDerivative(0));
    }

    static void fieldSpacecraftStates() {
        Frame gcrf = FramesFactory.getGCRF();
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        Gradient zero = field.getZero();
        FieldOrbit<Gradient> orbit = new FieldKeplerianOrbit<>(zero.add(7.0e6), zero.add(0.01), zero.add(0.8), zero, zero, zero, PositionAngleType.TRUE, gcrf, FieldAbsoluteDate.getJ2000Epoch(field), zero.add(Constants.EIGEN5C_EARTH_MU));
        var late = new org.orekit.attitudes.FieldAttitude<>(orbit.getDate().shiftedBy(3600.0), FramesFactory.getEME2000(), org.orekit.utils.FieldAngularCoordinates.getIdentity(field));
        var state = new org.orekit.propagation.FieldSpacecraftState<>(orbit, late, zero.add(1000.0), null, null);
        String plain;
        try { new org.orekit.propagation.SpacecraftState(orbit.toOrbit(), late.toAttitude(), 1000.0, null, null); plain = "accepted"; } catch (org.orekit.errors.OrekitIllegalArgumentException e) { plain = e.getMessage(); }
        System.out.println("F412 a state with an attitude in " + state.getAttitude().getReferenceFrame() + " " + state.getAttitude().getDate().durationFrom(orbit.getDate()).getReal() + " s after its orbit in " + state.getFrame() + " is accepted; without derivatives: " + plain);
        var burning = new org.orekit.propagation.FieldSpacecraftState<>(orbit).withMassRate(zero.add(-0.5));
        System.out.println("F413 mass rate " + burning.getMassRate().getReal() + " kg/s, after toSpacecraftState " + burning.toSpacecraftState().getMassRate() + "; mass 100 s later " + burning.shiftedBy(100.0).getMass().getReal() + " and " + burning.toSpacecraftState().shiftedBy(100.0).getMass());
        // two-body motion from a date that has a derivative
        FieldOrbit<Gradient> moving = new FieldKeplerianOrbit<>(zero.add(7.0e6), zero.add(0.01), zero.add(0.8), zero, zero, zero, PositionAngleType.TRUE, gcrf, FieldAbsoluteDate.getJ2000Epoch(field).shiftedBy(Gradient.variable(1, 0, 0.0)), zero.add(Constants.EIGEN5C_EARTH_MU));
        var twoBody = new org.orekit.propagation.analytical.FieldKeplerianPropagator<>(moving);
        var target = FieldAbsoluteDate.getJ2000Epoch(field).shiftedBy(60.0);
        var there = twoBody.propagateOrbit(target, null);
        System.out.println("F414 60 s after a date with derivative 1: the date asked for has derivative " + target.durationFrom(AbsoluteDate.J2000_EPOCH).getPartialDerivative(0) + ", that of the orbit "
            + there.getDate().durationFrom(AbsoluteDate.J2000_EPOCH).getPartialDerivative(0) + "; that of x " + there.getPosition().getX().getPartialDerivative(0) + " m/s, by shiftedBy " + moving.shiftedBy(target.durationFrom(moving.getDate())).getPosition().getX().getPartialDerivative(0));
        int[] steps = {0};
        twoBody.setStepHandler(interpolator -> { if (++steps[0] == 1000) throw new org.orekit.errors.OrekitException(org.orekit.errors.OrekitMessages.INTERNAL_ERROR, "stopped"); });
        String way;
        try { twoBody.propagate(target); way = "arrives"; } catch (org.orekit.errors.OrekitException e) { way = "still tries to reach its target, " + there.getDate().durationFrom(target).getReal() + " s away"; }
        System.out.println("F415 propagate after " + steps[0] + " steps: " + way);
        // two events 30 s before that date, going back
        int[] asked = {0};
        var stopped = new org.orekit.errors.OrekitException(org.orekit.errors.OrekitMessages.INTERNAL_ERROR, "stopped");
        for (int k = 0; k < 2; k++) {
            twoBody.addEventDetector(new org.orekit.propagation.events.FieldFunctionalDetector<>(field).withFunction(s -> {
                if (++asked[0] == 10000) throw stopped;
                return s.getDate().durationFrom(AbsoluteDate.J2000_EPOCH).add(30.0);
            }).withMaxCheck(20.0).withHandler((s, d, up) -> { System.out.println("F415 an event is told"); return org.hipparchus.ode.events.Action.CONTINUE; }));
        }
        steps[0] = 0;
        try { twoBody.propagate(target.shiftedBy(-120.0)); way = "arrives"; } catch (org.orekit.errors.OrekitException e) { way = "has told of no event and still looks for one"; }
        System.out.println("F415 with two events at one date, after " + asked[0] + " values and " + steps[0] + " steps: " + way);
        // a copy of a date detector whose second date is the earlier one
        AbsoluteDate now = AbsoluteDate.J2000_EPOCH;
        var orbitNow = new KeplerianOrbit(7.0e6, 0.01, 0.8, 0, 0, 0, PositionAngleType.TRUE, gcrf, now, Constants.EIGEN5C_EARTH_MU);
        var plainState = new org.orekit.propagation.SpacecraftState(orbitNow);
        var dates = new org.orekit.propagation.events.DateDetector(now.shiftedBy(100.0));
        dates.addEventDate(now.shiftedBy(50.0));
        var fieldState = new org.orekit.propagation.FieldSpacecraftState<>(field, plainState);
        var fieldNow = new FieldAbsoluteDate<>(field, now);
        @SuppressWarnings("unchecked")
        var fieldDates = new org.orekit.propagation.events.FieldDateDetector<>(field, fieldNow.shiftedBy(100.0));
        fieldDates.addEventDate(fieldNow.shiftedBy(50.0));
        System.out.println("F416 dates 100 s and 50 s ahead: g " + dates.g(plainState) + " s, of a copy " + dates.withMaxCheck(60.0).g(plainState) + " s; with derivatives " + fieldDates.g(fieldState).getReal() + " s, of a copy "
            + fieldDates.withMaxCheck(60.0).g(fieldState).getReal() + " s");
    }

    static void fieldRelativeManeuver() {
        // F374: FieldCWNaturalCircumnavigation skips the inclination rotation when inclination.getReal() == 0.0,
        // dropping d(velocity)/d(inclination) instead of returning +deltaV along W-bar.
        Frame gcrf = FramesFactory.getGCRF();
        double mu = Constants.EIGEN5C_EARTH_MU;
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        FieldAbsoluteDate<Gradient> t0 = FieldAbsoluteDate.getJ2000Epoch(field);
        var target = new FieldKeplerianOrbit<>(Gradient.constant(1, 7.0e6), Gradient.constant(1, 0.0),
            Gradient.constant(1, 0.8), Gradient.constant(1, 0.0), Gradient.constant(1, 0.0),
            Gradient.constant(1, 0.0), PositionAngleType.TRUE, gcrf, t0, Gradient.constant(1, mu));
        Gradient dist = Gradient.constant(1, 500.0);
        double dMinus = new org.orekit.control.relative.natural.FieldCWNaturalCircumnavigation<>(
            target, t0, dist, Gradient.variable(1, 0, -1e-6)).getChaserRelativePVCoordinates(LOFType.QSW)
            .getVelocity().getZ().getPartialDerivative(0);
        double dZero = new org.orekit.control.relative.natural.FieldCWNaturalCircumnavigation<>(
            target, t0, dist, Gradient.variable(1, 0, 0.0)).getChaserRelativePVCoordinates(LOFType.QSW)
            .getVelocity().getZ().getPartialDerivative(0);
        double dPlus = new org.orekit.control.relative.natural.FieldCWNaturalCircumnavigation<>(
            target, t0, dist, Gradient.variable(1, 0, 1e-6)).getChaserRelativePVCoordinates(LOFType.QSW)
            .getVelocity().getZ().getPartialDerivative(0);
        System.out.printf("F374 FieldCWNaturalCircumnavigation d(vz)/di (QSW, dist=500 m, a=7000 km): at i=-1e-6 -> %.9e, at i=0 -> %.9e, at i=+1e-6 -> %.9e%n",
            dMinus, dZero, dPlus);
    }

    /** Delays in the troposphere with derivatives. */
    static void fieldTroposphere() {
        var utc = TimeScalesFactory.getUTC();
        var field = GradientField.getField(1);
        var date = new FieldAbsoluteDate<>(field, new AbsoluteDate(2020, 1, 28, 0, 0, 0, utc));
        var sight = new FieldTrackingCoordinates<>(Gradient.constant(1, 0), Gradient.constant(1, 0.1), Gradient.constant(1, 1e7));
        var niell = new NiellMappingFunctionModel(utc);
        java.util.function.DoubleFunction<Gradient> at = l -> niell.mappingFactors(sight, new FieldGeodeticPoint<>(new Gradient(l, 1.0), Gradient.constant(1, 0), Gradient.constant(1, 0)), date)[0];
        System.out.printf("F391 hydrostatic factor of Niell at 0.7 rad of latitude, elevation 0.1 rad: derivative by the latitude %.3e, by differences %.3e%n", at.apply(0.7).getPartialDerivative(0),
            (at.apply(0.7001).getValue() - at.apply(0.6999).getValue()) / 2e-4);
        java.util.function.Supplier<ViennaThree> vienna = () -> new ViennaThree(new ConstantViennaAProvider(new ViennaACoefficients(1.2e-3, 5e-4)), new ConstantAzimuthalGradientProvider(null), new CanonicalSaastamoinenModel(), utc);
        java.util.function.BiFunction<ViennaThree, Double, Double> slope = (model, d) ->
            model.mappingFactors(sight, new FieldGeodeticPoint<>(new Gradient(0.7, d), Gradient.constant(1, 0.3), Gradient.constant(1, 0)), date)[0].getPartialDerivative(0);
        int different = 0;
        for (int i = 0; i < 1000; i++) {
            double d = 1 + i * 1e-3;
            var used = vienna.get();
            slope.apply(used, d);
            if (!slope.apply(used, Math.nextUp(d)).equals(slope.apply(vienna.get(), Math.nextUp(d)))) different++;
        }
        System.out.println("F392 derivatives of the factors of Vienna 3 after a call whose latitude has a derivative smaller by one last digit: " + different + " of 1000 are not those of a new model");
    }

    /** The rotation alone of a {@code FixedRate}, asked in another frame than its own. */
    static void fixedRateElsewhere() {
        AbsoluteDate t = AbsoluteDate.J2000_EPOCH;
        Frame own = FramesFactory.getGCRF(), turned = new Frame(own, new Transform(t, new Rotation(Vector3D.PLUS_K, FastMath.toRadians(30), RotationConvention.FRAME_TRANSFORM)), "turned by 30 degrees", true);
        var law = new FixedRate(new Attitude(t, own, new Rotation(Vector3D.PLUS_I, FastMath.toRadians(40), RotationConvention.FRAME_TRANSFORM), Vector3D.ZERO, Vector3D.ZERO));
        Rotation whole = law.getAttitude(null, t, turned).getRotation(), alone = law.getAttitudeRotation(null, t, turned);
        System.out.println("F454 FixedRate asked in a frame turned by 30 degrees: getAttitudeRotation and getAttitude differ by " + FastMath.toDegrees(Rotation.distance(alone, whole))
            + " degrees; in its own frame by " + FastMath.toDegrees(Rotation.distance(law.getAttitudeRotation(null, t, own), law.getAttitude(null, t, own).getRotation())));
    }

    /** The rotation of the Earth at a date that is not a number, with tides at the first question, and without them after another date. */
    static void earthAtNoDate() throws Exception {
        for (boolean before : new boolean[] {false, true}) {
            Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, before), gcrf = FramesFactory.getGCRF();
            if (before) gcrf.getStaticTransformTo(itrf, AbsoluteDate.J2000_EPOCH);
            String[] found = {"still running after 5 s"};
            Thread run = new Thread(() -> { try { found[0] = "q0 = " + gcrf.getStaticTransformTo(itrf, AbsoluteDate.J2000_EPOCH.shiftedBy(Double.NaN)).getRotation().getQ0(); } catch (RuntimeException e) { found[0] = e.toString(); } });
            run.setDaemon(true);
            run.start();
            run.join(5000);
            System.out.println("F455 from GCRF to ITRF " + (before ? "without tides" : "with tides") + " at a date that is not a number: " + found[0]);
        }
    }

    /** A Galileo satellite exactly at noon, asked for that date only, and after one a minute before it, which makes the turn known. */
    static void galileoAtNoon() {
        Frame gcrf = FramesFactory.getGCRF();
        var sun = CelestialBodyFactory.getSun();
        double mu = Constants.EIGEN5C_EARTH_MU, a = 29600e3, beta = FastMath.toRadians(0.5);
        int n = 1000, alone = 0, after = 0;
        for (int i = 0; i < n; i++) {
            AbsoluteDate noon = AbsoluteDate.J2000_EPOCH.shiftedBy(3600.0 * i);
            Vector3D s = sun.getPosition(noon, gcrf).normalize(), side = Vector3D.crossProduct(s, Vector3D.PLUS_K).normalize();
            Vector3D w = new Vector3D(FastMath.sin(beta), s, FastMath.cos(beta), side), up = new Vector3D(1, s, -Vector3D.dotProduct(s, w), w).normalize();
            var orbit = new CartesianOrbit(new TimeStampedPVCoordinates(noon, up.scalarMultiply(a), Vector3D.crossProduct(w, up).scalarMultiply(FastMath.sqrt(mu / a))), gcrf, mu);
            for (boolean known : new boolean[] {false, true}) {
                var law = new org.orekit.gnss.attitude.Galileo(org.orekit.gnss.attitude.Galileo.DEFAULT_YAW_RATE, AbsoluteDate.PAST_INFINITY, AbsoluteDate.FUTURE_INFINITY, sun, gcrf);
                if (known) law.getAttitude(orbit, noon.shiftedBy(-60), gcrf);
                if (Double.isNaN(law.getAttitude(orbit, noon, gcrf).getRotation().getQ0())) { if (known) after++; else alone++; }
            }
        }
        System.out.println("F456 Galileo exactly at noon for " + n + " dates: the attitude is NaN for " + alone + " of them if it is asked for alone, and for " + after + " after the date a minute before");
    }

    /** Parameters, their lists and their sequences. */
    static void parameters() {
        AbsoluteDate t0 = AbsoluteDate.J2000_EPOCH, t1 = t0.shiftedBy(10), t2 = t0.shiftedBy(20);
        var sequence = new ParameterDriversSequenceBuilder("x", 1, -10, 10, null).addReferenceValue(1.0, t0, t1).addReferenceValue(3.0, t1, t2).addReferenceValue(2.0, t1, t1).build();
        var last = sequence.getActiveDriver(t0.shiftedBy(15));
        System.out.println("F375 parameters from 0 to 10 s, for no time at 10 s, and from 10 to 20 s: that at 15 s is " + last + ", its number " + sequence.getActiveDriverIndex(t0.shiftedBy(15)) + " is that of "
            + sequence.getParametersDrivers().get(sequence.getActiveDriverIndex(t0.shiftedBy(15))));
        var a = new ParameterDriver("x", 1, 1, 0, 10, TimeInterval.UNLIMITED);
        var b = new ParameterDriver("x", 1, 1, 0, 4, TimeInterval.UNLIMITED);
        var list = new ParameterDriversList();
        list.add(a);
        list.add(b);
        try { a.setMinValue(5); } catch (OrekitException e) { System.out.print("F376 least value 5 for two parameters called x, up to 10 and up to 4: \"" + e.getMessage() + "\", then the limits are from " + a.getMinValue() + " and " + b.getMinValue()); }
        a.setValue(7);
        System.out.println(", and after setting the first to 7 the values are " + a.getValue() + " and " + b.getValue());
        var c = new ParameterDriver("x", 1, 1, 0, 10, TimeInterval.UNLIMITED);
        var d = new ParameterDriver("x", 1, 1, 0, 10, TimeInterval.UNLIMITED);
        ParameterDriversList one = new ParameterDriversList(), two = new ParameterDriversList();
        one.add(c);
        two.add(d);
        var held = two.getDrivers().getFirst();
        one.add(d);
        d.setValue(3);
        System.out.println("F377 the common parameter of a second list after a first list took its only member, whose value is " + d.getValue() + ": " + held.getValue() + "; the list now has another one with " + two.getDrivers().getFirst().getValue());
        // accelerations of 1e-6 and 2e-6 m/s2 per second, whose names come the other way round before
        var u = Vector3D.PLUS_I;
        var state = new SpacecraftState(new KeplerianOrbit(7e6, 0, 0, 0, 0, 0, PositionAngleType.MEAN, FramesFactory.getGCRF(), t0, Constants.EIGEN5C_EARTH_MU));
        var early = new PolynomialAccelerationModel("early", t0, 1);
        early.getParametersDrivers().get(0).setName("b");
        early.getParametersDrivers().get(1).setName("a");
        var late = new PolynomialAccelerationModel("late", t0, 1);
        late.getParametersDrivers().get(0).setName("a");
        late.getParametersDrivers().get(1).setName("b");
        early.getParametersDrivers().get(0).setValue(2e-6);
        early.getParametersDrivers().get(1).setValue(1e-6);
        var spans = new TimeSpanParametricAcceleration(u, true, early);
        spans.addAccelerationModelValidAfter(late, t0);
        System.out.println("F378 a model with the parameters a = 1e-6 and b = 2e-6, after one with b and a: it gets " + Arrays.toString(spans.extractParameters(spans.getParameters(), t0)) + " for them");
    }

    /** Files that are damaged or not finished, and what is made of them. */
    static void damagedFiles() throws Exception {
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources"), days = folder.resolve("regular-data/Earth-orientation-parameters");
        TimeScales scales = DataContext.getDefault().getTimeScales();
        UTCScale utc = scales.getUTC();
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));

        String bias = Files.readString(folder.resolve("sinex/code.bia"), StandardCharsets.ISO_8859_1), next = bias.replace(" G01 ", " G33 "), unnamed = next.replaceFirst(" TIME_SYSTEM.*\n", "");
        for (var files : List.of(List.of("one file", next), List.of("one that ends within its biases, and that one", bias.substring(0, bias.indexOf(" OSB  G061")), next)))
            System.out.println("F379 whether there are biases of G33 in " + files.getFirst() + ": " + biases(files).getSatellitesOsb().containsKey(new org.orekit.gnss.SatInSystem("G33")));
        for (var files : List.of(List.of("a file without time system", unnamed), List.of("such a file after one in GPS time", bias, unnamed)))
            System.out.println("F379 start of the biases of G33 in " + files.getFirst() + ": " + biases(files).getSatellitesOsb().get(new org.orekit.gnss.SatInSystem("G33")).getOsb().getMinimumValidDateForObservation("C1C").toString(scales.getGPS()) + " GPS");

        String antex = Files.readString(folder.resolve("antex/igs20-small.atx"), StandardCharsets.ISO_8859_1).replaceFirst("(?s)(NORTH / EAST / UP.*?)\n[^\n]*(NORTH / EAST / UP)", "$1\n" + " ".repeat(6) + "1.00      2.00      3.00" + " ".repeat(30) + "$2");
        int up = antex.indexOf("NORTH / EAST / UP", antex.indexOf("NORTH / EAST / UP") + 1);
        for (String text : List.of(antex, antex.substring(0, antex.lastIndexOf('\n', up)) + antex.substring(antex.indexOf('\n', up)))) System.out.println("F380 phase centers of the first antenna of a file, " + (text == antex ? "with" : "without") + " that of its second frequency: " + attempt(() -> {
            var antenna = new AntexLoader(text(text), scales.getGPS()).getSatellitesAntennas().getFirst().getFirstSpan();
            while (antenna.getData() == null) antenna = antenna.next();
            var a = antenna.getData();
            return a.getRadioWaves().stream().map(w -> w + " " + a.getEccentricities(w)).sorted().toList();
        }));

        String clocks = Files.readString(folder.resolve("gnss/clock/Exple_analysis_1_304.clk"), StandardCharsets.ISO_8859_1);
        for (String types : List.of("G    4", "G   -4")) System.out.println("F381 header with " + types + " types of observations: " + attempt(() -> GnssFilesParity.Clocks.java(clocks.replace("G    4  C1W", types + "  C1W")).getHeader().getSystemObservationTypes()));

        byte[] leaps = Files.readAllBytes(folder.resolve("regular-data/UTC-TAI.history"));
        String c04 = Files.readString(days.resolve("yearly/eopc04_08_IAU2000.03"));
        for (String text : List.of(c04, c04.replaceFirst(".*EOP \\(IERS\\) 08 C04.*\n", "\n")))
            System.out.println("F382 ITRF of EOP C04 " + (text == c04 ? "with" : "without") + " its title: " + attempt(() -> history(Map.of("UTC-TAI.history", leaps, "eopc04_08_IAU2000.03", text.getBytes())).getITRFVersion(new AbsoluteDate(2003, 6, 1, scales.getTAI()))));

        String first = Files.readString(folder.resolve("ionex/split-1.19i"), StandardCharsets.ISO_8859_1), second = Files.readString(folder.resolve("ionex/split-2.19i"), StandardCharsets.ISO_8859_1).replace("  6371.0                                                    BASE RADIUS", "  3000.0                                                    BASE RADIUS");
        for (boolean ended : new boolean[] {true, false}) System.out.println("F383 delay at 30° from a second IONEX file with another radius of the Earth, " + (ended ? "with" : "without") + " END OF HEADER: " + attempt(() -> {
            var model = new GlobalIonosphereMapModel(earth, utc, text(first), text(ended ? second : second.replaceFirst(".*END OF HEADER.*\n", "")));
            var date = new AbsoluteDate(2019, 1, 15, 3, 30, 0, utc);
            var point = new GeodeticPoint(0.5, 0.3, 0);
            var frame = new org.orekit.frames.TopocentricFrame(earth, point, "station");
            return model.pathDelay(Vector3D.ZERO, new Vector3D(1.732e7, 0, 1e7), frame, date, 1.57542e9, model.getParameters()) + " m";
        }));

        String wmm = Files.readString(folder.resolve("earth/WMM.COF"), StandardCharsets.ISO_8859_1);
        for (String text : List.of(wmm, wmm.replace("3012.50  -2845.60", "3012.50      none"))) System.out.println("F384 north, east and down (nT) with " + (text == wmm ? "a number" : "a word") + " for h21: " + attempt(() -> magnetic(text)));
        Thread run = new Thread(() -> attempt(() -> magnetic(wmm.substring(0, wmm.length() / 2))));
        run.setDaemon(true);
        run.start();
        run.join(5000);
        System.out.println("F384 half of the file: " + (run.isAlive() ? "still reading after 5 s" : "read"));

        String weather = Files.readString(folder.resolve("atmosphere/SpaceWeather-All-v1.2_snapshot_20200224.txt"), StandardCharsets.ISO_8859_1);
        for (String gone : List.of("nothing", "BEGIN MONTHLY_FIT")) System.out.println("F385 average F10.7 300 days before the end of space weather if " + gone + " is missing" + ": " + attempt(() -> {
            var data = new org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData(text(weather.replaceFirst(gone, "")), utc);
            return data.getAverageFlux(data.getMaxDate().shiftedBy(-300 * Constants.JULIAN_DAY));
        }));

        String head = "CCSDS_TDM_VERS = 2.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = UTC\nPARTICIPANT_1 = A\nMETA_STOP\nDATA_START\nANGLE_1 = 2021-01-01T00:00:00 1\nDATA_STOP\n";
        for (int times : new int[] {1, 2}) show("F387 metadata of the segments of a TDM whose data end " + times + " times", s -> parsers().buildTdmParser().parseMessage(text(s)).getSegments().stream()
            .map(s2 -> s2.getMetadata() == null ? "null" : "there").toList(), head + "DATA_STOP\n".repeat(times - 1));

        String compact = rinexLine("1.0                 COMPACT RINEX FORMAT", "CRINEX VERS   / TYPE") + rinexLine("RNX2CRX ver.2.0.1                       28-Dec-09 17:19", "CRINEX PROG / DATE")
            + rinexLine("     2.11           OBSERVATION DATA    G (GPS)", "RINEX VERSION / TYPE") + rinexLine("program             user                19980520 000000", "PGM / RUN BY / DATE") + rinexLine("NAME", "MARKER NAME") + rinexLine("1", "MARKER NUMBER")
            + rinexLine("user                agency", "OBSERVER / AGENCY") + rinexLine("1                   type                version", "REC # / TYPE / VERS") + rinexLine("1                   type", "ANT # / TYPE") + rinexLine("  1000.0000     1000.0000     1000.0000", "APPROX POSITION XYZ")
            + rinexLine("        0.0000        0.0000        0.0000", "ANTENNA: DELTA H/E/N") + rinexLine("     1     1", "WAVELENGTH FACT L1/2") + rinexLine("     1    C1", "# / TYPES OF OBSERV") + rinexLine("  1998     5    19    23    59   30.0000000     GPS", "TIME OF FIRST OBS") + rinexLine("", "END OF HEADER");
        String epoch = "&98  5 19 23 59 %s.0000000  0  1G01\n3&123456789\n3&20000000123\n";
        for (String event : List.of("", "&98  5 19 23 59 40.0000000  4  1\n" + rinexLine("something happens", "COMMENT"))) System.out.println("F388 clock offsets in a compressed file of version 1 " + (event.isEmpty() ? "without" : "with") + " an event record between two epochs: " + attempt(() -> {
            var source = new org.orekit.files.rinex.HatanakaCompressFilter().filter(new org.orekit.data.DataSource("made0010.98d", () -> new ByteArrayInputStream((compact + epoch.formatted("30") + event + epoch.formatted("50")).getBytes())));
            return new org.orekit.files.rinex.observation.RinexObservationParser().parse(source).getObservationDataSets().stream().map(d -> d.getRcvrClkOffset()).toList();
        }));
    }

    /** Small files for which Orekit takes all memory. */
    static void hugeFiles() throws Exception {
        byte[] grid = "! Range/resolution:   -90 90 0 360 0 2.5\n 90.0   0.0 0.00116059  0.00055318  2.3043  0.0096\n".getBytes();
        byte[] egm = "   2    3   0.1   0.1   0.0   0.0\n".getBytes();
        // when the memory is full, even a text cannot be made
        String[] result = {"something else", "something else"}, all = {"read or refused", "java.lang.OutOfMemoryError"};
        for (int k = 0; k < 2; k++) {
            int which = k;
            Thread run = new Thread(() -> {
                try {
                    if (which == 0) new ViennaModelCoefficientsLoader(".*", 0.8, 0.2, ViennaModelType.VIENNA_ONE).loadData(new ByteArrayInputStream(grid), "grid");
                        else new EGMFormatReader("", true).loadData(new ByteArrayInputStream(egm), "egm");
                    result[which] = all[0];
                } catch (OutOfMemoryError e) { result[which] = all[1]; } catch (Exception e) { result[which] = all[0]; }
            });
            run.start();
            run.join();
        }
        System.out.println("F389 a VMF grid of " + grid.length + " bytes whose latitudes have a step of 0: " + result[0]);
        System.out.println("F389 a gravity field of " + egm.length + " bytes in EGM format with a coefficient of degree 2 and order 3: " + result[1]);
    }

    private static org.orekit.files.sinex.SinexBias biases(List<String> files) { return new org.orekit.files.sinex.SinexBiasParser(DataContext.getDefault().getTimeScales()).parse(files.stream().skip(1).map(UpstreamFindings::text).toArray(org.orekit.data.DataSource[]::new)); }

    private static String magnetic(String file) throws Exception {
        var loader = new org.orekit.models.earth.GeoMagneticModelLoader();
        loader.loadData(new ByteArrayInputStream(file.getBytes()), "WMM.COF");
        var field = loader.getModels().iterator().next().calculateField(0.8, 0.2, 0).getFieldVector();
        return "%.1f %.1f %.1f".formatted(1e9 * field.getX(), 1e9 * field.getY(), 1e9 * field.getZ());
    }

    /** What propagators of all kinds do with handlers of steps, additional data and dates after their end. */
    static void propagators() {
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        Frame gcrf = FramesFactory.getGCRF();
        var law = new org.orekit.attitudes.FrameAlignedProvider(gcrf);
        KeplerianOrbit orbit = new KeplerianOrbit(7e6, 0.01, 1, 0, 0, 0, PositionAngleType.MEAN, gcrf, start, Constants.EIGEN5C_EARTH_MU);
        for (int way : new int[] {200, -200}) {
            List<Double> seen = new ArrayList<>();
            var p = new KeplerianPropagator(orbit, law);
            p.setStepHandler(100, s -> seen.add(s.getDate().durationFrom(start)));
            p.propagate(start.shiftedBy(way));
            System.out.println("F393 steps of 100 s over " + way + " s: " + seen);
        }
        var p = new KeplerianPropagator(orbit, law);
        p.resetInitialState(new SpacecraftState(orbit).addAdditionalData("n", 1.0));
        p.propagate(start.shiftedBy(10));
        p.resetInitialState(new SpacecraftState(orbit).addAdditionalData("n", 2.0));
        System.out.println("F394 after a new state with n = 2, the initial state has n = " + p.getInitialState().getAdditionalState("n")[0] + ", and the end of the next propagation n = " + p.propagate(start.shiftedBy(20)).getAdditionalState("n")[0]);
        var failing = new KeplerianPropagator(orbit, law);
        failing.getMultiplexer().add(i -> { throw new OrekitException(org.orekit.errors.OrekitMessages.INTERNAL_ERROR, "the handler"); });
        try { failing.propagate(start.shiftedBy(100)); } catch (OrekitException e) { }
        failing.getMultiplexer().add(new org.orekit.propagation.sampling.OrekitStepHandler() {
            @Override public void init(SpacecraftState s, AbsoluteDate target) { System.out.println("F395 a handler added after a failed propagation starts at once, for the target at " + target.durationFrom(start) + " s"); }
            @Override public void handleStep(org.orekit.propagation.sampling.OrekitStepInterpolator i) { }
        });
        AbsoluteDate end = start.shiftedBy(1000);
        var burning = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 300, 1e-3, 1e-9));
        burning.setInitialState(new SpacecraftState(orbit));
        double speed = 300 * Constants.G0_STANDARD_GRAVITY;
        burning.addForceModel(new org.orekit.forces.maneuvers.ConstantThrustManeuver(start.shiftedBy(-10), 2000, 0.01 * speed, 300, Vector3D.PLUS_I));
        var way = burning.getEphemerisGenerator();
        burning.propagate(end);
        var first = way.getGeneratedEphemeris();
        double rate = first.propagate(start.shiftedBy(500)).getMassRate();
        System.out.println("F397 mass rate " + rate + " kg/s in an ephemeris, " + first.getEphemerisGenerator().getGeneratedEphemeris().propagate(start.shiftedBy(500)).getMassRate() + " kg/s in the one made from it");
        var table = new org.orekit.propagation.analytical.Ephemeris(java.util.stream.IntStream.range(0, 5).mapToObj(k -> new SpacecraftState(orbit.shiftedBy(60 * k))).toList(),
            new SpacecraftStateInterpolator(2, orbit.getFrame(), orbit.getFrame()), null);
        table.addEventDetector(new org.orekit.propagation.events.DateDetector(start.shiftedBy(100)));
        String result;
        try { result = "" + table.propagate(start.shiftedBy(200)).getDate(); } catch (UnsupportedOperationException e) { result = e.toString(); }
        System.out.println("F398 a date detector 100 s after the start of an Ephemeris without attitude provider: " + result);
        var almanac = new org.orekit.propagation.analytical.gnss.data.GLONASSAlmanac(1, 0, 1, 1, 2024, 20000, 1, 0, 0, 0, 0, 0, 0, 0, 0);
        var circular = new org.orekit.propagation.analytical.gnss.GLONASSAnalyticalPropagatorBuilder(almanac).build();
        System.out.println("F399 a GLONASS almanac with eccentricity 0 at its date: position " + circular.getInitialState().getPosition() + ", velocity " + circular.getInitialState().getVelocity()
            + "; 1 s later: velocity " + circular.propagate(almanac.getDate().shiftedBy(1)).getVelocity());
        var kept = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 300, 1e-3, 1e-9));
        kept.setInitialState(new SpacecraftState(orbit).addAdditionalData("a", new double[] {1}));
        var generator = kept.getEphemerisGenerator();
        kept.propagate(end);
        java.util.function.Supplier<String> numbers = () -> generator.getGeneratedEphemeris().propagate(start.shiftedBy(10)).getAdditionalDataValues().getData().stream().map(e -> e.getKey() + " = " + ((double[]) e.getValue())[0]).toList().toString();
        String early = numbers.get();
        kept.resetInitialState(new SpacecraftState(orbit).addAdditionalData("a", new double[] {2}).addAdditionalData("b", new double[] {3}));
        System.out.println("F400 numbers in an ephemeris of a propagation with a = 1: " + early + "; asked for after another initial state: " + numbers.get());
        var modified = new KeplerianPropagator(orbit);
        java.util.function.Supplier<org.orekit.propagation.AbstractStateModifier> modifier = () -> new org.orekit.propagation.AbstractStateModifier() { @Override public SpacecraftState change(SpacecraftState s) { return s; } };
        modified.addAdditionalDataProvider(modifier.get());
        try { modified.addAdditionalDataProvider(modifier.get()); result = "taken"; } catch (org.orekit.errors.OrekitException e) { result = e.getMessage(); }
        System.out.println("F401 a second AbstractStateModifier: " + result);
        java.util.function.Supplier<org.orekit.propagation.AbstractStateModifier> lighter = () -> new org.orekit.propagation.AbstractStateModifier() { @Override public SpacecraftState change(SpacecraftState s) { return s.withMass(0.9 * s.getMass()); } };
        var toe = new GNSSDate(2300, 0.0, SatelliteSystem.GPS);
        var gps = new GPSAlmanac(DataContext.getDefault().getTimeScales(), 1, toe, new KeplerianOrbit(26.56e6, 0.01, 0.96, 0.5, 1, 0.3, PositionAngleType.MEAN, orbit.getFrame(), toe.getDate(), 3.986005e14), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, "SEM", 1, 0, 0, 0);
        var navigation = new GNSSPropagator<>(gps, orbit.getFrame(), FramesFactory.getITRF(IERSConventions.IERS_2010, true), FrameAlignedProvider.of(orbit.getFrame()), 1000);
        for (org.orekit.propagation.AbstractPropagator one : java.util.List.of(new KeplerianPropagator(orbit), navigation)) {
            one.addAdditionalDataProvider(lighter.get());
            System.out.println("F402 " + one.getClass().getSimpleName() + " of 1000 kg with 0.9 of its mass: " + one.getInitialState().getMass() + " kg at first, " + one.propagate(one.getInitialState().getDate().shiftedBy(60)).getMass() + " kg later");
        }
        var stored = new org.orekit.propagation.analytical.Ephemeris(java.util.stream.IntStream.range(0, 5).mapToObj(k -> new SpacecraftState(orbit.shiftedBy(60 * k))).toList(), 2);
        stored.addAdditionalDataProvider(new org.orekit.propagation.AdditionalDataProvider<double[]>() {
            @Override public String getName() { return "a"; }
            @Override public double[] getAdditionalData(SpacecraftState s) { return new double[] {1}; }
        });
        System.out.println("F403 \"a\" in the initial state of an Ephemeris: " + stored.getInitialState().hasAdditionalData("a") + ", in the state at the same date: " + stored.propagate(start).hasAdditionalData("a"));
        // the first orbit has no resonance with the Earth's rotation, the second one has
        var mean = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(43200), PropagationType.OSCULATING);
        mean.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTTesseral(FramesFactory.getITRF(IERSConventions.IERS_2010, true), Constants.WGS84_EARTH_ANGULAR_VELOCITY,
            GravityFieldFactory.getConstantUnnormalizedProvider(4, 4, start)));
        java.util.function.DoubleFunction<SpacecraftState> about = a ->
            new SpacecraftState(new EquinoctialOrbit(a, 1e-3, 0, 1e-3, 0, 1, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        mean.setInitialState(about.apply(3.6e7), PropagationType.MEAN);
        var record = mean.getEphemerisGenerator();
        mean.propagate(start.shiftedBy(86400));
        BoundedPropagator older = record.getGeneratedEphemeris();
        Vector3D before = older.getPosition(start.shiftedBy(3600), FramesFactory.getGCRF());
        mean.setInitialState(about.apply(4.2164e7), PropagationType.MEAN);
        mean.propagate(start.shiftedBy(86400));
        System.out.printf("F405 a position from an ephemeris of DSST changes by %.3g m when its propagator has propagated a geostationary satellite%n",
            older.getPosition(start.shiftedBy(3600), FramesFactory.getGCRF()).distance(before));
        numbersUndone();
    }

    /** A number that an event changes at the date of an impulse, on the way forward and back. */
    static void numbersUndone() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(7.2e6, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        StringBuilder ends = new StringBuilder();
        for (double sign : new double[] {1, -1}) for (boolean impulse : new boolean[] {false, true}) {
            var propagator = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 300, 1e-3, 1e-9));
            propagator.setInitialState(new SpacecraftState(orbit).addAdditionalData("a", new double[] {1}));
            AbsoluteDate there = start.shiftedBy(100 * sign);
            propagator.addEventDetector(new org.orekit.propagation.events.DateDetector(there).withHandler(new org.orekit.propagation.events.handlers.EventHandler() {
                @Override public org.hipparchus.ode.events.Action eventOccurred(SpacecraftState s, org.orekit.propagation.events.EventDetector d, boolean increasing) { return org.hipparchus.ode.events.Action.RESET_STATE; }
                @Override public SpacecraftState resetState(org.orekit.propagation.events.EventDetector d, SpacecraftState old) { return old.addAdditionalData("a", new double[] {2}); }
            }));
            if (impulse) propagator.addEventDetector(new org.orekit.forces.maneuvers.ImpulseManeuver(new org.orekit.propagation.events.DateDetector(there), new Vector3D(1, 0, 0), 300));
            ends.append(sign > 0 ? ", forwards " : ", backwards ").append(impulse ? "with an impulse at that date " : "").append(((double[]) propagator.propagate(start.shiftedBy(200 * sign)).getAdditionalData("a"))[0]);
        }
        System.out.println("F431 a number that an event sets from 1 to 2, at the end" + ends.substring(1));
    }

    private static void clockParameters() {
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var at = new org.orekit.time.FieldAbsoluteDate<>(org.hipparchus.analysis.differentiation.GradientField.getField(1), date);
        var constant = new org.orekit.time.clocks.ConstantClockModel(1e-3);
        var a0 = constant.getParametersDrivers().getFirst();
        a0.setSelected(true);
        System.out.println("F406 derivative of a constant clock offset by its parameter " + a0.getName() + ": " + constant.toGradient(1, Map.of(a0.getName(), 0)).getOffset(at).getBias().getPartialDerivative(0));
        var bias = new ParameterDriver("x-clock-bias", 0, 1, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, TimeInterval.UNLIMITED);
        bias.setValue(1e-3);
        var polynomial = new org.orekit.time.clocks.PolynomialClockModel(bias);
        String result;
        try { result = String.valueOf(polynomial.toGradient(1, Map.of()).getOffset(at).getBias().getValue()); } catch (NullPointerException e) { result = e.getClass().getSimpleName(); }
        System.out.println("F407 one term without a reference date: bias " + polynomial.getOffset(date).getBias() + ", with derivatives " + result);

        var gcrf = FramesFactory.getGCRF();
        var sender = new CartesianOrbit(new PVCoordinates(new Vector3D(2.65e7, 0, 0), new Vector3D(0, 3870, 0)), gcrf, date, Constants.WGS84_EARTH_MU);
        var receiver = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e6, 0), new Vector3D(0, 7500, 0)), gcrf, date, Constants.WGS84_EARTH_MU);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        var model = new org.orekit.models.earth.ionosphere.KlobucharIonoModel(earth, new double[] {1e-8, 0, 0, 0}, new double[] {1e5, 0, 0, 0});
        for (boolean corrected : new boolean[] {false, true}) {
            var range = new org.orekit.estimation.measurements.gnss.OneWayGNSSRange(new org.orekit.estimation.measurements.ObserverSatellite("G01", sender, new org.orekit.time.clocks.ConstantClockModel(1e-6)), date, 0, 1, 1,
                new org.orekit.estimation.measurements.ObservableSatellite(0, null, new org.orekit.time.clocks.ConstantClockModel(0)));
            if (corrected) range.addModifier(new org.orekit.estimation.measurements.modifiers.OneWayGNSSRangeIonosphericDelayModifier(model, 1575.42e6));
            var states = new org.orekit.propagation.SpacecraftState[] {new org.orekit.propagation.SpacecraftState(receiver)};
            try { result = String.valueOf(range.estimate(0, 0, states).getEstimatedValue()[0]); } catch (RuntimeException e) { result = e.getMessage(); }
            System.out.println("F408 one-way range from a satellite with a constant clock, " + (corrected ? "with" : "without") + " the delay of the ionosphere: " + range.estimateWithoutDerivatives(0, 0, states).getEstimatedValue()[0]
                + ", with derivatives " + result);
        }
    }

    static void impulsePlanning() {
        var solver = new org.orekit.control.heuristics.lambert.LambertSolver(Constants.EIGEN5C_EARTH_MU);
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        Vector3D from = new Vector3D(7e6, 0, 0), to = new Vector3D(0, 7.2e6, 1e6);
        for (double time : new double[] {40000, -40000}) for (int turns : new int[] {1, 99}) {
            String found;
            try {
                found = solver.solve(true, turns, new org.orekit.control.heuristics.lambert.LambertBoundaryConditions(date, from, date.shiftedBy(time), to, FramesFactory.getGCRF()))
                    .stream().map(s -> Integer.toString(s.getNRev())).collect(java.util.stream.Collectors.joining(" "));
            } catch (OrekitException e) { found = "none, " + e.getMessage(); }
            System.out.println("F409 Lambert transfer over " + time + " s with " + turns + " turns asked for: turns of the solutions: " + found);
        }
        Orbit orbit = new KeplerianOrbit(7e6, 0.01, 1, 1, 1, 1, PositionAngleType.TRUE, FramesFactory.getGCRF(), date, Constants.EIGEN5C_EARTH_MU);
        var theory = new org.orekit.propagation.conversion.osc2mean.BrouwerLyddaneTheory(GravityFieldFactory.getUnnormalizedProvider(5, 0), BrouwerLyddanePropagator.M2);
        for (var converter : List.of(new org.orekit.propagation.conversion.osc2mean.FixedPointConverter(theory), new org.orekit.propagation.conversion.osc2mean.LeastSquaresConverter(theory))) {
            String size;
            try { size = new org.orekit.control.heuristics.MeanSmaChangeImpulseProvider(7.01e6, converter).getImpulse(new SpacecraftState(orbit), true).getNorm() + " m/s"; }
            catch (RuntimeException e) { size = e.toString(); }
            System.out.println("F410 impulse for a mean semi-major axis with " + converter.getClass().getSimpleName() + ": " + size);
        }
    }

    /** F411. The fixed step builders construct an orbit in the frame of absolute coordinates. */
    static void shootingBuilders() {
        var frame = new Frame(FramesFactory.getGCRF(), Transform.IDENTITY, "non-inertial", false);
        var pv = new AbsolutePVCoordinates(frame, AbsoluteDate.J2000_EPOCH, Vector3D.PLUS_I, Vector3D.PLUS_J);
        var tolerance = org.orekit.propagation.ToleranceProvider.getDefaultToleranceProvider(1.e-3);
        for (var settings : List.of(ShootingIntegrationSettingsFactory.getMidpointIntegratorSettings(1),
                ShootingIntegrationSettingsFactory.getClassicalRungeKuttaIntegratorSettings(1),
                ShootingIntegrationSettingsFactory.getLutherIntegratorSettings(1),
                ShootingIntegrationSettingsFactory.getDormandPrince54IntegratorSettings(0.01, 1, tolerance),
                ShootingIntegrationSettingsFactory.getDormandPrince853IntegratorSettings(0.01, 1, tolerance))) {
            var builder = settings.getIntegratorBuilder();
            try {
                builder.buildIntegrator(pv);
                System.out.println("F411 " + builder.getClass().getSimpleName() + " accepted absolute coordinates");
            } catch (org.orekit.errors.OrekitIllegalArgumentException e) {
                if (e.getSpecifier() != org.orekit.errors.OrekitMessages.NON_PSEUDO_INERTIAL_FRAME) throw e;
                System.out.println("F411 " + builder.getClass().getSimpleName() + " threw " + e.getSpecifier());
            }
        }
    }

    /** Engines under integrators that start anew after each event. */
    static void restartedEngines() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(7.2e6, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        for (int method = 0; method < 3; method++) {
            SplittableRandom random = new SplittableRandom(1);
            int without = 0, endless = 0, all = 500;
            for (int i = 0; i < all; i++) {
                double[] absolute = {1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 1e-6}, relative = new double[7];
                var integrator = method == 0 ? new DormandPrince853Integrator(1e-3, 100, absolute, relative) : method == 1 ? new AdamsBashforthIntegrator(4, 1e-3, 100, absolute, relative) : new AdamsMoultonIntegrator(4, 1e-3, 100, absolute, relative);
                var propagator = new org.orekit.propagation.numerical.NumericalPropagator(integrator);
                propagator.setOrbitParamsType(OrbitParamsType.CARTESIAN);
                propagator.setInitialState(new SpacecraftState(orbit));
                double begin = random.nextDouble(100, 1000), duration = random.nextDouble(50, 500), isp = 300, thrust = 1;
                propagator.addForceModel(new ConstantThrustManeuver(start.shiftedBy(begin), duration, thrust, isp, Vector3D.PLUS_I));
                double burnt = 1000 - propagator.propagate(start.shiftedBy(3000)).getMass(), expected = duration * thrust / (isp * Constants.G0_STANDARD_GRAVITY);
                if (burnt == 0) without++;
                else if (burnt > 1.001 * expected) endless++;
            }
            System.out.printf("F457 %s: of %d burns, %d never begin and %d never end%n", List.of("DormandPrince853", "AdamsBashforth", "AdamsMoulton").get(method), all, without, endless);
        }
    }

    /** Averaged forces that are used again. */
    /** In a process of its own, since what does not end cannot be stopped. */
    static void neverEndingAlmanacs() throws Exception {
        for (double e : new double[] {0.95, 0.96, 0.97, 0.98, 0.99}) {
            int perigees = 21, late = 0;
            var refused = new java.util.concurrent.atomic.AtomicInteger();
            Thread[] all = new Thread[perigees];
            for (int k = 0; k < perigees; k++) {
                var almanac = new GLONASSAlmanac(1, 0, 1, 1, 2024, 20000, 1, 0, 0.15 * k, e, 0, 0, 0, 0, 0);
                all[k] = new Thread(() -> { try { new GLONASSAnalyticalPropagatorBuilder(almanac).build(); } catch (RuntimeException x) { refused.incrementAndGet(); } });
                all[k].setDaemon(true);
                all[k].start();
            }
            long end = System.nanoTime() + 5_000_000_000L;
            for (Thread t : all) { t.join(Math.max(1, (end - System.nanoTime()) / 1_000_000)); if (t.isAlive()) late++; }
            System.out.printf(Locale.ROOT, "F460 GLONASS almanacs with eccentricity %.2f: %d of %d perigees give no propagator within 5 s, %d end with an exception%n", e, late, perigees, refused.get());
        }
    }
    static void constantRateForLong() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(4.2e7, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var law = new org.orekit.attitudes.FixedRate(new org.orekit.attitudes.Attitude(start, FramesFactory.getGCRF(), org.hipparchus.geometry.euclidean.threed.Rotation.IDENTITY, new Vector3D(1e-3, 0, 0), Vector3D.ZERO));
        for (int years : new int[] {30, 33, 35, 40, 80}) {
            int refused = 0;
            for (int i = 0; i < 1000; i++) {
                Orbit later = orbit.shiftedBy(years * Constants.JULIAN_YEAR).shiftedBy(0.001234567 * i);
                try { new SpacecraftState(later, law.getAttitude(later, later.getDate(), later.getFrame())); } catch (org.orekit.errors.OrekitIllegalArgumentException e) { refused++; }
            }
            System.out.printf("F461 FixedRate %d years after its reference: %d of 1000 dates refused%n", years, refused);
        }
    }
    static void neverEndingAdams() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(8e6, 0.05, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        double[] errors = {1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 1e-3};
        class Enough extends RuntimeException { }
        for (boolean corrected : new boolean[] {false, true}) for (double least : new double[] {1e-3, 10}) {
            int away = 0, refused = 0, spans = 1000;
            double farthest = 0;
            for (int i = 1; i <= spans; i++) {
                double span = 0.0099 * i;
                var p = new NumericalPropagator(corrected ? new org.hipparchus.ode.nonstiff.AdamsMoultonIntegrator(2, least, 300, errors, new double[7])
                    : new org.hipparchus.ode.nonstiff.AdamsBashforthIntegrator(2, least, 300, errors, new double[7]));
                p.setInitialState(new SpacecraftState(orbit));
                double[] now = new double[2];
                p.setStepHandler(s -> { now[0] = s.getCurrentState().getDate().durationFrom(start); if (++now[1] > 1000) throw new Enough(); });
                try { p.propagate(start.shiftedBy(span)); } catch (Enough e) { away++; farthest = Math.max(farthest, Math.abs(now[0])); } catch (org.orekit.errors.OrekitException e) { refused++; }
            }
            System.out.printf(Locale.ROOT, "F459 %s with steps of %s to 300 s, over %d spans of up to 9.9 s: %d do not end within 1000 steps, which go up to %.0f s away, and %d end with an exception%n",
                corrected ? "Adams-Moulton" : "Adams-Bashforth", least, spans, away, farthest, refused);
        }
    }
    static void averagedForcesUsedAgain() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC()), end = start.shiftedBy(10 * 86400);
        double mu = Constants.EIGEN5C_EARTH_MU;
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getITRF(IERSConventions.IERS_2010, true));
        // the second one is nearly circular in one case, and very eccentric in the other
        Orbit[] orbits = Stream.of(0.001, 0.7).map(e -> new EquinoctialOrbit(new KeplerianOrbit(7.2e6 / (1 - e), e, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, mu))).toArray(Orbit[]::new);
        Map<String, java.util.function.Supplier<org.orekit.propagation.semianalytical.dsst.forces.DSSTForceModel>> forces = new LinkedHashMap<>();
        forces.put("DSSTThirdBody of the Moon", () -> new org.orekit.propagation.semianalytical.dsst.forces.DSSTThirdBody(CelestialBodyFactory.getMoon(), mu));
        forces.put("DSSTSolarRadiationPressure", () -> new DSSTSolarRadiationPressure(1.5, 20, CelestialBodyFactory.getSun(), earth, mu));
        for (int second = 0; second < 2; second++) for (var force : forces.entrySet()) {
            Vector3D[] ends = new Vector3D[2];
            for (int before = 0; before < 2; before++) {
                var builder = new org.orekit.propagation.conversion.DSSTPropagatorBuilder(new org.orekit.orbits.EquinoctialOrbitFactory((EquinoctialOrbit) orbits[second], 10, PositionAngleType.MEAN),
                    new org.orekit.propagation.conversion.ClassicalRungeKuttaIntegratorBuilder(43200), org.orekit.propagation.PropagationType.MEAN, org.orekit.propagation.PropagationType.MEAN);
                var model = force.getValue().get();
                builder.addForceModel(model);
                if (before == 1) {
                    var other = new DSSTPropagator(new org.hipparchus.ode.nonstiff.ClassicalRungeKuttaIntegrator(43200), org.orekit.propagation.PropagationType.MEAN);
                    other.addForceModel(model);
                    other.setInitialState(new SpacecraftState(orbits[1 - second]), org.orekit.propagation.PropagationType.MEAN);
                    other.propagate(end);
                }
                ends[before] = builder.buildPropagator().propagate(end).getPosition();
            }
            System.out.printf(Locale.ROOT, "F430 %s, e = %.3f: after 10 days %.3g m away if the force was used for an orbit with e = %.3f before%n", force.getKey(), orbits[second].getE(), ends[0].distance(ends[1]), orbits[1 - second].getE());
        }
    }

    /** Coefficients of the methods of Adams, which Hipparchus finds from whole numbers of 32 bits. */
    static void adamsWithManySteps() {
        StringBuilder errors = new StringBuilder();
        for (int steps = 6; steps <= 13; steps++) {
            // the scaled derivatives of t^steps, from the second to the last, for a step from 0 to 1: the method must find them without an error but for rounding
            double[][] start = new double[steps - 1][1];
            start[steps - 2][0] = 1;
            var transformer = AdamsNordsieckTransformer.getInstance(steps);
            var end = transformer.updateHighOrderDerivativesPhase1(new Array2DRowRealMatrix(start));
            transformer.updateHighOrderDerivativesPhase2(new double[] {0}, new double[] {steps}, end);
            double worst = 0;
            for (int k = 2; k <= steps; k++) worst = Math.max(worst, Math.abs(end.getEntry(k - 2, 0) / CombinatoricsUtils.binomialCoefficientDouble(steps, k) - 1));
            errors.append(String.format(Locale.ROOT, "%s %.1e for %d", errors.isEmpty() ? "" : ",", worst, steps));
        }
        System.out.println("F458 largest relative error of the derivatives of a polynomial after a step of an Adams method, by the number of steps:" + errors);
    }

    /** Numbers integrated beside the motion, and matrices, in ephemerides of propagations. */
    static void numbersInEphemerides() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(7.2e6, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        java.util.function.Supplier<NumericalPropagator> made = () -> {
            var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 1000, 1e-6, 1e-6));
            p.setInitialState(new SpacecraftState(orbit).addAdditionalData("seconds", 0.0));
            p.addAdditionalDerivativesProvider(new org.orekit.propagation.integration.AdditionalDerivativesProvider() {
                @Override public String getName() { return "seconds"; }
                @Override public int getDimension() { return 1; }
                @Override public org.orekit.propagation.integration.CombinedDerivatives combinedDerivatives(SpacecraftState s) { return new org.orekit.propagation.integration.CombinedDerivatives(new double[] {1}, null); }
            });
            p.addAdditionalDataProvider(new org.orekit.propagation.AdditionalDataProvider<double[]>() {
                @Override public String getName() { return "twice"; }
                @Override public boolean yields(SpacecraftState s) { return !s.hasAdditionalData("seconds"); }
                @Override public double[] getAdditionalData(SpacecraftState s) { return new double[] {2 * s.getAdditionalState("seconds")[0]}; }
            });
            return p;
        };
        var p = made.get();
        var record = p.getEphemerisGenerator();
        double direct = p.propagate(start.shiftedBy(100)).getAdditionalState("twice")[0];
        var stored = record.getGeneratedEphemeris().propagate(start.shiftedBy(100));
        System.out.printf("F462 twice the seconds since the start, computed from integrated seconds: %.0f from a propagation, %.0f from its ephemeris, whose seconds are %.0f%n", direct,
            stored.getAdditionalState("twice")[0], stored.getAdditionalState("seconds")[0]);

        var q = made.get();
        var harvester = q.setupMatricesComputation("stm", null, null);
        var whole = q.getEphemerisGenerator();
        q.propagate(start.shiftedBy(1000));
        var alone = whole.getGeneratedEphemeris();
        var joined = new AggregateBoundedPropagator(List.of(alone));
        SpacecraftState one = alone.propagate(start.shiftedBy(1000)), other = joined.propagate(start.shiftedBy(1000));
        System.out.printf("F463 after 1000 s an ephemeris gives %.0f integrated seconds and a state transition matrix of norm %.3g, an aggregate of this ephemeris alone %.0f and %.3g%n", one.getAdditionalState("seconds")[0],
            harvester.getStateTransitionMatrix(one).getFrobeniusNorm(), other.getAdditionalState("seconds")[0], harvester.getStateTransitionMatrix(other).getFrobeniusNorm());
    }

    /** Rates of numbers integrated beside the motion, behind effects that are added to a propagation. */
    static void ratesBehindEffects() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(7.2e6, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 1000, 1e-6, 1e-6));
        p.setInitialState(new SpacecraftState(orbit).addAdditionalData("seconds", 0.0));
        p.addAdditionalDerivativesProvider(new org.orekit.propagation.integration.AdditionalDerivativesProvider() {
            @Override public String getName() { return "seconds"; }
            @Override public int getDimension() { return 1; }
            @Override public org.orekit.propagation.integration.CombinedDerivatives combinedDerivatives(SpacecraftState s) { return new org.orekit.propagation.integration.CombinedDerivatives(new double[] {1}, null); }
        });
        var record = p.getEphemerisGenerator();
        p.propagate(start.shiftedBy(100));
        for (boolean effect : new boolean[] {false, true}) {
            var adapter = new AdapterPropagator(record.getGeneratedEphemeris());
            if (effect) adapter.addEffect(new J2DifferentialEffect(orbit, orbit, true, Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, Constants.EIGEN5C_EARTH_MU, 1.0826e-3));
            SpacecraftState s = adapter.propagate(start.shiftedBy(60));
            System.out.printf("F495 AdapterPropagator %s effect: %d rates of additional states, and %.0f integrated seconds after a minute%n", effect ? "with an" : "without", s.getAdditionalStatesDerivatives().size(),
                s.getAdditionalState("seconds")[0]);
        }
    }

    /** An ephemeris made from an ephemeris, with another attitude law. */
    static void formerLawOfAnEphemeris() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(7.2e6, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 1000, 1e-6, 1e-6));
        p.setInitialState(new SpacecraftState(orbit));
        var record = p.getEphemerisGenerator();
        p.propagate(start.shiftedBy(600));
        BoundedPropagator first = record.getGeneratedEphemeris();
        // attitudes for five minutes
        first.setAttitudeProvider(new org.orekit.attitudes.TabulatedProvider(FramesFactory.getGCRF(), java.util.stream.IntStream.range(0, 6)
            .mapToObj(i -> new TimeStampedAngularCoordinates(start.shiftedBy(60 * i), Rotation.IDENTITY, Vector3D.ZERO, Vector3D.ZERO)).toList(), 2, AngularDerivativesFilter.USE_R));
        BoundedPropagator second = first.getEphemerisGenerator().getGeneratedEphemeris();
        for (BoundedPropagator one : List.of(second, first)) {
            one.setAttitudeProvider(new FrameAlignedProvider(FramesFactory.getGCRF()));
            String what;
            try { what = "is at " + one.propagate(start.shiftedBy(500)).getPosition().getNorm() + " m"; } catch (OrekitException e) { what = e.getMessage(); }
            System.out.println("F497 " + (one == first ? "the ephemeris itself" : "an ephemeris made from an ephemeris") + ", with another law after its table of attitudes: " + what);
        }
    }

    /** Matrices that are asked for anew after they were cleared. */
    static void clearedMatrices() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new CartesianOrbit(new KeplerianOrbit(7.2e6, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        double[] norms = new double[2];
        for (int k = 0; k < 2; k++) {
            var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 1000, 1e-6, 1e-6));
            p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            p.setInitialState(new SpacecraftState(orbit));
            p.setResetAtEnd(false);
            p.getAllForceModels().forEach(f -> f.getParametersDrivers().forEach(d -> d.setSelected(true)));
            var h = p.setupMatricesComputation("stm", null, null);
            if (k == 1) {
                p.propagate(start.shiftedBy(100));
                p.clearMatricesComputation();
                p.setInitialState(new SpacecraftState(orbit));
                h = p.setupMatricesComputation("stm", null, null);
            }
            norms[k] = h.getParametersJacobian(p.propagate(start.shiftedBy(1000))).getFrobeniusNorm();
        }
        System.out.printf("F464 column for the central attraction after 1000 s: norm %.6g from new matrices, %.6g from matrices that were cleared and asked for again%n", norms[0], norms[1]);
    }

    /** What a provider of additional derivatives makes of the mass, and the rate that states show. */
    static void forgottenMassRate() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Orbit orbit = new KeplerianOrbit(7.2e6, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU);
        var leak = new org.orekit.propagation.integration.AdditionalDerivativesProvider() {
            @Override public String getName() { return "leak"; }
            @Override public int getDimension() { return 1; }
            @Override public org.orekit.propagation.integration.CombinedDerivatives combinedDerivatives(SpacecraftState s) { return new org.orekit.propagation.integration.CombinedDerivatives(new double[] {0}, new double[] {0, 0, 0, 0, 0, 0, -1}); }
        };
        var full = new NumericalPropagator(new ClassicalRungeKuttaIntegrator(10));
        var mean = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(10), PropagationType.MEAN);
        full.setInitialState(new SpacecraftState(orbit).addAdditionalData("leak", new double[] {0}));
        mean.setInitialState(new SpacecraftState(orbit).addAdditionalData("leak", new double[] {0}), PropagationType.MEAN);
        full.addAdditionalDerivativesProvider(leak);
        mean.addAdditionalDerivativesProvider(leak);
        SpacecraftState a = full.propagate(start.shiftedBy(100)), b = mean.propagate(start.shiftedBy(100));
        System.out.printf("F466 a provider takes 1 kg/s: after 100 s NumericalPropagator gives %.3f kg and %.1f kg/s, DSSTPropagator %.3f kg and %.1f kg/s%n", a.getMass(), a.getMassRate(), b.getMass(), b.getMassRate());
    }

    /** Matrices of mean elements after an event that makes the orbit more eccentric. */
    static void derivativesAfterEvent() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC()), middle = start.shiftedBy(20000), end = start.shiftedBy(40000);
        var field = GravityFieldFactory.getUnnormalizedProvider(20, 0);
        java.util.function.BiFunction<Double, AbsoluteDate, SpacecraftState> about = (e, date) -> new SpacecraftState(new EquinoctialOrbit(
            new KeplerianOrbit(1.4e7, e, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, field.getMu())));
        for (double e : new double[] {0.001, 0.5}) for (boolean matrices : new boolean[] {false, true}) {
            var p = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(4000), PropagationType.OSCULATING);
            p.addForceModel(new DSSTZonal(field));
            p.setInitialState(about.apply(0.001, start), PropagationType.MEAN);
            if (matrices) p.setupMatricesComputation("stm", null, null);
            p.addEventDetector(new org.orekit.propagation.events.DateDetector(middle).withHandler(new org.orekit.propagation.events.handlers.EventHandler() {
                @Override public org.hipparchus.ode.events.Action eventOccurred(SpacecraftState s, org.orekit.propagation.events.EventDetector d, boolean increasing) { return org.hipparchus.ode.events.Action.RESET_STATE; }
                @Override public SpacecraftState resetState(org.orekit.propagation.events.EventDetector d, SpacecraftState old) {
                    SpacecraftState other = about.apply(e, old.getDate());
                    for (var x : old.getAdditionalDataValues().getData()) other = other.addAdditionalData(x.getKey(), x.getValue());
                    return other;
                }
            }));
            String what;
            try { what = "a = " + p.propagate(end).getOrbit().getA() + " m"; } catch (RuntimeException x) { what = x.toString(); }
            System.out.println("F467 mean elements, eccentricity 0.001, from an event on " + e + (matrices ? ", with matrices: " : ", without matrices: ") + what);
        }
    }

    /** Attitudes that providers see at the start of a propagation after one that failed. */
    static void frozenAfterFailure() {
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC()), last = start.shiftedBy(50);
        Orbit orbit = new CartesianOrbit(new KeplerianOrbit(7.2e6, 0.01, 1.0, 0.3, 0.4, 0.5, PositionAngleType.MEAN, FramesFactory.getGCRF(), start, Constants.EIGEN5C_EARTH_MU));
        AttitudeProvider turning = new org.orekit.attitudes.LofOffset(FramesFactory.getGCRF(), org.orekit.frames.LOFType.QSW);
        // as a table of attitudes that ends
        AttitudeProvider limited = new AttitudeProvider() {
            @Override public Attitude getAttitude(org.orekit.utils.PVCoordinatesProvider pv, AbsoluteDate date, Frame frame) {
                if (date.isAfter(last)) throw new org.orekit.errors.OrekitException(org.orekit.errors.OrekitMessages.OUT_OF_RANGE_DATE, date, start, last);
                return turning.getAttitude(pv, date, frame);
            }
            @Override public <T extends org.hipparchus.CalculusFieldElement<T>> org.orekit.attitudes.FieldAttitude<T> getAttitude(org.orekit.utils.FieldPVCoordinatesProvider<T> pv, org.orekit.time.FieldAbsoluteDate<T> date, Frame frame) {
                return turning.getAttitude(pv, date, frame);
            }
        };
        List<Double> spins = new ArrayList<>();
        var p = new NumericalPropagator(new DormandPrince853Integrator(1e-3, 10, 1e-6, 1e-6), limited);
        p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
        p.setInitialState(new SpacecraftState(orbit, limited.getAttitude(orbit, start, orbit.getFrame())).addAdditionalData("seconds", new double[] {0}));
        p.addAdditionalDerivativesProvider(new org.orekit.propagation.integration.AdditionalDerivativesProvider() {
            @Override public String getName() { return "seconds"; }
            @Override public int getDimension() { return 1; }
            @Override public void init(SpacecraftState s, AbsoluteDate target) { spins.add(s.getAttitude().getSpin().getNorm()); }
            @Override public org.orekit.propagation.integration.CombinedDerivatives combinedDerivatives(SpacecraftState s) { return new org.orekit.propagation.integration.CombinedDerivatives(new double[] {1}, null); }
        });
        boolean failed = false;
        try { p.propagate(start.shiftedBy(100)); } catch (org.orekit.errors.OrekitException e) { failed = true; }
        p.propagate(start.shiftedBy(10));
        System.out.printf("F465 spin at the same start, as init of an AdditionalDerivativesProvider sees it: %.3g rad/s in a propagation that ends with an exception of the attitude law (%b), %.3g rad/s in the next one%n", spins.get(0), failed, spins.get(1));
    }

    /** Several propagators with the same handler: what they show of the attitude, and of an orbit whose states are osculating. */
    private static void propagatorsTogether() {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH;
        var orbit = new EquinoctialOrbit(new KeplerianOrbit(7.2e6, 0.01, 1.2, 0.3, 0.4, 0.5, PositionAngleType.MEAN, gcrf, start, Constants.EIGEN5C_EARTH_MU));
        java.util.function.Supplier<Propagator> numerical = () -> {
            var p = new org.orekit.propagation.numerical.NumericalPropagator(new org.hipparchus.ode.nonstiff.ClassicalRungeKuttaIntegrator(10));
            p.setInitialState(new SpacecraftState(orbit));
            p.setAttitudeProvider(new org.orekit.attitudes.LofOffset(gcrf, LOFType.LVLH_CCSDS));
            return p;
        };
        long[] seen = new long[2];
        new org.orekit.propagation.PropagatorsParallelizer(List.of(numerical.get(), numerical.get()), steps -> {
            for (var step : steps) for (int k = 0; k <= 50; k++) {
                seen[0]++;
                if (step.getInterpolatedState(step.getPreviousState().getDate().shiftedBy(0.2 * k)).getAttitude().getSpin().getNorm() == 0) seen[1]++;
            }
        }).propagate(start, start.shiftedBy(20000));
        System.out.printf("F485  two satellites along local axes in PropagatorsParallelizer: %s of %d states in their steps do not turn (another number in each run)%n", seen[1] > 0 ? "some" : "none", seen[0]);
        java.util.function.Supplier<Propagator> mean = () -> {
            var p = new org.orekit.propagation.semianalytical.dsst.DSSTPropagator(new org.hipparchus.ode.nonstiff.ClassicalRungeKuttaIntegrator(3600), PropagationType.OSCULATING);
            p.addForceModel(new org.orekit.propagation.semianalytical.dsst.forces.DSSTZonal(org.orekit.forces.gravity.potential.GravityFieldFactory.getUnnormalizedProvider(2, 0)));
            p.setInitialState(new SpacecraftState(orbit), PropagationType.MEAN);
            return p;
        };
        double[] a = new double[2];
        new org.orekit.propagation.PropagatorsParallelizer(List.of(mean.get(), mean.get()), steps -> {
            var end = steps.getFirst().getCurrentState();
            a[0] = steps.getFirst().getInterpolatedState(end.getDate()).getOrbit().getA(); a[1] = end.getOrbit().getA();
        }).propagate(start, start.shiftedBy(7200));
        System.out.printf("F486  semi-major axis of mean elements shown as osculating ones at the end of a common step: %.3f m by getInterpolatedState, %.3f m by getCurrentState%n", a[0], a[1]);
        Thread waits = new Thread(() -> new org.orekit.propagation.PropagatorsParallelizer(List.of(numerical.get(), numerical.get()), steps -> { }).propagate(start, start));
        waits.setDaemon(true);
        waits.start();
        try { waits.join(3000); } catch (InterruptedException e) { throw new IllegalStateException(e); }
        System.out.println("F487  PropagatorsParallelizer from a date to the same one: " + (waits.isAlive() ? "still waits after 3 s" : "ends") + "; one propagator alone: " + (numerical.get().propagate(start, start) == null ? "nothing" : "gives its state"));
    }

    /** An engine that starts and stops with events of filtered detectors. */
    private static void filteredTriggers() {
        var how = new org.orekit.propagation.events.EventDetectionSettings(600, 1e-6, 100);
        var node = new org.orekit.propagation.events.NodeDetector(how, new org.orekit.propagation.events.handlers.ContinueOnEvent(), FramesFactory.getGCRF());
        var up = new org.orekit.propagation.events.EventSlopeFilter<>(node, org.orekit.propagation.events.FilterType.TRIGGER_ONLY_INCREASING_EVENTS);
        var trigger = new org.orekit.forces.maneuvers.trigger.StartStopEventsTrigger<>(up, new org.orekit.propagation.events.ApsideDetector(how, new org.orekit.propagation.events.handlers.ContinueOnEvent()));
        var state = new SpacecraftState(new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 1e5), new Vector3D(0, 5300, 5300)), FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU));
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        String with;
        try { trigger.init(new org.orekit.propagation.FieldSpacecraftState<>(field, state), new FieldAbsoluteDate<>(field, state.getDate().shiftedBy(100))); with = "works"; } catch (NullPointerException e) { with = "NullPointerException"; }
        trigger.init(state, state.getDate().shiftedBy(100));
        System.out.println("F491  StartStopEventsTrigger with a filter, with derivatives: " + with + ", without: works");
    }

    /** A state with the derivatives by one parameter alone. */
    private static void narrowTransition() {
        var state = new SpacecraftState(new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 1e5), new Vector3D(0, 5300, 5300)), FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU));
        var column = org.hipparchus.linear.MatrixUtils.createRealMatrix(new double[][] {{1}, {2}, {3}, {4}, {5}, {6}, {7}});
        var s = org.orekit.utils.DerivativeStateUtils.buildSpacecraftStateTransitionGradient(state, column, null);
        var p = s.getPosition();
        System.out.println("F492 a state with the column 1 to 7 of derivatives: x " + p.getX().getGradient()[0] + ", y " + p.getY().getGradient()[0] + ", z " + p.getZ().getGradient()[0] + ", mass " + s.getMass().getGradient()[0]);
    }

    /** Nodes on three orbits by formula, whose handler makes the detectors look again. */
    private static void lookAgain() {
        var orbit = new KeplerianOrbit(7e6, 0.01, 1, 0, 0, 0, PositionAngleType.MEAN, FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU);
        var dates = new java.util.ArrayList<String>();
        var propagator = new org.orekit.propagation.analytical.KeplerianPropagator(orbit);
        propagator.addEventDetector(new org.orekit.propagation.events.NodeDetector(orbit, orbit.getFrame()).withHandler((s, d, increasing) -> {
            dates.add(String.format(java.util.Locale.US, "%.0f", s.getDate().durationFrom(orbit.getDate())));
            return dates.size() < 12 ? org.hipparchus.ode.events.Action.RESET_EVENTS : org.hipparchus.ode.events.Action.STOP;
        }));
        propagator.propagate(orbit.getDate().shiftedBy(3 * orbit.getKeplerianPeriod()));
        System.out.println("F494 RESET_EVENTS at every node of a motion by formula: events after " + dates + " s, and so on without an end");
    }

    /** Where a transition between two laws of attitude begins if the propagation goes backward. */
    private static void transitionBackward() {
        var orbit = new KeplerianOrbit(7e6, 0.01, 1, 0, 0, 0, PositionAngleType.MEAN, FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, Constants.EIGEN5C_EARTH_MU);
        AbsoluteDate event = orbit.getDate().shiftedBy(-1000), end = orbit.getDate().shiftedBy(-3000);
        double[] begin = new double[2];
        for (int k = 0; k < 2; k++) {
            int which = k;
            var laws = new org.orekit.attitudes.AttitudesSequence();
            var past = new org.orekit.attitudes.LofOffset(orbit.getFrame(), org.orekit.frames.LOFType.QSW);
            var future = new org.orekit.attitudes.LofOffset(orbit.getFrame(), org.orekit.frames.LOFType.TNW);
            laws.resetActiveProvider(future);
            laws.addSwitchingCondition(past, future, new org.orekit.propagation.events.SingleDateDetector(event).withHandler(new org.orekit.propagation.events.handlers.ContinueOnEvent()), true, true,
                new org.orekit.attitudes.transitions.models.TanyginTransitionModel(100, org.orekit.utils.AngularDerivativesFilter.USE_RR), (a, b, s) -> begin[which] = s.getDate().durationFrom(event));
            if (k == 0) new org.orekit.propagation.analytical.KeplerianPropagator(orbit, laws).propagate(end);
            else {
                var field = org.hipparchus.util.Binary64Field.getInstance();
                var same = new org.orekit.orbits.FieldKeplerianOrbit<>(field, orbit);
                new org.orekit.propagation.analytical.FieldKeplerianPropagator<>(same, laws).propagate(new FieldAbsoluteDate<>(field, end));
            }
        }
        System.out.println("F493 a transition backward begins " + begin[0] + " s after the event, with derivatives " + begin[1] + " s");
    }

    /** The velocity on an orbit at another date in a frame that turns. */
    private static void velocityLater() {
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH, later = date.shiftedBy(6 * 3600);
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 5300, 5300)), FramesFactory.getGCRF(), date, Constants.EIGEN5C_EARTH_MU);
        Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        System.out.println("F293  Orbit.getVelocity(date, ITRF) six hours later is " + orbit.getVelocity(later, itrf).distance(orbit.getPVCoordinates(later, itrf).getVelocity()) + " m/s from the velocity of getPVCoordinates");
    }

    /** The driver of the drag term of two-line elements. */
    private static void dragOfElements() {
        var tle = new org.orekit.propagation.analytical.tle.TLE("1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927", "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537");
        AbsoluteDate later = tle.getDate().shiftedBy(86400);
        Vector3D[] p = new Vector3D[3];
        for (int k = 0; k < 3; k++) {
            var propagator = org.orekit.propagation.analytical.tle.TLEPropagator.selectExtrapolator(tle);
            if (k > 0) propagator.getParametersDrivers().getFirst().setValue(1e-3);
            p[k] = k == 2 ? propagator.getPVCoordinates(later).getPosition() : propagator.propagate(later).getPosition();
        }
        System.out.println("F490  another drag term by its driver moves a satellite after a day by " + p[1].distance(p[0]) + " m when it is propagated, and by " + p[2].distance(p[0]) + " m for getPVCoordinates");
    }

    /** Laws at dates with derivatives: a body that turns about one of its axes, and where the ground is that an axis of the satellite meets. */
    private static void attitudesWithDerivatives() throws Exception {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 7500, 0)), gcrf, date, Constants.EIGEN5C_EARTH_MU);
        var inertia = new Inertia(new InertiaAxis(1, Vector3D.PLUS_I), new InertiaAxis(2, Vector3D.PLUS_J), new InertiaAxis(3, Vector3D.PLUS_K));
        var body = new TorqueFree(new Attitude(date, gcrf, new AngularCoordinates(Rotation.IDENTITY, new Vector3D(0, 0, 0.1), Vector3D.ZERO)), inertia);
        var field = org.hipparchus.analysis.differentiation.GradientField.getField(1);
        var satellite = new org.orekit.orbits.FieldCartesianOrbit<>(field, orbit);
        var later = new FieldAbsoluteDate<>(field, date).shiftedBy(org.hipparchus.analysis.differentiation.Gradient.variable(1, 0, 10));
        String[] found = {"still running after 2 s"};
        Thread run = new Thread(() -> { try { found[0] = "q3 = " + body.getAttitude(satellite, later, gcrf).getRotation().getQ3().getReal(); } catch (Throwable e) { found[0] = e.toString(); } });
        run.setDaemon(true);
        run.start();
        run.join(2000);
        System.out.println("F488  a body about its third axis after 10 s: q3 = " + body.getAttitude(orbit, date.shiftedBy(10), gcrf).getRotation().getQ3() + ", with derivatives: " + found[0]);
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, 0, gcrf);
        var target = GroundPointing.class.getDeclaredMethod("getTargetPV", FieldPVCoordinatesProvider.class, FieldAbsoluteDate.class, Frame.class);
        target.setAccessible(true);
        for (GroundPointing law : new GroundPointing[] {new LofOffsetPointing(gcrf, earth, new LofOffset(gcrf, LOFType.VVLH), Vector3D.PLUS_K), new NadirPointing(gcrf, earth)}) {
            @SuppressWarnings("unchecked")
            var pv = (FieldPVCoordinates<org.hipparchus.analysis.differentiation.Gradient>) target.invoke(law, satellite, new FieldAbsoluteDate<>(field, date).shiftedBy(org.hipparchus.analysis.differentiation.Gradient.variable(1, 0, 0)), gcrf);
            System.out.printf("F489  target of %s: velocity %.3f m/s, derivative of the position by the date %.3f m/s%n", law.getClass().getSimpleName(), pv.getVelocity().getY().getReal(), pv.getPosition().getY().getPartialDerivative(0));
        }
    }

    /** The date at which a signal is received, by the guess that the search for it starts with. */
    private static void receptionOfSignal() {
        Frame gcrf = FramesFactory.getGCRF();
        AbsoluteDate sent = AbsoluteDate.J2000_EPOCH;
        var timer = new org.orekit.signal.AdjustableReceiverSignalTimer(new ConstantPositionProvider(new Vector3D(2.0e7, 0, 0), gcrf));
        var emission = new org.orekit.signal.SignalEmissionCondition(sent, Vector3D.ZERO, gcrf);
        for (double guess : new double[] {0, 0.05, 0.1}) System.out.printf("F484  a signal over 20000 km, guess %.2f s after the emission: delay %.6f s, received %.6f s after the emission%n", guess,
            timer.computeDelay(emission, sent.shiftedBy(guess)), timer.computeReceptionCondition(emission, sent.shiftedBy(guess)).receptionDate().durationFrom(sent));
    }

    static void crdHumidity() {
        var block = new org.orekit.files.ilrs.CRD.CRDDataBlock();
        var t = AbsoluteDate.J2000_EPOCH;
        double[] h = {Double.NaN, 80, 90};
        for (int k = 0; k < h.length; k++) block.addMeteoData(new org.orekit.files.ilrs.CRD.MeteorologicalMeasurement(t.shiftedBy(10 * k), 1, 290, h[k]));
        var weather = block.getMeteoData();
        for (int dt : new int[]{5, 10, 15, 10}) {
            var date = t.shiftedBy(dt);
            System.out.println("F496 humidity at " + dt + " s, same reader " + weather.getMeteo(date).getHumidity() + ", fresh reader " + block.getMeteoData().getMeteo(date).getHumidity());
        }
    }

    public static void main(String[] args) throws Exception {
        // some leave threads behind, which would keep Java from ending
        Thread.currentThread().setUncaughtExceptionHandler((t, e) -> { e.printStackTrace(); System.exit(1); });
        Setup.orekitData();
        for (String part : args) UpstreamFindings.class.getDeclaredMethod(part).invoke(null);
        if (args.length > 0) System.exit(0);
        crdHumidity();
        impulsePlanning();
        shootingBuilders();
        zeroApsideInterval();
        restartedEngines();
        adamsWithManySteps();
        averagedForcesUsedAgain();
        neverEndingAdams();
        constantRateForLong();
        separately("neverEndingAlmanacs");
        separately("damagedArrays");
        separately("hugeFiles");
        infiniteOrder();
        productTooLarge();
        smallCovariance();
        blankCovariance();
        infiniteStages();
        lessCommonForces();
        osculatingDerivatives();
        termsAfterEvents();
        fitsToStates();
        resonanceAfterEvent();
        pointsOfFirstOrbit();
        matricesWithDetectors();
        engineStaysOff();
        sharedSolarIndices();
        empiricalAccelerations();
        torqueFree();
        adjustableIntervals();
        partials();
        sharedParameters();
        wideRegions();
        sameEventTwice();
        trackOfEccentricOrbit();
        ephemerisWithoutLength();
        sunlightNowhere();
        meanElementsOverNoTime();
        matricesOverNoTime();
        covariancesBetweenDates();
        covariancesInOtherFrames();
        storedOrbits();
        glonassAlmanacs();
        longGlonassOrbits();
        stepsBack();
        shadow();
        ccsdsMessages();
        attitudeHistories();
        writtenMessages();
        writtenFiles();
        orientationFiles();
        units();
        timeFiles();
        filesOfArraysAndStations();
        filesTogether();
        ephemerisFiles();
        environment();
        nequickDerivatives();
        nequickAtPoles();
        spaceWeather();
        analytical();
        events();
        earth();
        elements();
        tolerances();
        maneuvers();
        yawUnderThrust();
        gravityFile();
        exchangedOrder();
        missingInterval();
        coveredGap();
        replacedSpan();
        tides();
        gnss();
        frames();
        estimation();
        filterWithFixedCoordinates();
        severalSatellites();
        meanFilters();
        meanParameters();
        meanBatch();
        rmsOfRejected();
        gooding();
        collision();
        resonance();
        shortPeriods();
        rejectedStep();
        outlier();
        delayRate();
        twoStations();
        modifiersWithoutDerivatives();
        clocks();
        generation();
        laserRanges();
        propellant();
        ambiguities();
        ambiguityCache();
        delayAtZenith();
        stateOfModifiers();
        sharedEarth();
        processing();
        turns();
        messages();
        streams();
        subFrames();
        writers();
        earthModels();
        relativeMotion();
        optimalControl();
        loxodromes();
        rotatingFrame();
        magneticFrame();
        lagrangeOrbits();
        multipleShooting();
        rotatingPartials();
        tiles();
        densityDerivatives();
        clockWithoutTerms();
        splicedOrbits();
        messageStreams();
        polygonalFootprints();
        modelMatrices();
        tleMatrices();
        gnssMatrices();
        encounterFrames();
        changedStates();
        matricesOfChangedStates();
        burnDates();
        navigationFactories();
        effectsAndParts();
        receiverAntennas();
        treeOfFrames();
        fieldDates();
        fieldFrames();
        fieldOrbits();
        framesOfMessages();
        clockOfASatellite();
        geodeticTrajectories();
        segmentWithoutData();
        try { dataSets(); } catch (IOException | ParseException e) { throw new IllegalStateException(e); }
        fieldCollisionMethods();
        fieldEncounter();
        fieldRelativeManeuver();
        fieldSpacecraftStates();
        fieldNumericalPropagation();
        fieldMessages();
        numbersInEphemerides();
        ratesBehindEffects();
        formerLawOfAnEphemeris();
        clearedMatrices();
        frozenAfterFailure();
        forgottenMassRate();
        derivativesAfterEvent();
        receptionOfSignal();
        propagatorsTogether();
        propagators();
        separately("signOfNoAngle");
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
        parameters();
        fieldTroposphere();
        clockParameters();
        fixedRateElsewhere();
        separately("earthAtNoDate");
        casters();
        navigationClocks();
        calendars();
        knownOrbit();
        builtElements();
        sharedDrag();
        galileoAtNoon();
        // last, because they can leave threads running
        attitudesWithDerivatives();
        dragOfElements();
        velocityLater();
        filteredTriggers();
        narrowTransition();
        transitionBackward();
        lookAgain();
        movingFrames();
        freeMotion();
        freeMotionWithDetectorsAndForces();
        geometry();
        attitudes();
        gnssFiles();
        detectors();
        jacobi();
        meanFromAnEvent();
        System.exit(0);
    }
}
