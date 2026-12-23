package org.orekit.rust;

import java.nio.file.*;
import java.util.*;
import java.util.function.DoubleUnaryOperator;
import org.hipparchus.analysis.solvers.BracketingNthOrderBrentSolver;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.ode.*;
import org.hipparchus.ode.events.Action;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.hipparchus.util.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.files.ccsds.ndm.*;
import org.orekit.files.ccsds.ndm.cdm.Cdm;
import org.orekit.files.ccsds.ndm.odm.ocm.*;
import org.orekit.files.ccsds.ndm.odm.oem.*;
import org.orekit.files.ccsds.ndm.odm.omm.Omm;
import org.orekit.files.ccsds.ndm.odm.opm.Opm;
import org.orekit.files.ccsds.utils.generation.KvnGenerator;
import org.orekit.files.ilrs.*;
import org.orekit.files.rinex.navigation.*;
import org.orekit.files.stk.*;
import org.orekit.forces.gravity.HolmesFeatherstoneAttractionModel;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.ToleranceProvider;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.ContinueOnEvent;
import org.orekit.propagation.numerical.NumericalPropagator;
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
        show("C1    AEM with the angular velocity (0, 0, 1) deg/s in the spacecraft frame", rate, aem);
        show("C1    the same numbers in the outer frame", rate, aem.replace("ANGVEL_FRAME = SC_BODY_1", "ANGVEL_FRAME = EME2000"));
        String swapped = aem.replace("REF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1", "REF_FRAME_A = SC_BODY_1\nREF_FRAME_B = EME2000");
        show("C1    attitudes from the spacecraft to the outer frame, angular velocity in the spacecraft frame", rate, swapped);
        show("C1    the same numbers in the outer frame", rate, swapped.replace("ANGVEL_FRAME = SC_BODY_1", "ANGVEL_FRAME = EME2000"));

        String quaternion = aem.replace("/ANGVEL", "").replace("ANGVEL_FRAME = SC_BODY_1\n", "").replace(" 0 0 1\n", "\n");
        AbsoluteDate date = new AbsoluteDate(2020, 1, 1, TimeScalesFactory.getUTC());
        Reading attitude = s -> {
            var segment = parsers().buildAemParser().parseMessage(text(s)).getSegments().get(0);
            Vector3D x = Vector3D.PLUS_J;
            return "+Y of the outer frame is " + segment.getAngularCoordinates().get(0).getRotation().applyTo(x) + " from the coordinates, "
                + segment.getAttitudeProvider().getAttitude((d, f) -> new TimeStampedPVCoordinates(d, new Vector3D(7e6, 0, 0), new Vector3D(0, 7.5e3, 0)), date, FramesFactory.getEME2000()).getRotation().applyTo(x)
                + " from the provider";
        };
        show("C2    AEM from EME2000 to the spacecraft", attitude, quaternion);
        show("C2    the same numbers from the spacecraft to EME2000", attitude, quaternion.replace("REF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1", "REF_FRAME_A = SC_BODY_1\nREF_FRAME_B = EME2000"));

        String apm = "CCSDS_APM_VERS = 2.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nOBJECT_NAME = A\nOBJECT_ID = 2020-001A\nTIME_SYSTEM = UTC\nEPOCH = 2020-01-01T00:00:00\n"
            + "QUAT_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nQ1 = " + half + "\nQ2 = 0\nQ3 = 0\nQC = " + half + "\nQUAT_STOP\n"
            + "ANGVEL_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nANGVEL_FRAME = SC_BODY_1\nANGVEL_X = 0 [deg/s]\nANGVEL_Y = 0 [deg/s]\nANGVEL_Z = 1 [deg/s]\nANGVEL_STOP\n";
        Reading spin = s -> {
            Vector3D v = parsers().buildApmParser().parseMessage(text(s)).getSegments().get(0).getData().getAttitude(FramesFactory.getEME2000(), null).getSpin();
            return String.format(Locale.US, "(%.3f, %.3f, %.3f) deg/s along the spacecraft axes", FastMath.toDegrees(v.getX()), FastMath.toDegrees(v.getY()), FastMath.toDegrees(v.getZ()));
        };
        show("C3    APM with the angular velocity (0, 0, 1) deg/s in the spacecraft frame", spin, apm);
        show("C3    the same numbers in the outer frame", spin, apm.replace("ANGVEL_FRAME = SC_BODY_1", "ANGVEL_FRAME = EME2000"));
        show("C3    APM without EPOCH", s -> "read, epoch " + parsers().buildApmParser().parseMessage(text(s)).getSegments().get(0).getData().getEpoch(), apm.replace("EPOCH = 2020-01-01T00:00:00\n", ""));

        String cdm = ccsds("cdm/CDMExample1.txt");
        Reading miss = s -> parsers().buildCdmParser().parseMessage(text(s)).getRelativeMetadata().getMissDistance() + " m";
        show("C4    CDM, miss distance", miss, cdm);
        show("C4    CDM without MISS_DISTANCE", miss, cdm.replaceAll("MISS_DISTANCE.*\n", ""));
        Reading owners = s -> parsers().buildCdmParser().parseMessage(text(s)).getSegments().stream().map(o -> o.getData().getUserDefinedBlock().map(u -> u.getParameters().toString()).orElse("none")).toList();
        String xmlCdm = ccsds("cdm/CDMExample_issue_940.xml"), block = "<userDefinedParameters><USER_DEFINED_OWNER>%s</USER_DEFINED_OWNER></userDefinedParameters>";
        String second = xmlCdm.replaceAll("(?s)<userDefinedParameters>.*?</userDefinedParameters>", block.formatted("SECOND"));
        int end = second.indexOf("</data>", second.indexOf("<segment>"));
        show("C5    CDM with OWNER = FIRST in the first object and OWNER = SECOND in the second one, parameters of both", owners, second.substring(0, end) + block.formatted("FIRST") + second.substring(end));
        show("C5    CDM with this parameter in the second object only, in the form of the other XML messages, USER_DEFINED with an attribute", owners,
            second.replace("<USER_DEFINED_OWNER>SECOND</USER_DEFINED_OWNER>", "<USER_DEFINED parameter=\"OWNER\">SECOND</USER_DEFINED>"));
        String textCdm = ccsds("cdm/CDMExample_issue_940.txt");
        show("C5    CDM of version 2 in text with a parameter, second object with an alternate covariance", owners, textCdm);
        show("C5    the same without the alternate covariance", owners, textCdm.replaceAll("(?s)(OBJECT2.*?)ALT_COV_TYPE[^\n]*\n(.*?)CSIG3EIGVEC3[^\n]*\n", "$1$2"));

        String opm = "CCSDS_OPM_VERS = 3.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nOBJECT_NAME = A\nOBJECT_ID = 2020-001A\nCENTER_NAME = EARTH\nREF_FRAME = GCRF\nTIME_SYSTEM = UTC\n"
            + "EPOCH = 2020-01-01T00:00:00\nX = 7000\nY = 0\nZ = 0\nX_DOT = 0\nY_DOT = 7.5\nZ_DOT = 0\n";
        String burn = "MAN_EPOCH_IGNITION = 2020-01-01T01:00:00\nMAN_DURATION = 10\nMAN_DELTA_MASS = -1\nMAN_REF_FRAME = RTN\nMAN_DV_1 = 0\nMAN_DV_2 = 0.001\nMAN_DV_3 = 0\n";
        Reading burns = s -> parsers().buildOpmParser().parseMessage(text(s)).getData().getManeuvers().size() + " manoeuvres";
        show("C6    OPM with 2 manoeuvres", burns, opm + burn + burn);
        show("C6    OPM without the last line of the second", burns, opm + burn + burn.replace("MAN_DV_3 = 0\n", ""));
        String tdm = "CCSDS_TDM_VERS = 2.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = UTC\nPARTICIPANT_1 = A\nMETA_STOP\nDATA_START\n"
            + "ANGLE_1 = 2020-01-01T00:00:00 1\nANGLE_1 = 2020-01-01T00:00:01 2\nDATA_STOP\n";
        Reading segments = s -> parsers().buildTdmParser().parseMessage(text(s)).getSegments().stream().map(x -> x.getData().getObservations().size()).toList();
        show("C6    TDM, observations in each segment", segments, tdm);
        show("C6    TDM without DATA_STOP", segments, tdm.replace("DATA_STOP\n", ""));
        show("C6    TDM with DATA_START again before the second observation", segments, tdm.replace("ANGLE_1 = 2020-01-01T00:00:01", "DATA_START\nANGLE_1 = 2020-01-01T00:00:01"));
        show("C6    AEM without DATA_STOP, segments", s -> parsers().buildAemParser().parseMessage(text(s)).getSegments().size(), aem.replace("DATA_STOP\n", ""));
        String ocm = "CCSDS_OCM_VERS = 3.0\nCREATION_DATE = 2020-01-01T00:00:00\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = UTC\nEPOCH_TZERO = 2020-01-01T00:00:00\nMETA_STOP\n"
            + "TRAJ_START\nTRAJ_REF_FRAME = GCRF\nTRAJ_TYPE = KEPLERIAN\n0 7000 0.01 50 0 0 90\nTRAJ_STOP\n";
        Reading trajectories = s -> parsers().buildOcmParser().parseMessage(text(s)).getData().getTrajectoryBlocks().size() + " trajectories";
        show("C6    OCM with TRAJ_STOP twice", trajectories, ocm + "TRAJ_STOP\n");
        show("C6    OCM without TRAJ_STOP", s -> parsers().buildOcmParser().parseMessage(text(s)).getData().getTrajectoryBlocks(), ocm.replace("TRAJ_STOP\n", ""));

        Reading gm = s -> {
            Ocm m = parsers().buildOcmParser().parseMessage(text(s));
            var trajectory = m.getData().getTrajectoryBlocks().get(0);
            return trajectory.getCoordinates().get(0).getVelocity().getNorm() + " m/s, computed with " + trajectory.getMu() + " m3/s2, while the message has " + m.getData().getPerturbationsBlock().map(PerturbationsShow::gm).orElse("none");
        };
        show("C7    OCM with Keplerian elements, velocity", gm, ocm);
        show("C7    the same with GM = 300000 km3/s2 in the message", gm, ocm + "PERT_START\nGM = 300000 [km**3/s**2]\nPERT_STOP\n");

        String omm = ccsds("odm/omm/OMMExample1.txt");
        show("C8    OMM with a true anomaly, written again", s -> lines(written(parsers().buildOmmParser().parseMessage(text(s))), "ANOMALY"), omm.replace("MEAN_ANOMALY", "TRUE_ANOMALY"));
        show("C8    OMM with BTERM and AGOM instead of BSTAR, read", s -> "BTERM = " + parsers().buildOmmParser().parseMessage(text(s)).getData().getTLEBlock().get().getBTerm(), sgp4Xp(omm));
        show("C8    the same, written again", s -> lines(written(parsers().buildOmmParser().parseMessage(text(s))), "BTERM", "AGOM"), sgp4Xp(omm));
        show("C8    OPM with X_DDOT = 0.001 km/s2, written again", s -> lines(written(parsers().buildOpmParser().parseMessage(text(s))), "DDOT"), opm + "X_DDOT = 0.001\nY_DDOT = 0\nZ_DDOT = 0\n");
        show("C8    OPM with a manoeuvre without MAN_DURATION, written again", s -> lines(written(parsers().buildOpmParser().parseMessage(text(s))), "MAN_"), opm + burn.replace("MAN_DURATION = 10\n", ""));
        String[] kept = {"CLASSIFICATION", "CONJUNCTION_ID", "ALT_COV_TYPE", "CX_X", "USER_DEFINED"};
        String cdm2 = ccsds("cdm/CDMExample_issue_940.txt");
        show("C8    CDM 2.0, lines read", s -> lines(s, kept).length() > 2, cdm2);
        show("C8    the same lines written again", s -> lines(written(parsers().buildCdmParser().parseMessage(text(s))), kept), cdm2);

        show("C9    TDM without RANGE_MODULUS, getRangeModulus", s -> parsers().buildTdmParser().parseMessage(text(s)).getSegments().get(0).getMetadata().getRangeModulus(null), tdm.replace("META_STOP", "RANGE_UNITS = km\nMETA_STOP"));
        show("C9    TDM without CORRECTION_RANGE, getCorrectionRange", s -> parsers().buildTdmParser().parseMessage(text(s)).getSegments().get(0).getMetadata().getCorrectionRange(null), tdm.replace("META_STOP", "RANGE_UNITS = km\nMETA_STOP"));
        for (String word : List.of("YES", "UNKNOWN", "UNKOWN"))
            show("C9    CDM with OBS_BEFORE_NEXT_MESSAGE = " + word, s -> parsers().buildCdmParser().parseMessage(text(s)).getSegments().get(0).getMetadata().getObsBeforeNextMessage(),
                ccsds("cdm/CDMExample_issue_940.txt").replaceFirst("(?m)^OBS_BEFORE_NEXT_MESSAGE .*", "OBS_BEFORE_NEXT_MESSAGE = " + word));
        System.out.println("C9    values of YesNoUnknown: " + Arrays.toString(org.orekit.files.ccsds.definitions.YesNoUnknown.values()));
        show("C9    XML element whose only child has the same name", s -> parsers().buildOmmParser().parseMessage(text(s)), "<?xml version=\"1.0\"?>\n<omm id=\"CCSDS_OMM_VERS\" version=\"3.0\"><header><COMMENT><COMMENT>a</COMMENT></COMMENT></header></omm>");
    }

    static final class PerturbationsShow { static String gm(Perturbations p) { return "GM = " + p.getGm(); } }

    /** Turns the drag term of an OMM into those of the extended SGP4 model. */
    static String sgp4Xp(String omm) {
        return omm.replaceAll("EPHEMERIS_TYPE.*", "EPHEMERIS_TYPE = 4").replaceAll("BSTAR.*", "BTERM = 0.02 [m**2/kg]\nAGOM = 0.01 [m**2/kg]");
    }

    public static void main(String[] args) throws Exception {
        Setup.orekitData();
        ccsdsMessages();
        ephemerisFiles();
        spaceWeather();
        analytical();
        events();
        earth();
        elements();
        tolerances();
        maneuvers();
        gravityFile();
        tides();
        gnss();
        frames();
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
