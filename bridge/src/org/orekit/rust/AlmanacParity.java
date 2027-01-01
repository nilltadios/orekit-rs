package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.Function;
import java.util.stream.*;
import org.hipparchus.analysis.differentiation.UnivariateDerivative2;
import org.orekit.data.DataContext;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.GLONASSAlmanac;
import org.orekit.propagation.analytical.intelsat.*;
import org.orekit.propagation.conversion.averaging.*;
import org.orekit.propagation.conversion.averaging.converters.*;
import org.orekit.propagation.conversion.averaging.elements.*;
import org.orekit.rust.InterpolationParity.*;
import org.orekit.rust.RustAveraged.Theory;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares GLONASS almanacs, Intelsat's elements and mean elements by four theories with Orekit, bit for bit. */
public final class AlmanacParity {
    static final Frame GCRF = FramesFactory.getGCRF(), TEME = FramesFactory.getTEME();
    static final int DATES = 40;

    /** Mostly small numbers, of either sign, and sometimes zero. */
    static double some(SplittableRandom r, double size) {
        return switch (r.nextInt(12)) { case 0 -> 0; case 1 -> size * 1e-6 * r.nextDouble(-1, 1); default -> size * r.nextDouble(-1, 1); };
    }

    static List<AbsoluteDate> dates(SplittableRandom r, AbsoluteDate start, double span) {
        return IntStream.range(0, DATES).mapToObj(i -> i == 0 ? start : start.shiftedBy(some(r, span))).toList();
    }

    static GLONASSAlmanac almanac(SplittableRandom r, int i) {
        // corrected by J2 5000 s after the node, this perigee is at the node (F185)
        if (i == 0) return new GLONASSAlmanac(1, 0, 1, 1, 2024, 20000, 1, 0, -0.00031744, 0.01, 0, 0, 0, 0, 0);
        double e = switch (r.nextInt(8)) { case 0 -> 0; case 1 -> Math.pow(10, -9 * r.nextDouble()); case 2 -> 0.9 * r.nextDouble(); default -> 0.01 * r.nextDouble(); };
        double pa = switch (r.nextInt(8)) { case 0 -> r.nextInt(-2, 3) * Math.PI / 2; case 1 -> r.nextInt(-1, 2) * Math.PI + some(r, 1e-7); default -> 3.2 * r.nextDouble(-1, 1); };
        double time = r.nextInt(6) == 0 ? r.nextInt(24) * 3600 : 86400 * r.nextDouble();
        // day 27 of four years counts differently (F186)
        DateComponents day = r.nextInt(20) == 0 ? new DateComponents(2000 + 4 * r.nextInt(8), 1, 27) : new DateComponents(r.nextInt(1997, 2032), r.nextInt(1, 13), r.nextInt(1, 29));
        double lambda = some(r, 3.2), incline = some(r, 0.05), longer = some(r, 3000), rate = some(r, 0.01);
        // for ever otherwise (F357); what Rust gives then is compared below. The corrections change the eccentricity by less than 0.002
        while (!ends(e, pa, incline, longer) || !ends(e + 0.002, pa, incline, longer)) e -= 0.01;
        return new GLONASSAlmanac(i % 24, 0, day.getDay(), day.getMonth(), day.getYear(), time, lambda, incline, pa, e, longer, rate, 0, 0, 0);
    }

    /** Whether Orekit's search for the semi-major axis ends, by its formulas without the corrections. */
    static boolean ends(double e, double pa, double incline, double longer) {
        double period = 40544 + longer, node = period, last = 0, s = Math.sin(Math.toRadians(64.8) + incline), open = 1 - e * e, along = 1 + e * Math.cos(pa);
        if (e >= 1) return false;
        for (int k = 0; k < 1000; k++) {
            double a = Math.cbrt(Math.pow(node / (2 * Math.PI), 2) * 3.986004418e14), size = 6378136 / (a * open);
            if (Math.abs(a - last) <= 0.01) return true;
            node = period / (1 - 1.5 * 1.08262575e-3 * size * size * ((2 - 2.5 * s * s) * Math.pow(open, 1.5) / (along * along) + along * along * along / open));
            last = a;
        }
        return false;
    }

    static void glonass(RustContext ctx, Frame itrf, int n) {
        SplittableRandom r = Seeds.random(3);
        Count fixed = new Count(), inertial = new Count();
        for (int i = 0; i < n; i++) {
            GLONASSAlmanac a = almanac(r, i);
            List<AbsoluteDate> dates = new ArrayList<>(dates(r, a.getDate(), r.nextInt(4) == 0 ? 2e8 : 2e5));
            if (i == 0) dates.set(1, a.getDate().shiftedBy(5000));
            GLONASSAnalyticalPropagator orekit;
            // corrected by J2, the eccentricity of some is 1
            try { orekit = new GLONASSAnalyticalPropagatorBuilder(a).ecef(itrf).eci(GCRF).build(); } catch (RuntimeException e) {
                inertial.compare("almanac " + i + " of a line", new double[] {Double.NaN}, new double[] {RustAlmanacs.glonass(ctx, List.of(a), dates, true)[0][0].getVelocity().getX()});
                continue;
            }
            PVCoordinates[] there = RustAlmanacs.glonass(ctx, List.of(a), dates, false)[0], here = RustAlmanacs.glonass(ctx, List.of(a), dates, true)[0];
            for (int k = 0; k < DATES; k++) {
                AbsoluteDate date = dates.get(k);
                String what = "almanac " + i + ", e " + a.getE() + ", perigee " + a.getPa() + ", date " + k;
                fixed.compare(what, RustInterpolation.array(orekit.propagateInEcef(date)), RustInterpolation.array(there[k]));
                inertial.compare(what, RustInterpolation.array(orekit.propagateOrbit(date).getPVCoordinates()), RustInterpolation.array(here[k]));
            }
        }
        // for this eccentricity Orekit looks for the semi-major axis for ever (F357), Rust gives no numbers
        AbsoluteDate date = new AbsoluteDate(2024, 1, 1, TimeScalesFactory.getUTC());
        for (double x : RustInterpolation.array(RustAlmanacs.glonass(ctx, List.of(new GLONASSAlmanac(1, 0, 1, 1, 2024, 20000, 1, 0, 0, 0.96, 0, 0, 0, 0, 0)), List.of(date), false)[0][0]))
            fixed.compare("almanac without a semi-major axis", new double[] {Double.NaN}, new double[] {x});
        // a value that is not a number: Orekit looks for ever if it is the perigee, and does not begin if it is one of the others that count
        for (int i = 0; i < 6; i++) {
            double[] v = {1, 0.01, 0.5, 0.01, 100, 0.001};
            v[i] = Double.NaN;
            var a = new GLONASSAlmanac(1, 0, 1, 1, 2024, 20000, v[0], v[1], v[2], v[3], v[4], v[5], 0, 0, 0);
            double[] want = null;
            if (i != 2) try { want = RustInterpolation.array(new GLONASSAnalyticalPropagatorBuilder(a).ecef(itrf).eci(GCRF).build().propagateInEcef(date)); } catch (RuntimeException e) { }
            double[] got = RustInterpolation.array(RustAlmanacs.glonass(ctx, List.of(a), List.of(date), false)[0][0]);
            fixed.compare("almanac whose value " + i + " is not a number", want == null ? new double[] {Double.NaN} : want, want == null ? new double[] {got[3]} : got);
        }
        fixed.report("GLONASS almanacs, Earth-fixed");
        inertial.report("GLONASS almanacs in GCRF");
    }

    static double[] array(UnivariateDerivative2 x) { return new double[] {x.getValue(), x.getFirstDerivative(), x.getSecondDerivative()}; }

    static double[] numbers(PVCoordinates state, double[]... polar) {
        return InterpolationParity.join(Stream.concat(Stream.of(RustInterpolation.array(state)), Stream.of(polar)).toArray(double[][]::new));
    }

    static void intelsat(RustContext ctx, Frame itrf, AbsoluteDate start, int n) {
        SplittableRandom r = Seeds.random(5);
        Count fixed = new Count(), inertial = new Count();
        for (int i = 0; i < n; i++) {
            AbsoluteDate epoch = start.shiftedBy(some(r, 3e8));
            var e = new IntelsatElevenElements(epoch, 360 * r.nextDouble(), some(r, 0.05), some(r, 0.002), some(r, 0.05), some(r, 0.001), some(r, 0.05), some(r, 0.001),
                some(r, 0.1), some(r, 0.002), some(r, 0.1), some(r, 0.002));
            List<AbsoluteDate> dates = dates(r, epoch, r.nextInt(4) == 0 ? 3e7 : 7e5);
            var orekit = new IntelsatElevenElementsPropagator(e, GCRF, itrf);
            var there = RustAlmanacs.intelsat(ctx, List.of(e), dates, false)[0];
            var here = RustAlmanacs.intelsat(ctx, List.of(e), dates, true)[0];
            for (int k = 0; k < DATES; k++) {
                String what = "satellite " + i + ", date " + k;
                PVCoordinates want = orekit.propagateInEcef(dates.get(k));
                fixed.compare(what, numbers(want, array(orekit.getEastLongitudeDegrees()), array(orekit.getGeocentricLatitudeDegrees()), array(orekit.getOrbitRadius())),
                    numbers(there[k].state(), there[k].longitude(), there[k].latitude(), there[k].distance()));
                inertial.compare(what, RustInterpolation.array(orekit.propagateOrbit(dates.get(k)).getPVCoordinates()), RustInterpolation.array(here[k].state()));
            }
        }
        fixed.report("Intelsat's elements, Earth-fixed");
        inertial.report("Intelsat's elements in GCRF");
    }

    static AveragedOrbitalState state(Theory theory, UnnormalizedSphericalHarmonicsProvider field, AbsoluteDate date, double[] e) {
        return switch (theory) {
            case BROUWER_LYDDANE -> new BrouwerLyddaneOrbitalState(date, new AveragedKeplerianWithMeanAngle(e[0], e[1], e[2], e[3], e[4], e[5]), GCRF, field);
            case ECKSTEIN_HECHLER -> new EcksteinHechlerOrbitalState(date, new AveragedCircularWithMeanAngle(e[0], e[1], e[2], e[3], e[4], e[5]), GCRF, field);
            case SGP4 -> new SGP4OrbitalState(date, new AveragedKeplerianWithMeanAngle(e[0], e[1], e[2], e[3], e[4], e[5]));
            case DSST_6X0 -> new DSST6X0OrbitalState(date, new AveragedEquinoctialWithMeanAngle(e[0], e[1], e[2], e[3], e[4], e[5]), GCRF, field);
        };
    }

    static OsculatingToAveragedConverter<?> converter(Theory theory, UnnormalizedSphericalHarmonicsProvider field, double tolerance, int limit) {
        return switch (theory) {
            case BROUWER_LYDDANE -> new OsculatingToBrouwerLyddaneConverter(tolerance, limit, field);
            case ECKSTEIN_HECHLER -> new OsculatingToEcksteinHechlerConverter(tolerance, limit, field);
            case SGP4 -> new OsculatingToSGP4Converter(tolerance, limit, 1.0, DataContext.getDefault());
            case DSST_6X0 -> new OsculatingToDSST6X0Converter(tolerance, limit, field);
        };
    }

    /** Orbits for a theory in any variables, now and then with other forces, which mean elements must not depend on. */
    static Both osculating(SplittableRandom r, Theory theory, AbsoluteDate date) {
        Orbit o = AnalyticalParity.orbit(r, theory == Theory.ECKSTEIN_HECHLER, date);
        if (theory == Theory.SGP4) o = new CartesianOrbit(o.getPVCoordinates(), TEME, date, o.getMu());
        if (r.nextInt(5) == 0) {
            PVCoordinates p = o.getPVCoordinates();
            PVCoordinates forced = new PVCoordinates(p.getPosition(), p.getVelocity(), p.getAcceleration().scalarMultiply(1 + 1e-3 * r.nextDouble()));
            o = new CartesianOrbit(forced, o.getFrame(), date, o.getMu());
            OrbitParamsType to = InterpolationParity.TYPES[r.nextInt(4)];
            try { o = to.convertType(o); } catch (RuntimeException e) { /* stays as it is */ }
            // these remember the place they were made from
            if (o.getType() == OrbitParamsType.KEPLERIAN) return new Both(o, Row.through(o.getType(), forced, o.getMu()));
        }
        return new Both(o, Row.of(o));
    }

    static double[] elements(OrbitParamsType type, Orbit o) {
        double[] y = new double[6];
        type.mapOrbitToArray(o, PositionAngleType.MEAN, y, null);
        return y;
    }

    static void averaged(RustContext ctx, AbsoluteDate start, int n, Theory theory, UnnormalizedSphericalHarmonicsProvider field) {
        SplittableRandom r = Seeds.random(theory.ordinal());
        Count there = new Count(), back = new Count();
        double[][] limits = {{1e-12, 100}, {1e-9, 100}, {1e-13, 7}};
        for (double[] limit : limits) {
            List<AbsoluteDate> dates = new ArrayList<>();
            List<Both> orbits = new ArrayList<>();
            for (int i = 0; i < n; i++) { dates.add(start.shiftedBy(some(r, 1e8))); orbits.add(osculating(r, theory, dates.get(i))); }
            // just above the Earth with the mass that belongs to the orbit, and below with that of the model
            if (theory == Theory.SGP4) {
                Orbit o = new EquinoctialOrbit(6378137, 1e-3, 2e-3, 0.1, 0.2, 0.3, PositionAngleType.TRUE, TEME, dates.getLast(), Constants.EIGEN5C_EARTH_MU);
                orbits.set(n - 1, new Both(o, Row.of(o)));
            }
            var orekit = converter(theory, field, limit[0], (int) limit[1]);
            double[][] mean = IntStream.range(0, n).parallel().mapToObj(i -> InterpolationParity.tried(6, () -> orekit.convertToAveraged(orbits.get(i).orbit()).getAveragedElements().toArray())).toArray(double[][]::new);
            double[][] got = RustAveraged.toMean(ctx, theory, field, limit[0], (int) limit[1], dates, orbits.stream().map(Both::row).toList());
            for (int i = 0; i < n; i++) there.compare("orbit " + i + " within " + limit[0] + ", " + orbits.get(i).orbit(), mean[i], got[i]);

            // where there are none, the osculating ones serve as well
            OrbitParamsType type = switch (theory) { case ECKSTEIN_HECHLER -> OrbitParamsType.CIRCULAR; case DSST_6X0 -> OrbitParamsType.EQUINOCTIAL; default -> OrbitParamsType.KEPLERIAN; };
            for (int i = 0; i < n; i++) if (Double.isNaN(mean[i][0]) || i % 4 == 0) {
                Orbit o = orbits.get(i).orbit();
                mean[i] = InterpolationParity.tried(6, () -> elements(type, o));
            }
            Function<Integer, double[]> osculating = i -> InterpolationParity.tried(6, () -> {
                PVCoordinates p = state(theory, field, dates.get(i), mean[i]).toOsculatingOrbit().getPVCoordinates();
                return Arrays.copyOf(RustInterpolation.array(p), 6);
            });
            double[][] want = IntStream.range(0, n).parallel().mapToObj(osculating::apply).toArray(double[][]::new);
            got = RustAveraged.toOsculating(ctx, theory, field, dates, List.of(mean));
            for (int i = 0; i < n; i++) back.compare("orbit " + i + " from " + Arrays.toString(mean[i]), want[i], got[i]);
        }
        there.report(theory + ", mean elements");
        back.report(theory + ", osculating orbits");
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2020, 3, 1, TimeScalesFactory.getUTC());
        Frame itrf = new Frame(GCRF, new ExactEarth(false), "exact ITRF");
        var field = GravityFieldFactory.getUnnormalizedProvider(GravityFieldFactory.getConstantNormalizedProvider(6, 0, start));
        try (RustContext ctx = new RustContext(data)) {
            glonass(ctx, itrf, n);
            intelsat(ctx, itrf, start, n);
            for (Theory theory : Theory.values()) averaged(ctx, start, theory == Theory.DSST_6X0 ? n : 4 * n, theory, field);
        }
        System.out.println(InterpolationParity.failures == 0 ? "ALL BIT-IDENTICAL" : InterpolationParity.failures + " VALUES DIFFER");
        System.exit(InterpolationParity.failures == 0 ? 0 : 1);
    }
}
