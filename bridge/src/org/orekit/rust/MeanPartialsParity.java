package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.analysis.differentiation.Gradient;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.propagation.semianalytical.dsst.utilities.FieldAuxiliaryElements;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares derivatives of the averaged equations and of the short-period terms with Orekit's DSST, bit for bit. */
public final class MeanPartialsParity {
    /** With the elements as variables. */
    static FieldSpacecraftState<Gradient> state(Mean m) {
        Gradient[] e = IntStream.range(0, 6).mapToObj(i -> Gradient.variable(6, i, m.elements()[i])).toArray(Gradient[]::new);
        var orbit = new FieldEquinoctialOrbit<>(e[0], e[1], e[2], e[3], e[4], e[5], PositionAngleType.MEAN, MeanElementsParity.GCRF,
            new FieldAbsoluteDate<>(e[0].getField(), m.date()), Gradient.constant(6, MeanElementsParity.MU));
        return new FieldSpacecraftState<>(orbit, new FrameAlignedProvider(MeanElementsParity.GCRF).getAttitude(orbit, orbit.getDate(), orbit.getFrame())).withMass(Gradient.constant(6, m.mass()));
    }

    static void add(double[][] sum, Gradient[] elements) { for (int i = 0; i < 6; i++) for (int k = 0; k < 6; k++) sum[i][k] += elements[i].getGradient()[k]; }

    /** Derivatives of the rates, or of the short-period terms. */
    static double[][] orekit(List<DSSTForceModel> models, Mean first, Mean at, boolean terms) {
        double[][] sum = new double[6][6];
        try {
            var start = state(first);
            var here = state(at);
            for (var m : models) {
                m.init(new SpacecraftState(MeanElementsParity.orbit(first)).withMass(first.mass()), at.date());
                Gradient[] parameters = m.getParameters(start.getDate().getField());
                var list = m.initializeShortPeriodTerms(new FieldAuxiliaryElements<>(start.getOrbit(), 1), terms ? PropagationType.OSCULATING : PropagationType.MEAN, parameters);
                if (!terms) { add(sum, m.getMeanElementRate(here, new FieldAuxiliaryElements<>(here.getOrbit(), 1), parameters)); continue; }
                m.updateShortPeriodTerms(parameters, start);
                Gradient[] all = Stream.generate(() -> Gradient.constant(6, 0)).limit(6).toArray(Gradient[]::new);
                for (var t : list) { Gradient[] value = t.value(here.getOrbit()); for (int i = 0; i < 6; i++) all[i] = all[i].add(value[i]); }
                add(sum, all);
            }
            return sum;
        } catch (RuntimeException e) {
            for (double[] row : sum) Arrays.fill(row, Double.NaN);
            return sum;
        }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 150;
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame body = new Frame(MeanElementsParity.GCRF, new ExactEarth(false), "exact ITRF");
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        long failures = 0;
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, body);
            for (String name : List.of("two bodies", "zonal 2", "zonal 6", "zonal 20", "J2 squared", "Moon", "Sun", "tesseral 4x4", "tesseral 8x8", "tesseral 20x20")) {
                var world = new MeanElementsParity.World(date, body, earth, planets, null, null, null);
                Settings set = world.settings(name);
                SplittableRandom r = new SplittableRandom(name.hashCode());
                List<Job> jobs = new ArrayList<>();
                List<Mean> at = new ArrayList<>();
                for (int i = 0; i < n; i++) {
                    Mean f = MeanElementsParity.random(r, date.shiftedBy(1e6 * r.nextDouble()));
                    double[] e = f.elements().clone();
                    for (int k = 0; k < 6; k++) e[k] = k == 5 ? 20 * (r.nextDouble() - 0.5) : e[k] * (1 + (i % 20 == 0 ? 0.4 : 1e-3) * (r.nextDouble() - 0.5));
                    jobs.add(MeanElementsParity.job(r, f, 1, new double[2][7], name));
                    at.add(new Mean(f.date().shiftedBy(1e6 * r.nextDouble()), e, f.mass()));
                }
                double[][][] got = RustMeanElements.partials(ctx, set, jobs, at), want = new double[2 * n][][];
                IntStream.range(0, 2 * n).parallel().forEach(i -> {
                    int k = i / 2;
                    List<DSSTForceModel> models = world.models(name, jobs.get(k));
                    models.add(new DSSTNewtonianAttraction(MeanElementsParity.MU));
                    want[i] = orekit(models, jobs.get(k).start(), at.get(k), i % 2 != 0);
                });
                for (int part = 0; part < 2; part++) {
                    long bad = 0, none = 0;
                    int shown = 0;
                    for (int i = part; i < 2 * n; i += 2) {
                        String where = null;
                        for (int j = 0; j < 6; j++) for (int k = 0; k < 6; k++) if (!MathParity.same(want[i][j][k], got[i][j][k])) { bad++; where = "row " + j + ", column " + k + ": java " + want[i][j][k] + ", rust " + got[i][j][k]; }
                        if (Double.isNaN(want[i][0][0])) none++;
                        if (where != null && shown++ < 3) System.out.println("  " + Arrays.toString(at.get(i / 2).elements()) + " " + where);
                    }
                    failures += bad;
                    System.out.printf("%-4s derivatives of %s with %s: %,d orbits (%,d refused), %,d values differ%n", bad == 0 ? "PASS" : "FAIL", part == 0 ? "rates" : "short-period terms", name, n, none, bad);
                }
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
