package org.orekit.rust;

import java.util.*;
import java.util.function.Function;
import java.util.stream.*;
import org.hipparchus.analysis.differentiation.Gradient;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.ode.DenseOutputModel;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.propagation.semianalytical.dsst.utilities.FieldAuxiliaryElements;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

/** Compares derivatives of the averaged equations and of the short-period terms with Orekit's DSST, bit for bit. */
public final class MeanPartialsParity {
    static final FrameAlignedProvider LAW = new FrameAlignedProvider(MeanElementsParity.GCRF);

    /** With the elements as the first of {@code n} variables. */
    static FieldSpacecraftState<Gradient> state(Mean m, int n, double mu) {
        Gradient[] e = IntStream.range(0, 6).mapToObj(i -> Gradient.variable(n, i, m.elements()[i])).toArray(Gradient[]::new);
        var orbit = new FieldEquinoctialOrbit<>(e[0], e[1], e[2], e[3], e[4], e[5], PositionAngleType.MEAN, MeanElementsParity.GCRF,
            new FieldAbsoluteDate<>(e[0].getField(), m.date()), Gradient.constant(n, mu));
        return new FieldSpacecraftState<>(orbit, LAW.getAttitude(orbit, orbit.getDate(), orbit.getFrame())).withMass(Gradient.constant(n, m.mass()));
    }

    /** Derivatives of the rates, or of the short-period terms, with a row for each element, and columns for the elements and these parameters. */
    static double[][] orekit(List<DSSTForceModel> models, Mean first, Mean at, boolean terms, List<String> names) {
        double[][] sum = new double[6][6 + names.size()];
        double mu = MeanElementsParity.attraction(models);
        try {
            for (var m : models) {
                var drivers = m.getParametersDrivers();
                var own = drivers.stream().map(ParameterDriver::getName).filter(names::contains).toList();
                int size = 6 + own.size();
                var start = state(first, size, mu);
                var here = state(at, size, mu);
                m.init(new SpacecraftState(MeanElementsParity.orbit(first, mu)).withMass(first.mass()), at.date());
                m.registerAttitudeProvider(LAW);
                Gradient[] parameters = drivers.stream().map(d -> { int k = own.indexOf(d.getName()); return k < 0 ? Gradient.constant(size, d.getValue()) : Gradient.variable(size, 6 + k, d.getValue()); }).toArray(Gradient[]::new);
                var list = m.initializeShortPeriodTerms(new FieldAuxiliaryElements<>(start.getOrbit(), 1), terms ? PropagationType.OSCULATING : PropagationType.MEAN, parameters);
                Gradient[] all = Stream.generate(() -> Gradient.constant(size, 0)).limit(6).toArray(Gradient[]::new);
                if (terms) {
                    m.updateShortPeriodTerms(parameters, start);
                    for (var t : list) { Gradient[] value = t.value(here.getOrbit()); for (int i = 0; i < 6; i++) all[i] = all[i].add(value[i]); }
                } else all = m.getMeanElementRate(here, new FieldAuxiliaryElements<>(here.getOrbit(), 1), parameters);
                for (int i = 0; i < 6; i++) for (int k = 0; k < size; k++) sum[i][k < 6 ? k : 6 + names.indexOf(own.get(k - 6))] += all[i].getPartialDerivative(k);
            }
            return sum;
        } catch (RuntimeException e) {
            for (double[] row : sum) Arrays.fill(row, Double.NaN);
            return sum;
        }
    }

    /** Names of the parameters of these models: all, none, or one. */
    static List<String> parameters(List<DSSTForceModel> models, int which, SplittableRandom r) {
        var all = models.stream().flatMap(m -> m.getParametersDrivers().stream()).map(ParameterDriver::getName).distinct().sorted().toList();
        return which == 0 ? all : which == 1 ? List.of() : List.of(all.get(r.nextInt(all.size())));
    }

    /** Matrices from one start to 6 dates and the end, by propagation from and to mean or osculating elements. */
    static long propagations(RustContext ctx, Settings set, String name, Function<Job, List<DSSTForceModel>> models, AbsoluteDate date, int n, SplittableRandom r) {
        record Case(Job job, List<AbsoluteDate> dates, List<String> parameters, Settings set) { }
        List<Case> cases = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            Mean m = MeanElementsParity.random(r, date.shiftedBy(1e6 * r.nextDouble()));
            double span = (r.nextInt(3) == 0 ? -1 : 1) * 20 * 86400 * r.nextDouble();
            double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : 10).getTolerances(MeanElementsParity.orbit(m), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
            Job job = MeanElementsParity.job(r, m, span, tolerances, name);
            cases.add(new Case(job, DoubleStream.concat(DoubleStream.of(0), r.doubles(5).sorted()).mapToObj(x -> m.date().shiftedBy(x * span)).toList(), parameters(models.apply(job), i % 3, r),
                set.elements(i % 4 > 1 ? PropagationType.OSCULATING : PropagationType.MEAN, i % 2 == 0 ? PropagationType.OSCULATING : PropagationType.MEAN)));
        }
        double[][][][] want = new double[n][7][6][];
        IntStream.range(0, n).parallel().forEach(i -> { Case c = cases.get(i); want[i] = propagated(c.job, c.set, models.apply(c.job), c.dates, c.parameters); });
        long bad = 0, failed = 0;
        for (int i = 0; i < n; i++) {
            Case c = cases.get(i);
            if (Double.isNaN(want[i][6][0][0])) failed++;
            String[] where = {null};
            bad += unlike(want[i], RustMeanElements.propagate(ctx, c.set, List.of(joined(c.job)), c.dates, c.parameters), where)[0];
            if (where[0] != null) System.out.println("  " + c.parameters + " " + where[0]);
        }
        System.out.printf("%-4s propagated derivatives with %s: %,d orbits (%,d refused), %,d values differ%n", bad == 0 ? "PASS" : "FAIL", name, n, failed, bad);
        return bad;
    }

    /** As Orekit has it when it is asked for matrices. */
    static Job joined(Job j) { return j.values() == null ? j : j.with(j.values().join(List.of())); }

    /** How many values differ, and how many there are; the first that does as text. */
    static long[] unlike(double[][][] want, Changes got, String[] where) {
        long bad = 0, all = 0;
        for (int k = 0; k < 7; k++) for (int l = 0; l < 6; l++) {
            double[][] own = k == 6 ? got.last()[0] : got.sampled()[0][k], terms = got.terms() == null ? null : k == 6 ? got.terms().last()[0] : got.terms().sampled()[0][k];
            double[] rust = EstimationParity.join(new double[] {(k == 6 ? got.result().last()[0] : got.result().sampled()[0][k])[l]}, (terms == null ? own : RustMeanElements.added(own, terms))[l], terms == null ? new double[0] : terms[l]);
            for (int m = 0; m < rust.length; m++, all++) if (!MathParity.same(want[k][l][m], rust[m])) { bad++; if (where[0] == null) where[0] = "output " + k + ", element " + l + ", value " + m + ": java " + want[k][l][m] + ", rust " + rust[m]; }
        }
        return new long[] {bad, all};
    }

    /** By Orekit at 6 dates and at the end, for each element: itself, its derivatives, and for osculating elements those of the short-period terms. */
    static double[][][] propagated(Job j, Settings set, List<DSSTForceModel> models, List<AbsoluteDate> dates, List<String> parameters) {
        double[][][] want = new double[7][6][];
        double mu = MeanElementsParity.attraction(models);
        try {
            var integrator = new DormandPrince853Integrator(set.minStep(), set.maxStep(), j.tolerances()[0], j.tolerances()[1]);
            // the mean elements, which Orekit does not give from a propagation to osculating ones
            var mean = new DenseOutputModel();
            integrator.addStepHandler(mean);
            var p = new DSSTPropagator(integrator, set.wanted());
            for (var m : models) if (j.values() != null || !(m instanceof DSSTNewtonianAttraction)) p.addForceModel(m);
            p.setInitialState(new SpacecraftState(MeanElementsParity.orbit(j.start(), mu)).withMass(j.start().mass()), set.given());
            // among them the central attraction, which the propagator adds only now
            for (var m : p.getAllForceModels()) for (var d : m.getParametersDrivers()) d.setSelected(parameters.contains(d.getName()));
            var harvester = p.setupMatricesComputation("stm", null, null);
            var seen = new SpacecraftState[6];
            boolean[] back = {false};
            p.setStepHandler(step -> {
                AbsoluteDate from = step.getPreviousState().getDate(), to = step.getCurrentState().getDate();
                if (to.isAfter(from) != j.end().isAfter(j.start().date())) { back[0] = true; return; }
                for (int k = 0; k < 6; k++) if (dates.get(k).isBetweenOrEqualTo(from, to)) seen[k] = step.getInterpolatedState(dates.get(k));
            });
            var generator = p.getEphemerisGenerator();
            var last = p.propagate(j.end());
            var ephemeris = generator.getGeneratedEphemeris();
            // After a tiny step back at the end, the ephemeris has wrong short-period terms (F390). All states come before the derivatives of
            // short-period terms, which fill the list of harmonics anew that the ephemeris uses, too (the cause of F343).
            if (!back[0]) for (int k = 0; k < 6; k++) seen[k] = ephemeris.propagate(dates.get(k));
            for (int k = 0; k < 7; k++) {
                var s = k == 6 ? last : seen[k];
                double[] elements = MeanElementsParity.elements(s.getOrbit());
                if (set.wanted() == PropagationType.OSCULATING) {
                    double[] y = mean.getInterpolatedState(k == 6 ? mean.getFinalTime() : s.getDate().durationFrom(j.start().date())).getPrimaryState();
                    var here = new SpacecraftState(MeanElementsParity.orbit(new Mean(s.getDate(), y, y[6]), mu)).withMass(y[6]);
                    harvester.initializeFieldShortPeriodTerms(here);
                    harvester.updateFieldShortPeriodTerms(here);
                    harvester.setReferenceState(here);
                }
                var matrix = harvester.getStateTransitionMatrix(s);
                var columns = harvester.getParametersJacobian(s);
                for (int l = 0; l < 6; l++) want[k][l] = EstimationParity.join(new double[] {elements[l]}, matrix.getRow(l), columns == null ? new double[0] : columns.getRow(l));
                if (set.wanted() == PropagationType.OSCULATING) for (int l = 0; l < 6; l++) want[k][l] = EstimationParity.join(want[k][l], harvester.getB1().getRow(l), columns == null ? new double[0] : harvester.getB4().getRow(l));
            }
        } catch (RuntimeException e) { for (double[][] w : want) for (int l = 0; l < 6; l++) Arrays.fill(w[l] = new double[1 + (6 + parameters.size()) * (set.wanted() == PropagationType.OSCULATING ? 2 : 1)], Double.NaN); }
        return want;
    }

    /** Derivatives for {@code n} orbits, and fewer that are propagated. */
    static long all(RustContext ctx, Settings set, String name, Function<Job, List<DSSTForceModel>> models, int n, AbsoluteDate date) {
        long failures = 0;
        SplittableRandom r = Seeds.random(name.hashCode());
        List<Job> jobs = new ArrayList<>();
        List<Mean> at = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            Mean f = MeanElementsParity.random(r, date.shiftedBy(1e6 * r.nextDouble()));
            double[] e = f.elements().clone();
            for (int k = 0; k < 6; k++) e[k] = k == 5 ? 20 * (r.nextDouble() - 0.5) : e[k] * (1 + (i % 20 == 0 ? 0.4 : 1e-3) * (r.nextDouble() - 0.5));
            jobs.add(MeanElementsParity.job(r, f, 1, new double[2][7], name));
            at.add(new Mean(f.date().shiftedBy(1e6 * r.nextDouble()), e, f.mass()));
        }
        double[][][] got = new double[2 * n][][], want = new double[2 * n][][];
        List<List<String>> parameters = jobs.stream().map(j -> parameters(models.apply(j), jobs.indexOf(j) % 3, r)).toList();
        for (var some : Set.copyOf(parameters)) {
            int[] which = IntStream.range(0, n).filter(i -> parameters.get(i).equals(some)).toArray();
            double[][][] all = RustMeanElements.partials(ctx, set, IntStream.of(which).mapToObj(jobs::get).toList(), IntStream.of(which).mapToObj(at::get).toList(), some);
            for (int i = 0; i < all.length; i++) got[2 * which[i / 2] + i % 2] = all[i];
        }
        IntStream.range(0, 2 * n).parallel().forEach(i -> want[i] = orekit(models.apply(jobs.get(i / 2)), jobs.get(i / 2).start(), at.get(i / 2), i % 2 != 0, parameters.get(i / 2)));
        for (int part = 0; part < 2; part++) {
            long bad = 0, none = 0;
            int shown = 0;
            for (int i = part; i < 2 * n; i += 2) {
                String where = null;
                for (int j = 0; j < 6; j++) for (int k = 0; k < want[i][j].length; k++) if (!MathParity.same(want[i][j][k], got[i][j][k])) { bad++; where = parameters.get(i / 2) + " row " + j + ", column " + k + ": java " + want[i][j][k] + ", rust " + got[i][j][k]; }
                if (Double.isNaN(want[i][0][0])) none++;
                if (where != null && shown++ < 3) System.out.println("  " + Arrays.toString(at.get(i / 2).elements()) + " " + where);
            }
            failures += bad;
            System.out.printf("%-4s derivatives of %s with %s: %,d orbits (%,d refused), %,d values differ%n", bad == 0 ? "PASS" : "FAIL", part == 0 ? "rates" : "short-period terms", name, n, none, bad);
        }
        return failures + propagations(ctx, set, name, models, date, Math.max(3, n / 10), r);
    }

    static List<DSSTForceModel> models(MeanElementsParity.World world, String name, Job job) {
        List<DSSTForceModel> models = world.models(name, job);
        if (models.stream().noneMatch(m -> m instanceof DSSTNewtonianAttraction)) models.add(new DSSTNewtonianAttraction(MeanElementsParity.MU));
        return models;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 150;
        // a title has spaces
        String titles = String.join(" ", args).replaceFirst("\\S+ ?", "");
        boolean compared = false;
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame body = new Frame(MeanElementsParity.GCRF, new ExactEarth(false), "exact ITRF");
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        long failures = 0;
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, body);
            for (String name : List.of("two bodies", "zonal 2", "zonal 6", "zonal 20", "J2 squared", "Moon", "Sun", "tesseral 4x4", "tesseral 8x8", "tesseral 20x20", "sunlight", "Harris-Priester drag", "all 8x8", "all 2x2 with planets", "all 4x4 with own values", "zonal 6 with own values", "all 4x4 of other attraction")) {
                if (args.length > 1 && Arrays.stream(titles.split(",")).noneMatch(name::contains)) continue;
                compared = true;
                var world = new MeanElementsParity.World(date, body, earth, planets, null, new HarrisPriester(CelestialBodyFactory.getSun(), earth), null);
                Settings set = world.settings(name);
                failures += all(ctx, set, name, job -> models(world, name, job), n, date);
            }
        }
        if (!compared) throw new IllegalArgumentException("no title is one of " + titles);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
