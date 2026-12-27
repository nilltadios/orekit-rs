package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

/**
 * Compares the parameters of all forces of Orekit's DSST with those of the port, bit for bit: names, numbers and order, before and after those of one name are joined and
 * some are selected or set, the propagations with the own values of each force, and the matrices with a column for each that is selected.
 */
public final class MeanParametersParity {
    private static final String CENTRAL = DSSTNewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT;

    static List<ParameterDriver> drivers(List<DSSTForceModel> models) { return models.stream().flatMap(m -> m.getParametersDrivers().stream()).toList(); }

    /** Elements at the dates and at the end, or not numbers. */
    static double[][] propagated(Job j, Settings set, List<DSSTForceModel> models, List<AbsoluteDate> dates) {
        double[][] want = new double[dates.size() + 1][6];
        try {
            var p = new DSSTPropagator(new DormandPrince853Integrator(set.minStep(), set.maxStep(), j.tolerances()[0], j.tolerances()[1]), set.wanted());
            for (var m : models) p.addForceModel(m);
            p.setInitialState(new SpacecraftState(MeanElementsParity.orbit(j.start(), MeanElementsParity.attraction(models))).withMass(j.start().mass()), set.given());
            double[][] seen = new double[dates.size()][];
            boolean[] back = {false};
            p.setStepHandler(step -> {
                AbsoluteDate from = step.getPreviousState().getDate(), to = step.getCurrentState().getDate();
                if (to.isAfter(from) != j.end().isAfter(j.start().date())) { back[0] = true; return; }
                for (int k = 0; k < seen.length; k++) if (dates.get(k).isBetweenOrEqualTo(from, to)) seen[k] = MeanElementsParity.elements(step.getInterpolatedState(dates.get(k)).getOrbit());
            });
            var generator = p.getEphemerisGenerator();
            want[seen.length] = MeanElementsParity.elements(p.propagate(j.end()).getOrbit());
            // after a tiny step back at the end, the ephemeris has wrong short-period terms (F358)
            if (back[0]) { System.arraycopy(seen, 0, want, 0, seen.length); return want; }
            var ephemeris = generator.getGeneratedEphemeris();
            for (int k = 0; k < seen.length; k++) want[k] = MeanElementsParity.elements(ephemeris.propagate(dates.get(k)).getOrbit());
        } catch (RuntimeException e) { for (double[] w : want) Arrays.fill(w, Double.NaN); }
        return want;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 100;
        int one = Integer.getInteger("case", -1);
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame body = new Frame(MeanElementsParity.GCRF, new ExactEarth(false), "exact ITRF");
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        String[] parts = {"parameters", "propagations", "joined parameters and columns", "elements and matrices"};
        long[] bad = new long[4], all = new long[4], shown = {0};
        // a title has spaces
        String titles = String.join(" ", args).replaceFirst("\\S+ ?", "");
        var kinds = new ParametersParity.Kinds("other values once joined", "set once joined", "beyond a limit", "no column", "all columns", "the central attraction with a column", "the central attraction set", "a body with a column", "a body with its own attraction",
            "a factor with a column", "a Newtonian attraction with its own value", "to osculating elements", "from osculating elements", "backwards");
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, body);
            var world = new MeanElementsParity.World(date, body, earth, planets, null, new HarrisPriester(CelestialBodyFactory.getSun(), earth), null);
            for (String name : List.of("two bodies with own values", "zonal 6 with own values", "tesseral 4x4 with own values", "J2 squared with own values", "Moon with own values", "sunlight with own values", "Harris-Priester drag with own values",
                "all 4x4 with own values", "all 2x2 with planets with own values", "all 4x4 of other attraction with own values", "all 4x4")) {
                if (args.length > 1 && Arrays.stream(titles.split(",")).noneMatch(name::startsWith)) continue;
                long[] seeds = Seeds.random(name.hashCode()).longs(n).toArray();
                IntStream.range(0, n).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
                    SplittableRandom r = new SplittableRandom(seeds[i]);
                    Mean m = MeanElementsParity.random(r, date.shiftedBy(1e6 * r.nextDouble()));
                    double span = (r.nextInt(3) == 0 ? -1 : 1) * 10 * 86400 * r.nextDouble();
                    double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : 10).getTolerances(MeanElementsParity.orbit(m), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
                    Job plain = MeanElementsParity.job(r, m, span, tolerances, name), job = plain.values() == null ? plain.with(Values.usual()) : plain;
                    Settings set = world.settings(name).elements(i % 4 > 1 ? PropagationType.OSCULATING : PropagationType.MEAN, i % 2 == 0 ? PropagationType.OSCULATING : PropagationType.MEAN);
                    List<AbsoluteDate> dates = DoubleStream.concat(DoubleStream.of(0), r.doubles(5).sorted()).mapToObj(x -> m.date().shiftedBy(x * span)).toList();
                    long[] wrong = new long[4], count = new long[4];
                    var text = new StringBuilder();

                    // each force with its own values
                    var models = MeanPartialsParity.models(world, name, job);
                    var before = RustMeanElements.describe(ctx, set, job);
                    count[0] = drivers(models).size();
                    if (!AllParametersParity.same(drivers(models), before.all())) { wrong[0]++; text.append(" parameters").append(AllParametersParity.unlike(drivers(models), before.all())); }
                    double[][] alone = propagated(job, set, models, dates);
                    var got = RustMeanElements.propagate(ctx, set, List.of(job), dates);
                    for (int k = 0; k < 7; k++) for (int l = 0; l < 6; l++) {
                        double rust = (k == 6 ? got.last()[0] : got.sampled()[0][k])[l];
                        count[1]++;
                        if (!MathParity.same(alone[k][l], rust) && wrong[1]++ == 0) text.append(" output " + k + ", element " + l + ": java " + alone[k][l] + ", rust " + rust);
                    }

                    // joined as for matrices, then selected and set
                    // new models, since drag and sunlight keep how many points of the orbit they have looked at before
                    models = MeanPartialsParity.models(world, name, job);
                    var values = drivers(models).stream().map(ParameterDriver::getValue).toList();
                    var list = new ParameterDriversList();
                    for (ParameterDriver d : drivers(models)) list.add(d);
                    boolean other = !values.equals(drivers(models).stream().map(ParameterDriver::getValue).toList());
                    List<RustForces.Named> changes = new ArrayList<>();
                    int which = r.nextInt(4), changed = 0, beyond = 0, central = 0;
                    var order = new ArrayList<ParameterDriver>(list.getDrivers());
                    Collections.shuffle(order, new Random(r.nextLong()));
                    for (ParameterDriver d : order) {
                        boolean selected = which == 0 || which > 1 && r.nextInt(3) == 0;
                        double value = Double.NaN;
                        if (r.nextInt(3) == 0) {
                            value = d.getName().equals(CENTRAL) || d.getScale() > 1e9 && r.nextInt(6) != 0 ? d.getValue() * (1 + 2e-4 * (r.nextDouble() - 0.5)) : d.getScale() > 1e9 ? -1 : d.getValue() + 3 * (r.nextDouble() - 0.5);
                            d.setValue(value);
                            changed++;
                            if (d.getName().equals(CENTRAL)) central++;
                            if (d.getValue() != value) beyond++;
                        }
                        d.setSelected(selected);
                        if (selected || !Double.isNaN(value) || r.nextBoolean()) changes.add(new RustForces.Named(d.getName(), selected, value));
                    }
                    list.filter(true);
                    list.sort();
                    List<String> names = list.getDrivers().stream().map(ParameterDriver::getName).toList();
                    Job joined = job.with(job.values().join(changes));
                    var after = RustMeanElements.describe(ctx, set, joined);
                    count[2] = drivers(models).size() + names.size();
                    if (!AllParametersParity.same(drivers(models), after.all()) || !AllParametersParity.same(list.getDrivers(), after.columns())) {
                        wrong[2]++;
                        text.append(" joined parameters").append(AllParametersParity.unlike(drivers(models), after.all())).append(AllParametersParity.unlike(list.getDrivers(), after.columns()));
                    }
                    if (one >= 0) System.out.println(drivers(models).stream().map(d -> d.getName() + " " + d.getValue()).toList() + "\n" + changes + "\n" + job + "\n" + Arrays.toString(m.elements()) + "\n" + set.given() + " to " + set.wanted());
                    double[][][] want = MeanPartialsParity.propagated(joined, set, models, dates, names);
                    String[] where = {null};
                    long[] matrices = MeanPartialsParity.unlike(want, RustMeanElements.propagate(ctx, set, List.of(joined), dates, names), where);
                    wrong[3] = matrices[0];
                    count[3] = matrices[1];
                    if (where[0] != null) text.append(" matrices for ").append(names).append(": ").append(where[0]);
                    synchronized (kinds) {
                        if (!text.isEmpty() && shown[0]++ < 40 || one >= 0) System.out.println("  " + name + " " + i + ":" + text);
                        for (int k = 0; k < 4; k++) { bad[k] += wrong[k]; all[k] += count[k]; }
                        kinds.count("other values once joined", other);
                        kinds.count("set once joined", changed > 0);
                        kinds.count("beyond a limit", beyond > 0);
                        kinds.count("no column", names.isEmpty());
                        kinds.count("all columns", which == 0);
                        kinds.count("the central attraction with a column", names.contains(CENTRAL));
                        kinds.count("the central attraction set", central > 0);
                        kinds.count("a body with a column", names.stream().anyMatch(x -> x.endsWith("attraction coefficient") && !x.equals(CENTRAL)));
                        kinds.count("a body with its own attraction", !job.values().bodies().isEmpty());
                        kinds.count("a factor with a column", names.stream().anyMatch(x -> x.startsWith("global")));
                        kinds.count("a Newtonian attraction with its own value", !Double.isNaN(job.values().central()[Values.NEWTONIAN]));
                        kinds.count("propagations that fail in both", Double.isNaN(alone[6][0]) && wrong[1] == 0);
                        kinds.count("matrices that fail in both", Double.isNaN(want[6][0][0]) && wrong[3] == 0);
                        kinds.count("to osculating elements", set.wanted() == PropagationType.OSCULATING);
                        kinds.count("from osculating elements", set.given() == PropagationType.OSCULATING);
                        kinds.count("backwards", span < 0);
                    }
                });
            }
        }
        for (int k = 0; k < 4; k++) System.out.printf("%-4s mean elements, %s: %,d of %,d values differ%n", bad[k] == 0 ? "PASS" : "FAIL", parts[k], bad[k], all[k]);
        // a kind that never occurs proves nothing
        boolean every = n < 40 || args.length > 1 || one >= 0 || kinds.all();
        System.out.println((every ? "PASS" : "FAIL") + " kinds of cases: " + kinds);
        long sum = Arrays.stream(bad).sum() + (every ? 0 : 1);
        System.out.println(sum == 0 ? "ALL BIT-IDENTICAL" : sum + " VALUES DIFFER");
        System.exit(sum == 0 ? 0 : 1);
    }
}
