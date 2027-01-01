package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.linear.*;
import org.hipparchus.optim.nonlinear.vector.leastsquares.*;
import org.orekit.errors.*;
import org.orekit.estimation.leastsquares.BatchLSEstimator;
import org.orekit.estimation.measurements.ObservedMeasurement;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.propagation.conversion.PropagatorBuilder;
import org.orekit.rust.NamedEstimationParity.*;
import org.orekit.time.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ForceParity.uniform;

/**
 * Compares ambiguities as parameters, and how they are fixed at integers, with Orekit's AmbiguityCache and AmbiguitySolver, bit for bit: at first with random covariances, also where other parameters were estimated, some are known or fixed already or have
 * limits, and then after orbits were found from phases alone, which are then found again with the integers.
 */
public final class NamedAmbiguityParity {
    private static final AbsoluteDate DATE = AbsoluteDate.J2000_EPOCH.shiftedBy(7.6e8);

    /** The three methods of Orekit. */
    static IntegerLeastSquareSolver solver(int method, double least) { return switch (method) { case 0 -> new LambdaMethod(); case 1 -> new ModifiedLambdaMethod(); default -> new IntegerBootstrapping(least); }; }

    /** Symmetric but for a little, which shows from where a number is read. */
    static double[][] covariance(SplittableRandom r, int n, double size) {
        double other = r.nextBoolean() ? 1.03 : 1 + 1e-10;
        double[][] a = Stream.generate(() -> r.doubles(n, -1, 1).toArray()).limit(n).toArray(double[][]::new), out = new double[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            for (int k = 0; k < n; k++) out[i][j] += a[i][k] * a[j][k];
            out[i][j] = size * (out[i][j] + (i == j ? 0.1 : 0)) * (i < j ? other : 1);
        }
        return out;
    }

    /** How many values were compared and differ, and whether Orekit fails or fixes. */
    record Done(int values, int bad, String text) { }

    /** What {@link RustNamed#tell} should be: the parameters of one measurement, and those that are to be found. */
    private static long[] told(List<ParameterDriver> all, List<Integer> measured, ParameterDriversList list) {
        List<String> names = list.getDrivers().stream().map(ParameterDriver::getName).toList();
        var out = new ParametersParity.Out();
        for (int k = 0; k < RustMeasurements.PARAMETERS; k++) out.add(-1);
        out.add(measured.size());
        for (int k : measured) out.add(all.get(k), names.indexOf(all.get(k).getName()));
        for (var d : list.getDrivers()) out.add(d.getName(), d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue(), d.getNormalizedValue());
        return out.take();
    }

    static Done one(long seed, int i, ParametersParity.Kinds kinds) {
        SplittableRandom r = Seeds.random(seed);
        var cache = new AmbiguityCache();
        List<ParameterDriver> all = new ArrayList<>();
        List<Integer> kind = new ArrayList<>();
        List<long[]> code = new ArrayList<>(), changes = new ArrayList<>();
        int n = r.nextInt(1, 7), wrong = r.nextInt(3);
        String[] before = null;
        double length = 0;
        for (int k = 0; k < n; k++) {
            String emitter = "G" + r.nextInt(3), receiver = ParametersParity.pick(r, List.of("sat-0", "Toulouse", "ω 1"));
            double wavelength = r.nextInt(3) == 0 ? uniform(r, 0.005, 2) : NamedEstimationParity.WAVELENGTHS[r.nextInt(5)];
            // several signals of one satellite after each other have the same one
            if (before != null && r.nextInt(6) == 0) { emitter = before[0]; receiver = before[1]; wavelength = length; }
            before = new String[] {emitter, receiver};
            length = wavelength;
            // also one that differs in the last digit, for which the cache has another parameter with the same name (F187 in docs/UPSTREAM-FINDINGS.md)
            AmbiguityDriver d = cache.getAmbiguity(emitter, receiver, wavelength);
            code.add(RustEvents.code(1, emitter, receiver, wavelength));
            kinds.count("the same ambiguity again", all.contains(d));
            all.add(d);
            kind.add(1);
        }
        // further parameters, with which Orekit fails
        for (int k = 0; k < (wrong == 0 ? r.nextInt(3) : 0); k++) {
            var d = new ParameterDriver("x " + k, 0, 1, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, TimeInterval.UNLIMITED);
            code.add(RustEvents.code(0, d.getName(), 0.0, 1.0, d.getMinValue(), d.getMaxValue()));
            all.add(d);
            kind.add(0);
        }
        int changed = 0;
        double size = Math.pow(10, uniform(r, -6, 0));
        for (int k = 0; k < all.size(); k++) {
            ParameterDriver d = all.get(k);
            if (all.indexOf(d) < k) continue;
            double value = Math.rint(uniform(r, -1e4, 1e4)) + uniform(r, -1, 1) * Math.sqrt(size);
            d.setValue(value);
            changes.add(RustEvents.code(0, -1, k, value));
            d.setSelected(r.nextInt(wrong == 0 ? 6 : 200) > 0);
            changes.add(RustEvents.code(1, -1, k, d.isSelected()));
            changed += 2;
            if (r.nextInt(wrong == 1 ? 8 : 500) == 0) {
                // some of these exclude the integer, or are one
                double least = r.nextBoolean() ? Math.rint(value) : value - r.nextDouble(), most = r.nextBoolean() ? Math.max(least, Math.rint(value)) : Math.max(least, value + r.nextDouble());
                d.setMinValue(least);
                d.setMaxValue(most);
                changes.add(RustEvents.code(3, -1, k, least));
                changes.add(RustEvents.code(4, -1, k, most));
                changed += 2;
                kinds.count("with limits", true);
            }
        }
        // now and then one was not part of the measurements
        List<Integer> measured = IntStream.range(0, all.size()).filter(k -> r.nextInt(wrong == 0 ? 10 : 1000) > 0).boxed().collect(Collectors.toCollection(ArrayList::new));
        Collections.shuffle(measured, new Random(r.nextLong()));
        var list = new ParameterDriversList();
        for (int k : measured) list.add(all.get(k));
        for (var d : list.getDrivers()) if (d.getReferenceDate() == null) d.setReferenceDate(DATE);
        list.filter(true);
        list.sort();
        int first = r.nextInt(3) * 6, estimated = list.getNbParams(), whole = first + estimated + (r.nextInt(20) == 0 ? 1 : 0);
        double[][] covariance = covariance(r, whole, size);
        List<ParameterDriver> ambiguities = IntStream.range(0, all.size()).filter(k -> kind.get(k) == 1).<ParameterDriver>mapToObj(all::get).toList();
        int method = r.nextInt(3), values = 0, bad = 0;
        double least = r.nextDouble(), ratio = r.nextInt(3) == 0 ? 1 : r.nextDouble();
        var text = new StringBuilder();
        long[] script = Stream.of(Stream.of(RustEvents.code(0, all.size())), code.stream(), Stream.of(RustEvents.code(changed)), changes.stream(), Stream.of(RustEvents.code(1, 0, -1, measured, 1, DATE))).flatMap(s -> s).flatMapToLong(Arrays::stream).toArray();
        try (var named = new RustNamed(script)) {
            // twice the same makes the covariance singular, for which Orekit may never end (F104); then only the parameters are compared
            List<ParameterDriver> free = ambiguities.stream().filter(ParameterDriver::isSelected).toList();
            if (free.stream().map(ParameterDriver::getName).distinct().count() < free.size()) {
                kinds.count("the same twice, not to be fixed", true);
                long[] want = told(all, measured, list);
                boolean same = Arrays.equals(want, named.tell());
                return new Done(want.length, same ? 0 : 1, same ? "" : "  case %d: other values, limits or names of the same twice%n".formatted(i));
            }
            for (int round = 0; round < 2; round++) {
                List<String> fixed = null;
                RuntimeException why = null;
                try { fixed = new AmbiguitySolver(ambiguities, solver(method, least), new SimpleRatioAmbiguityAcceptance(ratio)).fixIntegerAmbiguities(first, list.getDrivers().stream().map(d -> (ParameterDriver) d).toList(), MatrixUtils.createRealMatrix(covariance)).stream().map(ParameterDriver::getName).toList(); }
                catch (RuntimeException e) { why = e; }
                int[] got = named.fix(method, least, ratio, first, covariance);
                List<String> names = list.getDrivers().stream().map(ParameterDriver::getName).toList();
                List<String> same = got == null ? null : Arrays.stream(got).mapToObj(names::get).toList();
                kinds.count(fixed == null ? "Orekit fails" : fixed.isEmpty() ? "not sure" : "fixed");
                values++;
                if (!Objects.equals(fixed, same)) { bad++; text.append("  case %d, method %d: fixed %s, not %s%n".formatted(i, method, same, fixed)); }
                // where nothing was estimated there is no covariance to give to Orekit, as a matrix needs a row
                String other = whole > 0 && why != null && got == null ? RustErrors.difference(why, null, "", false) : null;
                if (other != null) { bad++; text.append("  case %d: %s%n".formatted(i, other)); }
                kinds.count("an unknown parameter", why instanceof OrekitIllegalArgumentException x && x.getSpecifier() == OrekitMessages.UNSUPPORTED_PARAMETER_NAME);
                // some are changed before Orekit fails
                if (fixed == null) return new Done(values, bad, text.toString());
                values += 6 * names.size();
                if (!Arrays.equals(told(all, measured, list), named.tell())) { bad++; text.append("  case %d: other values, limits or names%n".formatted(i)); }
                // and again with one of them free, or all
                for (int k = 0; k < ambiguities.size(); k++) if (r.nextInt(6) > 0) {
                    new AmbiguitySolver(ambiguities, null, null).unFixAmbiguity(ambiguities.get(k));
                    named.unfix(k);
                    kinds.count("free again", true);
                }
            }
        }
        return new Done(values, bad, text.toString());
    }

    /** Fits the orbits by phases, fixes the ambiguities, and fits again. */
    static Done fitted(RustContext ctx, long seed, int i, AbsoluteDate start, ParametersParity.Kinds kinds) {
        try (Both b = NamedEstimationParity.make(seed, i, start, true, new ParametersParity.Kinds())) {
            if (b == null) return null;
            if (b.wrong() != null) return new Done(1, 1, "  fit " + i + ": " + b.wrong() + "\n");
            var fit = b.fit();
            List<ObservedMeasurement<?>> all = fit.java().apply(false);
            var estimator = new BatchLSEstimator(new LevenbergMarquardtOptimizer(), fit.crafts().stream().map(x -> x.builder("")).toArray(PropagatorBuilder[]::new));
            estimator.setParametersConvergenceThreshold(1e-3);
            estimator.setMaxIterations(30);
            estimator.setMaxEvaluations(50);
            for (var m : all) estimator.addMeasurement(m);
            RealMatrix covariance;
            try { estimator.estimate(); covariance = estimator.getPhysicalCovariances(1e-11); } catch (RuntimeException e) { return null; }
            var fits = RustEstimation.fit(ctx, fit.satellites(), fit.rust(), List.of(), RustEstimation.Method.LEVENBERG_MARQUARDT, 1e-3, 30, 50);
            int first = 6 * fit.crafts().size(), bad = 0;
            var text = new StringBuilder();
            List<ParameterDriver> found = estimator.getMeasurementsParametersDrivers(true).getDrivers().stream().map(d -> (ParameterDriver) d).toList();
            // they hold what was tried last (F95)
            double[] point = estimator.getOptimum().getPoint().toArray();
            for (int k = 0; k < found.size(); k++) found.get(k).setNormalizedValue(point[first + k]);
            if (!Arrays.equals(found.stream().mapToDouble(ParameterDriver::getValue).toArray(), fits.parameters()) || !Arrays.equals(EstimationParity.join(covariance.getData()), fits.covariance())) { bad++; text.append("  fit %d: other ambiguities or covariance%n".formatted(i)); }
            double[][] errors = IntStream.range(0, first + found.size()).mapToObj(k -> Arrays.copyOfRange(fits.covariance(), k * (first + found.size()), (k + 1) * (first + found.size()))).toArray(double[][]::new);
            b.first().take(fits.parameters());
            List<ParameterDriver> ambiguities = all.stream().flatMap(m -> m.getParametersDrivers().stream()).filter(AmbiguityDriver.class::isInstance).distinct().toList();
            int method = i % 3;
            // at most 1 takes the best integers, however sure they are
            double ratio = i % 2 == 0 ? 1 : 0.8;
            List<String> fixed = null;
            try { fixed = new AmbiguitySolver(ambiguities, solver(method, 0.01), new SimpleRatioAmbiguityAcceptance(ratio)).fixIntegerAmbiguities(first, found, covariance).stream().map(ParameterDriver::getName).toList(); } catch (RuntimeException e) { }
            int[] got = b.first().fix(method, 0.01, ratio, first, errors);
            List<String> names = found.stream().map(ParameterDriver::getName).toList(), same = got == null ? null : Arrays.stream(got).mapToObj(names::get).toList();
            kinds.count(fixed == null ? "Orekit fails after a fit" : fixed.isEmpty() ? "not sure after a fit" : "fixed after a fit");
            if (!Objects.equals(fixed, same)) { bad++; text.append("  fit %d: fixed %s, not %s%n".formatted(i, same, fixed)); }
            if (fixed == null) return new Done(2, bad, text.toString());
            long[] tell = b.first().tell();
            var out = new ParametersParity.Out();
            for (ParameterDriver d : found) out.add(d.getName(), d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue(), d.getNormalizedValue());
            long[] last = out.take();
            if (!Arrays.equals(last, Arrays.copyOfRange(tell, tell.length - last.length, tell.length))) { bad++; text.append("  fit %d: other values or limits after fixing%n".formatted(i)); }
            if (fixed.isEmpty()) return new Done(2 + 6 * found.size(), bad, text.toString());
            for (ParameterDriver d : found) b.setting().known().computeIfPresent(d.getName(), (name, k) -> new Known(k.truth(), d.getValue(), k.reference(), k.scale(), d.getMinValue(), d.getMaxValue(), k.date(), true));
            try (Both again = NamedEstimationParity.both(Seeds.random(i), i, b.setting(), b.looks(), fit.crafts(), b.error(), new ParametersParity.Kinds())) {
                if (again.wrong() != null) return new Done(1, 1, "  fit " + i + ", again: " + again.wrong() + "\n");
                var result = SeveralEstimationParity.compared(ctx, again.filters(), again.fit(), i);
                kinds.count("orbits with integers", true);
                return new Done(2 + 6 * found.size() + (int) Arrays.stream(result.counts()).mapToLong(c -> c[0]).sum(), bad + (int) Arrays.stream(result.counts()).mapToLong(c -> c[1]).sum(), text + result.text());
            }
        }
    }

    /** The numbers of cases with random covariances and of fits. */
    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 20000, fits = args.length > 1 ? Integer.parseInt(args[1]) : 48;
        var kinds = new ParametersParity.Kinds("the same ambiguity again", "the same twice, not to be fixed", "with limits", "Orekit fails", "an unknown parameter", "not sure", "fixed", "free again", "fixed after a fit", "not sure after a fit", "orbits with integers");
        long bad = 0;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        try (RustContext ctx = new RustContext(data)) {
            NamedEstimationParity.open(data, start);
            var random = IntStream.range(0, cases).parallel().mapToObj(i -> {
                var own = new ParametersParity.Kinds();
                Done d = one(Seeds.random(1302 + 7L * i).nextLong(), i, own);
                if (d != null) synchronized (kinds) { kinds.add(own); }
                return d;
            }).filter(Objects::nonNull).toList();
            var fitted = IntStream.range(0, fits).parallel().mapToObj(i -> {
                for (long seed = 0; seed < 50; seed++) {
                    var own = new ParametersParity.Kinds();
                    Done d;
                    try { d = fitted(ctx, 1000L * i + seed, i, start, own); } catch (OrekitException e) { continue; }
                    if (d == null) continue;
                    synchronized (kinds) { kinds.add(own); }
                    return d;
                }
                return null;
            }).filter(Objects::nonNull).toList();
            for (var all : List.of(random, fitted)) {
                all.stream().map(Done::text).filter(t -> !t.isEmpty()).limit(6).forEach(t -> System.out.print(t.lines().limit(6).collect(Collectors.joining("\n", "", "\n"))));
                long wrong = all.stream().mapToLong(Done::bad).sum();
                System.out.printf("%s ambiguities as parameters, %s: %,d cases, %,d of %,d values differ%n", wrong == 0 ? "PASS" : "FAIL", all == random ? "random covariances" : "after fits, and fits with integers", all.size(), wrong, all.stream().mapToLong(Done::values).sum());
                bad += wrong;
            }
            Moving.close();
        }
        boolean all = cases < 2000 || fits < 48 || kinds.all();
        System.out.println((all ? "PASS" : "FAIL") + " kinds of cases: " + kinds + ", " + RustErrors.compared());
        System.out.println(bad == 0 && all ? "ALL BIT-IDENTICAL" : bad + " VALUES DIFFER");
        System.exit(bad == 0 && all ? 0 : 1);
    }
}
