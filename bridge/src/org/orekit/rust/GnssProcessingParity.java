package org.orekit.rust;

import java.io.IOException;
import java.lang.reflect.Proxy;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.*;
import org.orekit.bodies.*;
import org.orekit.estimation.measurements.filtering.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.files.rinex.observation.*;
import org.orekit.frames.*;
import org.orekit.gnss.*;
import org.orekit.propagation.Propagator;
import org.orekit.rust.RustGnssProcessing.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

import static org.orekit.rust.GnssFilesParity.*;

/** Compares integer ambiguities, cycle slips, smoothed ranges and dilution of precision with Orekit, bit for bit. */
public final class GnssProcessingParity {
    static final double[] RATIOS = {0.1, 0.5, 0.9, 1};

    /** A solver that also says how many candidates it is asked for. */
    static AbstractLambdaMethod solver(Method method, double probability) {
        return switch (method) { case LAMBDA -> new LambdaMethod(); case MODIFIED_LAMBDA -> new ModifiedLambdaMethod(); case BOOTSTRAPPING -> new IntegerBootstrapping(probability); };
    }

    /** Covariances like those of tests of Orekit, or as they come from a few common unknowns and small noise. */
    static RealMatrix covariance(SplittableRandom r, int n, int kind) {
        int columns = kind == 1 ? n + 3 : n;
        double[][] a = new double[n][columns];
        for (int i = 0; i < n; i++) for (int j = 0; j < columns; j++) a[i][j] = kind == 0 ? 20 * r.nextDouble() - 10 : j < 3 ? 2 * r.nextDouble() - 1 : j == i + 3 ? 0.02 + 0.1 * r.nextDouble() : 0;
        if (kind == 2) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) a[i][j] = i == j ? Math.pow(10, 3 * r.nextDouble() - 2) : 0;
        RealMatrix m = MatrixUtils.createRealMatrix(a);
        return m.multiplyTransposed(m).scalarMultiply(kind == 0 ? Math.pow(10, 3 * r.nextDouble() - 5) : 1);
    }

    static void ambiguities(int n) {
        String[] kinds = {"random matrices", "few common unknowns", "independent"};
        for (Method method : Method.values()) for (int kind = 0; kind < 3; kind++) {
            SplittableRandom r = new SplittableRandom(7 + kind);
            int empty = 0, failed = 0, fixed = 0;
            context = method + ", " + kinds[kind];
            for (int i = 0; i < n; i++) {
                int all = 1 + r.nextInt(12), size = 1 + r.nextInt(all), count = 1 + r.nextInt(i % 3 == 0 ? 10 : 2);
                RealMatrix covariance = covariance(r, all, kind);
                int[] places = r.ints(0, all).distinct().limit(size).toArray();
                double scale = i % 10 == 3 ? 1e8 : 10;
                double[] estimates = r.doubles(size, -scale, scale).toArray();
                // halves lead to equal distances
                if (i % 7 == 0) for (int k = 0; k < size; k++) estimates[k] = Math.rint(2 * estimates[k]) / 2;
                double probability = r.nextDouble();
                IntegerLeastSquareSolution[] want = null, got;
                try { got = RustGnssProcessing.candidates(method, probability, count, estimates, places, covariance); } catch (IllegalStateException e) { fail("problem " + i + ", " + e.getCause()); continue; }
                try { want = solver(method, probability).solveILS(count, estimates, places, covariance); } catch (RuntimeException e) { failed++; }
                compared++;
                if (want == null || got == null) { if (want != got) fail("problem " + i + ", " + (want == null ? "Orekit" : "Rust") + " only refuses it"); }
                else {
                    if (want.length == 0) empty++;
                    if (want.length != got.length) fail("problem " + i + ", " + want.length + " and " + got.length + " candidates");
                    else for (int k = 0; k < want.length; k++) {
                        compared += 1 + size;
                        if (!same(want[k].getSquaredDistance(), got[k].getSquaredDistance()) || !Arrays.equals(want[k].getSolution(), got[k].getSolution()))
                            fail("problem " + i + " candidate " + k + ", " + want[k].getSquaredDistance() + " " + Arrays.toString(want[k].getSolution()) + " and " + got[k].getSquaredDistance() + " " + Arrays.toString(got[k].getSolution()));
                    }
                }

                // all ambiguities are fixed together
                List<ParameterDriver> drivers = IntStream.range(0, size).mapToObj(k -> {
                    ParameterDriver d = new AmbiguityDriver("G" + k, "station", 0.19);
                    d.setValue(estimates[k]);
                    d.setSelected(true);
                    return d;
                }).toList();
                double ratio = RATIOS[r.nextInt(4)];
                RealMatrix own = MatrixUtils.createRealMatrix(size, size);
                for (int a = 0; a < size; a++) for (int b = 0; b < size; b++) own.setEntry(a, b, covariance.getEntry(places[a], places[b]));
                // right at the limit
                if (i % 5 == 0 && want != null) {
                    IntegerLeastSquareSolution[] two = solver(method, probability).solveILS(2, estimates, IntStream.range(0, size).toArray(), own);
                    if (two.length == 2) ratio = two[0].getSquaredDistance() / two[1].getSquaredDistance();
                }
                String expected, found;
                try {
                    List<ParameterDriver> done = new AmbiguitySolver(drivers, solver(method, probability), new SimpleRatioAmbiguityAcceptance(ratio)).fixIntegerAmbiguities(0, drivers, own);
                    expected = Arrays.toString(done.stream().mapToLong(d -> (long) d.getValue()).toArray());
                    if (!done.isEmpty()) fixed++;
                } catch (RuntimeException e) { expected = "fails"; }
                try { found = Arrays.toString(RustGnssProcessing.fix(method, probability, ratio, estimates, places, covariance).orElse(new long[0])); } catch (IllegalArgumentException e) { found = "fails"; }
                compared++;
                if (!expected.equals(found)) fail("problem " + i + " fixed at " + expected + " and " + found);
            }
            report(context + ": " + n + " problems, " + empty + " without a candidate, " + failed + " where Orekit fails, " + fixed + " fixed");
        }
        // Orekit may not return from these
        double[][][] bad = {{{1, 2}, {2, 1}}, {{0, 0}, {0, 1}}, {{1, 0}, {0, -1}}, {{1, Double.NaN}, {Double.NaN, 1}}, {{Double.POSITIVE_INFINITY, 0}, {0, 1}}};
        for (Method method : Method.values()) for (double[][] c : bad) {
            compared++;
            if (RustGnssProcessing.candidates(method, 0.1, 2, new double[] {0.2, 0.7}, new int[] {0, 1}, MatrixUtils.createRealMatrix(c)) != null) fail(method + " accepts " + Arrays.deepToString(c));
        }
        report("covariances that are not positive definite are refused");
    }

    /** Leaves out values, sets indicators of lost lock and weak signals, and makes phases slip. */
    static String disturbed(String text, SplittableRandom r) {
        boolean body = false;
        StringBuilder out = new StringBuilder();
        for (String line : text.lines().toList()) {
            if (body && line.length() > 19 && Character.isUpperCase(line.charAt(0)) && line.charAt(0) != '>') {
                StringBuilder b = new StringBuilder(line);
                for (int at = 3; at + 16 <= line.length(); at += 16) {
                    String value = line.substring(at, at + 14);
                    switch (r.nextInt(60)) {
                        case 0 -> b.replace(at, at + 16, " ".repeat(16));
                        case 1 -> b.setCharAt(at + 14, (char) ('0' + r.nextInt(8)));
                        case 2 -> b.setCharAt(at + 15, (char) ('0' + r.nextInt(10)));
                        case 3 -> { if (!value.isBlank()) b.replace(at, at + 14, String.format("%14.3f", Double.parseDouble(value) + r.nextInt(-20, 20))); }
                        default -> { }
                    }
                }
                line = b.toString();
            }
            body |= line.contains("END OF HEADER");
            out.append(line).append('\n');
        }
        return out.toString();
    }

    /** Whether Orekit fails on a phase or range without a signal. */
    static boolean unknown(List<ObservationDataSet> sets) {
        return sets.stream().anyMatch(s -> s.getObservationData().stream().anyMatch(o -> !Double.isNaN(o.getValue()) && o.getObservationType().getSignal(s.getSatellite().getSystem()) == null
            && (o.getObservationType().getMeasurementType() == MeasurementType.CARRIER_PHASE || o.getObservationType().getMeasurementType() == MeasurementType.PSEUDO_RANGE)));
    }

    static final class Slips {
        static int slips, failed;

        static void compare(List<ObservationDataSet> sets, RustGnssFiles rust, int degree, double gap, double threshold, int count) {
            CycleSlipDetectors detector = degree < 0 ? new GeometryFreeCycleSlipDetector(gap, threshold, count) : new PhaseMinusCodeCycleSlipDetector(gap, threshold, count, degree);
            List<CycleSlipDetectorResults> want = null;
            List<Track> got = null;
            try { want = detector.detect(sets); } catch (RuntimeException e) { failed++; }
            try { got = RustGnssProcessing.slips(rust, degree, gap, threshold, count); } catch (IllegalArgumentException e) { }
            compared++;
            String where = "degree " + degree + ", gap " + gap + ", threshold " + threshold + ", " + count + " values: ";
            if (want == null || got == null) { if (want != null || got != null) fail(where + (want == null ? "Orekit" : "Rust") + " only fails"); return; }
            int signals = 0;
            for (CycleSlipDetectorResults w : want) signals += w.getCycleSlipMap().size();
            if (signals != got.size()) { fail(where + signals + " signals and " + got.size()); return; }
            for (Track t : got) {
                String name = SatelliteSystem.parseSatelliteSystem("" + t.system()).name() + " - " + t.prn();
                CycleSlipDetectorResults w = want.stream().filter(x -> x.getSatelliteName().equals(name)).findFirst().orElse(null);
                GnssSignal signal = PredefinedGnssSignal.valueOf(t.signal());
                compared += 3;
                if (w == null || !t.begin().equals(w.getBeginDate(signal)) || !t.end().equals(w.getEndDate(signal)) || !t.slips().equals(w.getCycleSlipMap().get(signal))) {
                    fail(where + t + " and " + (w == null ? null : w.getBeginDate(signal) + " " + w.getEndDate(signal) + " " + w.getCycleSlipMap().get(signal))); return;
                }
                compared += t.slips().size();
                slips += t.slips().size();
            }
        }
    }

    static final class Smoothing {
        static long smoothed;

        static void compare(RinexObservation java, RustGnssFiles rust, SatInSystem satellite, Aid aid, List<String> types, double interval, double threshold, int window) {
            List<ObservationDataSet> sets = java.getObservationDataSets();
            Map<String, List<SmoothedObservationDataSet>> want;
            if (aid == Aid.TWO_PHASES) {
                DualFrequencySmoother s = new DualFrequencySmoother(threshold, window);
                s.filterDataSet(sets, satellite.getSystem(), satellite.getPRN(), types.get(0), types.get(1));
                want = s.getFilteredDataMap();
            } else {
                SingleFrequencySmoother s = new SingleFrequencySmoother(aid == Aid.PHASE ? MeasurementType.CARRIER_PHASE : MeasurementType.DOPPLER, threshold, window, interval);
                s.filterDataSet(sets, satellite.getSystem(), satellite.getPRN(), types.getFirst());
                want = s.getFilteredDataMap();
            }
            Map<String, List<Smoothed>> got = RustGnssProcessing.smooth(rust, satellite, aid, types, interval, threshold, window).stream()
                .collect(Collectors.groupingBy(s -> sets.get(s.row()).getObservationData().get(s.place()).getObservationType().getName()));
            compared++;
            String where = satellite + " " + aid + " " + types + ": ";
            if (!want.keySet().equals(got.keySet())) { fail(where + want.keySet() + " and " + got.keySet()); return; }
            want.forEach((type, list) -> {
                List<Smoothed> other = got.get(type);
                if (list.size() != other.size()) { fail(where + type + " " + list.size() + " and " + other.size() + " values"); return; }
                compared += 2L * list.size();
                for (int i = 0; i < list.size(); i++) {
                    double value = list.get(i).getSmoothedData().getValue();
                    ObservationDataSet set = list.get(i).getDataSet();
                    if (set != sets.get(other.get(i).row()) || !same(value, other.get(i).value())) { fail(where + type + " number " + i + ", " + value + " and " + other.get(i).value()); return; }
                    if (set.getObservationData().get(other.get(i).place()).getValue() != value) smoothed++;
                }
            });
        }

        static void all(RinexObservation java, RustGnssFiles rust, SplittableRandom r) {
            Map<SatInSystem, Set<ObservationType>> seen = new LinkedHashMap<>();
            for (ObservationDataSet s : java.getObservationDataSets()) for (ObservationData o : s.getObservationData())
                if (!Double.isNaN(o.getValue()) && o.getObservationType().getSignal(s.getSatellite().getSystem()) != null) seen.computeIfAbsent(s.getSatellite(), k -> new LinkedHashSet<>()).add(o.getObservationType());
            seen.forEach((satellite, types) -> {
                for (Aid aid : Aid.values()) {
                    MeasurementType kind = aid == Aid.DOPPLER ? MeasurementType.DOPPLER : MeasurementType.CARRIER_PHASE;
                    List<String> names = types.stream().filter(t -> t.getMeasurementType() == kind).map(ObservationType::getName).toList();
                    if (names.size() < (aid == Aid.TWO_PHASES ? 2 : 1)) continue;
                    int first = r.nextInt(names.size()), second = (first + 1) % names.size();
                    compare(java, rust, satellite, aid, aid == Aid.TWO_PHASES ? List.of(names.get(first), names.get(second)) : List.of(names.get(first)), new double[] {1, 30}[r.nextInt(2)],
                        new double[] {0.5, 10, 1e9}[r.nextInt(3)], new int[] {1, 5, 100}[r.nextInt(3)]);
                }
            });
        }
    }

    /** @param longest file to read, in characters */
    static void files(int rounds, int longest) throws IOException {
        SplittableRandom r = new SplittableRandom(5);
        record File(String name, RinexObservation java, String text) { }
        List<File> files = new ArrayList<>();
        int skipped = 0;
        for (Path p : find("**{.[0-9][0-9]o,.[0-9][0-9]d,.[0-9][0-9]o.Z,.[0-9][0-9]d.Z,.crx,.crx.gz}")) {
            String text = text(p);
            if (text.length() > longest) continue;
            List<String> texts = new ArrayList<>(List.of(text));
            for (int i = 0; i < rounds && !compact(text) && text.length() < 600_000 && text.stripLeading().startsWith("3"); i++) texts.add(disturbed(text, r));
            for (int i = 0; i < texts.size(); i++) {
                RinexObservation java;
                try { java = Observations.java(texts.get(i)); } catch (RuntimeException e) { continue; }
                if (java.getObservationDataSets().isEmpty()) continue;
                if (unknown(java.getObservationDataSets())) { skipped++; continue; }
                files.add(new File(p.getFileName() + (i == 0 ? "" : " disturbed " + i), java, texts.get(i)));
            }
        }
        System.out.printf("     %d files; %d more have types without a signal, on which Orekit fails%n", files.size(), skipped);
        for (int step = 0; step < 3; step++) {
            for (File f : files) try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.OBSERVATIONS, f.text.getBytes(StandardCharsets.UTF_8))) {
                context = f.name;
                if (step == 2) { for (int i = 0; i < 3; i++) Smoothing.all(f.java, rust, r); continue; }
                for (int i = 0; i < 5; i++) Slips.compare(f.java.getObservationDataSets(), rust, step == 0 ? -1 : r.nextInt(5), new double[] {30, 31, 100, 1000}[r.nextInt(4)], Math.pow(10, 3 * r.nextDouble() - 1.5), 1 + r.nextInt(10));
            }
            if (step < 2) report((step == 0 ? "cycle slips, geometry-free: " : "cycle slips, phases minus ranges: ") + Slips.slips + " slips, " + Slips.failed + " runs where Orekit cannot fit a curve");
            else report("smoothed ranges, " + Smoothing.smoothed + " that differ from the measured ones");
            if (step < 2 && Slips.slips == 0 || step == 2 && Smoothing.smoothed == 0) failures++;
            Slips.slips = Slips.failed = 0;
        }
    }

    static void dop(int n) throws Exception {
        Frame itrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        SplittableRandom r = new SplittableRandom(3);
        int[] seen = new int[13];
        int failed = 0;
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        for (int i = 0; i < n; i++) {
            GeodeticPoint place = new GeodeticPoint(i % 20 == 0 ? Math.PI / 2 : Math.asin(2 * r.nextDouble() - 1), 7 * r.nextDouble() - 3.5, 5000 * r.nextDouble());
            int satellites = 3 + r.nextInt(10);
            double[][] mask = i % 3 != 0 ? null : r.doubles(1 + r.nextInt(8), 0, 6.28).mapToObj(a -> new double[] {a, 0.5 * r.nextDouble()}).toArray(double[][]::new);
            double lowest = i % 3 == 0 ? 0 : 0.6 * r.nextDouble() - 0.2;
            boolean same = i % 50 == 1;
            Vector3D[] positions = new Vector3D[satellites];
            // mostly above the horizon
            for (int k = 0; k < satellites; k++)
                positions[k] = same && k > 0 ? positions[0] : new Vector3D(2.66e7, new Vector3D(1, place.getZenith(), 1.2, new Vector3D(6.28 * r.nextDouble(), Math.asin(2 * r.nextDouble() - 1))).normalize());
            List<Propagator> fleet = Arrays.stream(positions).map(p -> (Propagator) Proxy.newProxyInstance(Propagator.class.getClassLoader(), new Class<?>[] {Propagator.class}, (self, method, args) -> {
                if (!method.getName().equals("getPosition")) throw new UnsupportedOperationException(method.getName());
                return itrf.getStaticTransformTo((Frame) args[1], (AbsoluteDate) args[0]).transformPosition(p);
            })).toList();
            DOPComputer computer = DOPComputer.create(earth, place);
            computer = mask == null ? computer.withMinElevation(lowest) : computer.withElevationMask(new ElevationMask(mask));
            double[] want = new double[6], got = RustGnssProcessing.dop(earth, place, lowest, mask, new Vector3D[][] {positions})[0];
            Arrays.fill(want, Double.NaN);
            try {
                DOP d = computer.compute(date, fleet);
                want = new double[] {d.getGnssNb(), d.getGdop(), d.getPdop(), d.getHdop(), d.getVdop(), d.getTdop()};
                seen[d.getGnssNb()]++;
            } catch (RuntimeException e) { failed++; }
            for (int k = 0; k < 6; k++) { compared++; if (!same(want[k], got[k])) { context = "place " + i; fail(Arrays.toString(want) + " and " + Arrays.toString(got)); } }
        }
        report("dilution of precision, by number of satellites in view " + Arrays.toString(seen) + ", " + failed + " where Orekit fails");
    }

    public static void main(String[] args) throws Exception {
        ctx = new RustContext(Setup.orekitData());
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        ambiguities(n);
        files(Math.max(1, n / 1000), n < 1000 ? 200_000 : 2_500_000);
        dop(n);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED, VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
