package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.*;
import org.hipparchus.analysis.UnivariateFunction;
import org.hipparchus.analysis.polynomials.PolynomialFunction;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.linear.*;
import org.hipparchus.optim.nonlinear.vector.leastsquares.*;
import org.hipparchus.util.*;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.estimation.leastsquares.*;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.sequential.*;
import org.orekit.forces.gravity.potential.TideSystem;
import org.orekit.frames.Frame;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.gnss.GNSSPropagatorBuilder;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.propagation.analytical.tle.generation.FixedPointTleGenerationAlgorithm;
import org.orekit.propagation.conversion.*;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustEstimation.Method;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares orbit determination with builders of propagators that go by formulas, bit for bit: BatchLSEstimator, KalmanEstimator and UnscentedKalmanEstimator with two-body motion, Brouwer-Lyddane, Eckstein-Hechler, two-line elements and navigation messages.
 * All kinds of measurements are taken in GCRF with two-body motion in Cartesian or equinoctial elements and with Eckstein-Hechler, and positions and velocities in all frames and with all elements; some fits have two satellites. As in {@link EstimationParity} a zero may have another sign: derivatives by a clock that does not matter do. Arguments: cases of each kind, and the kinds or "all". -Dcase=7 runs only that case.
 */
public final class BuiltEstimationParity {
    private static final FunctionDescriptor WHAT = FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_DOUBLE, ADDRESS, ADDRESS, JAVA_LONG);
    private static final MethodHandle FIT = Native.bind("orekit_rs_fit_built", WHAT.appendArgumentLayouts(ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FILTER = Native.bind("orekit_rs_filter_built", WHAT.appendArgumentLayouts(ADDRESS, JAVA_LONG, ADDRESS));
    private static final List<Kind> KINDS = List.of(Kind.KEPLER, Kind.BROUWER_LYDDANE, Kind.ECKSTEIN_HECHLER, Kind.TLE, Kind.NAVIGATION);

    /** A builder on both sides: what Rust reads, and how Orekit makes it. Each time it is new. */
    record Built(Supplier<AbstractPropagatorBuilder<?, ?, ?>> java, long[] rust, Frame frame, String what) { }

    /** Changes a parameter: see {@link Builders#change}. */
    record Change(String name, int what, double x) { }

    record Seen(List<ObservedMeasurement<?>> java, List<Observation> rust) { }

    /** All that a case has. */
    record Case(List<Built> built, List<List<Change>> changes, Supplier<List<ObservedMeasurement<?>>> java, List<Observation> rust, double[][] others, double mu) {
        List<AbstractPropagatorBuilder<?, ?, ?>> builders() {
            return IntStream.range(0, built.size()).<AbstractPropagatorBuilder<?, ?, ?>>mapToObj(k -> {
                var b = built.get(k).java.get();
                for (Change c : changes.get(k)) Builders.change(drivers(b).stream().filter(d -> d.getName().equals(c.name)).findFirst().orElseThrow(), c.what, c.x);
                return b;
            }).toList();
        }
        long[] orders() {
            return RustEvents.code(ForceParity.earth.getEquatorialRadius(), ForceParity.earth.getFlattening(), 0, built.size(), IntStream.range(0, built.size()).mapToObj(k -> RustEvents.code(built.get(k).rust, changes.get(k).size(),
                changes.get(k).stream().flatMapToLong(c -> Arrays.stream(RustEvents.code(c.name.chars().boxed().toList(), c.what, c.x))).toArray())).flatMapToLong(Arrays::stream).toArray());
        }
        /** How many numbers are looked for. */
        int unknowns() {
            int n = 0;
            Set<String> names = new HashSet<>();
            for (var b : builders()) {
                n += (int) b.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().stream().filter(ParameterDriver::isSelected).count();
                b.getPropagationParametersDrivers().getDrivers().stream().filter(ParameterDriver::isSelected).forEach(d -> names.add(d.getName()));
            }
            return n + names.size() + others.length;
        }
    }

    static List<ParameterDriver> drivers(AbstractPropagatorBuilder<?, ?, ?> b) {
        List<ParameterDriver> all = new ArrayList<>(b.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers());
        all.addAll(b.getPropagationParametersDrivers().getDrivers());
        return all;
    }

    /** With elements of any type, unless {@code signals} are to be followed. */
    static Built built(World w, SplittableRandom r, Kind kind, Orbit given, int f, boolean signals) {
        Frame frame = w.frames().get(f);
        PositionAngleType angle = PropagatorParity.ANGLES.get(r.nextInt(3));
        double position = Math.pow(10, r.nextDouble(-1, 2));
        AbsoluteDate at = given.getDate();
        // derivatives by other elements than Cartesian ones are wrong in Orekit, so that few of these fits end
        Made m = PropagatorParity.made(r, given, r.nextInt(3) > 0 ? OrbitParamsType.CARTESIAN : signals ? OrbitParamsType.EQUINOCTIAL : PropagatorParity.type(r, given), false);
        double[] c = PropagatorParity.C;
        double radius = PropagatorParity.RADIUS, mu = PropagatorParity.MU, m2 = r.nextBoolean() ? 0 : Math.pow(10, -15 + 3 * r.nextDouble());
        return new Built(() -> {
            var factory = OrbitFactoryParity.factory(m.orbit(), position, angle);
            return switch (kind) {
                case KEPLER -> new KeplerianPropagatorBuilder(factory);
                case BROUWER_LYDDANE -> new BrouwerLyddanePropagatorBuilder(factory, radius, mu, TideSystem.UNKNOWN, c[0], c[1], c[2], c[3], m2);
                default -> new EcksteinHechlerPropagatorBuilder(factory, radius, mu, TideSystem.UNKNOWN, c[0], c[1], c[2], c[3], c[4]);
            };
        }, RustEvents.code(kind, PropagatorBuilderParity.factory(m, angle, f, at, position), radius, mu, c[0], c[1], c[2], c[3], c[4], m2), frame, kind + " in " + frame + " of " + m.orbit().getType() + " with " + angle);
    }

    /** Whether the model takes the orbit, and gives numbers. */
    static boolean flies(Built b) {
        try { var p = b.java.get().buildPropagator(); return IntStream.of(-20000, 0, 20000).allMatch(dt -> !Double.isNaN(p.propagate(p.getInitialState().getDate().shiftedBy(dt)).getPosition().getX())); } catch (RuntimeException e) { return false; }
    }

    static Built tle(World w, SplittableRandom r, List<AutoCloseable> open) {
        TimeScale utc = TimeScalesFactory.getUTC();
        Frame frame = w.frames().get(2);
        TLE tle = Satellites.random(1 + r.nextInt(7), r, utc, AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * r.nextDouble(-900, 11000)));
        RustTles tles = new RustTles(w.ctx(), List.of(tle));
        open.add(tles);
        return new Built(() -> new TLEPropagatorBuilder(DataContext.getDefault(), new FixedPointTleGenerationAlgorithm(tle, FixedPointTleGenerationAlgorithm.EPSILON_DEFAULT, FixedPointTleGenerationAlgorithm.MAX_ITERATIONS_DEFAULT,
            FixedPointTleGenerationAlgorithm.SCALE_DEFAULT, utc, frame), org.orekit.attitudes.FrameAlignedProvider.of(frame)), RustEvents.code(Kind.TLE, tles.handle.address(), 2), frame, "TLE " + tle);
    }

    static Built navigation(World w, SplittableRandom r, GNSSOrbitalElements<?> message, List<AutoCloseable> open) {
        int f = r.nextInt(2);
        Frame frame = w.frames().get(f);
        RustGnssFactory rust = new RustGnssFactory(w.ctx(), message, f == 1, false);
        open.add(rust);
        return new Built(() -> {
            var factory = GnssFitParity.factory(message, frame, false);
            if (factory instanceof AbstractNavigationMessageFactory<?> f1) f1.setTransmissionTime(message.getTimeOfEphemeris());
            return new GNSSPropagatorBuilder(factory);
        }, RustEvents.code(Kind.NAVIGATION, f, rust.handle.address()), frame, "navigation " + message.getClass().getSimpleName() + " in " + frame);
    }

    /** Which parameters are looked for, and how far their first guess is off. */
    static List<Change> changes(SplittableRandom r, Kind kind, Built built, double off) {
        List<Change> all = new ArrayList<>();
        var b = built.java.get();
        var six = b.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers();
        boolean some = r.nextInt(4) == 0;
        for (var d : six) {
            if (some && r.nextInt(3) == 0) all.add(new Change(d.getName(), 4, 0)); else all.add(new Change(d.getName(), 1, d.getNormalizedValue() + off * r.nextDouble(-1, 1)));
        }
        for (var d : b.getPropagationParametersDrivers().getDrivers()) {
            boolean attraction = d.getName().equals(org.orekit.forces.gravity.NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT);
            // Orekit fails where the model has no derivatives
            if (r.nextInt(attraction ? 16 : kind == Kind.NAVIGATION ? 60 : 2) == 0) all.add(new Change(d.getName(), 4, 1));
        }
        return all;
    }

    /** Positions of one satellite or another in the frame of its propagator, some with velocities. */
    static Case direct(World w, SplittableRandom r, Kind kind, List<Built> built, double off) {
        double span = r.nextDouble(2000, 20000), side = r.nextInt(3) == 0 ? -r.nextDouble() : -r.nextInt(2);
        int n = 8 + r.nextInt(30);
        List<Observation> rust = new ArrayList<>();
        var truth = built.stream().map(b -> b.java.get().buildPropagator()).toList();
        double error = Math.pow(10, r.nextDouble(-1, 2));
        for (int k = 0; k < n; k++) {
            int of = r.nextInt(built.size());
            AbsoluteDate date = truth.get(of).getInitialState().getDate().shiftedBy(span * (side + (k + 0.5 * r.nextDouble()) / n));
            PVCoordinates pv = truth.get(of).propagate(date).getPVCoordinates();
            int width = r.nextInt(3) == 0 ? 6 : 3;
            double[] x = EstimationParity.join(pv.getPosition().toArray(), pv.getVelocity().toArray()), sigma = new double[width], weight = new double[width];
            for (int j = 0; j < width; j++) { sigma[j] = error * (j < 3 ? 1 : 1e-3); x[j] += sigma[j] * (r.nextDouble() + r.nextDouble() - 1); weight[j] = 1; }
            Outlier outlier = r.nextInt(3) > 0 ? null : new Outlier(r.nextInt(4), r.nextDouble(0.7, 4), r.nextBoolean());
            rust.add(new Observation(date, null, null, Arrays.copyOf(x, width), sigma, weight, new int[] {-1, -1, -1, -1, -1, -1}, null, outlier, of, 1 - of < 0 ? 0 : 1 - of));
        }
        Supplier<List<ObservedMeasurement<?>>> java = () -> {
            var satellites = IntStream.range(0, built.size()).mapToObj(ObservableSatellite::new).toList();
            return rust.stream().<ObservedMeasurement<?>>map(o -> {
                double[] x = o.value();
                Vector3D p = new Vector3D(x[0], x[1], x[2]);
                ObservedMeasurement<?> m = x.length == 3 ? new PositionMeasurement(o.date(), p, o.sigma(), 1, satellites.get(o.of()[0])) : new PVMeasurement(o.date(), p, new Vector3D(x[3], x[4], x[5]), o.sigma(), 1, satellites.get(o.of()[0]));
                if (o.outlier() != null) EstimationParity.addFilter(m, o.outlier());
                return m;
            }).toList();
        };
        return new Case(built, built.stream().map(b -> changes(r, kind, b, off)).toList(), java, built.size() > 1 ? rust : rust.stream().map(o -> new Observation(o.date(), null, null, o.value(), o.sigma(), o.weight(), o.bias(), null, o.outlier())).toList(),
            new double[0][], PropagatorParity.MU);
    }

    /** What both sides have found, or not a number where there is nothing. */
    static double[] orekit(Case c, Method method, double threshold) {
        var builders = c.builders();
        var estimator = new BatchLSEstimator(method == Method.GAUSS_NEWTON ? new GaussNewtonOptimizer() : new LevenbergMarquardtOptimizer(), builders.toArray(PropagatorBuilder[]::new));
        estimator.setParametersConvergenceThreshold(threshold);
        estimator.setMaxIterations(20);
        estimator.setMaxEvaluations(30);
        var all = c.java.get();
        for (var m : all) estimator.addMeasurement(m);
        List<Map.Entry<double[], Map<ObservedMeasurement<?>, EstimatedMeasurement<?>>>> tried = new ArrayList<>();
        estimator.setObserver((iterations, evaluations, orbits, orbital, propagation, measurement, provider, evaluation) ->
            tried.add(Map.entry(EstimationParity.join(evaluation.getPoint().toArray(), new double[] {evaluation.getCost()}), new IdentityHashMap<>(estimator.getLastEstimations()))));
        try {
            List<double[]> out = new ArrayList<>();
            var found = estimator.estimate();
            out.add(new double[] {estimator.getIterationsCount()});
            for (var p : found) { var s = p.getInitialState(); if (builders.getFirst() instanceof GNSSPropagatorBuilder<?> && s.getPVCoordinates().getVelocity().isNaN()) throw new NullPointerException(STILL); out.add(PropagationParity.values(s.getPVCoordinates())); out.add(new double[] {s.getMass()}); }
            out.add(new double[] {estimator.getOptimum().getRMS()});
            double[] point = estimator.getOptimum().getPoint().toArray();
            int k = 0;
            for (var list : List.of(estimator.getOrbitalParametersDrivers(true), estimator.getPropagationParametersDrivers(true), estimator.getMeasurementsParametersDrivers(true)))
                for (var d : list.getDrivers()) out.add(new double[] {Math.clamp(d.getReferenceValue() + d.getScale() * point[k++], d.getMinValue(), d.getMaxValue())});
            double[][] covariance;
            RustErrors.Error why = null;
            try { covariance = estimator.getPhysicalCovariances(1e-11).getData(); } catch (OrekitException e) { why = why(e); covariance = new double[k][k]; for (double[] row : covariance) Arrays.fill(row, Double.NaN); }
            out.add(EstimationParity.join(covariance));
            var estimated = tried.stream().filter(x -> Arrays.equals(x.getKey(), EstimationParity.join(point, new double[] {estimator.getOptimum().getCost()}))).findFirst().orElseThrow().getValue();
            for (var m : all) {
                boolean outlier = estimated.get(m).getStatus() == EstimatedMeasurementBase.Status.REJECTED;
                double[] value = estimated.get(m).getEstimatedValue(), real = m.getObservedValue(), sigma = m.getTheoreticalStandardDeviation(), weight = m.getBaseWeight(), row = new double[12];
                Arrays.fill(row, Double.NaN);
                for (int j = 0; j < value.length; j++) { row[j] = value[j]; if (!outlier) row[6 + j] = weight[j] * (value[j] - real[j]) / sigma[j]; }
                out.add(row);
            }
            return EstimationParity.because(why, EstimationParity.join(out.toArray(double[][]::new)));
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException | NullPointerException e) { return failed(e); }
    }

    /** Now and then the threads for several satellites disturb each other (F483 in docs/UPSTREAM-FINDINGS.md); then once more. */
    static <T> T undisturbed(java.util.function.Supplier<T> fit) {
        for (int i = 0; ; i++) try { return fit.get(); } catch (ConcurrentModificationException e) { if (i == 4) throw e; }
    }

    static final Map<String, Integer> WHY = new TreeMap<>();
    static double[] failed(RuntimeException e) {
        synchronized (WHY) { WHY.merge(e.getClass().getSimpleName() + ": " + String.valueOf(e.getMessage()).replaceAll("[-+0-9.,E]{3,}", "#"), 1, Integer::sum); }
        if (EventParity.ONE >= 0) e.printStackTrace(System.out);
        return EstimationParity.because(why(e), new double[] {Double.NaN});
    }

    static double[] rust(World w, Case c, Method method, double threshold) {
        int n = c.unknowns(), count = c.rust.size();
        try (Arena arena = Arena.ofConfined()) {
            long[] orders = c.orders();
            MemorySegment out = arena.allocate(96L * count, 8), summary = arena.allocate(8L * (7 * c.built.size() + 1 + n + n * n), 8);
            int iterations = (int) FIT.invokeExact(w.ctx().handle, w.tree().handle, w.planets().handle, PropagatorParity.GROUND, arena.allocateFrom(JAVA_LONG, orders), (long) orders.length, c.mu, RustEstimation.observations(arena, c.rust, List.of()),
                RustEstimation.others(arena, c.others), (long) c.others.length, new Search(method, false, threshold, 20, 30, null).write(arena, MemorySegment.NULL), out, summary);
            if (iterations < 0) return EstimationParity.because(RustErrors.last(w.ctx(), ""), new double[] {Double.NaN, iterations});
            double[] found = summary.toArray(JAVA_DOUBLE);
            RustErrors.Error why = Double.isNaN(found[found.length - 1]) ? RustErrors.last(w.ctx(), "") : null;
            return EstimationParity.because(why, EstimationParity.join(new double[] {iterations}, found, out.toArray(JAVA_DOUBLE)));
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private static final String STILL = "velocity that is not a number";

    /** What Orekit says, or nothing where it goes on and only the port ends. */
    static RustErrors.Error why(RuntimeException e) { return STILL.equals(e.getMessage()) ? null : RustErrors.why(e); }

    /** How much is known at first, and what comes to it. */
    record Unsure(double[][] covariance, double[][] noise, Growing growing) { }

    static Unsure unsure(SplittableRandom r, Case c, double off) {
        var b = c.builders().getFirst();
        double[] sigma = DoubleStream.concat(drivers(b).stream().filter(ParameterDriver::isSelected).mapToDouble(d -> (off + 1) * d.getScale()), Arrays.stream(c.others).mapToDouble(o -> 3 * o[1])).toArray();
        int n = sigma.length;
        double[][] covariance = new double[n][n], noise = new double[n][n];
        boolean none = r.nextInt(5) == 0;
        for (int j = 0; j < n; j++) for (int k = 0; k <= j; k++) {
            covariance[j][k] = covariance[k][j] = sigma[j] * sigma[k] * (j == k ? 1 : 0.1 * (r.nextDouble() - 0.5));
            noise[j][k] = noise[k][j] = none ? 0 : 1e-8 * covariance[j][k];
        }
        // such noise is about position and velocity, all of them
        boolean all = b.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().stream().allMatch(ParameterDriver::isSelected);
        double[] size = sigma.clone();
        for (int j = 0; j < Math.min(6, n); j++) size[j] = j < 3 ? 10 : 0.01;
        return new Unsure(covariance, noise, all && r.nextInt(3) == 0 ? EstimationParity.growing(r, size) : null);
    }

    static double[][] part(double[][] a, int n) { return Arrays.stream(a, 0, n).map(row -> Arrays.copyOf(row, n)).toArray(double[][]::new); }

    static double[][] orekitFilter(Case c, Unsure u, RustEstimation.Spread spread, PositionAngleType angle, int count) {
        double[][] out = new double[count][];
        try {
            var builder = c.builders().getFirst();
            var given = c.java.get();
            var parameters = new ParameterDriversList();
            for (var m : given) for (var d : m.getParametersDrivers()) if (d.isSelected()) parameters.add(d);
            parameters.sort();
            int n = u.covariance.length;
            RealMatrix first = MatrixUtils.createRealMatrix(u.covariance);
            CovarianceMatrixProvider noise;
            if (u.growing == null) noise = new ConstantProcessNoise(first, MatrixUtils.createRealMatrix(u.noise)); else {
                UnivariateFunction[] f = Arrays.stream(u.growing.coefficients()).map(PolynomialFunction::new).toArray(UnivariateFunction[]::new);
                noise = new UnivariateProcessNoise(first, u.growing.frame(), angle, Arrays.copyOf(f, 6), Arrays.copyOfRange(f, 6, n - c.others.length), Arrays.copyOfRange(f, n - c.others.length, n));
            }
            java.util.function.Function<ObservedMeasurement<?>, Propagator[]> step;
            AbstractKalmanEstimator estimator;
            if (spread != null) {
                var transform = spread.alpha() == 0 ? new JulierUnscentedTransform(n, spread.kappa()) : new MerweUnscentedTransform(n, spread.alpha(), spread.beta(), spread.kappa());
                var filter = new UnscentedKalmanEstimatorBuilder().estimatedMeasurementsParameters(parameters, null).addPropagationConfiguration(builder, noise).unscentedTransformProvider(transform).build();
                estimator = filter;
                step = filter::estimationStep;
            } else {
                var filter = new KalmanEstimatorBuilder().estimatedMeasurementsParameters(parameters, null).addPropagationConfiguration(builder, noise).build();
                estimator = filter;
                step = filter::estimationStep;
            }
            KalmanEstimation[] last = new KalmanEstimation[1];
            estimator.setObserver(e -> last[0] = e);
            for (int i = 0; i < count; i++) {
                step.apply(given.get(i));
                SpacecraftState s = last[0].getCorrectedSpacecraftStates()[0];
                // with an eccentricity of 1 the propagator of a message has no velocity (F303), and the port ends there
                if (builder instanceof GNSSPropagatorBuilder<?> && s.getPVCoordinates().getVelocity().isNaN()) throw new NullPointerException(STILL);
                out[i] = EstimationParity.join(PropagationParity.values(s.getPVCoordinates()), new double[] {s.getMass()}, estimator.getPhysicalEstimatedState().toArray(), EstimationParity.join(estimator.getPhysicalEstimatedCovarianceMatrix().getData()),
                    EstimationParity.six(last[0].getPredictedMeasurement().getEstimatedValue()), EstimationParity.six(last[0].getCorrectedMeasurement().getEstimatedValue()), EstimationParity.matrices(last[0]));
            }
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException | NullPointerException e) { failed(e); EstimationParity.because(why(e), out); }
        return out;
    }

    static double[][] rustFilter(World w, Case c, Unsure u, RustEstimation.Spread spread, int count) {
        int n = u.covariance.length, each = 19 + n + n * n + (n + 6) * (n + 6);
        try (Arena arena = Arena.ofConfined()) {
            long[] orders = c.orders();
            MemorySegment out = arena.allocate(8L * each * count, 8);
            int code = (int) FILTER.invokeExact(w.ctx().handle, w.tree().handle, w.planets().handle, PropagatorParity.GROUND, arena.allocateFrom(JAVA_LONG, orders), (long) orders.length, c.mu, RustEstimation.observations(arena, c.rust.subList(0, count), List.of()),
                RustEstimation.others(arena, c.others), (long) c.others.length, RustEstimation.uncertain(arena, new Errors(u.covariance, u.noise, u.growing), spread), (long) n, out);
            if (EventParity.ONE >= 0 && code < 0) System.out.println("  Rust ends with " + code);
            if (code == -5 || code == -9) throw new IllegalStateException("code " + code);
            return EstimationParity.because(code < 0 ? RustErrors.last(w.ctx(), "") : null, IntStream.range(0, count).mapToObj(i -> out.asSlice(8L * each * i, 8L * each).toArray(JAVA_DOUBLE)).toArray(double[][]::new));
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** Values that were compared and that differ, results that both have, and those that neither has. */
    static final class Count { long values, bad, found, none; String first = ""; }

    static void compare(Count n, double[] java, double[] rust, String what) {
        boolean none = java == null || Double.isNaN(java[0]);
        long bad = 0, values = 0;
        String first = "", reasons = EstimationParity.reasons(java, rust);
        if (reasons != null) { bad++; first = reasons; }
        if (none || Double.isNaN(rust[0])) { values++; if (!none || !Double.isNaN(rust[0])) { bad++; first = none ? "only Rust has a result" : "only Orekit has a result, Rust says " + (rust.length > 1 ? rust[1] : Double.NaN); } }
        else for (int j = 0; j < java.length; j++) { values++; if (!MathParity.same(java[j], rust[j])) { if (bad++ == 0) first = "value " + j + " of " + java.length + ": Orekit " + java[j] + ", Rust " + rust[j]; } }
        synchronized (n) {
            n.values += values; n.bad += bad;
            if (none) n.none++; else n.found++;
            if (bad > 0 && (n.first.isEmpty() || EventParity.ONE >= 0 || Boolean.getBoolean("all"))) { if (n.first.isEmpty()) n.first = what + ", " + first; System.out.println("  " + what + ", " + first + " (" + bad + " differ)"); }
        }
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 40;
        String only = args.length > 1 && !args[1].equals("all") ? args[1] : "";
        Builders.world(w -> {
            AbsoluteDate start = ForceParity.DATE;
            CorrectionParity.open(w.ctx(), ForceParity.earth, start);
            Moving.open(Setup.orekitData(), ForceParity.earth, start.shiftedBy(-10 * 86400), start.shiftedBy(30 * 86400));
            for (Kind kind : KINDS) {
                if (!kind.toString().contains(only)) continue;
                Count[] n = {new Count(), new Count(), new Count()};
                var messages = kind != Kind.NAVIGATION ? null : IntStream.range(0, cases).<GNSSOrbitalElements<?>>mapToObj(i -> GnssParity.random(i % 5, i % 3 == 0)).toList();
                IntStream.range(0, cases).filter(i -> EventParity.ONE < 0 || EventParity.ONE == i).parallel().forEach(i -> {
                    var r = Seeds.random(1000L * kind.ordinal() + i);
                    List<AutoCloseable> open = Collections.synchronizedList(new ArrayList<>());
                    Case c;
                    double off = Math.pow(10, r.nextDouble(-1, 2));
                    if ((kind == Kind.KEPLER || kind == Kind.ECKSTEIN_HECHLER) && i % 2 == 0) {
                        // all measurements of the comparison with numerical propagation
                        var e = EstimationParity.make(r, i, start, PropagatorParity.MU, ForceParity.earth, List.of(), 0);
                        Built b = built(w, r, kind, e.guess(), 0, true);
                        c = new Case(List.of(b), List.of(changes(r, kind, b, 0)), e::measurements, e.rust(), e.others(), PropagatorParity.MU);
                    } else {
                        int satellites = i % 5 == 3 ? 2 : 1;
                        List<Built> built = IntStream.range(0, satellites).mapToObj(k -> {
                            if (kind == Kind.TLE) { Built b; do b = tle(w, r, open); while (!flies(b)); return b; }
                            if (kind == Kind.NAVIGATION) return navigation(w, r, messages.get((i + k) % cases), open);
                            Built b;
                            do { int f = r.nextInt(3); b = built(w, r, kind, PropagatorParity.orbit(r, kind, start.shiftedBy(86400 * r.nextDouble()), w.frames().get(f)), f, false); } while (!flies(b));
                            return b;
                        }).toList();
                        c = direct(w, r, kind, built, off);
                    }
                    String what = kind + " " + i + " (" + c.built.stream().map(Built::what).collect(Collectors.joining(" and ")) + ", " + c.unknowns() + " unknowns)";
                    Method method = r.nextBoolean() ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT;
                    double threshold = Math.pow(10, -r.nextInt(1, 6));
                    if (c.unknowns() > 0) compare(n[0], undisturbed(() -> orekit(c, method, threshold)), rust(w, c, method, threshold), what + ", " + method);
                    if (c.built.size() == 1 && c.unknowns() > 0) {
                        Unsure u = unsure(r, c, off);
                        PositionAngleType angle = c.builders().getFirst().getOrbitalStateFactory().getPositionAngleType();
                        var spread = r.nextBoolean() ? new RustEstimation.Spread(0, 0, 2 * r.nextInt(2) * r.nextDouble()) : new RustEstimation.Spread(r.nextBoolean() ? 0.5 : 0.1 + 0.9 * r.nextDouble(), 2, r.nextInt(2) * r.nextDouble());
                        for (int k = 1; k < 3; k++) {
                            int count = Math.min(c.rust.size(), k == 1 ? 25 : 8);
                            double[][] java = orekitFilter(c, u, k == 1 ? null : spread, angle, count), rust = rustFilter(w, c, u, k == 1 ? null : spread, count);
                            for (int j = 0; j < count; j++) {
                                compare(n[k], java[j], rust[j], what + (k == 1 ? ", extended filter" : ", unscented filter") + ", measurement " + j);
                                if (java[j] == null) break;
                            }
                            String reasons = EstimationParity.reasons(java, rust);
                            if (reasons != null) synchronized (n[k]) { if (n[k].bad++ < 3) System.out.println("  " + what + ", filter: " + reasons); }
                        }
                        int less = u.covariance.length - 1;
                        if (i % 3 == 0 && less > 0) {
                            // not about all unknowns
                            Unsure small = new Unsure(part(u.covariance, less), part(u.noise, less), null);
                            String reasons = EstimationParity.reasons(orekitFilter(c, small, null, angle, 1), rustFilter(w, c, small, null, 1));
                            if (reasons != null) synchronized (n[1]) { n[1].bad++; System.out.println("  " + what + ", covariance of another size: " + reasons); }
                        }
                    }
                    for (var o : open) try { o.close(); } catch (Exception e) { throw new IllegalStateException(e); }
                });
                for (int k = 0; k < 3; k++) {
                    System.out.printf("%-4s %s, %s: %,d results and %,d times none, %,d values, %,d differ%s%n", n[k].bad == 0 ? "PASS" : "FAIL", kind, List.of("least squares", "extended filter", "unscented filter").get(k), n[k].found, n[k].none, n[k].values, n[k].bad,
                        n[k].bad == 0 ? "" : "; first: " + n[k].first);
                    ForceParity.failures += n[k].bad;
                }
                System.out.println("     why Orekit has none: " + WHY);
                WHY.clear();
            }
            Moving.close();
        });
    }
}
