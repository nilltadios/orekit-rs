package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.frames.LOFType;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/**
 * Orbit determination with a numerical propagator in Cartesian coordinates: {@link #fit} is the counterpart of {@code BatchLSEstimator}
 * with a {@code GaussNewtonOptimizer} or a {@code LevenbergMarquardtOptimizer}, {@link #filter} that of {@code KalmanEstimator} and {@code UnscentedKalmanEstimator} with {@code ConstantProcessNoise}.
 */
public final class RustEstimation {
    private static final MethodHandle FIT = Native.bind("orekit_rs_fit", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle FIT_MEAN = Native.bind("orekit_rs_fit_mean_orbit", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle FILTER = Native.bind("orekit_rs_filter", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FILTER_MEAN = Native.bind("orekit_rs_filter_mean", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    /** Bytes of what Rust gets for each observation. */
    private static final long SIZE = 296;
    private static final GeodeticPoint NOWHERE = new GeodeticPoint(0, 0, 0);

    private RustEstimation() { }

    /**
     * What was measured, as for Orekit's measurements. Of a measurement, the state of the satellite, {@code near} and which parameters are chosen are not used; its effects are added before the bias.
     * @param station what is measured with a station, or null
     * @param link what the satellite measures of a signal from another one on a known orbit, which has the second of the states, or null. If both are null, this is a position in GCRF or, with six values, position and velocity
     * @param bias which of {@link Model#others} is the bias in each value, as with the modifier {@code Bias}, or -1
     * @param found which of them is each of the 28 parameters of {@link Details}, or -1 if its value is known; null if all are
     * @param outlier when to leave the measurement out, or null for never
     */
    public record Observation(AbsoluteDate date, Measurement station, Between link, double[] value, double[] sigma, double[] weight, int[] bias, int[] found, Outlier outlier) {
        /** As a measurement with a station; a satellite on a known orbit has the state, and its clock is in the place of that of the station. */
        private Measurement measurement() {
            return station != null ? station : link != null ? received(link) : new Measurement(Kind.RANGE, false, date, date, PVCoordinates.ZERO, NOWHERE, 0, Rotation.IDENTITY);
        }
    }

    /** What a satellite measures of a signal from another one, in the form of a measurement with a station. */
    static Measurement received(Between link) {
        var sender = link.states().get(1);
        Details d = link.details();
        return new Measurement(Kind.values()[Kind.ONE_WAY_RANGE.ordinal() + link.kind().ordinal()], link.way() == Way.TWO, link.date(), sender.getDate(), sender, NOWHERE, 0, Rotation.IDENTITY, null,
            new double[] {link.wavelength(), link.ambiguity()}, d == null ? null : new Details(d.clocks(), List.of(), d.effects()));
    }

    /** The counterpart of {@code OutlierFilter} or, if {@code dynamic}, of {@code DynamicOutlierFilter}. */
    public record Outlier(int warmup, double maxSigma, boolean dynamic) { }

    /** The counterpart of {@code MerweUnscentedTransform}, or of {@code JulierUnscentedTransform} if {@code alpha} is 0. */
    public record Spread(double alpha, double beta, double kappa) { }

    /**
     * The counterpart of {@code UnivariateProcessNoise}, for the mean longitude if it is about mean elements.
     * @param coefficients for position and velocity in the local orbital frame and each parameter, those of the polynomial that gives the standard deviation after some seconds; as many for each
     */
    public record Growing(LOFType frame, double[][] coefficients) {
        private MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(32, 8);
            byte[] name = frame.name().getBytes(java.nio.charset.StandardCharsets.UTF_8);
            s.set(ADDRESS, 0, arena.allocateFrom(JAVA_BYTE, name));
            s.set(JAVA_LONG, 8, name.length);
            s.set(ADDRESS, 16, arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(coefficients).flatMapToDouble(Arrays::stream).toArray()));
            s.set(JAVA_LONG, 24, coefficients[0].length);
            return s;
        }
    }

    public enum Method { GAUSS_NEWTON, LEVENBERG_MARQUARDT }

    /**
     * What to look for besides the orbit, and how to integrate.
     * @param parameters of the forces to find too, at most 8, or 64 with dates or durations of burns ({@link Parameter#timing}), which an unscented filter refuses; starting from their values there or in the first guess. Orekit takes them in the order of their names
     * @param maneuvers with first guesses of their thrusts
     * @param others first guess and scale of each number of the observations that is to be found, and maybe its least and largest value: biases, terms of clocks, offsets of stations, ambiguities, delays at zenith
     *     (at least 0 in Orekit) and contents of layers of the ionosphere (0 to 1000). Orekit sorts them by their names
     * @param scale position scale of the orbit factory (m)
     * @param tolerance error of the position allowed in a step, as given to {@code DormandPrince853IntegratorBuilder} (m)
     */
    public record Model(List<Parameter> parameters, List<RustManeuvers.Maneuver> maneuvers, double[][] others, double scale, double tolerance) {
        /** Finds the drag coefficient, the reflection coefficient and the thrusts of some of the burns. */
        public Model(boolean drag, boolean reflection, List<RustManeuvers.Maneuver> maneuvers, int[] thrusts, double[][] others, double scale, double tolerance) {
            this(Stream.of(drag ? Stream.of(Parameter.DRAG_COEFFICIENT) : Stream.<Parameter>empty(), reflection ? Stream.of(Parameter.REFLECTION_COEFFICIENT) : Stream.<Parameter>empty(),
                Arrays.stream(thrusts).mapToObj(Parameter::thrust)).flatMap(s -> s).toList(), maneuvers, others, scale, tolerance);
        }

        int unknown() { return parameters.size() + others.length; }
    }

    /**
     * @param iterations or why there is no result: -1 no propagation, -2 a signal cannot be followed, -3 the measurements do not
     * determine the orbit, -4 too many iterations, -5 no measurements, or unknown ones or effects, -6 the method is stuck
     * @param parameters those of the forces and numbers of the observations, as far as they were looked for
     * @param estimates six estimated values and six weighted residuals for each measurement, which are not numbers if it is left out
     * @param covariance of position, velocity and parameters, by rows
     */
    public record Fit(int iterations, double[] state, double[] parameters, double[][] estimates, double rms, double[] covariance) { }

    /**
     * The best orbit for all measurements.
     * @param guess gives the first orbit and its mass, and the areas and coefficients for sunlight and drag
     * @param threshold of {@code setParametersConvergenceThreshold}
     */
    public static Fit fit(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Method method, double threshold, int maxIterations, int maxEvaluations) {
        int n = all.size(), k = model.unknown();
        int[] iterations = new int[1];
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment wanted = write(arena, model), given = observations(arena, all), out = arena.allocate(96L * n, 8), summary = arena.allocate(8L * (1 + k + (6 + k) * (6 + k)), 8);
            var result = RustPropagation.run(set, List.of(guess), List.of(), (s, one, job, m, epochs, none, calls) -> {
                iterations[0] = (int) FIT.invokeExact(c.handle, s, job, wanted, given, method.ordinal(), threshold, maxIterations, maxEvaluations, out, summary);
                if (iterations[0] == -8) throw new IllegalArgumentException(RustPropagation.NO_DERIVATIVES);
                return 0;
            });
            double[] numbers = summary.toArray(JAVA_DOUBLE);
            return new Fit(iterations[0], result.last()[0], Arrays.copyOfRange(numbers, 1, 1 + k), rows(out, n, 12), numbers[0], Arrays.copyOfRange(numbers, 1 + k, numbers.length));
        }
    }

    /**
     * The best mean or osculating elements for all measurements: the counterpart of {@code BatchLSEstimator} with a {@code DSSTPropagatorBuilder}.
     * @param set also says of which type the first guess is ({@code stateType}), and with which type of propagation the measurements are compared
     * @param guess its end is not used
     * @param scale the position scale of the orbit factory (m)
     * @param parameters names of the drivers of the forces that are looked for too, in Orekit's order
     * @param others see {@link Model}
     */
    public static Fit fitMean(RustContext c, RustMeanElements.Settings set, RustMeanElements.Job guess, double scale, List<String> parameters, double[][] others, List<Observation> all, Method method, double threshold, int maxIterations, int maxEvaluations) {
        int n = all.size(), k = parameters.size() + others.length;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment wanted = write(arena, new Model(List.of(), List.of(), others, scale, 0)), out = arena.allocate(96L * n, 8), summary = arena.allocate(8L * (1 + k + (6 + k) * (6 + k)), 8), job = RustMeanElements.writeJobs(arena, List.of(guess));
            wanted.set(JAVA_LONG, 16, parameters.size());
            wanted.set(ADDRESS, 24, RustMeanElements.parameters(arena, parameters));
            int iterations = (int) FIT_MEAN.invokeExact(c.handle, set.write(arena), job, wanted, observations(arena, all), method.ordinal(), threshold, maxIterations, maxEvaluations, out, summary);
            double[] numbers = summary.toArray(JAVA_DOUBLE);
            return new Fit(iterations, RustMeanElements.state(job), Arrays.copyOfRange(numbers, 1, 1 + k), rows(out, n, 12), numbers[0], Arrays.copyOfRange(numbers, 1 + k, numbers.length));
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /**
     * A Kalman filter over the measurements in the given order. Gives after each one position, velocity and mass, the parameters of the
     * forces and numbers of the observations as far as they are looked for, the covariance by rows, and the six values as predicted and as
     * corrected; not numbers from where the filter fails.
     * @param spread null for an extended filter, or how an unscented one spreads its orbits
     * @param covariance of the first guess: position, velocity, parameters, numbers of the observations
     * @param noise what each measurement adds to it
     */
    public static double[][] filter(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, double[][] noise) {
        return run(c, set, guess, model, all, spread, covariance, noise, null, false).after;
    }

    /** The same with noise that grows with time. */
    public static double[][] filter(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, Growing noise) {
        return run(c, set, guess, model, all, spread, covariance, covariance, noise, false).after;
    }

    /**
     * What a filter over mean elements finds.
     * @param code 0, or why it ended: -1 no propagation, -2 a signal cannot be followed, -3 a matrix is singular, -5 no measurements, or unknown ones or effects, -7 the covariance is negative
     * @param last mean elements at the last measurement
     * @param after for each measurement the osculating elements, the correction of the mean ones and the parameters, its covariance by rows, and six values as predicted and as corrected
     * @param last mean elements and then the parameters
     */
    public record MeanFiltered(int code, AbsoluteDate date, double[] last, double[][] after) { }

    /**
     * The counterpart of {@code SemiAnalyticalUnscentedKalmanEstimator}, or without {@code spread} of {@code SemiAnalyticalKalmanEstimator}, with a builder that propagates mean elements. Takes the measurements in the order of time.
     * The latter fails with forces that have no derivatives.
     * @param guess its end is not used
     * @param scale the position scale of the orbit factory (m)
     * @param parameters names of the drivers of the forces that are looked for too, in Orekit's order
     * @param covariance of the mean elements
     * @param noise what each measurement adds to it, unless {@code growing} is not null
     */
    public static MeanFiltered filterMean(RustContext c, RustMeanElements.Settings set, RustMeanElements.Job guess, double scale, List<String> parameters, List<Observation> all, Spread spread, double[][] covariance, double[][] noise, Growing growing) {
        int n = 6 + parameters.size(), each = 18 + n + n * n;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment last = arena.allocate(64, 8), values = arena.allocate(8L * n, 8), out = arena.allocate(8L * each * all.size(), 8), numbers = spread == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, spread.alpha, spread.beta, spread.kappa);
            MemorySegment first = arena.allocateFrom(JAVA_DOUBLE, java.util.stream.Stream.of(covariance, noise).flatMap(Arrays::stream).flatMapToDouble(Arrays::stream).toArray());
            MemorySegment grows = growing == null ? MemorySegment.NULL : growing.write(arena);
            int code = (int) FILTER_MEAN.invokeExact(c.handle, set.write(arena), RustMeanElements.writeJobs(arena, List.of(guess)), scale, (long) parameters.size(),
                RustMeanElements.parameters(arena, parameters), observations(arena, all), numbers, first, grows, last, values, out);
            return new MeanFiltered(code, code == 0 ? new AbsoluteDate(new TimeOffset(last.get(JAVA_LONG, 0), last.get(JAVA_LONG, 8))) : null, EstimationParity.join(last.asSlice(16, 48).toArray(JAVA_DOUBLE), values.asSlice(0, 8L * parameters.size()).toArray(JAVA_DOUBLE)), rows(out, all.size(), each));
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** The same as {@link #filter}, and as after it by {@code RtsSmoother}. */
    public static Smoothed smooth(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, double[][] noise) {
        return run(c, set, guess, model, all, spread, covariance, noise, null, true);
    }

    /** The same with noise that grows with time. */
    public static Smoothed smooth(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, Growing noise) {
        return run(c, set, guess, model, all, spread, covariance, covariance, noise, true);
    }

    /**
     * @param after what {@link #filter} gives
     * @param smoothed by all measurements: position, velocity, parameters and numbers of the observations, and their covariance by rows, at the start and at each measurement; zeros if the filter fails
     */
    public record Smoothed(double[][] after, double[][] smoothed) { }

    private static Smoothed run(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, double[][] noise, Growing growing, boolean smooth) {
        int k = model.unknown(), each = 19 + k + (6 + k) * (6 + k), smoothed = (6 + k) * (7 + k);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment wanted = write(arena, model), given = observations(arena, all), out = arena.allocate(8L * each * all.size(), 8), better = smooth ? arena.allocate(8L * smoothed * (all.size() + 1), 8) : MemorySegment.NULL;
            MemorySegment first = arena.allocateFrom(JAVA_DOUBLE, IntStream.range(0, 2).mapToObj(i -> i == 0 ? covariance : noise).flatMap(Arrays::stream).flatMapToDouble(Arrays::stream).toArray());
            MemorySegment numbers = spread == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, spread.alpha, spread.beta, spread.kappa), grows = growing == null ? MemorySegment.NULL : growing.write(arena);
            RustPropagation.run(set, List.of(guess), List.of(), (s, one, job, m, epochs, none, calls) -> {
                int bad = (int) FILTER.invokeExact(c.handle, s, job, wanted, given, numbers, first, grows, out, better);
                if (bad == -8) throw new IllegalArgumentException(RustPropagation.NO_DERIVATIVES);
                if (bad == -5) throw new IllegalArgumentException("unknown measurement, effect or number");
                return 0;
            });
            return new Smoothed(rows(out, all.size(), each), smooth ? rows(better, all.size() + 1, smoothed) : null);
        }
    }

    private static double[][] rows(MemorySegment out, int n, int width) {
        return IntStream.range(0, n).mapToObj(i -> out.asSlice(8L * width * i, 8L * width).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
    }

    private static MemorySegment write(Arena arena, Model model) {
        MemorySegment wanted = arena.allocate(64, 8), others = arena.allocate(32L * model.others.length + 8, 8);
        for (int i = 0; i < model.others.length; i++) {
            double[] x = model.others[i], row = {x[0], x[1], x.length > 2 ? x[2] : Double.NEGATIVE_INFINITY, x.length > 2 ? x[3] : Double.POSITIVE_INFINITY};
            MemorySegment.copy(row, 0, others, JAVA_DOUBLE, 32L * i, 4);
        }
        wanted.set(JAVA_DOUBLE, 0, model.scale);
        wanted.set(JAVA_DOUBLE, 8, model.tolerance);
        wanted.set(JAVA_LONG, 16, model.parameters.size());
        wanted.set(ADDRESS, 24, RustPartials.write(arena, model.parameters));
        wanted.set(JAVA_LONG, 32, model.others.length);
        wanted.set(ADDRESS, 40, others);
        wanted.set(JAVA_LONG, 48, model.maneuvers.size());
        wanted.set(ADDRESS, 56, RustManeuvers.write(arena, List.of(model.maneuvers)));
        return wanted;
    }

    private static MemorySegment observations(Arena arena, List<Observation> all) {
        int n = all.size();
        List<Measurement> measurements = all.stream().map(Observation::measurement).toList();
        MemorySegment observed = arena.allocate(SIZE * n, 8), given = arena.allocate(24 + RustMeasurements.EFFECTS_SIZE, 8);
        for (int i = 0; i < n; i++) {
            Observation o = all.get(i);
            MemorySegment item = observed.asSlice(SIZE * i, SIZE);
            double[][] three = {o.value, o.sigma, o.weight};
            for (int j = 0; j < 3; j++) MemorySegment.copy(three[j], 0, item, JAVA_DOUBLE, 48 * j, three[j].length);
            int[] numbers = new int[10 + RustMeasurements.PARAMETERS];
            Arrays.fill(numbers, -1);
            System.arraycopy(o.bias, 0, numbers, 0, o.bias.length);
            if (o.found != null) System.arraycopy(o.found, 0, numbers, 10, RustMeasurements.PARAMETERS);
            MemorySegment.copy(numbers, 0, item, JAVA_INT, 144, numbers.length);
            item.set(JAVA_INT, 168, o.station != null ? 0 : o.link != null ? 1 : o.value.length);
            item.set(JAVA_INT, 172, o.outlier == null ? 0 : o.outlier.dynamic ? -1 - o.outlier.warmup : o.outlier.warmup);
            item.set(JAVA_DOUBLE, 176, o.outlier == null ? 0 : o.outlier.maxSigma);
        }
        given.set(JAVA_LONG, 0, n);
        given.set(ADDRESS, 8, RustMeasurements.write(arena, measurements));
        given.set(ADDRESS, 16, observed);
        MemorySegment.copy(RustMeasurements.effects(arena, measurements.stream().map(Measurement::details).toList()), 0, given, 24, RustMeasurements.EFFECTS_SIZE);
        return given;
    }
}
