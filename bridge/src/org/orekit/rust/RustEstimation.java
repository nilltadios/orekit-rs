package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/**
 * Orbit determination with a numerical propagator in Cartesian coordinates: {@link #fit} is the counterpart of {@code BatchLSEstimator}
 * with a {@code GaussNewtonOptimizer} or a {@code LevenbergMarquardtOptimizer}, {@link #filter} that of {@code KalmanEstimator} and {@code UnscentedKalmanEstimator} with {@code ConstantProcessNoise}.
 */
public final class RustEstimation {
    private static final MethodHandle FIT = Native.bind("orekit_rs_fit", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle FILTER = Native.bind("orekit_rs_filter", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    /** Bytes of what Rust gets for each observation. */
    private static final long SIZE = 256;

    private RustEstimation() { }

    /**
     * What was measured, as for Orekit's measurements.
     * @param kind null for a position in GCRF or, with six values, position and velocity; then station and axes are not used
     * @param bias number of the bias in each value, as with the modifier {@code Bias}, or -1
     * @param correction effect of the atmosphere, or null
     * @param outlier when to leave the measurement out, or null for never
     */
    public record Observation(Kind kind, boolean twoWay, AbsoluteDate date, GeodeticPoint station, Rotation axes, double[] value, double[] sigma, double[] weight, int[] bias, Correction correction, Outlier outlier) { }

    /** An effect of the atmosphere, added before the bias. */
    public sealed interface Correction { }

    /**
     * The counterpart of {@code RangeTroposphericDelayModifier} and {@code RangeRateTroposphericDelayModifier}. Works with the modified Saastamoinen model, Marini-Murray and Mendes-Pavlis.
     * @param micrometres wavelength for the last two
     * @param weather constant weather: altitude, pressure, temperature, pressure of water vapour (SI units)
     */
    public record Troposphere(RustTroposphere.Model model, double micrometres, double[] weather) implements Correction { }

    /** The counterpart of {@code AngularRadioRefractionModifier} for azimuth and elevation, with an {@code EarthStandardAtmosphereRefraction} for this pressure (Pa) and temperature (K). */
    public record Refraction(double pressure, double temperature) implements Correction { }

    /** The counterpart of {@code OutlierFilter} or, if {@code dynamic}, of {@code DynamicOutlierFilter}. */
    public record Outlier(int warmup, double maxSigma, boolean dynamic) { }

    /** The counterpart of {@code MerweUnscentedTransform}, or of {@code JulierUnscentedTransform} if {@code alpha} is 0. */
    public record Spread(double alpha, double beta, double kappa) { }

    public enum Method { GAUSS_NEWTON, LEVENBERG_MARQUARDT }

    /**
     * What to look for besides the orbit, and how to integrate.
     * @param parameters of the forces to find too, at most 8, starting from their values there or in the first guess; Orekit takes them in the order of their names
     * @param maneuvers with first guesses of their thrusts
     * @param biases first guess and scale of each bias
     * @param scale position scale of the orbit factory (m)
     * @param tolerance error of the position allowed in a step, as given to {@code DormandPrince853IntegratorBuilder} (m)
     */
    public record Model(List<Parameter> parameters, List<RustManeuvers.Maneuver> maneuvers, double[][] biases, double scale, double tolerance) {
        /** Finds the drag coefficient, the reflection coefficient and the thrusts of some of the burns. */
        public Model(boolean drag, boolean reflection, List<RustManeuvers.Maneuver> maneuvers, int[] thrusts, double[][] biases, double scale, double tolerance) {
            this(Stream.of(drag ? Stream.of(Parameter.DRAG_COEFFICIENT) : Stream.<Parameter>empty(), reflection ? Stream.of(Parameter.REFLECTION_COEFFICIENT) : Stream.<Parameter>empty(),
                Arrays.stream(thrusts).mapToObj(Parameter::thrust)).flatMap(s -> s).toList(), maneuvers, biases, scale, tolerance);
        }

        int unknown() { return parameters.size() + biases.length; }
    }

    /**
     * @param iterations or why there is no result: -1 no propagation, -2 a signal cannot be followed, -3 the measurements do not
     * determine the orbit, -4 too many iterations, -5 no measurements or unknown biases, -6 the method is stuck
     * @param parameters those of the forces and the biases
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
                return 0;
            });
            double[] numbers = summary.toArray(JAVA_DOUBLE);
            return new Fit(iterations[0], result.last()[0], Arrays.copyOfRange(numbers, 1, 1 + k), rows(out, n, 12), numbers[0], Arrays.copyOfRange(numbers, 1 + k, numbers.length));
        }
    }

    /**
     * A Kalman filter over the measurements in the given order. Gives after each one position, velocity and mass, the parameters
     * of the forces and the biases, the covariance by rows, and the six values as predicted and as
     * corrected; not numbers from where the filter fails.
     * @param spread null for an extended filter, or how an unscented one spreads its orbits
     * @param covariance of the first guess: position, velocity, parameters, biases
     * @param noise what each measurement adds to it
     */
    public static double[][] filter(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, double[][] noise) {
        return run(c, set, guess, model, all, spread, covariance, noise, false).after;
    }

    /** The same as {@link #filter}, and as after it by {@code RtsSmoother}. */
    public static Smoothed smooth(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, double[][] noise) {
        return run(c, set, guess, model, all, spread, covariance, noise, true);
    }

    /**
     * @param after what {@link #filter} gives
     * @param smoothed by all measurements: position, velocity, parameters and biases, and their covariance by rows, at the start and at each measurement; zeros if the filter fails
     */
    public record Smoothed(double[][] after, double[][] smoothed) { }

    private static Smoothed run(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, double[][] noise, boolean smooth) {
        int k = model.unknown(), each = 19 + k + (6 + k) * (6 + k), smoothed = (6 + k) * (7 + k);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment wanted = write(arena, model), given = observations(arena, all), out = arena.allocate(8L * each * all.size(), 8), better = smooth ? arena.allocate(8L * smoothed * (all.size() + 1), 8) : MemorySegment.NULL;
            MemorySegment first = arena.allocateFrom(JAVA_DOUBLE, IntStream.range(0, 2).mapToObj(i -> i == 0 ? covariance : noise).flatMap(Arrays::stream).flatMapToDouble(Arrays::stream).toArray());
            MemorySegment numbers = spread == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, spread.alpha, spread.beta, spread.kappa);
            RustPropagation.run(set, List.of(guess), List.of(), (s, one, job, m, epochs, none, calls) -> {
                if ((int) FILTER.invokeExact(c.handle, s, job, wanted, given, numbers, first, out, better) == -5) throw new IllegalArgumentException("unknown measurement or bias");
                return 0;
            });
            return new Smoothed(rows(out, all.size(), each), smooth ? rows(better, all.size() + 1, smoothed) : null);
        }
    }

    private static double[][] rows(MemorySegment out, int n, int width) {
        return IntStream.range(0, n).mapToObj(i -> out.asSlice(8L * width * i, 8L * width).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
    }

    private static MemorySegment write(Arena arena, Model model) {
        MemorySegment wanted = arena.allocate(64, 8), biases = arena.allocate(16L * model.biases.length + 8, 8);
        for (int i = 0; i < model.biases.length; i++) MemorySegment.copy(model.biases[i], 0, biases, JAVA_DOUBLE, 16L * i, 2);
        wanted.set(JAVA_DOUBLE, 0, model.scale);
        wanted.set(JAVA_DOUBLE, 8, model.tolerance);
        wanted.set(JAVA_LONG, 16, model.parameters.size());
        wanted.set(ADDRESS, 24, RustPartials.write(arena, model.parameters));
        wanted.set(JAVA_LONG, 32, model.biases.length);
        wanted.set(ADDRESS, 40, biases);
        wanted.set(JAVA_LONG, 48, model.maneuvers.size());
        wanted.set(ADDRESS, 56, RustManeuvers.write(arena, List.of(model.maneuvers)));
        return wanted;
    }

    private static MemorySegment observations(Arena arena, List<Observation> all) {
        int n = all.size();
        MemorySegment items = RustMeasurements.write(arena, all.stream().map(o -> new Measurement(o.kind == null ? Kind.RANGE : o.kind, o.twoWay, o.date, o.date, PVCoordinates.ZERO,
            o.station == null ? new GeodeticPoint(0, 0, 0) : o.station, o.value[0], o.axes == null ? Rotation.IDENTITY : o.axes)).toList());
        MemorySegment observed = arena.allocate(SIZE * n, 8), given = arena.allocate(24, 8);
        for (int i = 0; i < n; i++) {
            Observation o = all.get(i);
            double[][] three = {o.value, o.sigma, o.weight};
            for (int j = 0; j < 3; j++) MemorySegment.copy(three[j], 0, observed, JAVA_DOUBLE, SIZE * i + 48 * j, three[j].length);
            int[] bias = Arrays.copyOf(o.bias, 8);
            Arrays.fill(bias, o.bias.length, 6, -1);
            bias[6] = o.kind == null ? o.value.length : 0;
            if (o.outlier != null) bias[7] = o.outlier.dynamic ? -1 - o.outlier.warmup : o.outlier.warmup;
            MemorySegment.copy(bias, 0, observed, JAVA_INT, SIZE * i + 144, 8);
            observed.set(JAVA_DOUBLE, SIZE * i + 176, o.outlier == null ? 0 : o.outlier.maxSigma);
            switch (o.correction) {
                case null -> { }
                case Troposphere t -> {
                    observed.set(JAVA_INT, SIZE * i + 184, 1);
                    observed.set(JAVA_INT, SIZE * i + 188, t.model.ordinal());
                    observed.set(JAVA_DOUBLE, SIZE * i + 192, t.micrometres);
                    MemorySegment.copy(t.weather, 0, observed, JAVA_DOUBLE, SIZE * i + 208, 4);
                }
                case Refraction r -> {
                    observed.set(JAVA_INT, SIZE * i + 184, 2);
                    observed.set(JAVA_DOUBLE, SIZE * i + 192, r.pressure);
                    observed.set(JAVA_DOUBLE, SIZE * i + 200, r.temperature);
                }
            }
        }
        given.set(JAVA_LONG, 0, n);
        given.set(ADDRESS, 8, items);
        given.set(ADDRESS, 16, observed);
        return given;
    }
}
