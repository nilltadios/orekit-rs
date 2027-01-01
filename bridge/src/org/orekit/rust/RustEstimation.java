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
 * The orbits of several satellites can be found together, also by what they measure of each other.
 */
public final class RustEstimation {
    private static final MethodHandle FIT = Native.bind("orekit_rs_fit", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIT_MEAN = Native.bind("orekit_rs_fit_mean_orbit", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle KNOWN = Native.bind("orekit_rs_known_from_covariance", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE));
    private static final MethodHandle FORGET = Native.bind("orekit_rs_known_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle FILTER = Native.bind("orekit_rs_filter", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FILTER_MEAN = Native.bind("orekit_rs_filter_mean", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    /** Bytes of what Rust gets for each observation. */
    private static final long SIZE = 312;
    private static final GeodeticPoint NOWHERE = new GeodeticPoint(0, 0, 0);

    private RustEstimation() { }

    /**
     * What was measured, as for Orekit's measurements. Of a measurement, the state of the satellite, {@code near} and which parameters are chosen are not used; its effects are added before the bias.
     * @param station what is measured with a station, or null
     * @param link what the satellite measures of a signal from another one, or null. If its way is {@link Way#KNOWN}, the other one is on a known orbit and has the second of the states; otherwise its orbit is to be found too. If both are null, this is a position in GCRF or, with six values, position and velocity
     * @param bias which of {@link Model#others} is the bias in each value, as with the modifier {@code Bias}, or -1
     * @param found which of them is each of the 28 parameters of {@link Details}, or -1 if its value is known; null if all are
     * @param outlier when to leave the measurement out, or null for never
     * @param of number of the satellite, and of the other one whose orbit is to be found if there is one
     */
    public record Observation(AbsoluteDate date, Measurement station, Between link, double[] value, double[] sigma, double[] weight, int[] bias, int[] found, Outlier outlier, double[][] covariance, int... of) {
        public Observation { if (of.length == 0) of = new int[2]; }

        /** Of values with errors that do not go together. */
        public Observation(AbsoluteDate date, Measurement station, Between link, double[] value, double[] sigma, double[] weight, int[] bias, int[] found, Outlier outlier, int... of) { this(date, station, link, value, sigma, weight, bias, found, outlier, null, of); }

        /** Of the only satellite. */
        public Observation(AbsoluteDate date, Measurement station, Between link, double[] value, double[] sigma, double[] weight, int[] bias, int[] found, Outlier outlier) { this(date, station, link, value, sigma, weight, bias, found, outlier, 0, 0); }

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
            new double[] {link.wavelength(), link.ambiguity()}, d == null ? null : new Details(d.clocks(), List.of(), d.effects(), List.of(), List.of(), d.named()));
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
            byte[] name = frame == null ? new byte[0] : frame.name().getBytes(java.nio.charset.StandardCharsets.UTF_8);
            s.set(ADDRESS, 0, arena.allocateFrom(JAVA_BYTE, name));
            s.set(JAVA_LONG, 8, name.length);
            s.set(ADDRESS, 16, arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(coefficients).flatMapToDouble(Arrays::stream).toArray()));
            s.set(JAVA_LONG, 24, coefficients[0].length);
            return s;
        }
    }

    /**
     * The counterpart of {@code MultiplexedMeasurement}: some observations that follow one another in the list and count as one measurement, which is made at the date of the first one.
     * @param outlier when to leave them all out, or null; in Orekit, their own {@link Observation#outlier} has no effect
     */
    public record Together(int first, int count, Outlier outlier) { }

    public enum Method { GAUSS_NEWTON, LEVENBERG_MARQUARDT }

    /** What is known about the scaled unknowns before a fit with {@code GAUSS_NEWTON}: the counterpart of the evaluation in a {@code SequentialGaussNewtonOptimizer}. */
    public static final class Earlier implements AutoCloseable {
        private final MemorySegment handle;

        private Earlier(MemorySegment handle) { this.handle = handle; }

        /** As {@code withAPrioriData}; null if Orekit refuses the covariance. */
        public static Earlier of(double[][] covariance, double symmetry, double least) {
            try (Arena arena = Arena.ofConfined()) {
                var handle = (MemorySegment) KNOWN.invokeExact((long) covariance.length, arena.allocateFrom(JAVA_DOUBLE, EstimationParity.join(covariance)), symmetry, least);
                return handle.equals(MemorySegment.NULL) ? null : new Earlier(handle);
            } catch (Throwable e) { throw new IllegalStateException(e); }
        }

        @Override public void close() { try { FORGET.invokeExact(handle); } catch (Throwable e) { throw new IllegalStateException(e); } }
    }

    /**
     * How to look for the best orbits.
     * @param rms whether the threshold is that of a {@code RMSConvergenceChecker} instead of {@code setParametersConvergenceThreshold}
     * @param known or null
     */
    public record Search(Method method, boolean rms, double threshold, int iterations, int evaluations, Earlier known) {
        MemorySegment write(Arena arena, MemorySegment learned) {
            MemorySegment s = arena.allocate(40, 8);
            s.set(JAVA_INT, 0, method.ordinal());
            s.set(JAVA_INT, 4, rms ? 1 : 0);
            s.set(JAVA_DOUBLE, 8, threshold);
            s.set(JAVA_INT, 16, iterations);
            s.set(JAVA_INT, 20, evaluations);
            s.set(ADDRESS, 24, known == null ? MemorySegment.NULL : known.handle);
            s.set(ADDRESS, 32, learned);
            return s;
        }
    }

    /**
     * What to look for besides the orbit, and how to integrate.
     * @param parameters of the forces to find too, at most 64; an unscented filter refuses dates and durations of burns ({@link Parameter#timing}); starting from their values there or in the first guess. Orekit takes them in the order of their names
     * @param maneuvers with first guesses of their thrusts
     * @param others first guess and scale of each number of the observations that is to be found, maybe its least and largest value, and maybe how many times the scale the first guess is away from the number that is given, which is a reference then: biases, terms of clocks, offsets of stations, ambiguities, delays at zenith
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
     * One of several satellites whose orbits are to be found together, like a propagator builder of Orekit.
     * @param guess gives the first orbit and its mass, and the areas and coefficients for sunlight and drag
     * @param model {@link Model#others} counts for the first satellite only
     * @param names of the parameters of the forces in Orekit, for each of {@link Model#parameters}, which must be sorted by them. Those of the same name have the same value for all satellites, for which the first one gives the first guess
     * @param fixed which of the six coordinates are known
     */
    public record Satellite(RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<String> names, int... fixed) {
        int coordinates() { return 6 - fixed.length; }
    }

    private static final List<String> COORDINATES = List.of("Px", "Py", "Pz", "Vx", "Vy", "Vz");

    /** What the numbers that are found stand for, except those of the observations: the coordinates and then the parameters of the forces, in the order in which they first appear. Covariances of filters have the latter in the order of their names. */
    public static List<String> names(List<Satellite> all) {
        var coordinates = IntStream.range(0, all.size()).boxed().flatMap(k -> IntStream.range(0, 6).filter(c -> Arrays.stream(all.get(k).fixed).noneMatch(f -> f == c)).mapToObj(c -> COORDINATES.get(c) + (all.size() > 1 ? "[" + k + "]" : "")));
        return Stream.concat(coordinates, all.stream().flatMap(s -> s.names.stream()).distinct()).toList();
    }

    /**
     * @param iterations or -1 if there is no result, and -5 for unknown measurements or effects
     * @param why there is no result or no covariance, otherwise null
     * @param parameters those of the forces and numbers of the observations, as far as they were looked for
     * @param estimates six estimated values and six weighted residuals for each measurement, which are not numbers if it is left out
     * @param covariance of position, velocity and parameters, by rows
     */
    public record Fit(int iterations, double[] state, double[] parameters, double[][] estimates, double rms, double[] covariance, RustErrors.Error why) { }

    /** The same for several satellites, with the unknowns in the order of {@link #names}; {@code estimates} are for each observation. */
    public record Fits(int iterations, double[][] states, double[] parameters, double[][] estimates, double rms, double[] covariance, RustErrors.Error why) { }

    /**
     * The best orbit for all measurements.
     * @param guess gives the first orbit and its mass, and the areas and coefficients for sunlight and drag
     * @param threshold of {@code setParametersConvergenceThreshold}
     */
    public static Fit fit(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Method method, double threshold, int maxIterations, int maxEvaluations) {
        return fit(c, set, guess, model, all, new Search(method, false, threshold, maxIterations, maxEvaluations, null), null);
    }

    /** @param learned gets what is known afterwards, unless it is null or there is no orbit */
    public static Fit fit(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Search way, Earlier[] learned) {
        Fits f = fit(c, alone(set, guess, model), all, List.of(), way, learned);
        return new Fit(f.iterations, f.states[0], f.parameters, f.estimates, f.rms, f.covariance, f.why);
    }

    /** The best orbits of several satellites, some of whose measurements count as one. */
    public static Fits fit(RustContext c, List<Satellite> satellites, List<Observation> all, List<Together> together, Method method, double threshold, int maxIterations, int maxEvaluations) {
        return fit(c, satellites, all, together, new Search(method, false, threshold, maxIterations, maxEvaluations, null), null);
    }

    private static Fits fit(RustContext c, List<Satellite> satellites, List<Observation> all, List<Together> together, Search way, Earlier[] learned) {
        int n = all.size(), others = others(satellites), p = names(satellites).size() + others - coordinates(satellites), k = p + coordinates(satellites);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(96L * n, 8), summary = arena.allocate(8L * (1 + p + k * k), 8), jobs = arena.allocate((long) RustPropagation.JOB * satellites.size(), 8);
            MemorySegment known = arena.allocate(ADDRESS);
            int iterations = (int) FIT.invokeExact(c.handle, (long) satellites.size(), write(arena, satellites, jobs), observations(arena, all, together), way.write(arena, learned == null ? MemorySegment.NULL : known), out, summary);
            if (learned != null && iterations >= 0) learned[0] = new Earlier(known.get(ADDRESS, 0));
            if (iterations == -8) throw new IllegalArgumentException(RustPropagation.NO_DERIVATIVES);
            double[] numbers = summary.toArray(JAVA_DOUBLE);
            double[][] states = IntStream.range(0, satellites.size()).mapToObj(i -> jobs.asSlice((long) RustPropagation.JOB * i + 32, 56).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
            return new Fits(iterations, states, Arrays.copyOfRange(numbers, 1, 1 + p), rows(out, n, 12), numbers[0], Arrays.copyOfRange(numbers, 1 + p, numbers.length), why(c, iterations, numbers[1 + p]));
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** The error that the last call has kept if it gives this. */
    private static RustErrors.Error why(RustContext c, int code, double covariance) { return code == -1 || code >= 0 && Double.isNaN(covariance) ? RustErrors.last(c, "") : null; }

    private static int others(List<Satellite> all) { return all.getFirst().model.others.length; }
    private static int coordinates(List<Satellite> all) { return all.stream().mapToInt(Satellite::coordinates).sum(); }

    /** The names do not matter then, only their order. */
    private static List<Satellite> alone(RustPropagation.Settings set, RustPropagation.Job guess, Model model) {
        return List.of(new Satellite(set, guess, model, IntStream.range(0, model.parameters.size()).mapToObj("%02d"::formatted).toList()));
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
            int iterations = (int) FIT_MEAN.invokeExact(c.handle, set.write(arena), job, wanted, observations(arena, all, List.of()), new Search(method, false, threshold, maxIterations, maxEvaluations, null).write(arena, MemorySegment.NULL), out, summary);
            double[] numbers = summary.toArray(JAVA_DOUBLE);
            return new Fit(iterations, RustMeanElements.state(job), Arrays.copyOfRange(numbers, 1, 1 + k), rows(out, n, 12), numbers[0], Arrays.copyOfRange(numbers, 1 + k, numbers.length), why(c, iterations, numbers[1 + k]));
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
        return run(c, set, guess, model, all, spread, new Errors(covariance, noise, null), false).after;
    }

    /** The same with noise that grows with time. */
    public static double[][] filter(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, Growing noise) {
        return run(c, set, guess, model, all, spread, new Errors(covariance, null, noise), false).after;
    }

    /**
     * The counterpart of a {@code CovarianceMatrixProvider}, about the coordinates of a satellite that are looked for, its parameters by their names and the numbers of the observations.
     * @param noise what each measurement adds, unless {@code growing} is not null, which needs all six coordinates or none; then its frame is null
     */
    public record Errors(double[][] covariance, double[][] noise, Growing growing) { }

    /**
     * What a filter for several satellites finds.
     * @param code 0, or -1 if it ended with an error, {@code why}; what was not reached is not a number
     * @param after for each measurement position, velocity and mass of each satellite, the parameters of the forces and numbers of the observations in the order of {@link #names}, and the covariance by rows, where the parameters of the forces are
     *     in the order of their names
     * @param estimates for each observation, six values as predicted and as corrected
     * @param smoothed by all measurements: the coordinates and numbers that are looked for, and their covariance by rows, at the start and at each measurement; zeros if the filter fails, and null if this is not wanted
     * @param matrices for each measurement those that {@code KalmanEstimation} has, one after the other and by rows: transition, measurement, innovation covariance and gain; not numbers where Orekit has none
     */
    public record Filtered(int code, double[][] after, double[][] estimates, double[][] smoothed, double[][] matrices, RustErrors.Error why) { }

    /**
     * A Kalman filter for several satellites, over the measurements in the given order.
     * @param errors for each satellite
     * @param others null, or those of the numbers of the observations on their own; {@code errors} are not about these then
     */
    public static Filtered filter(RustContext c, List<Satellite> satellites, List<Observation> all, List<Together> together, Spread spread, List<Errors> errors, Errors others, boolean smooth) {
        int k = names(satellites).size() + others(satellites), each = 7 * satellites.size() + k - coordinates(satellites) + k * k, n = all.size() - together.stream().mapToInt(t -> t.count - 1).sum();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8L * each * n, 8), estimates = arena.allocate(96L * all.size(), 8), better = smooth ? arena.allocate(8L * k * (k + 1) * (n + 1), 8) : MemorySegment.NULL;
            int[] sizes = widths(all, together).map(w -> (k + w) * (k + w)).toArray();
            MemorySegment matrices = arena.allocate(8L * IntStream.of(sizes).sum(), 8);
            List<Errors> about = others == null ? errors : Stream.concat(errors.stream(), Stream.of(others)).toList();
            MemorySegment uncertain = uncertain(arena, about, others == null ? 0 : 1, spread);
            MemorySegment jobs = arena.allocate((long) RustPropagation.JOB * satellites.size(), 8);
            int bad = (int) FILTER.invokeExact(c.handle, (long) satellites.size(), write(arena, satellites, jobs), observations(arena, all, together), uncertain, out, estimates, matrices, better);
            if (bad == -8) throw new IllegalArgumentException(RustPropagation.NO_DERIVATIVES);
            if (bad == -5) throw new IllegalArgumentException("unknown measurement, effect or number");
            double[] told = matrices.toArray(JAVA_DOUBLE);
            double[][] apart = new double[n][];
            for (int i = 0, at = 0; i < n; at += sizes[i++]) apart[i] = Arrays.copyOfRange(told, at, at + sizes[i]);
            return new Filtered(bad, rows(out, n, each), rows(estimates, all.size(), 12), smooth ? rows(better, n + 1, k * (k + 1)) : null, apart, why(c, bad, 0));
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /**
     * What a filter over mean elements finds.
     * @param code 0, or -1 if it ended with an error, {@code why}, and -5 for unknown measurements or effects
     * @param last mean elements at the last measurement
     * @param after for each measurement the osculating elements, the correction of the mean ones and the parameters, its covariance by rows, six values as predicted and as corrected, and the matrices as {@link Filtered} has them
     * @param last mean elements and then the parameters
     */
    public record MeanFiltered(int code, AbsoluteDate date, double[] last, double[][] after, RustErrors.Error why) { }

    /**
     * The counterpart of {@code SemiAnalyticalUnscentedKalmanEstimator}, or without {@code spread} of {@code SemiAnalyticalKalmanEstimator}, with a builder that propagates mean elements. Takes the measurements in the order of time.
     * The latter fails with forces that have no derivatives.
     * @param guess its end is not used
     * @param scale the position scale of the orbit factory (m)
     * @param parameters names of the drivers of the forces that are looked for too, in Orekit's order
     * @param others numbers of the observations that are looked for too, as in {@link Model}
     * @param covariance of the mean elements, the parameters and the numbers of the observations
     * @param noise what each measurement adds to it, unless {@code growing} is not null
     */
    public static MeanFiltered filterMean(RustContext c, RustMeanElements.Settings set, RustMeanElements.Job guess, double scale, List<String> parameters, double[][] others, List<Observation> all, Spread spread, double[][] covariance, double[][] noise, Growing growing) {
        int k = parameters.size() + others.length, n = 6 + k, own = 18 + n + n * n, each = own + (n + 6) * (n + 6);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment last = arena.allocate(64, 8), values = arena.allocate(8L * n, 8), out = arena.allocate(8L * each * all.size(), 8), numbers = spread == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, spread.alpha, spread.beta, spread.kappa);
            MemorySegment first = arena.allocateFrom(JAVA_DOUBLE, java.util.stream.Stream.of(covariance, noise).flatMap(Arrays::stream).flatMapToDouble(Arrays::stream).toArray());
            MemorySegment wanted = write(arena, new Model(List.of(), List.of(), others, scale, 0));
            wanted.set(JAVA_LONG, 16, parameters.size());
            wanted.set(ADDRESS, 24, RustMeanElements.parameters(arena, parameters));
            MemorySegment grows = growing == null ? MemorySegment.NULL : growing.write(arena);
            int code = (int) FILTER_MEAN.invokeExact(c.handle, set.write(arena), RustMeanElements.writeJobs(arena, List.of(guess)), wanted,
                observations(arena, all, List.of()), numbers, first, grows, last, values, out);
            return new MeanFiltered(code, code == 0 ? new AbsoluteDate(new TimeOffset(last.get(JAVA_LONG, 0), last.get(JAVA_LONG, 8))) : null, EstimationParity.join(last.asSlice(16, 48).toArray(JAVA_DOUBLE), values.asSlice(0, 8L * k).toArray(JAVA_DOUBLE)), rows(out, all.size(), each), why(c, code, 0));
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** The same as {@link #filter}, and as after it by {@code RtsSmoother}. */
    public static Smoothed smooth(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, double[][] noise) {
        return run(c, set, guess, model, all, spread, new Errors(covariance, noise, null), true);
    }

    /** The same with noise that grows with time. */
    public static Smoothed smooth(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, double[][] covariance, Growing noise) {
        return run(c, set, guess, model, all, spread, new Errors(covariance, null, noise), true);
    }

    /**
     * @param after what {@link #filter} gives
     * @param smoothed by all measurements: position, velocity, parameters and numbers of the observations, and their covariance by rows, at the start and at each measurement; zeros if the filter fails
     * @param matrices as in {@link Filtered}
     * @param why the filter failed, otherwise null
     */
    public record Smoothed(double[][] after, double[][] smoothed, double[][] matrices, RustErrors.Error why) { }

    /** How many numbers each measurement has. */
    private static IntStream widths(List<Observation> all, List<Together> together) {
        var begins = together.stream().collect(java.util.stream.Collectors.toMap(Together::first, Together::count));
        var widths = IntStream.builder();
        for (int i = 0; i < all.size();) {
            int end = i + begins.getOrDefault(i, 1), width = 0;
            while (i < end) width += all.get(i++).value.length;
            widths.add(width);
        }
        return widths.build();
    }

    private static Smoothed run(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Model model, List<Observation> all, Spread spread, Errors errors, boolean smooth) {
        Filtered f = filter(c, alone(set, guess, model), all, List.of(), spread, List.of(errors), null, smooth);
        return new Smoothed(IntStream.range(0, all.size()).mapToObj(i -> Stream.of(f.after[i], f.estimates[i]).flatMapToDouble(Arrays::stream).toArray()).toArray(double[][]::new), f.smoothed, f.matrices, f.why);
    }

    /** @param jobs room for the job of each, where the results of a fit appear */
    private static MemorySegment write(Arena arena, List<Satellite> all, MemorySegment jobs) {
        MemorySegment out = arena.allocate(40L * all.size(), 8);
        List<String> names = all.stream().flatMap(s -> s.names.stream()).distinct().sorted().toList();
        Map<RustPropagation.Settings, MemorySegment> settings = new IdentityHashMap<>();
        for (int i = 0; i < all.size(); i++) {
            Satellite s = all.get(i);
            if (!s.set.forces().isEmpty() && s.set.forces().size() != 1) throw new IllegalArgumentException("one list of forces per satellite");
            if (!s.names.equals(s.names.stream().sorted().toList()) || s.names.size() != s.model.parameters.size()) throw new IllegalArgumentException("one name for each parameter, sorted");
            MemorySegment job = jobs.asSlice((long) RustPropagation.JOB * i, RustPropagation.JOB), o = out.asSlice(40L * i, 40);
            RustPropagation.write(arena, s.guess, job);
            o.set(ADDRESS, 0, settings.computeIfAbsent(s.set, x -> RustPropagation.write(arena, x)));
            o.set(ADDRESS, 8, job);
            o.set(ADDRESS, 16, write(arena, s.model));
            o.set(ADDRESS, 24, arena.allocateFrom(JAVA_INT, s.names.stream().mapToInt(names::indexOf).toArray()));
            o.set(JAVA_LONG, 32, Arrays.stream(s.fixed).mapToLong(f -> 1L << f).sum());
        }
        return out;
    }

    private static double[][] rows(MemorySegment out, int n, int width) {
        return IntStream.range(0, n).mapToObj(i -> out.asSlice(8L * width * i, 8L * width).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
    }

    /** Numbers of the observations that are looked for, see {@link Model}. */
    static MemorySegment others(Arena arena, double[][] all) {
        MemorySegment others = arena.allocate(40L * all.length + 8, 8);
        for (int i = 0; i < all.length; i++) {
            double[] x = all[i], row = {x[0], x[1], x.length > 2 ? x[2] : Double.NEGATIVE_INFINITY, x.length > 2 ? x[3] : Double.POSITIVE_INFINITY, x.length > 4 ? x[4] : 0};
            MemorySegment.copy(row, 0, others, JAVA_DOUBLE, 40L * i, 5);
        }
        return others;
    }

    /** How large the errors of one satellite are. */
    static MemorySegment uncertain(Arena arena, Errors e, Spread spread) { return uncertain(arena, List.of(e), 0, spread); }

    private static MemorySegment uncertain(Arena arena, List<Errors> about, int separate, Spread spread) {
        MemorySegment uncertain = arena.allocate(32, 8), growing = arena.allocate(32L * about.size(), 8);
        for (int i = 0; i < about.size(); i++) if (about.get(i).growing != null) MemorySegment.copy(about.get(i).growing.write(arena), 0, growing, 32L * i, 32);
        uncertain.set(ADDRESS, 0, arena.allocateFrom(JAVA_DOUBLE, about.stream().flatMap(e -> Stream.of(e.covariance, e.noise == null ? e.covariance : e.noise)).flatMap(Arrays::stream).flatMapToDouble(Arrays::stream).toArray()));
        uncertain.set(ADDRESS, 8, growing);
        uncertain.set(JAVA_LONG, 16, separate);
        uncertain.set(ADDRESS, 24, spread == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, spread.alpha, spread.beta, spread.kappa));
        return uncertain;
    }

    private static MemorySegment write(Arena arena, Model model) {
        MemorySegment wanted = arena.allocate(64, 8), others = others(arena, model.others);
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

    private static int after(Outlier o) { return o == null ? 0 : o.dynamic ? -1 - o.warmup : o.warmup; }

    static MemorySegment observations(Arena arena, List<Observation> all, List<Together> together) {
        int n = all.size();
        List<Measurement> measurements = all.stream().map(Observation::measurement).toList();
        MemorySegment observed = arena.allocate(SIZE * n, 8), given = arena.allocate(24 + RustMeasurements.EFFECTS_SIZE + 16, 8), groups = arena.allocate(32L * together.size() + 8, 8);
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
            item.set(JAVA_INT, 168, o.station != null ? 0 : o.link != null ? o.link.way() == Way.KNOWN ? 1 : 2 : o.value.length);
            item.set(JAVA_INT, 172, after(o.outlier));
            item.set(JAVA_DOUBLE, 176, o.outlier == null ? 0 : o.outlier.maxSigma);
            MemorySegment covariance = o.covariance == null ? MemorySegment.NULL : arena.allocate(288, 8);
            if (o.covariance != null) for (int j = 0; j < o.covariance.length; j++) MemorySegment.copy(o.covariance[j], 0, covariance, JAVA_DOUBLE, 48 * j, o.covariance.length);
            item.set(ADDRESS, 304, covariance);
            for (int j = 0; j < 2; j++) item.set(JAVA_INT, 296 + 4 * j, o.of[Math.min(j, o.of.length - 1)]);
        }
        for (int i = 0; i < together.size(); i++) {
            Together t = together.get(i);
            groups.set(JAVA_LONG, 32L * i, t.first);
            groups.set(JAVA_LONG, 32L * i + 8, t.count);
            groups.set(JAVA_DOUBLE, 32L * i + 16, t.outlier == null ? 0 : t.outlier.maxSigma);
            groups.set(JAVA_LONG, 32L * i + 24, after(t.outlier));
        }
        given.set(JAVA_LONG, 0, n);
        given.set(JAVA_LONG, 24 + RustMeasurements.EFFECTS_SIZE, together.size());
        given.set(ADDRESS, 32 + RustMeasurements.EFFECTS_SIZE, groups);
        given.set(ADDRESS, 8, RustMeasurements.write(arena, measurements));
        given.set(ADDRESS, 16, observed);
        MemorySegment.copy(RustMeasurements.effects(arena, measurements.stream().map(Measurement::details).toList()), 0, given, 24, RustMeasurements.EFFECTS_SIZE);
        return given;
    }
}
