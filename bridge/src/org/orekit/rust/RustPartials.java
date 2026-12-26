package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.linear.*;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/**
 * Propagation with the state transition matrix and derivatives with respect to parameters of the forces: the counterpart of
 * {@code NumericalPropagator.setupMatricesComputation} and its harvester.
 */
public final class RustPartials {
    static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate_partials", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    private static final MethodHandle PROPAGATE_FROM = Native.bind("orekit_rs_propagate_from_partials", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS));

    private RustPartials() { }

    /** A parameter, by its number in src/ffi/partials.rs. */
    public record Parameter(int id) {
        /** Of all forces that have it: Newtonian attraction, gravity field, tides and relativity. Their values must agree. */
        public static final Parameter CENTRAL_ATTRACTION = new Parameter(0);
        public static final Parameter DRAG_COEFFICIENT = new Parameter(1), REFLECTION_COEFFICIENT = new Parameter(2);
        /**
         * Date of the start, on which the attraction of other bodies depends since they move. With it, all derivatives are those of
         * {@code EpochDerivativesEquations} with {@code ThirdBodyAttractionEpoch} for each body: of the Cartesian state whatever the variables, and without
         * the jumps at the edges of the Earth's shadow.
         */
        public static final Parameter EPOCH = new Parameter(-1);
        /** Thrust of burn number {@code i} of each satellite, for a constant rate of change of the mass, as in Orekit. */
        public static Parameter thrust(int i) { return new Parameter(3 + i); }
        /** Factors of drag and of light on panels, and the coefficient of absorption; as above, those of all forces that have it. */
        public static final Parameter DRAG_FACTOR = new Parameter(-2), LIGHT_FACTOR = new Parameter(-3), ABSORPTION = new Parameter(-4);
        /** Attraction coefficient of another body, in all forces that have it. */
        public static Parameter attraction(RustEphemeris.Body body) { return new Parameter(-10 - body.ordinal()); }
        /** Parameter {@code k} that only the less common force {@code i} of each satellite has: its place among {@code getParametersDrivers} of Orekit, where the shared ones above count too but keep their
         * numbers. If several forces of drag or empirical accelerations have a parameter of the same name, it is that of the first one; {@link RustForces#describe} gives the numbers. */
        public static Parameter of(int i, int k) { return new Parameter(1 << 30 | i << 16 | k); }
        /** The flow of propellant of a burn. */
        public static Parameter flow(int i) { return new Parameter((1 << 29) + i); }
        /** The start, stop, middle or duration of burn number {@code i} of each satellite: the drivers of its {@code DateBasedManeuverTriggers}. Only for {@link #runFrom}. */
        public static Parameter timing(int i, RustEvents.Limit limit) { return new Parameter((-1 << 30) + 4 * i + limit.ordinal()); }
        /** The same for the less common force {@code i} of each satellite, an engine that burns while a date is between two others. */
        public static Parameter timingOf(int i, RustEvents.Limit limit) { return new Parameter((-1 << 29) + 4 * i + limit.ordinal()); }
    }

    /**
     * @param states what {@link RustPropagation#run} gives; the derivatives do not change it
     * @param tangents for each satellite, derivatives at its end and then at each date: 36 values by rows for those with
     *        respect to the starting state, and 6 for each parameter
     */
    public record Result(RustPropagation.Result states, int parameters, double[][] tangents) {
        private int at(int k) { return k * (36 + 6 * parameters); }
        /** State transition matrix of satellite {@code i} from its start to its end ({@code k = 0}) or to date {@code k - 1}. */
        public RealMatrix transition(int i, int k) {
            double[][] m = new double[6][];
            for (int j = 0; j < 6; j++) m[j] = Arrays.copyOfRange(tangents[i], at(k) + 6 * j, at(k) + 6 * j + 6);
            return new Array2DRowRealMatrix(m, false);
        }
        /** Derivatives of that state with respect to the parameters, one column for each; null if there are none. */
        public RealMatrix jacobian(int i, int k) {
            if (parameters == 0) return null;
            double[][] m = new double[6][parameters];
            for (int p = 0; p < parameters; p++) for (int j = 0; j < 6; j++) m[j][p] = tangents[i][at(k) + 36 + 6 * p + j];
            return new Array2DRowRealMatrix(m, false);
        }
    }

    /** @param parameters at most 64, with columns in this order (Orekit sorts them by name) */
    public static Result run(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<RustManeuvers.Maneuver>> maneuvers,
        List<AbsoluteDate> dates, List<Parameter> parameters) {
        double[][] tangents = new double[jobs.size()][];
        var states = RustManeuvers.run(c, set, jobs, maneuvers, dates, parameters.stream().mapToInt(Parameter::id).toArray(), tangents);
        return new Result(states, parameters.size(), tangents);
    }

    /**
     * Derivatives at the start: for each satellite a matrix by rows and one column for each parameter, all with a row for the mass if that is wanted. Without matrices they are the
     * identity, and without columns zeros, as in {@code setupMatricesComputation}.
     */
    public record Start(boolean mass, double[][] matrices, double[][] columns) {
        public int dimension() { return mass ? 7 : 6; }
    }

    /**
     * The same from any derivatives at the start, with those by the mass if wanted, and by the dates of burns.
     * @param parameters at most 64, not the date of the start
     * @return with derivatives in the order of the matrices and columns at the start, for each satellite at its end and then at each date
     */
    public static Later runFrom(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<RustManeuvers.Maneuver>> maneuvers,
        List<AbsoluteDate> dates, List<Parameter> parameters, Start start) {
        if (maneuvers.size() != jobs.size()) throw new IllegalArgumentException("one list of manoeuvres per job");
        int d = start.dimension(), size = d * (d + parameters.size());
        long each = 8L * (dates.size() + 1) * size;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment burns = RustManeuvers.write(arena, maneuvers), wanted = write(arena, parameters), tangent = arena.allocate(each * jobs.size(), 8);
            MemorySegment matrices = write(arena, start.matrices, jobs.size(), d * d), columns = write(arena, start.columns, jobs.size(), d * parameters.size());
            var states = RustPropagation.run(set, jobs, dates, (s, n, all, m, epochs, out, calls) -> (long) PROPAGATE_FROM.invokeExact(c.handle, s, n, all, m, epochs, out, calls,
                burns.byteSize() / RustManeuvers.SIZE, burns, (long) parameters.size(), wanted, start.mass ? 1 : 0, matrices, columns, tangent));
            double[][][] tangents = new double[jobs.size()][dates.size() + 1][];
            for (int i = 0; i < tangents.length; i++) for (int k = 0; k <= dates.size(); k++) tangents[i][k] = tangent.asSlice(each * i + 8L * size * k, 8L * size).toArray(JAVA_DOUBLE);
            return new Later(states, d, tangents);
        }
    }

    /** @param tangents for each satellite and date, the first of which is its end, a matrix of {@code dimension} rows and then a column for each parameter */
    public record Later(RustPropagation.Result states, int dimension, double[][][] tangents) {
        /** State transition matrix as in {@link Result}. */
        public RealMatrix transition(int i, int k) {
            double[][] m = new double[dimension][];
            for (int j = 0; j < dimension; j++) m[j] = Arrays.copyOfRange(tangents[i][k], dimension * j, dimension * (j + 1));
            return new Array2DRowRealMatrix(m, false);
        }
        /** Derivatives by parameter number {@code p}. */
        public double[] column(int i, int k, int p) { return Arrays.copyOfRange(tangents[i][k], dimension * (dimension + p), dimension * (dimension + p + 1)); }
    }

    private static MemorySegment write(Arena arena, double[][] all, int n, int size) {
        if (all == null) return MemorySegment.NULL;
        if (all.length != n) throw new IllegalArgumentException("one matrix and as many columns as parameters per job");
        MemorySegment s = arena.allocate(8L * n * size + 8, 8);
        for (int i = 0; i < n; i++) {
            if (all[i].length != size) throw new IllegalArgumentException("wrong size of derivatives at the start");
            MemorySegment.copy(all[i], 0, s, JAVA_DOUBLE, 8L * i * size, size);
        }
        return s;
    }

    static MemorySegment write(Arena arena, List<Parameter> parameters) {
        return arena.allocateFrom(ValueLayout.JAVA_INT, IntStream.concat(parameters.stream().mapToInt(Parameter::id), IntStream.of(0)).toArray());
    }

    /** The same without manoeuvres. */
    public static Result run(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<AbsoluteDate> dates, List<Parameter> parameters) {
        return run(c, set, jobs, Collections.nCopies(jobs.size(), List.of()), dates, parameters);
    }
}
