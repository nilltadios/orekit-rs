package org.orekit.rust;

import java.lang.foreign.FunctionDescriptor;
import java.lang.invoke.MethodHandle;
import java.util.*;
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

    /** @param parameters at most 16, with columns in this order (Orekit sorts them by name) */
    public static Result run(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<RustManeuvers.Maneuver>> maneuvers,
        List<AbsoluteDate> dates, List<Parameter> parameters) {
        double[][] tangents = new double[jobs.size()][];
        var states = RustManeuvers.run(c, set, jobs, maneuvers, dates, parameters.stream().mapToInt(Parameter::id).toArray(), tangents);
        return new Result(states, parameters.size(), tangents);
    }

    /** The same without manoeuvres. */
    public static Result run(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<AbsoluteDate> dates, List<Parameter> parameters) {
        return run(c, set, jobs, Collections.nCopies(jobs.size(), List.of()), dates, parameters);
    }
}
