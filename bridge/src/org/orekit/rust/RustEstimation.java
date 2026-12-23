package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Orbit determination: the counterpart of {@code BatchLSEstimator} with a numerical propagator in Cartesian coordinates and a {@code GaussNewtonOptimizer}. */
public final class RustEstimation {
    private static final MethodHandle FIT = Native.bind("orekit_rs_fit",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private RustEstimation() { }

    /** What was measured, as for Orekit's measurements; ranges and their rates only use the first number of each array. */
    public record Observation(Kind kind, boolean twoWay, AbsoluteDate date, GeodeticPoint station, Rotation axes, double[] value, double[] sigma, double[] weight) { }

    /**
     * How to look for the orbit.
     * @param scale position scale of the orbit factory (m)
     * @param tolerance error of the position allowed in a step, as given to {@code DormandPrince853IntegratorBuilder} (m)
     * @param threshold of {@code setParametersConvergenceThreshold}
     */
    public record Search(double scale, double tolerance, double threshold, int maxIterations) { }

    /**
     * @param iterations or why there is no result: -1 no propagation, -2 a signal cannot be followed, -3 the measurements do not
     * determine the orbit, -4 too many iterations, -5 no measurements
     * @param estimates two estimated values and two weighted residuals for each measurement
     * @param covariance of position and velocity, by rows
     */
    public record Fit(int iterations, double[] state, double[][] estimates, double rms, double[] covariance) { }

    /** @param guess gives the first orbit and its mass, and the areas for sunlight and drag */
    public static Fit run(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Search search, List<Observation> all) {
        int n = all.size();
        int[] iterations = new int[1];
        double[][] estimates = new double[n][];
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment items = RustMeasurements.write(arena, all.stream().map(o ->
                new Measurement(o.kind, o.twoWay, o.date, o.date, PVCoordinates.ZERO, o.station, o.value[0], o.axes)).toList());
            MemorySegment observed = arena.allocate(48L * n, 8), out = arena.allocate(32L * n, 8), summary = arena.allocate(37 * 8, 8);
            for (int i = 0; i < n; i++) {
                double[][] three = {all.get(i).value, all.get(i).sigma, all.get(i).weight};
                for (int k = 0; k < 3; k++) MemorySegment.copy(three[k], 0, observed, JAVA_DOUBLE, 48L * i + 16 * k, three[k].length);
            }
            MemorySegment how = arena.allocateFrom(JAVA_DOUBLE, search.scale, search.tolerance, search.threshold);
            var result = RustPropagation.run(set, List.of(guess), List.of(), (s, one, job, m, epochs, none, calls) -> {
                iterations[0] = (int) FIT.invokeExact(c.handle, s, job, how, search.maxIterations, (long) n, items, observed, out, summary);
                return 0;
            });
            for (int i = 0; i < n; i++) estimates[i] = out.asSlice(32L * i, 32).toArray(JAVA_DOUBLE);
            double[] numbers = summary.toArray(JAVA_DOUBLE);
            return new Fit(iterations[0], result.last()[0], estimates, numbers[0], Arrays.copyOfRange(numbers, 1, 37));
        }
    }
}
