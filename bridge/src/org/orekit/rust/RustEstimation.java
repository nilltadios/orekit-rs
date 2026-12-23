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
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private RustEstimation() { }

    /**
     * What was measured, as for Orekit's measurements; ranges and their rates only use the first number of each array.
     * @param bias number of the bias in each value, as with the modifier {@code Bias}, or -1
     */
    public record Observation(Kind kind, boolean twoWay, AbsoluteDate date, GeodeticPoint station, Rotation axes, double[] value, double[] sigma, double[] weight, int[] bias) { }

    /**
     * How to look for the orbit.
     * @param drag whether to find the drag coefficient too, starting from that of the first guess
     * @param reflection the same for the reflection coefficient
     * @param biases first guess and scale of each bias
     * @param scale position scale of the orbit factory (m)
     * @param tolerance error of the position allowed in a step, as given to {@code DormandPrince853IntegratorBuilder} (m)
     * @param threshold of {@code setParametersConvergenceThreshold}
     */
    public record Search(boolean drag, boolean reflection, double[][] biases, double scale, double tolerance, double threshold, int maxIterations) { }

    /**
     * @param iterations or why there is no result: -1 no propagation, -2 a signal cannot be followed, -3 the measurements do not
     * determine the orbit, -4 too many iterations, -5 no measurements or unknown biases
     * @param parameters drag coefficient, reflection coefficient and biases, as far as they were looked for
     * @param estimates two estimated values and two weighted residuals for each measurement
     * @param covariance of position, velocity and parameters, by rows
     */
    public record Fit(int iterations, double[] state, double[] parameters, double[][] estimates, double rms, double[] covariance) { }

    /** @param guess gives the first orbit and its mass, and the areas for sunlight and drag */
    public static Fit run(RustContext c, RustPropagation.Settings set, RustPropagation.Job guess, Search search, List<Observation> all) {
        int n = all.size(), k = (search.drag ? 1 : 0) + (search.reflection ? 1 : 0) + search.biases.length;
        int[] iterations = new int[1];
        double[][] estimates = new double[n][];
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment items = RustMeasurements.write(arena, all.stream().map(o ->
                new Measurement(o.kind, o.twoWay, o.date, o.date, PVCoordinates.ZERO, o.station, o.value[0], o.axes)).toList());
            MemorySegment observed = arena.allocate(56L * n, 8), out = arena.allocate(32L * n, 8), summary = arena.allocate(8L * (1 + k + (6 + k) * (6 + k)), 8);
            for (int i = 0; i < n; i++) {
                double[][] three = {all.get(i).value, all.get(i).sigma, all.get(i).weight};
                for (int j = 0; j < 3; j++) MemorySegment.copy(three[j], 0, observed, JAVA_DOUBLE, 56L * i + 16 * j, three[j].length);
                MemorySegment.copy(all.get(i).bias, 0, observed, JAVA_INT, 56L * i + 48, 2);
            }
            MemorySegment wanted = arena.allocate(40, 8), biases = arena.allocate(16L * search.biases.length + 8, 8);
            MemorySegment.copy(new double[] {search.scale, search.tolerance, search.threshold}, 0, wanted, JAVA_DOUBLE, 0, 3);
            MemorySegment.copy(new int[] {search.maxIterations, search.drag ? 1 : 0, search.reflection ? 1 : 0, search.biases.length}, 0, wanted, JAVA_INT, 24, 4);
            for (int i = 0; i < search.biases.length; i++) MemorySegment.copy(search.biases[i], 0, biases, JAVA_DOUBLE, 16L * i, 2);
            var result = RustPropagation.run(set, List.of(guess), List.of(), (s, one, job, m, epochs, none, calls) -> {
                iterations[0] = (int) FIT.invokeExact(c.handle, s, job, wanted, biases, (long) n, items, observed, out, summary);
                return 0;
            });
            for (int i = 0; i < n; i++) estimates[i] = out.asSlice(32L * i, 32).toArray(JAVA_DOUBLE);
            double[] numbers = summary.toArray(JAVA_DOUBLE);
            return new Fit(iterations[0], result.last()[0], Arrays.copyOfRange(numbers, 1, 1 + k), estimates, numbers[0], Arrays.copyOfRange(numbers, 1 + k, numbers.length));
        }
    }
}
