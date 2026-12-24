package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Fits an orbit model to states that another one gives: the counterpart of {@code FiniteDifferencePropagatorConverter}, {@code JacobianPropagatorConverter} and {@code LeastSquaresConverter}. */
public final class RustConversion {
    private static final FunctionDescriptor MODEL = FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS);
    private static final MethodHandle ANALYTICAL = Native.bind("orekit_rs_fit_analytical", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MEAN = Native.bind("orekit_rs_fit_mean", MODEL);
    private static final MethodHandle NUMERICAL = Native.bind("orekit_rs_fit_numerical",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle TLES = Native.bind("orekit_rs_fit_tle",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle OSCULATING = Native.bind("orekit_rs_osculating_with_derivatives", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle LEAST_SQUARES = Native.bind("orekit_rs_mean_by_least_squares",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_INT, ADDRESS));
    private static final long PLACE = 72;

    private RustConversion() { }

    /** Where the satellite is to be, in the frame of the model, and the attraction that Orekit's orbit has there, on which the weight of the velocity depends. */
    public record Place(AbsoluteDate date, PVCoordinates state, double mu) { }

    /** Orekit's analytical models. */
    public enum Model { KEPLERIAN, BROUWER_LYDDANE, ECKSTEIN_HECHLER }

    /** When to stop, and whether to leave the velocities out. */
    public record Request(double threshold, int iterations, boolean onlyPositions) { }

    /**
     * What to look for.
     * @param orbit the first guess
     * @param scale small change of the position (m), as for Orekit's orbit factories
     * @param m2 first guess of the drag coefficient of Brouwer-Lyddane
     * @param freeM2 whether to look for it too
     * @param freeMu whether to look for the attraction too, only with analytical models
     * @param tolerance error of the position allowed in a step of an integrator (m)
     */
    public record Guess(AbsoluteDate start, Row orbit, double mass, double scale, double m2, boolean freeM2, boolean freeMu, double tolerance) { }

    /** Elements, then the other parameters that were looked for, or null if there is no fit; root mean square of the residuals with their weights. */
    public record Fit(double[] values, double rms, int evaluations) { }

    /** @param field reference radius, attraction and coefficients without normalization of degree 2 to 6; null for two-body motion */
    public static Fit analytical(Model model, double[] field, Guess guess, List<Place> places, Request request) {
        return fit(guess, places, request, (arena, wanted, all, out) -> {
            MemorySegment f = field == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, field);
            return (int) ANALYTICAL.invokeExact(model.ordinal(), f, wanted, (long) places.size(), all, out);
        });
    }

    /** Mean elements with the mean longitude argument. Of the job only areas and coefficients count, of the settings the kinds say what the guess and the places are. */
    public static Fit mean(RustContext c, RustMeanElements.Settings set, RustMeanElements.Job job, Guess guess, List<Place> places, Request request) {
        return fit(guess, places, request, (arena, wanted, all, out) ->
            (int) MEAN.invokeExact(c.handle, set.write(arena), RustMeanElements.writeJobs(arena, List.of(job)), wanted, (long) places.size(), all, out));
    }

    /** @param integrated whether to integrate derivatives too, for Cartesian coordinates only, as {@code JacobianPropagatorConverter} */
    public static Fit numerical(RustContext c, RustPropagation.Settings set, RustPropagation.Job job, boolean integrated, Guess guess, List<Place> places, Request request) {
        return fit(guess, places, request, (arena, wanted, all, out) -> {
            int[] status = new int[1];
            RustPropagation.run(set, List.of(job), List.of(), (s, n, jobs, m, epochs, none, calls) -> {
                status[0] = (int) NUMERICAL.invokeExact(c.handle, s, jobs, integrated ? 1 : 0, wanted, (long) places.size(), all, out);
                return 0;
            });
            return status[0];
        });
    }

    /** Mean motion, e, i, argument of perigee, node and mean anomaly for the date of the first guess, then the drag term if it is free. The places are in TEME. */
    public static Fit tle(RustContext c, TLE guess, boolean freeBStar, List<Place> places, Request r) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment lines = arena.allocateFrom(JAVA_BYTE, (guess.getLine1() + guess.getLine2()).getBytes(StandardCharsets.US_ASCII)), out = arena.allocate(80, 8);
            if (lines.byteSize() != 138) throw new IllegalArgumentException("these elements do not have two 69-character lines");
            int status = (int) TLES.invokeExact(c.handle, lines, freeBStar ? 1 : 0, r.threshold, r.iterations, r.onlyPositions ? 1 : 0, (long) places.size(), write(arena, places), out);
            return read(status, out, freeBStar ? 7 : 6);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** A mean orbit, the root mean square of the residuals with their weights, and the iterations. */
    public record Mean(PVCoordinates state, double rms, int iterations) { }

    /** Mean elements by least squares with Brouwer-Lyddane or Eckstein-Hechler, or null; {@code field} as for {@link #analytical}. */
    public static Mean mean(RustContext c, Model theory, double[] field, Place osculating, double threshold, int iterations) { return mean(c, theory.ordinal(), field, null, null, osculating, threshold, iterations); }

    /** The same with SGP4 or SDP4, for a place in TEME. Orekit's template changes nothing. */
    public static Mean mean(RustContext c, Place osculating, double threshold, int iterations) { return mean(c, 0, new double[7], null, null, osculating, threshold, iterations); }

    /** The same with DSST, for the place that belongs to the equinoctial elements of the orbit. Of the job only the mass, the areas and the coefficients count, of the settings the forces. */
    public static Mean mean(RustContext c, RustMeanElements.Settings set, RustMeanElements.Job job, Place osculating, double threshold, int iterations) { return mean(c, 3, new double[7], set, job, osculating, threshold, iterations); }

    private static Mean mean(RustContext c, int theory, double[] numbers, RustMeanElements.Settings set, RustMeanElements.Job job, Place osculating, double threshold, int iterations) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(64, 8), forces = set == null ? MemorySegment.NULL : set.write(arena), satellite = job == null ? MemorySegment.NULL : RustMeanElements.writeJobs(arena, List.of(job));
            int status = (int) LEAST_SQUARES.invokeExact(c.handle, theory, arena.allocateFrom(JAVA_DOUBLE, numbers), forces, satellite, write(arena, List.of(osculating)), threshold, iterations, out);
            double[] x = out.toArray(JAVA_DOUBLE);
            return status != 0 ? null : new Mean(new PVCoordinates(new Vector3D(x[0], x[1], x[2]), new Vector3D(x[3], x[4], x[5])), x[6], (int) x[7]);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Osculating position and velocity of a mean orbit, each number with its derivatives with respect to the mean position and velocity after it, by SGP4 if {@code set} is null and else by DSST. */
    static double[] osculating(RustContext c, RustMeanElements.Settings set, RustMeanElements.Job job, Place mean) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8 * 42, 8), forces = set == null ? MemorySegment.NULL : set.write(arena), satellite = job == null ? MemorySegment.NULL : RustMeanElements.writeJobs(arena, List.of(job));
            if ((int) OSCULATING.invokeExact(c.handle, set == null ? 0 : 3, arena.allocate(56, 8), forces, satellite, write(arena, List.of(mean)), out) != 0) throw new IllegalStateException();
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private interface Call { int run(Arena arena, MemorySegment wanted, MemorySegment places, MemorySegment out) throws Throwable; }

    private static Fit fit(Guess g, List<Place> places, Request r, Call call) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment w = arena.allocate(264, 8), out = arena.allocate(80, 8);
            MemorySegment.copy(RustTles.epochs(arena, List.of(g.start)), 0, w, 0, 16);
            MemorySegment.copy(RustInterpolation.write(arena, List.of(g.orbit)), 0, w, 16, RustInterpolation.ROW);
            MemorySegment.copy(new double[] {g.mass, g.scale, g.m2, g.tolerance, r.threshold}, 0, w, JAVA_DOUBLE, 208, 5);
            MemorySegment.copy(new int[] {r.iterations, r.onlyPositions ? 1 : 0, g.freeM2 ? 1 : 0, g.freeMu ? 1 : 0}, 0, w, JAVA_INT, 248, 4);
            return read(call.run(arena, w, write(arena, places), out), out, 6 + (g.freeM2 ? 1 : 0) + (g.freeMu ? 1 : 0));
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static Fit read(int status, MemorySegment out, int size) {
        if (status < 0) throw new IllegalArgumentException("wrong field, forces or lines");
        return status > 0 ? null : new Fit(out.asSlice(0, 8L * size).toArray(JAVA_DOUBLE), out.get(JAVA_DOUBLE, 64), (int) out.get(JAVA_DOUBLE, 72));
    }

    private static MemorySegment write(Arena arena, List<Place> places) {
        MemorySegment all = arena.allocate(PLACE * places.size(), 8);
        MemorySegment dates = RustTles.epochs(arena, places.stream().map(Place::date).toList());
        for (int i = 0; i < places.size(); i++) {
            Place p = places.get(i);
            MemorySegment.copy(dates, 16L * i, all, PLACE * i, 16);
            MemorySegment.copy(p.state.getPosition().toArray(), 0, all, JAVA_DOUBLE, PLACE * i + 16, 3);
            MemorySegment.copy(p.state.getVelocity().toArray(), 0, all, JAVA_DOUBLE, PLACE * i + 40, 3);
            all.set(JAVA_DOUBLE, PLACE * i + 64, p.mu);
        }
        return all;
    }
}
