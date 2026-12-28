package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Fits an orbit model to states that another one gives: the counterpart of {@code FiniteDifferencePropagatorConverter}, {@code JacobianPropagatorConverter} and {@code LeastSquaresConverter}. */
public final class RustConversion {
    private static final MethodHandle ANALYTICAL = Native.bind("orekit_rs_fit_analytical", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MEAN = Native.bind("orekit_rs_fit_mean", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle NUMERICAL = Native.bind("orekit_rs_fit_numerical",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle PLACES_FROM = Native.bind("orekit_rs_fit_places_from", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS));
    private static final MethodHandle SAMPLE_DATES = Native.bind("orekit_rs_fit_sample_dates", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS));
    private static final MethodHandle TLES = Native.bind("orekit_rs_fit_tle",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle OSCULATING = Native.bind("orekit_rs_osculating_with_derivatives", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle LEAST_SQUARES = Native.bind("orekit_rs_mean_by_least_squares",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_INT, ADDRESS));
    private static final long PLACE = 72;
    /** Numbers for a result: more than all parameters can have. */
    private static final long ROOM = 1 << 15;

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
     * @param fixed which elements are not looked for, by their numbers
     * @param free names of the other parameters to look for
     * @param tolerance error of the position allowed in a step of an integrator (m)
     */
    public record Guess(AbsoluteDate start, Row orbit, double mass, double scale, double m2, Set<Integer> fixed, List<String> free, double tolerance) { }

    /** Why there is no fit. */
    public enum Failure { NONE, NO_ORBIT, TOO_MANY_ITERATIONS, SEARCH, NO_SUCH_NAME, NOT_CARTESIAN, UNREACHED, INCONSISTENT }

    /**
     * @param names for {@link Failure#NO_SUCH_NAME}, this one and those that the model has; for {@link Failure#INCONSISTENT} the first one that does not go with those before
     * @param values elements, then the other parameters that were looked for in the order of their names; null if there is no fit
     * @param rms root mean square of the residuals with their weights
     * @param parameters all parameters besides the elements, as {@link RustForces.Known#driver}
     */
    public record Fit(Failure failure, List<String> names, double[] values, double rms, int evaluations, List<long[]> parameters) { }

    /** @param field reference radius, attraction and coefficients without normalization of degree 2 to 6; null for two-body motion */
    public static Fit analytical(RustContext c, Model model, double[] field, Guess guess, List<Place> places, Request request) { return analytical(c, model, field, null, List.of(), guess, places, request); }

    /** The same with impulses, each a detector and what it does to the state; the scene says how the satellite is turned. */
    public static Fit analytical(RustContext c, Model model, double[] field, RustEvents.Scene scene, List<RustFlights.Watch> impulses, Guess guess, List<Place> places, Request request) {
        return fit(guess, places, request, (arena, wanted, all, out) -> {
            MemorySegment f = field == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, field);
            MemorySegment watcher = scene == null ? MemorySegment.NULL : RustEvents.watcher(arena, scene, RustEvents.code(impulses));
            return (long) ANALYTICAL.invokeExact(c.handle, model.ordinal(), f, watcher, wanted, (long) places.size(), all, out);
        });
    }

    /** Mean elements. Of the job only areas and coefficients count, of the settings the kinds say what the guess and the places are. */
    public static Fit mean(RustContext c, RustMeanElements.Settings set, RustMeanElements.Job job, Guess guess, List<Place> places, Request request) {
        return fit(guess, places, request, (arena, wanted, all, out) ->
            (long) MEAN.invokeExact(c.handle, set.write(arena), RustMeanElements.writeJobs(arena, List.of(job)), wanted, (long) places.size(), all, out));
    }

    /** @param integrated whether to integrate derivatives too, for Cartesian coordinates only, as {@code JacobianPropagatorConverter} */
    public static Fit numerical(RustContext c, RustPropagation.Settings set, RustPropagation.Job job, List<RustManeuvers.Maneuver> maneuvers, boolean integrated, Guess guess, List<Place> places, Request request) {
        return numerical(c, set, job, maneuvers, null, List.of(), integrated, guess, places, request);
    }

    /** The same with detectors that set off impulses, see {@link RustManeuvers.Maneuver#atEvents}; the scene may be null if there are none. */
    public static Fit numerical(RustContext c, RustPropagation.Settings set, RustPropagation.Job job, List<RustManeuvers.Maneuver> maneuvers, RustEvents.Scene scene, List<RustEvents.Detector> detectors, boolean integrated,
        Guess guess, List<Place> places, Request request) {
        return fit(guess, places, request, (arena, wanted, all, out) -> {
            long[] size = new long[1];
            MemorySegment plan = RustManeuvers.write(arena, List.of(maneuvers)), watcher = detectors.isEmpty() ? MemorySegment.NULL : RustEvents.watcher(arena, scene, detectors);
            RustPropagation.run(set, List.of(job), List.of(), (s, n, jobs, m, epochs, none, calls) -> {
                size[0] = (long) NUMERICAL.invokeExact(c.handle, s, jobs, (long) maneuvers.size(), plan, watcher, integrated ? 1 : 0, wanted, (long) places.size(), all, out);
                return 0;
            });
            return size[0];
        });
    }

    /** Places in one frame of a tree as places in another, that of the orbit to be found. */
    public static List<Place> from(RustFrameTree tree, int own, int other, List<Place> places) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = write(arena, places);
            PLACES_FROM.invokeExact(tree.handle, own, other, (long) places.size(), all);
            return IntStream.range(0, places.size()).mapToObj(i -> {
                double[] x = all.asSlice(72L * i + 16, 48).toArray(JAVA_DOUBLE);
                return new Place(places.get(i).date(), new PVCoordinates(new Vector3D(x[0], x[1], x[2]), new Vector3D(x[3], x[4], x[5])), places.get(i).mu());
            }).toList();
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** The dates for {@code convert} with another propagator, a time span and a number of points, or null if Orekit would go on for ever. */
    public static List<AbsoluteDate> sampleDates(AbsoluteDate start, double span, int points) {
        try (Arena arena = Arena.ofConfined()) {
            int room = Math.max(points, 0) + 2;
            MemorySegment out = arena.allocate(16L * room, 8);
            long n = (long) SAMPLE_DATES.invokeExact(RustTles.epochs(arena, List.of(start)), span, points, (long) room, out);
            if (n > room) throw new IllegalStateException(n + " dates");
            return n < 0 ? null : IntStream.range(0, (int) n).mapToObj(i -> new AbsoluteDate(new TimeOffset(out.getAtIndex(JAVA_LONG, 2L * i), out.getAtIndex(JAVA_LONG, 2L * i + 1)))).toList();
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Mean motion, e, i, argument of perigee, node and mean anomaly for the date of the first guess, then the drag term if it is free. The places are in TEME. */
    public static Fit tle(RustContext c, TLE guess, boolean freeBStar, List<Place> places, Request r) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment lines = arena.allocateFrom(JAVA_BYTE, (guess.getLine1() + guess.getLine2()).getBytes(StandardCharsets.US_ASCII)), out = room(arena);
            if (lines.byteSize() != 138) throw new IllegalArgumentException("these elements do not have two 69-character lines");
            long size = (long) TLES.invokeExact(c.handle, lines, freeBStar ? 1 : 0, r.threshold, r.iterations, r.onlyPositions ? 1 : 0, (long) places.size(), write(arena, places), out);
            return read(size, out);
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

    private interface Call { long run(Arena arena, MemorySegment wanted, MemorySegment places, MemorySegment out) throws Throwable; }

    private static Fit fit(Guess g, List<Place> places, Request r, Call call) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment w = arena.allocate(280, 8), out = room(arena);
            MemorySegment.copy(RustTles.epochs(arena, List.of(g.start)), 0, w, 0, 16);
            MemorySegment.copy(RustInterpolation.write(arena, List.of(g.orbit)), 0, w, 16, RustInterpolation.ROW);
            MemorySegment.copy(new double[] {g.mass, g.scale, g.m2, g.tolerance, r.threshold}, 0, w, JAVA_DOUBLE, 208, 5);
            MemorySegment.copy(new int[] {r.iterations, r.onlyPositions ? 1 : 0}, 0, w, JAVA_INT, 248, 2);
            long[] free = RustEvents.code(g.free);
            w.set(JAVA_LONG, 256, g.fixed.stream().mapToLong(i -> 1L << i).sum());
            w.set(ADDRESS, 264, arena.allocateFrom(JAVA_LONG, free));
            w.set(JAVA_LONG, 272, free.length);
            return read(call.run(arena, w, write(arena, places), out), out);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Where a result goes: an address, how much room there is, and the numbers after these. */
    private static MemorySegment room(Arena arena) {
        MemorySegment room = arena.allocate(16 + 8 * ROOM, 8);
        room.set(ADDRESS, 0, room.asSlice(16));
        room.set(JAVA_LONG, 8, ROOM);
        return room;
    }

    private static Fit read(long size, MemorySegment room) {
        if (size < 0) throw new IllegalArgumentException("wrong field, forces, manoeuvres, names or lines (" + size + ")");
        if (size > ROOM) throw new IllegalStateException("a result of " + size + " numbers");
        long[] all = room.asSlice(16, 8 * size).toArray(JAVA_LONG);
        Failure failure = Failure.values()[(int) all[0]];
        if (failure != Failure.NONE) {
            List<String> names = new ArrayList<>();
            for (int at = 1; at < all.length; at += 1 + ((int) all[at] + 7) / 8) names.add(RustForces.name(all, at));
            return new Fit(failure, names, null, Double.NaN, 0, List.of());
        }
        int n = (int) all[1], at = 5 + n;
        double[] values = Arrays.stream(all, 2, 4 + n).mapToDouble(Double::longBitsToDouble).toArray();
        List<long[]> parameters = new ArrayList<>();
        for (long k = all[4 + n]; k > 0; k--) {
            int end = RustForces.driverEnd(all, at);
            parameters.add(Arrays.copyOfRange(all, at, end));
            at = end;
        }
        return new Fit(failure, List.of(), Arrays.copyOf(values, n), values[n], (int) values[n + 1], parameters);
    }

    static MemorySegment write(Arena arena, List<Place> places) {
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
