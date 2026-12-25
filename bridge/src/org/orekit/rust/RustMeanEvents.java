package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.*;
import java.util.*;
import java.util.stream.IntStream;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustFlights.Watch;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** Propagation of mean elements in GCRF as {@link RustMeanElements}, with event detectors, impulses and other changes of the state, and with equations of its own beside the elements. */
public final class RustMeanEvents {
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate_mean_events",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final FunctionDescriptor RATES = FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS);

    private RustMeanEvents() { }

    /** Equations beside the mean elements, as {@code AdditionalDerivativesProvider}. */
    public interface Equations {
        /**
         * @param job number of the satellite
         * @param state the mean elements, the mass and the additional numbers
         * @return what is added to the rates of the elements and the mass, and then the rates of the additional numbers
         */
        double[] rates(int job, AbsoluteDate date, double[] state);
    }

    /** Additional numbers of each satellite, at most 8, at the start and with their equations. They have no part in the size of the steps. */
    public record Beside(Equations equations, double[][] start) { }

    /**
     * What came out: a satellite that an event stops has its last state there.
     * @param ends the dates of the last states
     * @param last additional numbers by satellite at the end, and {@code sampled} also by date
     */
    public record Outcome(Result result, List<AbsoluteDate> ends, List<Event> events, double[][] last, double[][][] sampled) { }

    /**
     * Propagates every satellite with its own detectors, which see states of the kind that is wanted, and changes the state at the events.
     * @param watches the detectors of each satellite, in the order in which they are added to Orekit's propagator
     * @param beside null for the mean elements alone
     * @throws IllegalArgumentException if one of the detectors cannot be used here
     */
    public static Outcome propagate(Scene scene, Settings set, List<Job> jobs, List<AbsoluteDate> dates, List<List<Watch>> watches, Beside beside) {
        int n = jobs.size(), m = dates.size(), own = beside == null ? 0 : beside.start[0].length;
        if (watches.size() != n || beside != null && beside.start.length != n) throw new IllegalArgumentException("lists of different length");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = RustMeanElements.writeJobs(arena, jobs), out = arena.allocate(56L * n * m, 8), count = arena.allocate(JAVA_LONG);
            MemorySegment numbers = arena.allocate(JAVA_DOUBLE, (long) n * own), sampled = arena.allocate(JAVA_DOUBLE, (long) n * m * own);
            for (int i = 0; i < n && own > 0; i++) MemorySegment.copy(beside.start[i], 0, numbers, JAVA_DOUBLE, 8L * i * own, own);
            long[] code = watches.stream().flatMapToLong(w -> Arrays.stream(RustEvents.code(w))).toArray();
            MemorySegment others = beside == null ? MemorySegment.NULL : write(arena, beside, own, numbers, sampled);
            var found = (MemorySegment) PROPAGATE.invokeExact(scene.context().handle, set.write(arena), (long) n, all, (long) m, RustTles.epochs(arena, dates), out,
                RustEvents.watcher(arena, scene, code), others, count);
            return new Outcome(RustMeanElements.result(all, out, n, m), IntStream.range(0, n).mapToObj(i -> date(all, (long) RustMeanElements.JOB * i + 16)).toList(), RustEvents.take(found, count),
                rows(numbers, 0, n, own), IntStream.range(0, n).mapToObj(i -> rows(sampled, i * m, m, own)).toArray(double[][][]::new));
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static double[][] rows(MemorySegment all, int first, int count, int width) {
        return IntStream.range(first, first + count).mapToObj(i -> all.asSlice(8L * i * width, 8L * width).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
    }

    private static AbsoluteDate date(MemorySegment s, long at) { return new AbsoluteDate(new TimeOffset(s.get(JAVA_LONG, at), s.get(JAVA_LONG, at + 8))); }

    private static MemorySegment write(Arena arena, Beside beside, int own, MemorySegment numbers, MemorySegment sampled) throws ReflectiveOperationException {
        var call = MethodHandles.lookup().findStatic(RustMeanEvents.class, "call", MethodType.methodType(void.class, Equations.class, int.class, long.class, MemorySegment.class, MemorySegment.class, MemorySegment.class));
        MemorySegment s = arena.allocate(32, 8);
        s.set(ADDRESS, 0, Linker.nativeLinker().upcallStub(MethodHandles.insertArguments(call, 0, beside.equations, 7 + own), RATES, arena));
        s.set(JAVA_LONG, 8, own);
        s.set(ADDRESS, 16, numbers);
        s.set(ADDRESS, 24, sampled);
        return s;
    }

    /** Called by Rust. An exception here would end the program. */
    @SuppressWarnings("unused")
    private static void call(Equations equations, int size, long job, MemorySegment date, MemorySegment state, MemorySegment rates) {
        double[] slope;
        try { slope = equations.rates((int) job, date(date.reinterpret(16), 0), state.reinterpret(8L * size).toArray(JAVA_DOUBLE)); }
        catch (RuntimeException e) { slope = new double[size]; Arrays.fill(slope, Double.NaN); }
        MemorySegment.copy(slope, 0, rates.reinterpret(8L * size), JAVA_DOUBLE, 0, size);
    }
}
