package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.DoubleStream;
import org.hipparchus.geometry.euclidean.threed.Rotation;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Simulated measurements of satellites that move by numerical propagation: the counterpart of Orekit's {@code Generator} with its schedulers and builders. */
public final class RustGeneration {
    private static final MethodHandle GENERATE = Native.bind("orekit_rs_generate", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_generated_free", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG));
    private static final int PLAN = 48, PART = 16 + RustMeasurements.SIZE, CLOCK = 40, WIDEST = 8, ROW = 32 + WIDEST * 8;

    private RustGeneration() { }

    /**
     * One of the measurements that are made together. Of {@code station} and {@code link}, dates and states are not used, but the state of a sender on a known orbit is.
     * @param satellite number of the satellite that is measured or measures
     * @param other the one whose signal the satellite measures, or -1
     * @param station what is measured with a station, or null
     * @param link what the satellite measures of a signal from another one, or null; if both are null, this is a position or, if {@code velocity} is set, position and velocity
     * @param noise null for perfect measurements
     */
    public record Part(int satellite, int other, Measurement station, Between link, boolean velocity, Noise noise) {
        public static Part station(int satellite, Measurement m) { return new Part(satellite, -1, m, null, false, null); }
        /** With a sender on a known orbit, which has the second of the states. */
        public static Part known(int satellite, Between m) { return new Part(satellite, -1, null, m, false, null); }
        public static Part between(int satellite, int other, Between m) { return new Part(satellite, other, null, m, false, null); }
        public static Part position(int satellite, boolean velocity) { return new Part(satellite, -1, null, null, velocity, null); }
        /** The same with noise after all corrections. */
        public Part with(Noise noise) { return new Part(satellite, other, station, link, velocity, noise); }

        private int form() { return station != null ? 0 : link == null ? velocity ? 6 : 3 : other < 0 ? 1 : 2; }
        private Measurement measurement() {
            return station != null ? station : link != null ? RustEstimation.received(link)
                : new Measurement(Kind.RANGE, false, AbsoluteDate.ARBITRARY_EPOCH, AbsoluteDate.ARBITRARY_EPOCH, PVCoordinates.ZERO, new GeodeticPoint(0, 0, 0), 0, Rotation.IDENTITY);
        }
    }

    /**
     * The counterpart of {@code MeasurementNoise} with a {@code CorrelatedRandomVectorGenerator}: errors of all values of a measurement.
     * @param source which of the generators the random numbers come from
     * @param small variance up to which what is left counts as none
     */
    public record Noise(int source, double[] mean, double[][] covariance, double small) { }

    /** When to measure: every {@code step} seconds as {@code FixedStepSelector}, or like {@code BurstSelector} if {@code period} is not 0. {@code align} is the number of the time scale as for {@link RustContext}, or -1. */
    public record Rhythm(int size, double step, double period, int align) { }

    /**
     * Measurements with one or more parts at the same dates, as with {@code MultiplexedMeasurementBuilder}.
     * @param detector null, or measure only while its function is not negative, or not positive, as with {@code EventBasedScheduler}
     * @param watched satellite that the detector looks at
     */
    public record Plan(Rhythm rhythm, List<Part> parts, RustEvents.Detector detector, int watched, boolean positive) { }

    /** Values of all parts one after the other. */
    public record Generated(int plan, AbsoluteDate date, double[] values) { }

    /** Why there are no measurements: -1 a satellite cannot be propagated, -2 a detector cannot be used, -3 a signal cannot be followed or Orekit confuses satellites (F208 in docs/UPSTREAM-FINDINGS.md), -4 something is not known, -5 a rhythm would never end (F210). */
    public static final class Failed extends RuntimeException {
        public final int reason;
        Failed(int reason) { super("no measurements: " + reason); this.reason = reason; }
    }

    /**
     * All measurements from the start to the end of the jobs, which have to be the same for all, in the order of time.
     * @param clocks of the satellites, null for perfect ones
     * @param seeds of the generators for noise, as for {@code new GaussianRandomGenerator(new Well19937a(seed))}. In Orekit it depends on threads in which order two satellites take their numbers from one of them
     */
    public static List<Generated> generate(RustEvents.Scene scene, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<Clock> clocks, List<Plan> plans, long... seeds) {
        for (var j : jobs) if (!j.start().equals(jobs.getFirst().start()) || !j.end().equals(jobs.getFirst().end())) throw new IllegalArgumentException("all satellites need the same span");
        List<Generated> all = new ArrayList<>();
        List<RustEvents.Detector> detectors = plans.stream().map(Plan::detector).filter(Objects::nonNull).toList();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment count = arena.allocate(JAVA_LONG), watcher = RustEvents.watcher(arena, scene, detectors), given = write(arena, plans, seeds), c = arena.allocate((long) CLOCK * jobs.size(), 8);
            new Details(clocks == null ? Collections.nCopies(jobs.size(), null) : clocks, null, List.of()).write(arena, c, 0);
            RustPropagation.run(set, jobs, List.of(), (s, n, j, m, epochs, out, calls) -> {
                var rows = (MemorySegment) GENERATE.invokeExact(scene.context().handle, s, n, j, c, watcher, given, count);
                long size = count.get(JAVA_LONG, 0);
                if (rows.address() == 0) throw new Failed((int) size);
                MemorySegment r = rows.reinterpret(ROW * size);
                for (long i = 0; i < size; i++) {
                    MemorySegment row = r.asSlice(ROW * i, ROW);
                    double[] values = new double[(int) row.get(JAVA_LONG, 24)];
                    // the next rows have what one has no room for
                    for (int k = 0; k < values.length; k++) {
                        if (k > 0 && k % WIDEST == 0) i++;
                        values[k] = r.get(JAVA_DOUBLE, ROW * i + 32 + 8 * (k % WIDEST));
                    }
                    all.add(new Generated((int) row.get(JAVA_LONG, 0), new AbsoluteDate(new TimeOffset(row.get(JAVA_LONG, 8), row.get(JAVA_LONG, 16))), values));
                }
                FREE.invokeExact(rows, size);
                return 0;
            });
        } catch (IllegalStateException e) { throw e.getCause() instanceof Failed f ? f : e; }
        return all;
    }

    private static MemorySegment write(Arena arena, List<Plan> plans, long[] seeds) {
        List<Part> parts = plans.stream().flatMap(p -> p.parts.stream()).toList();
        List<Noise> noises = parts.stream().map(Part::noise).filter(Objects::nonNull).toList();
        List<Measurement> measurements = parts.stream().map(Part::measurement).toList();
        MemorySegment items = arena.allocate((long) PLAN * plans.size(), 8), part = arena.allocate((long) PART * parts.size(), 8), all = arena.allocate(64 + RustMeasurements.EFFECTS_SIZE, 8), written = RustMeasurements.write(arena, measurements);
        for (int i = 0, first = 0, detector = 0; i < plans.size(); i++) {
            Plan p = plans.get(i);
            MemorySegment o = items.asSlice((long) PLAN * i, PLAN);
            MemorySegment.copy(new double[] {p.rhythm.step, p.rhythm.period}, 0, o, JAVA_DOUBLE, 0, 2);
            MemorySegment.copy(new int[] {p.rhythm.size, p.rhythm.align, p.detector == null ? -1 : detector++, p.watched, p.positive ? 1 : 0, first, p.parts.size()}, 0, o, JAVA_INT, 16, 7);
            first += p.parts.size();
        }
        for (int i = 0, noise = 0; i < parts.size(); i++) {
            Part p = parts.get(i);
            MemorySegment.copy(new int[] {p.satellite, p.other, p.form(), p.noise == null ? -1 : noise++}, 0, part, JAVA_INT, (long) PART * i, 4);
            MemorySegment.copy(written, (long) RustMeasurements.SIZE * i, part, (long) PART * i + 16, RustMeasurements.SIZE);
        }
        all.set(JAVA_LONG, 0, plans.size());
        all.set(ADDRESS, 8, items);
        all.set(JAVA_LONG, 16, parts.size());
        all.set(ADDRESS, 24, part);
        MemorySegment.copy(RustMeasurements.effects(arena, measurements.stream().map(Measurement::details).toList()), 0, all, 32, RustMeasurements.EFFECTS_SIZE);
        MemorySegment noisy = arena.allocate(32L * Math.max(noises.size(), 1), 8);
        for (int i = 0; i < noises.size(); i++) {
            Noise x = noises.get(i);
            MemorySegment o = noisy.asSlice(32L * i, 32);
            o.set(JAVA_LONG, 0, x.source);
            o.set(JAVA_LONG, 8, x.mean.length);
            o.set(JAVA_DOUBLE, 16, x.small);
            o.set(ADDRESS, 24, arena.allocateFrom(JAVA_DOUBLE, DoubleStream.concat(Arrays.stream(x.mean), Arrays.stream(x.covariance).flatMapToDouble(Arrays::stream)).toArray()));
        }
        all.set(JAVA_LONG, 32 + RustMeasurements.EFFECTS_SIZE, noises.size());
        all.set(ADDRESS, 40 + RustMeasurements.EFFECTS_SIZE, noisy);
        all.set(JAVA_LONG, 48 + RustMeasurements.EFFECTS_SIZE, seeds.length);
        all.set(ADDRESS, 56 + RustMeasurements.EFFECTS_SIZE, arena.allocateFrom(JAVA_LONG, seeds));
        return all;
    }
}
