package org.orekit.rust;

import java.io.File;
import java.lang.foreign.*;
import java.lang.management.ManagementFactory;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.orekit.data.*;
import org.orekit.frames.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Times Orekit and Rust on the same satellites and dates; median of repeated runs after warm-up. */
public final class TleBench {
    interface Job { void run() throws Throwable; }

    static double seconds(Job job) throws Throwable {
        for (int i = 0; i < 4; i++) job.run();
        double[] t = new double[7];
        for (int i = 0; i < t.length; i++) { long s = System.nanoTime(); job.run(); t[i] = (System.nanoTime() - s) * 1e-9; }
        Arrays.sort(t);
        return t[t.length / 2];
    }

    interface Timing { double get() throws Throwable; }

    /** With -Dturned=true Rust is timed first, since what comes first may warm up the processor for the other, or take its share of a shared machine. */
    static final boolean TURNED = Boolean.getBoolean("turned");

    /** What Orekit takes and what Rust takes, one timed after the other. */
    static double[] inTurn(Timing java, Timing rust) throws Throwable {
        double first = (TURNED ? rust : java).get(), second = (TURNED ? java : rust).get();
        return TURNED ? new double[] {second, first} : new double[] {first, second};
    }

    static void java(List<TLE> tles, List<AbsoluteDate> dates, double[] out, Frame teme, boolean parallel) {
        int n = dates.size();
        IntStream s = IntStream.range(0, tles.size());
        (parallel ? s.parallel() : s).forEach(k -> {
            TLEPropagator p = TLEPropagator.selectExtrapolator(tles.get(k), teme);
            for (int i = 0; i < n; i++) {
                PVCoordinates pv = p.getPVCoordinates(dates.get(i));
                int o = 6 * (k * n + i);
                out[o] = pv.getPosition().getX(); out[o + 1] = pv.getPosition().getY(); out[o + 2] = pv.getPosition().getZ();
                out[o + 3] = pv.getVelocity().getX(); out[o + 4] = pv.getVelocity().getY(); out[o + 5] = pv.getVelocity().getZ();
            }
        });
    }

    public static void main(String[] args) throws Throwable {
        Path data = Path.of(System.getProperty("orekit.data"));
        DataContext.getDefault().getDataProvidersManager().addProvider(new DirectoryCrawler(new File(data.toString())));
        UTCScale utc = TimeScalesFactory.getUTC();
        Frame teme = FramesFactory.getTEME();
        int sats = 500, n = 288, cores = Runtime.getRuntime().availableProcessors();
        var threads = (com.sun.management.ThreadMXBean) ManagementFactory.getThreadMXBean();
        System.out.printf("%d satellites x %d dates (one day every 5 min), %d hardware threads%n", sats, n, cores);
        for (int kind : new int[] {1, 4, 5}) {
            SplittableRandom r = new SplittableRandom(kind);
            List<TLE> tles = new ArrayList<>();
            AbsoluteDate start = new AbsoluteDate(2026, 12, 1, utc);
            while (tles.size() < sats) tles.add(Satellites.random(kind, r, utc, start.shiftedBy(-86400 * 5 * r.nextDouble())));
            List<AbsoluteDate> dates = new ArrayList<>();
            for (int i = 0; i < n; i++) dates.add(start.shiftedBy(300.0 * i));
            double[] out = new double[6 * sats * n];
            long pts = (long) sats * n;
            try (RustContext ctx = new RustContext(data); Arena arena = Arena.ofConfined(); RustTles rust = new RustTles(ctx, tles)) {
                MemorySegment e = RustTles.epochs(arena, dates), o = arena.allocate(JAVA_DOUBLE, 6L * pts);
                double[] one = inTurn(() -> seconds(() -> java(tles, dates, out, teme, false)), () -> seconds(() -> rust.propagate(e, n, o, 1)));
                double[] all = inTurn(() -> seconds(() -> java(tles, dates, out, teme, true)), () -> seconds(() -> rust.propagate(e, n, o, cores)));
                double j1 = one[0], r1 = one[1], jn = all[0], rn = all[1];
                long a0 = threads.getCurrentThreadAllocatedBytes();
                java(tles, dates, out, teme, false);
                long garbage = (threads.getCurrentThreadAllocatedBytes() - a0) / pts;
                for (int i = 0; i < out.length; i++) if (!MathParity.same(out[i], o.getAtIndex(JAVA_DOUBLE, i))) throw new IllegalStateException("results differ at " + i);
                System.out.printf("%-15s 1 thread: Java %5.0f, Rust %4.0f ns/point (%.1fx) | %d threads: Java %4.0f, Rust %4.0f ns/point (%.1fx) | Java garbage %,d B/point%n",
                    Satellites.KINDS[kind], j1 / pts * 1e9, r1 / pts * 1e9, j1 / r1, cores, jn / pts * 1e9, rn / pts * 1e9, jn / rn, garbage);
            }
        }
    }
}
