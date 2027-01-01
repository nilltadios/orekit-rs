package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.stream.IntStream;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** Times the exact GCRF to ITRF transform (no ocean tides) in both languages. */
public final class FrameBench {
    public static void main(String[] args) throws Throwable {
        var data = Setup.orekitData();
        ExactEarth exact = new ExactEarth(false);
        int n = 3000, cores = Runtime.getRuntime().availableProcessors();
        List<AbsoluteDate> dates = new ArrayList<>();
        for (int i = 0; i < n; i++) dates.add(new AbsoluteDate(2024, 1, 1, TimeScalesFactory.getUTC()).shiftedBy(60.0 * i));
        double[] sink = new double[n];
        java.util.function.IntConsumer one = i -> {
            sink[i] = exact.getTransform(dates.get(i)).getRotation().getQ0();
        };
        try (RustContext ctx = new RustContext(data); Arena arena = Arena.ofConfined()) {
            MemorySegment e = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_DOUBLE, 7L * n);
            double[] single = TleBench.inTurn(() -> TleBench.seconds(() -> { for (int i = 0; i < n; i++) one.accept(i); }), () -> TleBench.seconds(() -> RustFrames.transforms(ctx, RustFrames.Change.GCRF_TO_ITRF, n, e, out, 1)));
            double[] all = TleBench.inTurn(() -> TleBench.seconds(() -> IntStream.range(0, n).parallel().forEach(one)), () -> TleBench.seconds(() -> RustFrames.transforms(ctx, RustFrames.Change.GCRF_TO_ITRF, n, e, out, cores)));
            double j1 = single[0], r1 = single[1], jn = all[0], rn = all[1];
            for (int i = 0; i < n; i++) if (sink[i] != out.getAtIndex(JAVA_DOUBLE, 7L * i)) throw new IllegalStateException("results differ at " + i);
            System.out.printf("GCRF->ITRF exact  1 thread: Java %.1f, Rust %.1f us/date (%.1fx) | %d threads: Java %.2f, Rust %.2f us/date (%.1fx)%n",
                j1 / n * 1e6, r1 / n * 1e6, j1 / r1, cores, jn / n * 1e6, rn / n * 1e6, jn / rn);
            double teme = TleBench.seconds(() -> RustFrames.transforms(ctx, RustFrames.Change.TEME_TO_GCRF, n, e, out, 1));
            System.out.printf("TEME->GCRF exact  1 thread: Rust %.2f us/date%n", teme / n * 1e6);
        }
    }
}
