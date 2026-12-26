package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** What the comparisons of the Earth's surroundings with derivatives share: numbers, places and dates with derivatives, results that Orekit may refuse, and the comparison itself. */
final class FieldEarthCases {
    /** Latitude, longitude, altitude, and what the date is shifted by. */
    static final int PLACE = 4;
    final EnvironmentCheck c;
    final SplittableRandom r;
    /** How often Orekit threw an exception and how often it did not, since the last comparison. */
    private static final AtomicInteger REFUSED = new AtomicInteger(), GIVEN = new AtomicInteger();

    FieldEarthCases(long seed) { c = new EnvironmentCheck(seed); r = c.random; }

    /** Numbers whose derivatives have a given size; some have none, some are zero with a sign. */
    void put(FieldKind<?> kind, double[] x, int at, double size, double... values) {
        boolean none = r.nextInt(8) == 0;
        for (int j = 0; j < values.length; j++) {
            x[(at + j) * kind.size] = values[j];
            for (int k = 1; k < kind.size; k++) x[(at + j) * kind.size + k] = none ? 0 : r.nextInt(8) == 0 ? (r.nextBoolean() ? 0.0 : -0.0) : size * c.uniform(-1, 1) * Math.pow(10, c.uniform(-3, 0));
        }
    }

    /** A place and what the date is shifted by. */
    void place(FieldKind<?> kind, double[] x, GeodeticPoint p) {
        put(kind, x, 0, 1, p.getLatitude(), p.getLongitude());
        put(kind, x, 2, 1e3, p.getAltitude());
        put(kind, x, 3, 1, r.nextInt(3) == 0 ? 0 : c.uniform(-100, 100));
    }

    static <T extends CalculusFieldElement<T>> FieldGeodeticPoint<T> point(Numbers<T> in) { return new FieldGeodeticPoint<>(in.next(), in.next(), in.next()); }

    /** A result that Orekit may refuse: 1 and `n` numbers, or 0 and as many that are none. */
    static <T extends CalculusFieldElement<T>> void perhaps(Results<T> results, int n, Runnable run) {
        int before = results.all.size();
        results.put(1);
        try {
            run.run();
            GIVEN.incrementAndGet();
        } catch (OrekitException | MathRuntimeException | OrekitIllegalArgumentException | OrekitIllegalStateException | ArrayIndexOutOfBoundsException e) {
            while (results.all.size() > before) results.all.removeLast();
            results.put(0);
            for (int i = 0; i < n; i++) results.put(Double.NaN);
            REFUSED.incrementAndGet();
        }
        if (results.all.size() != before + 1 + n) throw new IllegalStateException(results.all.size() - before - 1 + " results in place of " + n);
    }

    static MemorySegment rows(Arena arena, List<double[]> x) {
        int size = x.getFirst().length;
        MemorySegment all = arena.allocate(JAVA_DOUBLE, (long) x.size() * size);
        for (int i = 0; i < x.size(); i++) MemorySegment.copy(x.get(i), 0, all, JAVA_DOUBLE, 8L * i * size, size);
        return all;
    }

    static MemorySegment dates(Arena arena, List<AbsoluteDate> dates) {
        MemorySegment all = arena.allocate(JAVA_LONG, 2L * dates.size());
        for (int i = 0; i < dates.size(); i++) FieldCoordinateCases.write(all, 2L * i, dates.get(i));
        return all;
    }

    /** What Rust writes for n items with so many doubles each. */
    static double[][] run(int n, int size, BiConsumer<Arena, MemorySegment> call) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) n * size);
            call.accept(arena, out);
            return RustFrameTree.rows(out, n, size);
        }
    }

    /** Compares all numbers of all cases, says how many Orekit refuses, and that every number is there at least once, except those in {@code never}. Then the speed for some of them. */
    <A> void compare(String name, FieldKind<?> kind, List<A> cases, Function<List<A>, double[][]> rust, Function<A, double[]> orekit) {
        REFUSED.set(0); GIVEN.set(0);
        String full = name + ", " + kind.name;
        double[][] got = rust.apply(cases), want = cases.stream().parallel().map(orekit).toArray(double[][]::new);
        int refused = REFUSED.get(), given = GIVEN.get();
        c.compare(full + " (" + cases.size() + " cases; of " + (refused + given) + " results " + refused + " refused by both)", cases.size(), c.rows(cases.size(), i -> got[i]), i -> want[i]);
        if (cases.size() >= 500) c.expect(full + ": every number was there at least once", IntStream.range(0, want[0].length).allMatch(j -> Arrays.stream(want).anyMatch(row -> Double.isFinite(row[j]))));
        List<A> few = cases.subList(0, Math.min(200, cases.size()));
        EnvironmentCheck.speed(full, few.size(), () -> few.forEach(orekit::apply), () -> rust.apply(few));
    }
}
