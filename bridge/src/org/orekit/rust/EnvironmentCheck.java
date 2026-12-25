package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.function.IntFunction;
import java.util.stream.IntStream;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** What the comparisons of the Earth environment models share: random and awkward inputs, comparison of bits, timing. */
final class EnvironmentCheck {
    final Arena arena = Arena.ofShared();
    final SplittableRandom random;
    long failures = 0;

    EnvironmentCheck(long seed) { random = Seeds.random(seed); }

    double uniform(double a, double b) { return a + (b - a) * random.nextDouble(); }

    MemorySegment allocate(long doubles) { return arena.allocate(8 * doubles, 8); }

    /** One row of doubles for each point. */
    MemorySegment rows(int n, IntFunction<double[]> row) {
        MemorySegment s = null;
        for (int i = 0; i < n; i++) {
            double[] r = row.apply(i);
            if (s == null) s = allocate((long) n * r.length);
            MemorySegment.copy(r, 0, s, JAVA_DOUBLE, 8L * i * r.length, r.length);
        }
        return s;
    }

    /** Places anywhere, with some at the poles, on the equator, at the date line and on round degrees. */
    GeodeticPoint[] points(int n, double low, double high) {
        GeodeticPoint[] p = new GeodeticPoint[n];
        for (int i = 0; i < n; i++) {
            double lat = FastMath.asin(uniform(-1, 1)), lon = uniform(-FastMath.PI, FastMath.PI);
            switch (i % 16) {
                case 0 -> lat = random.nextBoolean() ? FastMath.PI / 2 : -FastMath.PI / 2;
                case 1 -> lat = 0;
                case 2 -> lon = random.nextBoolean() ? FastMath.PI : -FastMath.PI;
                case 3 -> lon = 0;
                case 4, 5 -> { lat = FastMath.toRadians(random.nextInt(-180, 181) / 2.0); lon = FastMath.toRadians(random.nextInt(-360, 361) / 2.0); }
                case 6 -> lon = uniform(-1e-9, 1e-9);
                default -> { }
            }
            p[i] = new GeodeticPoint(lat, lon, i % 7 == 0 ? low : i % 7 == 1 ? FastMath.max(low, 0) : uniform(low, high));
        }
        return p;
    }

    MemorySegment segment(GeodeticPoint[] p) { return rows(p.length, i -> new double[] {p[i].getLatitude(), p[i].getLongitude(), p[i].getAltitude()}); }

    /** Dates between two years, with some at the start of a day or a year, and just before. */
    List<AbsoluteDate> dates(int n, int from, int to, TimeScale utc) {
        List<AbsoluteDate> dates = new ArrayList<>();
        AbsoluteDate start = new AbsoluteDate(from, 1, 1, utc), end = new AbsoluteDate(to, 1, 1, utc);
        for (int i = 0; i < n; i++) {
            AbsoluteDate d = start.shiftedBy(uniform(0, end.durationFrom(start)));
            DateComponents day = d.getComponents(utc).getDate();
            dates.add(switch (i % 8) {
                case 0 -> new AbsoluteDate(day, utc);
                case 1 -> new AbsoluteDate(day, utc).shiftedBy(-1e-6);
                case 2 -> new AbsoluteDate(day.getYear(), 1, 1, utc).shiftedBy(random.nextInt(-1, 2) * 0.5);
                default -> d;
            });
        }
        return dates;
    }

    /** Elevations from horizon to zenith, with both ends and values close to them. */
    double[] elevations(int n) {
        double[] e = new double[n];
        for (int i = 0; i < n; i++) e[i] = switch (i % 12) { case 0 -> FastMath.PI / 2; case 1 -> 0.05; case 2 -> uniform(1e-3, 0.06); case 3 -> FastMath.PI / 2 - 1e-9 * random.nextDouble(); default -> uniform(0.05, FastMath.PI / 2); };
        return e;
    }

    /** Compares rows of doubles; two NaN are equal. */
    void compare(String name, int n, MemorySegment got, IntFunction<double[]> want) {
        long bad = 0, values = 0, finite = 0;
        String first = "";
        for (int i = 0; i < n; i++) {
            double[] w = want.apply(i);
            for (int j = 0; j < w.length; j++, values++) {
                double g = got.getAtIndex(JAVA_DOUBLE, (long) i * w.length + j);
                if (Double.isFinite(w[j])) finite++;
                if (Double.doubleToLongBits(w[j]) != Double.doubleToLongBits(g) && bad++ == 0) first = "; first: item " + i + ", value " + j + ": " + g + " for " + w[j];
            }
        }
        // a comparison of nothing but NaN would show nothing
        if (finite == 0) bad++;
        failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ%s%n", bad == 0 ? "PASS" : "FAIL", name, values, bad, first);
    }

    /** The same on all cores, for slow models of Orekit that can be used by several threads. */
    void compareInParallel(String name, int n, MemorySegment got, IntFunction<double[]> want) {
        double[][] all = IntStream.range(0, n).parallel().mapToObj(want).toArray(double[][]::new);
        compare(name, n, got, i -> all[i]);
    }

    void expect(String name, boolean good) {
        if (!good) failures++;
        System.out.println((good ? "PASS " : "FAIL ") + name);
    }

    /** Nanoseconds per item, median of several runs after warming up. */
    static double time(int n, Runnable r) {
        double[] t = new double[7];
        for (int i = -4; i < t.length; i++) {
            long start = System.nanoTime();
            r.run();
            if (i >= 0) t[i] = (System.nanoTime() - start) / (double) n;
        }
        Arrays.sort(t);
        return t[t.length / 2];
    }

    /** Not with -Dspeed=false, for runs that only look for differences. */
    static void speed(String name, int n, Runnable java, Runnable rust) {
        if (Seeds.OTHER || System.getProperty("speed", "").equals("false")) return;
        double a = time(n, java), b = time(n, rust);
        System.out.printf("speed %s, 1 thread: Orekit %.0f ns, Rust %.0f ns, ratio %.1f%n", name, a, b, a / b);
    }

    void finish() {
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER OR CHECKS FAILED");
        System.exit(failures == 0 ? 0 : 1);
    }
}
