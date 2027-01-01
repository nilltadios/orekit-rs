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

    /** What an item is, for the first ones that differ, as many as -Dtell says. */
    IntFunction<String> about;

    EnvironmentCheck(long seed) { random = Seeds.random(seed); }

    double uniform(double a, double b) { return Seeds.odd(random, a + (b - a) * random.nextDouble()); }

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
            // what is left of angles beyond 1e15 changes when it is brought to its range once more, as the port does
            if (Seeds.ODD && (p[i].getLatitude() != new GeodeticPoint(p[i].getLatitude(), p[i].getLongitude(), 0).getLatitude() || Math.abs(p[i].getLongitude()) > Math.PI)) i--;
        }
        return p;
    }

    MemorySegment segment(GeodeticPoint[] p) { return rows(p.length, i -> new double[] {p[i].getLatitude(), p[i].getLongitude(), p[i].getAltitude()}); }

    /** Dates between two years, with some at the start of a day or a year, and just before. */
    List<AbsoluteDate> dates(int n, int from, int to, TimeScale utc) {
        List<AbsoluteDate> dates = new ArrayList<>();
        AbsoluteDate start = new AbsoluteDate(from, 1, 1, utc), end = new AbsoluteDate(to, 1, 1, utc);
        for (int i = 0; i < n; i++) {
            AbsoluteDate d = start.shiftedBy(end.durationFrom(start) * random.nextDouble());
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
        int width = 0;
        for (int i = 0; i < n; i++) {
            double[] w;
            // where Orekit throws for a strange number, the port need not have a number either, but at least one of its row is none
            try { w = want.apply(i); width = w.length; } catch (RuntimeException e) {
                if (!Seeds.ODD || width == 0) throw e;
                int at = i, of = width;
                values += of;
                if (IntStream.range(0, of).noneMatch(j -> Double.isNaN(got.getAtIndex(JAVA_DOUBLE, (long) at * of + j))) && bad++ == 0) first = "; first: item " + i + " has " + got.getAtIndex(JAVA_DOUBLE, (long) i * of) + " and so on, but Orekit " + e;
                continue;
            }
            for (int j = 0; j < w.length; j++, values++) {
                double g = got.getAtIndex(JAVA_DOUBLE, (long) i * w.length + j);
                if (Double.isFinite(w[j])) finite++;
                if (Double.doubleToLongBits(w[j]) != Double.doubleToLongBits(g) && bad++ == 0) first = "; first: item " + i + ", value " + j + ": " + g + " for " + w[j];
            }
        }
        for (int i = 0, left = about == null ? 0 : Integer.getInteger("tell", 0); i < n && left > 0; i++) {
            double[] w;
            try { w = want.apply(i); } catch (RuntimeException e) { continue; }
            long at = (long) i * w.length;
            double[] g = IntStream.range(0, w.length).mapToDouble(j -> got.getAtIndex(JAVA_DOUBLE, at + j)).toArray();
            if (Arrays.equals(w, g)) continue;
            left--;
            System.out.println("item " + i + ": " + about.apply(i) + "\n  java " + Arrays.toString(w) + "\n  rust " + Arrays.toString(g));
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
        double[] t = new double[2];
        for (int k : TleBench.TURNED ? new int[] {1, 0} : new int[] {0, 1}) t[k] = time(n, k == 0 ? java : rust);
        double a = t[0], b = t[1];
        System.out.printf("speed %s, 1 thread: Orekit %.0f ns, Rust %.0f ns, ratio %.1f%n", name, a, b, a / b);
    }

    void finish() {
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER OR CHECKS FAILED");
        System.exit(failures == 0 ? 0 : 1);
    }
}
