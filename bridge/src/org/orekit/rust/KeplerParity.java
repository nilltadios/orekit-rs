package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares anomalies, Keplerian elements and two-body motion with Orekit, bit for bit; then their speed. */
public final class KeplerParity {
    static final double MU = Constants.EIGEN5C_EARTH_MU;
    static long failures = 0;

    static void report(String name, long bad, long n) {
        failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, n, bad);
    }

    static double[] elements(SplittableRandom r) {
        boolean open = r.nextInt(5) == 0;
        double e = open ? 1 + Math.pow(10, -4 + 5 * r.nextDouble()) : switch (r.nextInt(3)) { case 0 -> r.nextDouble() * 0.01; case 1 -> r.nextDouble(); default -> 1 - Math.pow(10, -6 * r.nextDouble()); };
        double perigee = 6.6e6 + 3e7 * r.nextDouble();
        return new double[] {perigee / (1 - e), e, Math.PI * r.nextDouble(), 7 * r.nextDouble() - 3.5, 7 * r.nextDouble() - 3.5, open ? 20 * r.nextDouble() - 10 : 14 * r.nextDouble() - 7};
    }

    static double[] state(PVCoordinates pv) {
        Vector3D p = pv.getPosition(), v = pv.getVelocity();
        return new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()};
    }

    static long differ(double[] want, MemorySegment got, long i) {
        long bad = 0;
        for (int j = 0; j < 6; j++) if (!MathParity.same(want[j], got.getAtIndex(JAVA_DOUBLE, 6 * i + j))) bad++;
        return bad;
    }

    public static void main(String[] args) {
        Setup.orekitData();
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 200_000;
        Frame frame = FramesFactory.getGCRF();
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        try (Arena arena = Arena.ofShared()) {
            SplittableRandom r = Seeds.random(7);
            MemorySegment e = arena.allocate(JAVA_DOUBLE, n), x = arena.allocate(JAVA_DOUBLE, n), y = arena.allocate(JAVA_DOUBLE, n);
            for (int i = 0; i < n; i++) {
                double[] k = elements(r);
                e.setAtIndex(JAVA_DOUBLE, i, k[1]);
                double limit = k[1] > 1 ? 0.99 * Math.acos(-1 / k[1]) : 0;
                // true anomalies stay within the asymptotes, whatever the kind being converted
                x.setAtIndex(JAVA_DOUBLE, i, i % 1000 == 0 ? 0 : k[1] > 1 ? limit * (2 * r.nextDouble() - 1) : k[5]);
            }
            for (PositionAngleType from : PositionAngleType.values()) for (PositionAngleType to : PositionAngleType.values()) {
                RustKepler.anomaly(from, to, n, e, x, y);
                long bad = IntStream.range(0, n).parallel().filter(i -> !MathParity.same(y.getAtIndex(JAVA_DOUBLE, i),
                    KeplerianAnomalyUtility.convertAnomaly(from, x.getAtIndex(JAVA_DOUBLE, i), e.getAtIndex(JAVA_DOUBLE, i), to))).count();
                report("anomaly " + from + " to " + to, bad, n);
            }
            MemorySegment in = arena.allocate(48L * n, 8), out = arena.allocate(48L * n, 8), back = arena.allocate(48L * n, 8);
            for (int i = 0; i < n; i++) MemorySegment.copy(elements(r), 0, in, JAVA_DOUBLE, 48L * i, 6);
            for (int i = 0; i < n; i++) if (in.getAtIndex(JAVA_DOUBLE, 6L * i + 1) > 1) in.setAtIndex(JAVA_DOUBLE, 6L * i + 5, in.getAtIndex(JAVA_DOUBLE, 6L * i + 5) / 10 * 0.99 * Math.acos(-1 / in.getAtIndex(JAVA_DOUBLE, 6L * i + 1)));
            for (PositionAngleType type : PositionAngleType.values()) {
                RustKepler.states(MU, type, n, in, out);
                RustKepler.elements(MU, type, n, out, back);
                long[] bad = new long[2];
                for (int i = 0; i < n; i++) {
                    double[] k = in.asSlice(48L * i, 48).toArray(JAVA_DOUBLE), s = out.asSlice(48L * i, 48).toArray(JAVA_DOUBLE);
                    bad[0] += differ(state(new KeplerianOrbit(k[0], k[1], k[2], k[3], k[4], k[5], type, frame, date, MU).getPVCoordinates()), out, i);
                    KeplerianOrbit o = new KeplerianOrbit(new PVCoordinates(new Vector3D(s[0], s[1], s[2]), new Vector3D(s[3], s[4], s[5])), frame, date, MU);
                    bad[1] += differ(new double[] {o.getA(), o.getE(), o.getI(), o.getPeriapsisArgument(), o.getRightAscensionOfAscendingNode(), o.getAnomaly(type)}, back, i);
                }
                report("elements with " + type + " anomaly to states", bad[0], 6L * n);
                report("states to elements with " + type + " anomaly", bad[1], 6L * n);
            }

            int sats = 400, m = 1001;
            List<AbsoluteDate> starts = new ArrayList<>(), dates = new ArrayList<>();
            for (int i = 0; i < sats; i++) starts.add(date.shiftedBy(1e6 * r.nextDouble()));
            for (int i = 0; i < m; i++) dates.add(date.shiftedBy(5e5 + 86.4 * i));
            MemorySegment want = arena.allocate(48L * sats * m, 8), got = arena.allocate(48L * sats * m, 8);
            MemorySegment s = RustTles.epochs(arena, starts), d = RustTles.epochs(arena, dates);
            KeplerianPropagator[] java = new KeplerianPropagator[sats];
            for (int i = 0; i < sats; i++) {
                double[] k = in.asSlice(48L * i, 48).toArray(JAVA_DOUBLE);
                java[i] = new KeplerianPropagator(new KeplerianOrbit(k[0], k[1], k[2], k[3], k[4], k[5], PositionAngleType.MEAN, frame, starts.get(i), MU));
            }
            double[] best = {1e9, 1e9};
            for (int round = 0; round < (args.length > 0 ? 1 : 8); round++) {
                long t0 = System.nanoTime();
                for (int i = 0; i < sats; i++) for (int j = 0; j < m; j++)
                    MemorySegment.copy(state(java[i].propagateOrbit(dates.get(j)).getPVCoordinates()), 0, want, JAVA_DOUBLE, 48L * (i * (long) m + j), 6);
                long t1 = System.nanoTime();
                RustKepler.propagate(MU, sats, in, s, m, d, got, 1);
                long t2 = System.nanoTime();
                best[0] = Math.min(best[0], t1 - t0);
                best[1] = Math.min(best[1], t2 - t1);
            }
            long bad = 0;
            for (long i = 0; i < 6L * sats * m; i++) if (!MathParity.same(want.getAtIndex(JAVA_DOUBLE, i), got.getAtIndex(JAVA_DOUBLE, i))) bad++;
            report("two-body motion", bad, 6L * sats * m);
            System.out.printf("one thread, per state: Orekit %.0f ns, Rust %.0f ns (%.1fx)%n", best[0] / sats / m, best[1] / sats / m, best[0] / best[1]);
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
