package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.control.heuristics.lambert.*;
import org.orekit.errors.OrekitException;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.Constants;

import static java.lang.foreign.ValueLayout.*;

/** Compares Lambert solutions with Orekit, bit for bit; then the speed of one thread. */
public final class LambertParity {
    static final double MU = Constants.WGS84_EARTH_MU;
    static final int REVOLUTIONS = 3, SLOTS = 2 * REVOLUTIONS + 1;

    static double at(MemorySegment s, long i) { return s.getAtIndex(JAVA_DOUBLE, i); }

    static List<LambertSolution> java(MemorySegment p, long i, boolean posigrade) {
        AbsoluteDate t = AbsoluteDate.J2000_EPOCH;
        i *= 7;
        return new LambertSolver(MU).solve(posigrade, new LambertBoundaryConditions(t, new Vector3D(at(p, i), at(p, i + 1), at(p, i + 2)),
            t.shiftedBy(at(p, i + 6)), new Vector3D(at(p, i + 3), at(p, i + 4), at(p, i + 5)), null));
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 200_000;
        SplittableRandom r = Seeds.random(5);
        long failures = 0;
        try (Arena arena = Arena.ofShared()) {
            MemorySegment p = arena.allocate(56L * n, 8), out = arena.allocate(48L * SLOTS * n, 8);
            for (int i = 0; i < n; i++) {
                double r1 = 6.6e6 * Math.pow(10, r.nextDouble()), r2 = i % 3 == 0 ? r1 * (1 + 1e-3 * r.nextDouble()) : 6.6e6 * Math.pow(10, r.nextDouble());
                Vector3D u = new Vector3D(6.3 * r.nextDouble(), Math.asin(2 * r.nextDouble() - 1));
                // some transfers of nearly 0 or 180 degrees, and some exactly in the equator
                Vector3D v = i % 10 == 0 ? new Vector3D(i % 20 == 0 ? 1 : -1, u, 1e-3, new Vector3D(6.3 * r.nextDouble(), r.nextDouble())).normalize() : new Vector3D(6.3 * r.nextDouble(), Math.asin(2 * r.nextDouble() - 1));
                if (i % 10 == 1) { u = new Vector3D(6.3 * r.nextDouble(), 0); v = new Vector3D(6.3 * r.nextDouble(), 0); }
                // over the poles, or in a line with the centre
                if (i % 50 == 2) { double turn = 6.3 * r.nextDouble(); u = new Vector3D(r.nextInt(3) - 1, 0, 0.1 + r.nextDouble()); v = new Vector3D(1, 0, 2 * r.nextDouble() - 1); if (r.nextBoolean()) { u = new Vector3D(Math.cos(turn), Math.sin(turn), 0); v = Vector3D.PLUS_K; } }
                if (i % 200 == 3) v = i % 400 == 3 ? u : u.negate();
                double period = 2 * Math.PI * Math.sqrt(Math.pow((r1 + r2) / 2, 3) / MU);
                double dt = period * Math.pow(10, 3 * r.nextDouble() - 2.3) * (i % 7 == 0 ? -1 : 1);
                double[] row = {r1 * u.getX(), r1 * u.getY(), r1 * u.getZ(), r2 * v.getX(), r2 * v.getY(), r2 * v.getZ(), dt};
                MemorySegment.copy(row, 0, p, JAVA_DOUBLE, 56L * i, 7);
            }
            for (boolean posigrade : new boolean[] {true, false}) {
                long found = RustLambert.solve(MU, posigrade, REVOLUTIONS, n, p, out, 8);
                long[] bad = IntStream.range(0, n).parallel().mapToObj(i -> {
                    double[] want = new double[6 * SLOTS];
                    Arrays.fill(want, Double.NaN);
                    long[] c = new long[3];
                    try {
                        for (LambertSolution s : java(p, i, posigrade)) {
                            if (s.getNRev() > REVOLUTIONS) continue;
                            c[1]++;
                            int slot = s.getNRev() == 0 ? 0 : 2 * s.getNRev() - (s.getPathType() == LambertPathType.LOW_PATH ? 1 : 0);
                            System.arraycopy(s.getBoundaryVelocities().getInitialVelocity().toArray(), 0, want, 6 * slot, 3);
                            System.arraycopy(s.getBoundaryVelocities().getTerminalVelocity().toArray(), 0, want, 6 * slot + 3, 3);
                        }
                    } catch (OrekitException | MathRuntimeException e) { c[2]++; }
                    // then Rust finds none either
                    if (c[2] > 0) for (int j = 0; j < want.length; j++) if (!Double.isNaN(at(out, 6L * SLOTS * i + j))) c[0]++;
                    if (c[2] == 0) for (int j = 0; j < want.length; j++) if (Double.compare(want[j], at(out, 6L * SLOTS * i + j)) != 0) c[0]++;
                    return c;
                }).reduce(new long[3], (a, b) -> new long[] {a[0] + b[0], a[1] + b[1], a[2] + b[2]});
                boolean ok = bad[0] == 0 && (bad[2] > 0 || bad[1] == found);
                if (!ok) failures++;
                System.out.printf("%s %s: %,d problems, %,d solutions in Rust, %,d in Orekit, which gave up on %d problems; %,d values differ%n",
                    ok ? "PASS" : "FAIL", posigrade ? "posigrade" : "retrograde", n, found, bad[1], bad[2], bad[0]);
            }
            // all solutions up to 3 revolutions in Rust; Orekit returns every one, so use short transfers only
            int m = 0;
            for (int i = 0; i < n && m < 20_000; i++) if (i % 200 != 3 && i % 50 != 2 && Math.abs(at(p, 7L * i + 6)) < 5000) MemorySegment.copy(p, 56L * i, p, 56L * m++, 56);
            double[] best = {1e18, 1e18};
            double sum = 0;
            for (int round = 0; round < (args.length > 0 ? 1 : 25); round++) {
                long t0 = System.nanoTime();
                for (int i = 0; i < m; i++) sum += java(p, i, true).size();
                long t1 = System.nanoTime();
                sum -= RustLambert.solve(MU, true, REVOLUTIONS, m, p, out, 1);
                long t2 = System.nanoTime();
                best[0] = Math.min(best[0], t1 - t0);
                best[1] = Math.min(best[1], t2 - t1);
            }
            System.out.printf("transfers under 5000 s, one thread, per problem: Orekit %.0f ns, Rust %.0f ns (%.1fx) %s%n", best[0] / m, best[1] / m, best[0] / best[1], sum == 0 ? "" : "(solution counts differ by " + sum + ")");
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " CASES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
