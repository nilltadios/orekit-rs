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

    static final class Count {
        long problems, solutions, lost, jacobians, noJacobian, values, bad;
        final Map<Object, Long> kinds = new TreeMap<>(Comparator.comparing(Object::toString));
        String first;
        void differ(String text) { if (bad++ == 0) first = text; }
        void error(String about, RuntimeException java) { String difference = RustErrors.difference(java, null, "", false); if (difference != null) differ(about + ": " + difference); }
    }

    static boolean same(double[] a, double[] b) { return IntStream.range(0, a.length).allMatch(i -> MathParity.same(a[i], b[i])); }

    /** Any settings and numbers of revolutions, with the kinds of solutions, why there are none, and the derivatives of the velocities. */
    static long solver(int n, MemorySegment p) {
        Count c = new Count();
        IntStream.range(0, n).parallel().forEach(i -> {
            SplittableRandom r = Seeds.random(1_000_003L * i + 17);
            long k = 7L * i;
            Vector3D[] ends = {new Vector3D(at(p, k), at(p, k + 1), at(p, k + 2)), new Vector3D(at(p, k + 3), at(p, k + 4), at(p, k + 5))};
            double time = at(p, k + 6), mu = r.nextInt(4) == 0 ? 4.9028e12 : MU;
            boolean posigrade = r.nextBoolean();
            // exactly a parabola, or the path with the least energy
            if (i % 4 == 1) {
                double a = ends[0].getNorm2(), b = ends[1].getNorm2(), d = ends[1].subtract(ends[0]).getNorm2(), s = (a + b + d) / 2, sigma = Math.sqrt(1 - Math.min(1, d / s));
                if (ends[0].crossProduct(ends[1]).getZ() < 0 == posigrade) sigma = -sigma;
                time = (r.nextBoolean() ? 2.0 / 3 * (1 - sigma * sigma * sigma) : Math.acos(sigma) + sigma * Math.sqrt(1 - sigma * sigma)) / Math.sqrt(2 * mu / (s * s * s)) * (r.nextInt(5) == 0 ? -1 : 1);
            }
            if (Seeds.ODD) time = AbsoluteDate.J2000_EPOCH.shiftedBy(time).durationFrom(AbsoluteDate.J2000_EPOCH);
            var search = r.nextInt(3) == 0 ? new HouseholderParameters(2000, 1e-5, 1e-7) : new HouseholderParameters(r.nextInt(4) == 0 ? r.nextInt(5) : 50 + r.nextInt(100), Math.pow(10, -2 - 10 * r.nextDouble()), Math.pow(10, -2 - 10 * r.nextDouble()));
            int turns = r.nextInt(4) - 1;
            AbsoluteDate t = AbsoluteDate.J2000_EPOCH;
            var conditions = new LambertBoundaryConditions(t, ends[0], t.shiftedBy(time), ends[1], null);
            var solver = new LambertSolver(mu, search);
            List<LambertSolution> want = null;
            RuntimeException thrown = null;
            try { want = turns < 0 ? solver.solve(posigrade, conditions) : solver.solve(posigrade, turns, conditions); }
            catch (OrekitException | MathRuntimeException e) { thrown = e; }
            var got = RustLambert.solve(mu, search, posigrade, ends, time, turns);
            String about = "case " + i + ", " + time + " s, " + turns + " revolutions";
            synchronized (c) {
                c.problems++;
                if (want == null) c.lost++;
                if ((want == null) != (got == null) || want != null && want.size() != got.size()) { c.differ(about + ": " + want + " and " + got); return; }
                if (want == null) { c.error(about, thrown); return; }
            }
            for (int j = 0; j < want.size(); j++) {
                LambertSolution a = want.get(j);
                var b = got.get(j);
                var v = a.getBoundaryVelocities();
                boolean fine = a.getNRev() == b.revolutions() && a.getPathType() == b.path() && a.getOrbitType() == b.orbit() && a.getPosigrade() == posigrade
                    && same(v.getInitialVelocity().toArray(), b.velocities()[0].toArray()) && same(v.getTerminalVelocity().toArray(), b.velocities()[1].toArray());
                double[] x = null;
                thrown = null;
                try { x = Arrays.stream(solver.computeJacobian(conditions, v).getData()).flatMapToDouble(Arrays::stream).toArray(); } catch (OrekitException | MathRuntimeException e) { thrown = e; }
                double[] y = RustLambert.jacobian(mu, ends[0], v.getInitialVelocity(), t.shiftedBy(time).durationFrom(t));
                synchronized (c) {
                    c.solutions++; c.values += 6;
                    c.kinds.merge((a.getNRev() > 0 ? "revolutions, " : "direct, ") + a.getOrbitType() + " " + a.getPathType() + (time < 0 ? " backward" : ""), 1L, Long::sum);
                    if (!fine) c.differ(about + ": " + a + " and " + b);
                    if (x == null) c.noJacobian++; else { c.jacobians++; c.values += 48; }
                    if ((x == null) != (y == null) || x != null && !same(x, y)) c.differ(about + ": derivatives " + Arrays.toString(x) + " and " + Arrays.toString(y));
                    else if (x == null) c.error(about + ", derivatives", thrown);
                }
            }
        });
        System.out.printf("%s any settings: %,d problems, %,d solutions, none for %,d; %,d matrices of derivatives, %,d refused; %,d values; %,d differ%n%s",
            c.bad == 0 ? "PASS" : "FAIL", c.problems, c.solutions, c.lost, c.jacobians, c.noJacobian, c.values, c.bad, c.bad == 0 ? "" : "  first: " + c.first + "\n");
        System.out.println("INFO " + c.kinds);
        System.out.println("     " + RustErrors.compared());
        return c.bad;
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
                if (Seeds.ODD) {
                    double[] odd = Arrays.stream(row).map(x -> Seeds.odd(r, x)).toArray();
                    double s = (Vector3D.distance(new Vector3D(odd[0], odd[1], odd[2]), new Vector3D(odd[3], odd[4], odd[5])) + new Vector3D(odd[0], odd[1], odd[2]).getNorm() + new Vector3D(odd[3], odd[4], odd[5]).getNorm()) / 2;
                    // dates count in attoseconds
                    if (Double.isFinite(odd[6])) odd[6] = AbsoluteDate.J2000_EPOCH.shiftedBy(odd[6]).durationFrom(AbsoluteDate.J2000_EPOCH);
                    // Orekit gives a solution for every revolution that fits, so not where millions of them do
                    if (!(Math.abs(odd[6]) * Math.sqrt(2 * MU / (s * s * s)) > 1e4)) row = odd;
                }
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
            failures += solver(n / 4, p);
            // all solutions up to 3 revolutions in Rust; Orekit returns every one, so use short transfers only
            int m = 0;
            if (!Seeds.ODD) for (int i = 0; i < n && m < 20_000; i++) if (i % 200 != 3 && i % 50 != 2 && Math.abs(at(p, 7L * i + 6)) < 5000) MemorySegment.copy(p, 56L * i, p, 56L * m++, 56);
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
