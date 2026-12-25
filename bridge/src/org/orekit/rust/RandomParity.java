package org.orekit.rust;

import java.util.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.linear.MatrixUtils;
import org.hipparchus.random.*;
import org.orekit.rust.RustRandom.Kind;

/** Compares random numbers with Hipparchus's Well19937a, and errors made of normal numbers with its CorrelatedRandomVectorGenerator, bit for bit. */
public final class RandomParity {
    static long bad;

    static void check(String name, double[] want, double[] got, String what) {
        for (int k = 0; k < want.length; k++) if (Double.doubleToLongBits(want[k]) != Double.doubleToLongBits(got[k]) && bad++ < 5) System.out.printf("  %s, %s, value %d: Hipparchus %s, Rust %s%n", name, what, k, want[k], got[k]);
    }

    static long generator(int n) {
        var r = new SplittableRandom(1);
        long values = 0, before = bad;
        for (int i = 0; i < n; i++) {
            // seeds as one long number, and as words, often more than there is room for: of the last one that is used only one bit matters
            long whole = i < 4 ? new long[] {0, 1, -1, Long.MIN_VALUE}[i] : r.nextLong();
            int[] seed = i % 2 == 0 || i < 4 ? new int[] {(int) (whole >>> 32), (int) whole} : r.ints(i % 4 == 1 ? r.nextInt(625, 700) : 1 + r.nextInt(5)).toArray();
            for (Kind kind : Kind.values()) {
                var java = i % 2 == 0 || i < 4 ? new Well19937a(whole) : new Well19937a(seed);
                double[] want = new double[1500];
                for (int k = 0; k < want.length; k++) want[k] = switch (kind) { case WORD -> Integer.toUnsignedLong(java.nextInt()); case NUMBER -> java.nextDouble(); case NORMAL -> java.nextGaussian(); };
                check("generator " + i, want, RustRandom.numbers(seed, kind, want.length), kind.name());
                values += want.length;
            }
        }
        System.out.printf("%-4s WELL19937a: %,d numbers of %d seeds, %,d differ%n", bad == before ? "PASS" : "FAIL", values, n, bad - before);
        return bad - before;
    }

    /** A covariance, sometimes of numbers that depend on each other, with equal variances, with a tiny or negative rest, or of another matrix. */
    static double[][] covariance(SplittableRandom r, int i, int n) {
        int rank = i % 3 == 0 ? 1 + r.nextInt(n) : n;
        double[][] a = new double[n][rank], c = new double[n][n];
        for (double[] row : a) { double size = Math.pow(10, r.nextInt(-3, 4)); for (int k = 0; k < rank; k++) row[k] = i % 7 == 0 ? r.nextInt(-2, 3) : size * (r.nextDouble() - 0.5); }
        for (int j = 0; j < n; j++) for (int k = 0; k < n; k++) for (int l = 0; l < rank; l++) c[j][k] += a[j][l] * a[k][l];
        if (i % 11 == 0) c[r.nextInt(n)][r.nextInt(n)] += r.nextDouble() - 0.5;
        if (i % 13 == 0) for (int k = 0, j = r.nextInt(n); k < n; k++) c[j][k] = c[k][j] = 0;
        return c;
    }

    static long errors(int n) {
        var r = new SplittableRandom(2);
        long values = 0, before = bad;
        int none = 0, fewer = 0;
        for (int i = 0; i < n; i++) {
            int size = 1 + r.nextInt(8);
            double[] mean = r.doubles(size, -5, 5).toArray(), normal = new Random(i).doubles(5 * size).map(x -> 4 * x - 2).toArray();
            double[][] c = covariance(r, i, size);
            double small = r.nextInt(3) == 0 ? 0 : Math.pow(10, -r.nextInt(1, 14));
            int[] used = {0};
            CorrelatedRandomVectorGenerator java;
            try { java = new CorrelatedRandomVectorGenerator(mean, MatrixUtils.createRealMatrix(c), small, () -> normal[used[0]++]); } catch (MathRuntimeException e) { java = null; none++; }
            var rust = RustRandom.errors(mean, c, small, normal);
            if (java == null || rust == null) {
                if ((java == null) != (rust == null) && bad++ < 5) System.out.printf("  errors %d: Hipparchus has %s, Rust %s%n", i, java == null ? "none" : "some", rust == null ? "none" : "some");
                continue;
            }
            double[] want = new double[5 * size + 1];
            for (int k = 0; k < 5; k++) System.arraycopy(java.nextVector(), 0, want, k * size, size);
            want[5 * size] = java.getRank();
            if (java.getRank() < size) fewer++;
            double[] got = Arrays.copyOf(rust.vectors(), 5 * size + 1);
            got[5 * size] = rust.rank();
            check("errors " + i, want, got, "size " + size);
            values += want.length;
        }
        System.out.printf("%-4s errors with a covariance: %,d values of %,d covariances, %,d differ (%,d of lower rank, Hipparchus refuses %,d)%n", bad == before ? "PASS" : "FAIL", values, n, bad - before, fewer, none);
        return bad - before;
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1_000;
        long failures = generator(n) + errors(20 * n);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
