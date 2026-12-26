package org.orekit.rust;

import java.lang.foreign.MemorySegment;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.util.*;

/**
 * Compares numbers with derivatives, and dates, time scales and what is interpolated in time with such numbers, with Hipparchus and Orekit bit for bit: the value and
 * every derivative, for all types of numbers. Then the speed.
 */
public final class FieldTimeParity {
    final EnvironmentCheck c = new EnvironmentCheck(17);

    /** A double of about a size, or one that is special. */
    double special(double size) {
        return switch (c.random.nextInt(24)) {
            case 0 -> 0.0;
            case 1 -> -0.0;
            case 2 -> c.random.nextInt(-3, 4);
            case 3 -> Math.scalb(c.uniform(-1, 1), c.random.nextInt(-300, 300));
            default -> c.uniform(-size, size);
        };
    }

    /** What hardly ever makes sense. */
    double awkward() {
        double[] all = {Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.MIN_VALUE, -Double.MIN_VALUE, Double.MAX_VALUE, 1, -1, 0, -0.0};
        return all[c.random.nextInt(all.length)];
    }

    /** Numbers whose values are within a size and whose derivatives are of any size, some of them zero. */
    double[] numbers(int kindSize, int count, double size) {
        double[] x = new double[kindSize * count];
        double slope = Math.pow(10, c.uniform(-3, 3));
        boolean odd = c.random.nextInt(12) == 0;
        for (int i = 0; i < x.length; i++) x[i] = odd && c.random.nextInt(6) == 0 ? awkward() : i % kindSize == 0 ? special(size) : c.random.nextInt(6) == 0 ? 0.0 : special(slope);
        return x;
    }

    /** All functions of numbers in the order of the Rust side. */
    static <T extends CalculusFieldElement<T>> List<T> functions(FieldKind<T> kind, T[] x, double[] p) {
        T a = x[0], b = x[1], c = x[2], d = x[3], e = x[4], f = x[5], g = x[6], h = x[7], zero = kind.field.getZero();
        int n = (int) p[3];
        FieldSinCos<T> sc = a.sinCos();
        FieldSinhCosh<T> sch = a.sinhCosh();
        T[] a2 = Arrays.copyOf(x, 2), b2 = Arrays.copyOf(x, 2), a3 = Arrays.copyOf(x, 3), b3 = Arrays.copyOf(x, 3), a4 = Arrays.copyOf(x, 4), b4 = Arrays.copyOf(x, 4);
        a2[0] = a3[0] = a4[0] = a; a2[1] = a3[1] = a4[1] = b; a3[2] = a4[2] = e; a4[3] = g;
        b2[0] = b3[0] = b4[0] = c; b2[1] = b3[1] = b4[1] = d; b3[2] = b4[2] = f; b4[3] = h;
        T[] first = Arrays.copyOf(x, 3);
        // Binary64 compares bits, all others compare numbers
        boolean same = kind.code == 0 ? a.getReal() == b.getReal() : a.equals(b);
        return List.of(
            a.add(b), a.subtract(b), a.negate(), a.multiply(b), a.divide(b), a.add(p[0]), a.subtract(p[0]), a.multiply(p[0]), a.divide(p[0]), a.getAddendum(),
            a.linearCombination(a, c, b, d), a.linearCombination(a, c, b, d, e, f), a.linearCombination(a, c, b, d, e, f, g, h),
            a.linearCombination(a2, b2), a.linearCombination(a3, b3), a.linearCombination(a4, b4),
            a.linearCombination(p[0], a, p[1], b), a.linearCombination(p[0], a, p[1], b, p[2], c), a.linearCombination(p[0], a, p[1], b, p[2], c, p[3], d),
            a.linearCombination(Arrays.copyOf(p, 3), first),
            a.square(), a.sqrt(), a.reciprocal(), kind.code == 0 ? zero.newInstance(p[0]).divide(a) : a.reciprocal().multiply(p[0]), a.cbrt(), a.rootN(n), a.rootN(2), a.rootN(3), a.exp(), a.log(), a.log10(), a.log1p(),
            a.sin(), a.cos(), sc.sin(), sc.cos(), a.tan(), a.asin(), a.acos(), a.atan(), a.atan2(b), a.sinh(), a.cosh(), sch.sinh(), sch.cosh(), a.tanh(), a.asinh(),
            a.pow(p[1]), a.pow(n), a.pow(b), kind.power(p[2], a), a.hypot(b), a.remainder(b), a.remainder(p[0]),
            a.copySign(b), a.copySign(p[0]), a.scalb(n), a.abs(), a.toDegrees(), a.toRadians(),
            a.floor(), a.ceil(), a.rint(), a.sign(), FastMath.ulp(a), zero.newInstance(a.norm()), zero.newInstance(a.isZero() ? 1 : 0),
            zero.newInstance((a.isSmall(b, p[1]) ? 1 : 0) + (same ? 2 : 0)),
            a.subtract(b).abs(), a.linearCombination(Arrays.copyOf(x, 1), Arrays.copyOfRange(x, 1, 2)));
    }

    <T extends CalculusFieldElement<T>> void numbers(FieldKind<T> kind, int n) {
        double[][] x = new double[n][], p = new double[n][];
        for (int i = 0; i < n; i++) {
            x[i] = numbers(kind.size, 8, i % 23 == 4 ? 1e200 : i % 23 == 5 ? 1e-200 : i % 3 == 0 ? 1 : i % 3 == 1 ? 30 : 1e5);
            // numbers that differ little, or not at all
            if (i % 11 == 0) {
                System.arraycopy(x[i], 0, x[i], kind.size, kind.size);
                int k = kind.size + c.random.nextInt(kind.size);
                if (i % 2 == 0) x[i][k] = c.random.nextBoolean() ? Math.nextUp(x[i][k]) : Math.nextUp(Math.nextUp(x[i][k]));
            }
            // infinities that cancel
            if (i % 97 == 0) x[i][0] = x[i][kind.size] = Double.POSITIVE_INFINITY;
            // hyperbolic cosines that FastMath rounds in two ways, alone and together with the sine
            if (i % 19 == 7) do x[i][0] = c.uniform(0.1, 0.25); while (FastMath.cosh(x[i][0]) == FastMath.sinhCosh(x[i][0]).cosh());
            // products that cancel
            if (i % 13 == 0) { System.arraycopy(x[i], 0, x[i], 3 * kind.size, kind.size); for (int k = 0; k < kind.size; k++) x[i][2 * kind.size + k] = -x[i][kind.size + k]; }
            p[i] = new double[] {special(9), i % 5 == 0 ? c.random.nextInt(-3, 4) : special(3), i % 17 == 0 ? 0 : Math.abs(special(4)), i % 7 == 0 ? 2 : c.random.nextInt(1, 9) * (c.random.nextInt(4) == 0 ? -1 : 1)};
            if (i % 40 == 0) p[i][c.random.nextInt(3)] = awkward();
        }
        MemorySegment xs = c.rows(n, i -> x[i]), ps = c.rows(n, i -> p[i]), out = c.allocate((long) n * FieldKind.functions() * kind.size);
        kind.functions(n, xs, ps, out);
        c.compare("numbers, " + kind.name, n, out, i -> kind.row(functions(kind, read(kind, x[i], 8), p[i])));
    }

    static <T extends CalculusFieldElement<T>> T[] read(FieldKind<T> kind, double[] x, int count) {
        T[] all = MathArrays.buildArray(kind.field, count);
        for (int k = 0; k < count; k++) all[k] = kind.read(x, k * kind.size);
        return all;
    }

    <T extends CalculusFieldElement<T>> void speedOfNumbers(FieldKind<T> kind) {
        int n = 2_000;
        double[][] x = new double[n][], p = new double[n][];
        for (int i = 0; i < n; i++) {
            x[i] = new double[8 * kind.size];
            for (int k = 0; k < x[i].length; k++) x[i][k] = c.uniform(0.1, 0.9);
            p[i] = new double[] {1.5, 2.5, 3.5, 5};
        }
        MemorySegment xs = c.rows(n, i -> x[i]), ps = c.rows(n, i -> p[i]), out = c.allocate((long) n * FieldKind.functions() * kind.size);
        List<T[]> all = Arrays.stream(x).map(row -> read(kind, row, 8)).toList();
        EnvironmentCheck.speed("all functions of numbers, " + kind.name, n, () -> {
            double sum = 0;
            for (int i = 0; i < n; i++) sum += functions(kind, all.get(i), p[i]).get(4).getReal();
            if (sum == 1) throw new IllegalStateException();
        }, () -> kind.functions(n, xs, ps, out));
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? 10 * Integer.parseInt(args[0]) : 20_000;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("numbers", "dates", "orientation", "interpolation", "clocks");
        FieldTimeParity p = new FieldTimeParity();
        if (parts.contains("numbers")) for (FieldKind<?> kind : FieldKind.all()) p.numbers(kind, n);
        // dates need the leap seconds
        FieldDateCases dates = parts.equals(List.of("numbers")) ? null : new FieldDateCases(p);
        if (parts.contains("dates")) for (FieldKind<?> kind : FieldKind.all()) dates.dates(kind, n);
        if (parts.contains("orientation")) for (FieldKind<?> kind : FieldKind.all()) dates.orientation(kind, n / 20);
        FieldInterpolationCases others = new FieldInterpolationCases(p);
        if (parts.contains("interpolation")) for (FieldKind<?> kind : FieldKind.all()) others.interpolate(kind, n / 10);
        if (parts.contains("clocks")) { for (FieldKind<?> kind : FieldKind.all()) others.clocks(kind, n / 5); others.parameters(n / 20); }
        if (args.length == 0) for (FieldKind<?> kind : FieldKind.all()) { p.speedOfNumbers(kind); dates.speed(kind); others.speed(kind); }
        p.c.finish();
    }
}
