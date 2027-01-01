package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.SplittableRandom;
import java.util.function.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.hipparchus.util.MathArrays;
import org.hipparchus.util.MathUtils;

import static java.lang.foreign.ValueLayout.*;

/** Compares every ported math function with Hipparchus, bit for bit, on random and special values. */
public final class MathParity {
    static final MethodHandle M1 = Native.bind("orekit_rs_math1", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    static final MethodHandle M2 = Native.bind("orekit_rs_math2", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    static final MethodHandle GEO = Native.bind("orekit_rs_geometry_probe", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS));
    static final double[] SPECIAL = {0.0, -0.0, 1, -1, 0.5, -0.5, 2, 3, 10, 1.5707963267948966, 3.141592653589793, 1e-300, -1e-300,
        Double.MIN_VALUE, Double.MAX_VALUE, -Double.MAX_VALUE, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN,
        709.5, 710, -709.5, -745, -746.5, 3294198.0, 3294199.0, 1e22, 0.99, 1.01, 0.995, 1.005, Double.MIN_NORMAL, 1 - 1e-16, 1e-320, 1.5, 2.5, -1.5, -2.5, -Double.MIN_VALUE,
        // close to multiples of pi, the last one closer than any other double
        245850922, 5371151992734.0, 428224593349304.0, 6134899525417045.0, 0x1.6ac5b262ca1ffp849};
    static int failures = 0;

    /** Same bits, or both NaN. */
    static boolean same(double a, double b) {
        Counted.values(1);
        return Double.doubleToRawLongBits(a) == Double.doubleToRawLongBits(b) || Double.isNaN(a) && Double.isNaN(b);
    }

    /** The same number, also in the sign of zero, and not NaN. */
    static boolean identical(double a, double b) { return a == b && same(a, b); }

    static double draw(SplittableRandom r, int i, double scale) {
        return switch (i & 3) {
            case 0 -> (r.nextDouble() * 2 - 1) * scale;
            case 1 -> (r.nextDouble() * 2 - 1) * 10;
            case 2 -> (r.nextDouble() * 2 - 1);
            default -> Double.longBitsToDouble(r.nextLong());
        };
    }

    static void report(String name, long bad, int n, String first) {
        if (bad > 0) failures++;
        System.out.printf("%-4s %-14s %,d values, %,d differ %s%n", bad == 0 ? "PASS" : "FAIL", name, n, bad, first);
    }

    static void one(String name, int op, int n, double scale, DoubleUnaryOperator java) throws Throwable {
        one(name, op, n, (r, i) -> i < SPECIAL.length ? SPECIAL[i] : draw(r, i, scale), java);
    }

    static void one(String name, int op, int n, BiFunction<SplittableRandom, Integer, Double> input, DoubleUnaryOperator java) throws Throwable {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment x = arena.allocate(JAVA_DOUBLE, n), out = arena.allocate(JAVA_DOUBLE, n);
            SplittableRandom r = Seeds.random(op + 1);
            for (int i = 0; i < n; i++) x.setAtIndex(JAVA_DOUBLE, i, input.apply(r, i));
            if ((int) M1.invokeExact(op, (long) n, x, out) != 0) throw new IllegalStateException(name);
            long bad = 0;
            String first = "";
            for (int i = 0; i < n; i++) {
                double in = x.getAtIndex(JAVA_DOUBLE, i), want = java.applyAsDouble(in), got = out.getAtIndex(JAVA_DOUBLE, i);
                if (!same(want, got) && bad++ == 0) first = "first: f(" + in + ") java=" + want + " rust=" + got;
            }
            report(name, bad, n, first);
        }
    }

    static void two(String name, int op, int n, double sx, double sy, DoubleBinaryOperator java) throws Throwable {
        int k = SPECIAL.length;
        pairs(name, op, n, (r, i) -> i < k * k ? new double[] {SPECIAL[i / k], SPECIAL[i % k]} : new double[] {draw(r, i, sx), draw(r, i / 4, sy)}, java);
    }

    /** Four numbers at a time, mostly ordinary ones so that they stay in the fast part, sometimes with a special one among them. */
    static double lane(SplittableRandom r, int i, double scale) {
        return i / 4 % 16 == 0 && i % 4 == r.nextInt(4) ? SPECIAL[r.nextInt(SPECIAL.length)] : (r.nextDouble() * 2 - 1) * (i / 4 % 2 == 0 ? scale : 1);
    }

    static void pairs(String name, int op, int n, BiFunction<SplittableRandom, Integer, double[]> input, DoubleBinaryOperator java) throws Throwable {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment x = arena.allocate(JAVA_DOUBLE, n), y = arena.allocate(JAVA_DOUBLE, n), out = arena.allocate(JAVA_DOUBLE, n);
            SplittableRandom r = Seeds.random(op + 100);
            for (int i = 0; i < n; i++) {
                double[] pair = input.apply(r, i);
                x.setAtIndex(JAVA_DOUBLE, i, pair[0]);
                y.setAtIndex(JAVA_DOUBLE, i, pair[1]);
            }
            if ((int) M2.invokeExact(op, (long) n, x, y, out) != 0) throw new IllegalStateException(name);
            long bad = 0;
            String first = "";
            for (int i = 0; i < n; i++) {
                double a = x.getAtIndex(JAVA_DOUBLE, i), b = y.getAtIndex(JAVA_DOUBLE, i);
                double want = java.applyAsDouble(a, b), got = out.getAtIndex(JAVA_DOUBLE, i);
                if (!same(want, got) && bad++ == 0) first = "first: f(" + a + ", " + b + ") java=" + want + " rust=" + got;
            }
            report(name, bad, n, first);
        }
    }

    static void geometry(int n) throws Throwable {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(JAVA_DOUBLE, 7), out = arena.allocate(JAVA_DOUBLE, 23);
            SplittableRandom r = Seeds.random(7);
            long bad = 0;
            String first = "";
            for (int k = 0; k < n; k++) {
                double[] p = new double[7];
                for (int i = 0; i < 7; i++) p[i] = (r.nextDouble() * 2 - 1) * (k % 2 == 0 ? 1 : 7e6);
                double apart = k % 15 == 0 ? Math.pow(10, -8 + 4 * r.nextDouble()) : 1e-9;
                if (k % 5 == 0) for (int i = 0; i < 3; i++) p[i + 3] = p[i] * (k % 10 == 0 ? -1 : 1) * (1 + apart * i);
                // no rotation at all
                if (k % 70 == 35) { System.arraycopy(p, 0, p, 3, 3); p[6] = 0; }
                // axes, where sums are zeros of either sign
                if (k % 7 == 3) for (int i = r.nextInt(3), j = r.nextInt(3), l = 0; l < 3; l++) {
                    if (l != i) p[l] = r.nextBoolean() ? 0.0 : -0.0;
                    if (l != j) p[l + 3] = r.nextBoolean() ? 0.0 : -0.0;
                }
                MemorySegment.copy(p, 0, in, JAVA_DOUBLE, 0, 7);
                GEO.invokeExact(in, out);
                Vector3D u = new Vector3D(p[0], p[1], p[2]), v = new Vector3D(p[3], p[4], p[5]);
                Rotation a = new Rotation(u, p[6], RotationConvention.VECTOR_OPERATOR), s = new Rotation(u, v);
                Rotation c = a.compose(s, RotationConvention.FRAME_TRANSFORM), d = a.composeInverse(s, RotationConvention.VECTOR_OPERATOR);
                Vector3D x = u.crossProduct(v), e = c.applyTo(v), f = d.applyInverseTo(u), l = new Vector3D(p[6], u, 2.5, v, -1.25, x);
                double[] want = {u.dotProduct(v), Vector3D.angle(u, v), u.getAlpha(), u.getDelta(), x.getX(), x.getY(), x.getZ(),
                    e.getX(), e.getY(), e.getZ(), f.getX(), f.getY(), f.getZ(), l.getX(), l.getY(), l.getZ(), c.getAngle(),
                    c.getQ0(), c.getQ1(), c.getQ2(), c.getQ3(), d.getAxis(RotationConvention.VECTOR_OPERATOR).getX(),
                    MathArrays.linearCombination(new double[] {p[0], p[1], p[2], -p[2], -p[0], -p[1]}, new double[] {p[3], p[4], p[5], p[5], p[3], p[4] * (1 + 1e-15)})};
                for (int i = 0; i < want.length; i++) {
                    double got = out.getAtIndex(JAVA_DOUBLE, i);
                    if (!same(want[i], got) && bad++ == 0) first = "first: value " + i + " java=" + want[i] + " rust=" + got;
                }
            }
            report("geometry", bad, n * 23, first);
        }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2_000_000;
        one("sin", 0, n, 1e7, FastMath::sin);
        one("cos", 1, n, 1e7, FastMath::cos);
        one("tan", 2, n, 1e7, FastMath::tan);
        one("asin", 3, n, 1, FastMath::asin);
        one("acos", 4, n, 1, FastMath::acos);
        one("atan", 5, n, 100, FastMath::atan);
        one("exp", 6, n, 750, FastMath::exp);
        one("log", 7, n, 1e9, FastMath::log);
        one("log10", 8, n, 1e9, FastMath::log10);
        one("cbrt", 9, n, 1e9, FastMath::cbrt);
        one("toRadians", 10, n, 360, FastMath::toRadians);
        one("toDegrees", 11, n, 7, FastMath::toDegrees);
        one("sinCos.sin", 12, n, 1e7, x -> FastMath.sinCos(x).sin());
        one("sinCos.cos", 13, n, 1e7, x -> FastMath.sinCos(x).cos());
        one("rint", 14, n, 1e5, FastMath::rint);
        one("floor", 15, n, 1e5, FastMath::floor);
        one("ceil", 16, n, 1e5, FastMath::ceil);
        one("sinh", 17, n, 30, FastMath::sinh);
        one("tanh", 18, n, 30, FastMath::tanh);
        one("asinh", 19, n, 1e5, FastMath::asinh);
        one("cosh", 20, n, 30, FastMath::cosh);
        one("log1p", 24, n, 1e9, FastMath::log1p);
        one("log1p, near", 24, n / 4, (r, i) -> (i % 3 == 0 ? -1 : r.nextBoolean() ? 1e-6 : -1e-6) * (1 + (i % 7 == 0 ? 1e-15 : 1e-1) * (r.nextDouble() - 0.5)), FastMath::log1p);
        two("atan2", 0, n, 1e7, 1e7, FastMath::atan2);
        two("pow", 1, n, 100, 30, FastMath::pow);
        two("hypot", 2, n, 1e7, 1e7, FastMath::hypot);
        two("normalizeAngle", 3, n, 1e4, 7, MathUtils::normalizeAngle);
        one("round", 23, n, 1e5, x -> FastMath.round(x));
        one("sin, 4 at once", 21, n, (r, i) -> lane(r, i, i % 256 < 4 ? 1e13 : i % 64 < 32 ? 1e7 : 1e4), FastMath::sin);
        one("cos, 4 at once", 22, n, (r, i) -> lane(r, i, i % 256 < 4 ? 1e13 : i % 64 < 32 ? 1e7 : 1e4), FastMath::cos);
        // where the way to compute changes
        one("log, near", 7, n / 4, (r, i) -> (r.nextBoolean() ? 1.01 : 0.99) + (r.nextDouble() - 0.5) * 0.004, FastMath::log);
        one("sin, near", 0, n / 4, (r, i) -> (r.nextBoolean() ? 1 : -1) * (3294198 + (r.nextDouble() - 0.5) * 600), FastMath::sin);
        one("cos, near", 1, n / 4, (r, i) -> 3294198 + (r.nextDouble() - 0.5) * 600, FastMath::cos);
        two("scalb", 4, n, 1e10, 2300, (x, y) -> FastMath.scalb(x, (int) y));
        // from and to the smallest and largest numbers
        pairs("scalb, limits", 4, n, (r, i) -> {
            int from = r.nextBoolean() ? r.nextInt(4) : 2043 + r.nextInt(4), to = r.nextBoolean() ? r.nextInt(-56, 4) : r.nextInt(2040, 2050);
            double x = Double.longBitsToDouble(r.nextLong(1L << 52) >> (r.nextInt(3) == 0 ? r.nextInt(52) : 0) | (long) from << 52 | (r.nextBoolean() ? 1L << 63 : 0));
            return new double[] {x, to - from};
        }, (x, y) -> FastMath.scalb(x, (int) y));
        two("whole power", 5, n, 100, 400, (x, y) -> FastMath.pow(x, (long) y));
        two("min", 6, n, 100, 30, FastMath::min);
        two("max", 7, n, 100, 30, FastMath::max);
        pairs("hypot, alike", 2, n, (r, i) -> { double x = draw(r, i, 1e7); return new double[] {x, FastMath.scalb(x * (1 + r.nextDouble()), r.nextInt(-30, 31))}; }, FastMath::hypot);
        pairs("atan2, 4 once", 8, n, (r, i) -> new double[] {lane(r, i, 1e7), lane(r, i, i % 32 < 16 ? 1e7 : 1e-3)}, FastMath::atan2);
        // large powers of numbers close to one
        pairs("pow, near one", 1, n, (r, i) -> new double[] {(r.nextInt(8) == 0 ? -1 : 1) * (1 + (r.nextInt(9) - 4) * 0x1p-53),
            (r.nextBoolean() ? 1 : -1) * FastMath.scalb(1 + r.nextDouble(), r.nextInt(48, 66))}, FastMath::pow);
        double[] exponent = {0};
        pairs("pow, 4 at once", 9, n, (r, i) -> {
            if (i % 4 == 0) exponent[0] = i % 256 == 64 ? FastMath.rint(lane(r, i, 11)) : lane(r, i, 11);
            return new double[] {i % 64 < 4 ? lane(r, i, 10) : FastMath.exp(lane(r, i, 47)), exponent[0]};
        }, FastMath::pow);
        geometry(n / 10);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " FUNCTION(S) DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
