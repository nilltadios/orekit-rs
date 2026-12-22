package org.orekit.rust;

import java.util.SplittableRandom;
import java.util.function.DoubleUnaryOperator;
import org.hipparchus.util.FastMath;
import org.orekit.time.TimeOffset;

/** Reproduces, with Java code only, the upstream issues listed in docs/UPSTREAM-FINDINGS.md. */
public final class UpstreamFindings {
    static void worst(String name, double scale, DoubleUnaryOperator fast, DoubleUnaryOperator strict) {
        SplittableRandom r = new SplittableRandom(1);
        double worst = 0, at = 0;
        for (int i = 0; i < 3_000_000; i++) {
            double x = (r.nextDouble() * 2 - 1) * scale, a = fast.applyAsDouble(x), b = strict.applyAsDouble(x);
            double ulps = Math.abs(a - b) / Math.ulp(b);
            if (ulps > worst) { worst = ulps; at = x; }
        }
        System.out.printf("ulp   %-6s |x|<%-7.0e largest difference from StrictMath: %.0f ulp at %s%n", name, scale, worst, at);
    }

    public static void main(String[] args) {
        System.out.println("F1    FastMath.rint(-0.5) = " + FastMath.rint(-0.5) + ", Math.rint(-0.5) = " + Math.rint(-0.5));
        TimeOffset tiny = new TimeOffset(-1e-20);
        System.out.println("F2    new TimeOffset(-1e-20) = " + tiny.getSeconds() + " s + " + tiny.getAttoSeconds() + " as; isZero = " + tiny.isZero()
            + ", toDouble = " + tiny.toDouble() + ", equals ZERO = " + tiny.equals(TimeOffset.ZERO) + ", compareTo ZERO = " + tiny.compareTo(TimeOffset.ZERO));
        TimeOffset neg = new TimeOffset(-1L, 999_999_999_999_999_999L);
        System.out.println("F3    (-1 as) / 2 = " + neg.divide(2).getSeconds() + " s + " + neg.divide(2).getAttoSeconds() + " as; (-1 s) / 3 = "
            + new TimeOffset(-1L, 0L).divide(3).getSeconds() + " s + " + new TimeOffset(-1L, 0L).divide(3).getAttoSeconds() + " as");
        for (double s : new double[] {1, 1e4, 1e9, 1e15}) {
            worst("sin", s, FastMath::sin, StrictMath::sin);
            worst("cos", s, FastMath::cos, StrictMath::cos);
        }
        worst("tan", 1, FastMath::tan, StrictMath::tan);
        worst("atan", 10, FastMath::atan, StrictMath::atan);
        worst("exp", 100, FastMath::exp, StrictMath::exp);
        worst("log", 1e6, x -> FastMath.log(Math.abs(x)), x -> StrictMath.log(Math.abs(x)));
        worst("cbrt", 1e6, FastMath::cbrt, StrictMath::cbrt);
    }
}
