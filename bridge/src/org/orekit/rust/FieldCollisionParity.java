package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Supplier;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.integration.*;
import org.hipparchus.special.Erf;
import org.orekit.ssa.collision.shorttermencounter.probability.twod.*;
import org.orekit.ssa.metrics.FieldProbabilityOfCollision;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares 2D short-term encounter probability of collision methods with derivatives ({@code Chan1997}, {@code Alfriend1999},
 * {@code Alfriend1999Max}, {@code Laas2015}, {@code Alfano2005}, {@code Patera2005}, custom {@code Laas2015} limits,
 * custom {@code Patera2005} integrators/limits, squared Mahalanobis distance, and Hipparchus' {@code Erf.erf(T)})
 * against Orekit bit for bit across all {@link FieldKind}s, then times each method.
 */
public final class FieldCollisionParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_collision_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle METHODS = Native.bind("orekit_rs_field_collision_methods",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle METHOD = Native.bind("orekit_rs_field_collision_method",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FIELD_ERF = Native.bind("orekit_rs_field_erf",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));

    private static final int GIVEN = count(0), RESULTS = count(1), DOUBLES = count(2), INTS = count(3), PROBABILITY = count(4);

    private static final String[] METHOD_NAMES = {"Chan1997", "Alfriend1999", "Alfriend1999Max", "Laas2015", "Alfano2005", "Patera2005"};
    private static final ShortTermEncounter2DPOCMethod[] OREKIT_METHODS = {
        new Chan1997(), new Alfriend1999(), new Alfriend1999Max(), new Laas2015(), new Alfano2005(), new Patera2005()
    };

    private static final String KIND = System.getProperty("kind", "");

    private final EnvironmentCheck c = new EnvironmentCheck(41);

    private static int count(int what) {
        try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private static List<FieldKind<?>> kinds() {
        return FieldKind.all().stream().filter(k -> k.name.startsWith(KIND)).toList();
    }

    private record Case(double[] x, double[] doubles, int[] ints) { }

    private static final double[] AWKWARD = {0.0, -0.0, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, 1e-170, -1e-170, 1e170, -1.0, 1.0, Double.MIN_VALUE};

    private double awkward() { return AWKWARD[c.random.nextInt(AWKWARD.length)]; }

    /** Fills a row of 5 field numbers with values [xm, ym, sx, sy, r] and varied derivatives. */
    private double[] pack(int kindSize, double xm, double ym, double sx, double sy, double r, boolean zeroDerivs) {
        double[] row = new double[GIVEN * kindSize];
        double[] vals = {xm, ym, sx, sy, r};
        double scale = Math.pow(10, c.uniform(-3, 2));
        boolean odd = !zeroDerivs && c.random.nextInt(15) == 0;
        for (int k = 0; k < GIVEN; k++) {
            row[k * kindSize] = vals[k];
            if (!zeroDerivs) {
                for (int d = 1; d < kindSize; d++) {
                    row[k * kindSize + d] = odd && c.random.nextInt(6) == 0 ? awkward() : c.random.nextInt(5) == 0 ? 0.0 : c.uniform(-scale, scale);
                }
            }
        }
        return row;
    }

    private Case makeCase(int kindSize, int i) {
        double xm, ym, sx, sy, r;
        double laasAcc = 1e-30;
        int laasTerms = 37_000;
        int intKind = i % 4;
        double relAcc = 1e-6, absAcc = 1e-15;
        int minIt = 3, maxIt = intKind == 3 ? 32 : 64, maxEval = 50_000;
        boolean zeroDerivs = false;

        switch (i) {
            case 0 -> { // miss distance 0, equal sigmas (inside hardbody, Alfano hits M=10000 cap)
                xm = 0.0; ym = 0.0; sx = 50.0; sy = 50.0; r = 5.0;
                intKind = 0; maxEval = 50_000;
            }
            case 1 -> { // miss distance 0, small radius, Patera special case |miss - r| <= 0.1
                xm = 0.0; ym = 0.0; sx = 20.0; sy = 30.0; r = 0.05;
                intKind = 1;
            }
            case 2 -> { // |miss - r| <= 0.1 exact boundary special case, non-zero xm, ym
                xm = 3.0; ym = 4.0; sx = 15.0; sy = 40.0; r = 5.02;
                intKind = 2; relAcc = 1e-5; absAcc = 1e-12; minIt = 4; maxIt = 20;
            }
            case 3 -> { // inside hardbody: miss < r - 0.1, probability near 1
                xm = 2.0; ym = -3.0; sx = 10.0; sy = 15.0; r = 60.0;
                intKind = 3; relAcc = 1e-7; absAcc = 1e-14; minIt = 3; maxIt = 16;
            }
            case 4 -> { // very unequal sigmas (ratio 1000:1)
                xm = 5.0; ym = 200.0; sx = 1.0; sy = 1000.0; r = 2.0;
                laasAcc = 1e-12; laasTerms = 200; intKind = 0;
            }
            case 5 -> { // equal sigmas, tiny radius, probability near 0
                xm = 500.0; ym = -300.0; sx = 100.0; sy = 100.0; r = 1e-3;
                laasAcc = 1e-5; laasTerms = 50; // triggers Laas u0 - l0 <= accuracy
                intKind = 1; minIt = 2; maxIt = 12;
            }
            case 6 -> { // large radius, probability very near 1, Laas rescaling (sum > 1e10) and u0 > 1
                xm = 5.0; ym = 5.0; sx = 5.0; sy = 8.0; r = 40.0;
                laasAcc = 1e-20; laasTerms = 500; intKind = 3;
            }
            case 7 -> { // Chan M = 3 regime (u <= 0.01 || v <= 1)
                xm = 10.0; ym = 5.0; sx = 100.0; sy = 120.0; r = 5.0;
                intKind = 0; minIt = 5; maxIt = 64;
            }
            case 8 -> { // Chan M = 10 regime (0.01 < u <= 1 || 1 < v <= 9)
                xm = 60.0; ym = 40.0; sx = 40.0; sy = 60.0; r = 20.0;
                intKind = 1; minIt = 3; maxIt = 64;
            }
            case 9 -> { // Chan M = 20 regime (1 < u <= 25 || 9 < v <= 25)
                xm = 120.0; ym = 120.0; sx = 35.0; sy = 45.0; r = 50.0;
                intKind = 2; minIt = 3; maxIt = 64;
            }
            case 10 -> { // Chan M = 60 regime (u > 25 && v > 25)
                xm = 200.0; ym = 250.0; sx = 30.0; sy = 40.0; r = 200.0;
                intKind = 3; minIt = 3; maxIt = 32;
            }
            case 11 -> { // Alfano intermediate M (10 < M < 10000), also Laas custom small maxTerms = 2
                xm = 15.0; ym = 10.0; sx = 4.0; sy = 6.0; r = 18.0;
                laasAcc = 1e-30; laasTerms = 2; intKind = 0; maxEval = 15; // maxEval too small -> failure
            }
            case 12 -> { // Alfano M = 10000 cap (without xm=ym=0): 5*r / min(sx, sy, miss) >= 10000
                xm = 0.01; ym = 0.01; sx = 20.0; sy = 30.0; r = 35.0;
                laasAcc = 1e-30; laasTerms = 4; intKind = 1; minIt = 1; maxIt = 10; // Simpson minIt=1 -> NPE/None
            }
            case 13 -> { // Singular covariance: sigma_x = 0
                xm = 10.0; ym = 5.0; sx = 0.0; sy = 50.0; r = 5.0; zeroDerivs = true;
                intKind = 0;
            }
            case 14 -> { // Singular covariance: sigma_y = 0
                xm = 10.0; ym = 5.0; sx = 50.0; sy = 0.0; r = 5.0; zeroDerivs = true;
                intKind = 2;
            }
            case 15 -> { // Out-of-range probability > 1 for Alfriend1999 / Alfriend1999Max
                xm = 1.0; ym = 1.0; sx = 5.0; sy = 5.0; r = 20.0;
                laasAcc = 1e-30; laasTerms = 0; intKind = 3; maxIt = 33; // invalid Romberg maxIt > 32
            }
            case 16 -> { // Negative radius -> triggers negative probability out of [0, 1]
                xm = 10.0; ym = 20.0; sx = 30.0; sy = 40.0; r = -5.0;
                intKind = 0; minIt = 0; maxIt = 10; // invalid minIt <= 0
            }
            case 17 -> { // sigmaX > sigmaY (non-standard order)
                xm = 25.0; ym = -15.0; sx = 80.0; sy = 20.0; r = 10.0;
                intKind = 2; minIt = 5; maxIt = 5; // invalid maxIt <= minIt
            }
            case 18 -> { // Alfano erf argument == 0 (ym == radius) and negative xm, ym
                xm = -12.0; ym = 8.0; sx = 25.0; sy = 35.0; r = 8.0;
                intKind = 3; relAcc = 1e-9; absAcc = 1e-15; minIt = 4; maxIt = 20;
            }
            case 19 -> { // Alfano |erf arg| > 40 branch
                xm = 1.0; ym = 5000.0; sx = 50.0; sy = 10.0; r = 5.0;
                intKind = 0; maxEval = 0; // 0 evals -> failure
            }
            case 20 -> { // Very small probability (underflow / near 0)
                xm = 800.0; ym = 600.0; sx = 20.0; sy = 25.0; r = 1.0;
                laasAcc = 1e-30; laasTerms = 1000; intKind = 1;
            }
            case 21 -> { // Laas rescaling in the first 4 terms (alpha0 * r^2 > 1e10 -> very tiny sigma, huge r)
                xm = 0.001; ym = 0.002; sx = 1e-4; sy = 2e-4; r = 50.0;
                laasAcc = 1e-30; laasTerms = 50; intKind = 0; maxEval = 100;
            }
            case 22 -> { // Laas rescaling in main loop + negative derivatives
                xm = 10.0; ym = 2.0; sx = 2.0; sy = 4.0; r = 15.0;
                laasAcc = 1e-25; laasTerms = 400; intKind = 1; relAcc = 1e-8; absAcc = 1e-15;
            }
            case 23 -> { // Patera special case right on +0.099 and -0.099 edges
                xm = 10.0; ym = 0.0; sx = 30.0; sy = 60.0; r = 10.099;
                intKind = 2; relAcc = 1e-6; absAcc = 1e-15; minIt = 3; maxIt = 64;
            }
            case 24 -> { // Patera special case right on -0.099 edge
                xm = 0.0; ym = -10.0; sx = 25.0; sy = 50.0; r = 9.901;
                intKind = 3; relAcc = 1e-6; absAcc = 1e-15; minIt = 3; maxIt = 32;
            }
            case 25 -> { // Exact zero radius (returns NaN in Alfriend1999Max if xm=ym=0)
                xm = 0.0; ym = 0.0; sx = 25.0; sy = 35.0; r = 0.0;
                intKind = 0;
            }
            case 26 -> { // MidPoint integrator max_iterations exhaustion
                xm = 50.0; ym = 30.0; sx = 20.0; sy = 150.0; r = 8.0;
                intKind = 2; relAcc = 1e-14; absAcc = 1e-30; minIt = 2; maxIt = 4; maxEval = 50_000;
            }
            case 27 -> { // Romberg integrator max_iterations exhaustion
                xm = 50.0; ym = 30.0; sx = 20.0; sy = 150.0; r = 8.0;
                intKind = 3; relAcc = 1e-14; absAcc = 1e-30; minIt = 2; maxIt = 4; maxEval = 50_000;
            }
            case 28 -> { // Trapezoid integrator max_iterations exhaustion
                xm = 50.0; ym = 30.0; sx = 20.0; sy = 150.0; r = 8.0;
                intKind = 0; relAcc = 1e-14; absAcc = 1e-30; minIt = 2; maxIt = 4; maxEval = 50_000;
            }
            case 29 -> { // Simpson integrator max_iterations exhaustion
                xm = 50.0; ym = 30.0; sx = 20.0; sy = 150.0; r = 8.0;
                intKind = 1; relAcc = 1e-14; absAcc = 1e-30; minIt = 2; maxIt = 4; maxEval = 50_000;
            }
            case 30 -> { // Negative maxEval -> failure
                xm = 20.0; ym = 15.0; sx = 40.0; sy = 60.0; r = 5.0;
                intKind = 0; maxEval = -1;
            }
            case 31 -> { // NaN input
                xm = Double.NaN; ym = 10.0; sx = 30.0; sy = 40.0; r = 5.0;
                intKind = 0;
            }
            default -> {
                // Broad random coverage across scales, aspect ratios, inside/outside/boundary of hardbody, and integrator settings
                double scale = Math.pow(10, c.uniform(0.3, 3.3));
                sx = scale * Math.pow(10, c.uniform(-1.0, 0.2));
                sy = sx * Math.pow(10, c.uniform(0.0, 1.5));
                if (c.random.nextInt(10) == 0) sy = sx; // equal sigmas
                if (c.random.nextInt(15) == 0) { double tmp = sx; sx = sy; sy = tmp; } // swapped sigmas
                r = Math.pow(10, c.uniform(-1.5, 2.0));
                double angle = c.uniform(-Math.PI, Math.PI);
                double miss = switch (i % 12) {
                    case 0 -> r + c.uniform(-0.095, 0.095); // Patera special case
                    case 1 -> r * c.uniform(0.05, 0.8); // inside hardbody
                    case 2 -> sx * c.uniform(3.0, 9.0); // very small probability
                    default -> Math.pow(10, c.uniform(-0.5, 3.0));
                };
                if (miss < 0) miss = 0;
                xm = miss * Math.cos(angle);
                ym = miss * Math.sin(angle);
                // Most random cases keep Alfano's M small, so that the comparison is fast; the others reach any M up to its limit
                double minDenom = Math.min(Math.min(sx, sy), Math.hypot(xm, ym));
                if (r * 5.0 / minDenom > 800.0 && c.random.nextInt(100) != 0) r = minDenom * c.uniform(0.1, 40.0);

                laasAcc = Math.pow(10, -c.random.nextInt(5, 31));
                laasTerms = c.random.nextInt(8) == 0 ? c.random.nextInt(-2, 7) : new int[] {3, 10, 50, 500, 37_000}[c.random.nextInt(5)];
                intKind = c.random.nextInt(4);
                relAcc = Math.pow(10, -c.random.nextInt(3, 9));
                absAcc = Math.pow(10, -c.random.nextInt(8, 16));
                minIt = c.random.nextInt(2, 6);
                maxIt = intKind == 3 ? c.random.nextInt(minIt + 1, 20) : c.random.nextInt(minIt + 1, 25);
                maxEval = new int[] {30, 200, 2000, 50_000}[c.random.nextInt(4)];
                switch (c.random.nextInt(40)) {
                    case 0 -> { minIt = 1; maxIt = c.random.nextInt(2, 10); } // Simpson's rule fails, the others work
                    case 1 -> { minIt = c.random.nextInt(-1, 4); maxIt = c.random.nextInt(-1, 6); } // some are invalid
                    case 2 -> maxIt = c.random.nextInt(30, 67); // some are above the limits, which are 32 and 64
                    case 3 -> maxEval = c.random.nextInt(-2, 12); // between the evaluations of the first stages
                    case 4 -> { if (c.random.nextBoolean()) relAcc = awkward(); else absAcc = awkward(); maxEval = 2000; }
                    case 5 -> {
                        double odd = awkward();
                        switch (c.random.nextInt(6)) { case 0 -> xm = odd; case 1 -> ym = odd; case 2 -> sx = odd; case 3 -> sy = odd; case 4 -> r = odd; default -> laasAcc = odd; }
                    }
                    case 6 -> { minIt = c.random.nextInt(2, 6); maxIt = minIt; relAcc = 0.5; } // would converge at once if it were allowed
                    case 7 -> { // around the limits between the numbers of terms of Chan's method, with a large radius
                        double v = new int[] {1, 9, 25}[c.random.nextInt(3)] + c.uniform(-0.9, 0.5);
                        xm = sx * Math.sqrt(v) * Math.cos(angle);
                        ym = sy * Math.sqrt(v) * Math.sin(angle);
                        r = Math.sqrt(sx * sy) * c.uniform(1.0, 6.0);
                    }
                    default -> { }
                }
            }
        }
        return new Case(pack(kindSize, xm, ym, sx, sy, r, zeroDerivs), new double[] {laasAcc, relAcc, absAcc}, new int[] {laasTerms, intKind, minIt, maxIt, maxEval});
    }

    private static <T extends CalculusFieldElement<T>> void putProb(FieldKind<T> kind, List<T> out, Supplier<FieldProbabilityOfCollision<T>> s) {
        T zero = kind.field.getZero(), one = kind.field.getOne(), nan = zero.newInstance(Double.NaN);
        try {
            FieldProbabilityOfCollision<T> p = s.get();
            out.add(one);
            out.add(p.getValue());
            out.add(p.getLowerLimit());
            out.add(p.getUpperLimit());
        } catch (RuntimeException e) {
            out.add(zero);
            out.add(nan);
            out.add(nan);
            out.add(nan);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putOne(FieldKind<T> kind, List<T> out, Supplier<T> s) {
        T zero = kind.field.getZero(), one = kind.field.getOne(), nan = zero.newInstance(Double.NaN);
        try {
            T v = s.get();
            out.add(one);
            out.add(v);
        } catch (RuntimeException e) {
            out.add(zero);
            out.add(nan);
        }
    }

    private static <T extends CalculusFieldElement<T>> FieldUnivariateIntegrator<T> makeIntegrator(
        FieldKind<T> kind, int intKind, double relAcc, double absAcc, int minIt, int maxIt
    ) {
        return switch (intKind) {
            case 0 -> new FieldTrapezoidIntegrator<>(kind.field, relAcc, absAcc, minIt, maxIt);
            case 1 -> new FieldSimpsonIntegrator<>(kind.field, relAcc, absAcc, minIt, maxIt);
            case 2 -> new FieldMidPointIntegrator<>(kind.field, relAcc, absAcc, minIt, maxIt);
            case 3 -> new FieldRombergIntegrator<>(kind.field, relAcc, absAcc, minIt, maxIt);
            default -> throw new IllegalArgumentException("integrator " + intKind);
        };
    }

    private static <T extends CalculusFieldElement<T>> double[] orekitAll(FieldKind<T> kind, Case item) {
        T[] x = FieldTimeParity.read(kind, item.x, GIVEN);
        T xm = x[0], ym = x[1], sx = x[2], sy = x[3], r = x[4];
        List<T> out = new ArrayList<>(RESULTS);
        for (ShortTermEncounter2DPOCMethod m : OREKIT_METHODS) {
            putProb(kind, out, () -> m.compute(xm, ym, sx, sy, r));
        }
        putProb(kind, out, () -> new Laas2015(item.doubles[0], item.ints[0]).compute(xm, ym, sx, sy, r));
        putProb(kind, out, () -> {
            FieldUnivariateIntegrator<T> integrator = makeIntegrator(kind, item.ints[1], item.doubles[1], item.doubles[2], item.ints[2], item.ints[3]);
            return new Patera2005().compute(xm, ym, sx, sy, r, integrator, item.ints[4]);
        });
        putOne(kind, out, () -> FieldShortTermEncounter2DDefinition.computeSquaredMahalanobisDistance(xm, ym, sx, sy));
        return kind.row(out);
    }

    private <T extends CalculusFieldElement<T>> void compareErf(FieldKind<T> kind, int n) {
        double[] special = {0.0, -0.0, 1e-12, -1e-12, 0.5, -0.5, 1.0, -1.0, Math.sqrt(1.5), -Math.sqrt(1.5),
            Math.nextDown(Math.sqrt(1.5)), Math.nextUp(Math.sqrt(1.5)), 2.0, -2.0, 5.0, -5.0, 39.9, 40.0, 40.1, -40.0, -40.1,
            Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN};
        int count = Math.max(n, special.length);
        double[][] rows = new double[count][kind.size];
        for (int i = 0; i < count; i++) {
            rows[i][0] = i < special.length ? special[i] : i % 4 == 0 ? (c.random.nextBoolean() ? 1 : -1) * Math.pow(10, c.uniform(-200, 1.7)) : c.uniform(-10.0, 10.0);
            for (int d = 1; d < kind.size; d++) rows[i][d] = i % 15 == 0 && c.random.nextInt(6) == 0 ? awkward() : c.random.nextInt(5) == 0 ? 0.0 : c.uniform(-2.0, 2.0);
        }
        MemorySegment xs = c.rows(count, i -> rows[i]);
        MemorySegment out = c.allocate((long) count * 2 * kind.size);
        try { FIELD_ERF.invokeExact(kind.code, (long) count, xs, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        c.compare("field erf, " + kind.name, count, out, i -> {
            T v = kind.read(rows[i], 0);
            List<T> res = new ArrayList<>(2);
            putOne(kind, res, () -> Erf.erf(v));
            return kind.row(res);
        });
    }

    private <T extends CalculusFieldElement<T>> void compareMethods(FieldKind<T> kind, int n) {
        Case[] items = new Case[n];
        for (int i = 0; i < n; i++) items[i] = makeCase(kind.size, i);
        MemorySegment xs = c.rows(n, i -> items[i].x);
        MemorySegment ds = c.rows(n, i -> items[i].doubles);
        MemorySegment is = c.arena.allocate(4L * n * INTS, 4);
        for (int i = 0; i < n; i++) MemorySegment.copy(items[i].ints, 0, is, JAVA_INT, 4L * i * INTS, INTS);
        MemorySegment out = c.allocate((long) n * RESULTS * kind.size);
        try { METHODS.invokeExact(kind.code, (long) n, xs, ds, is, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        c.compare("2D collision methods, " + kind.name, n, out, i -> orekitAll(kind, items[i]));
    }

    private <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) {
        int n = 400;
        double[][] raw = new double[n][];
        for (int i = 0; i < n; i++) {
            double sx = c.uniform(15.0, 80.0);
            double sy = sx * c.uniform(1.0, 4.0);
            double r = c.uniform(1.0, 15.0);
            double xm = c.uniform(-100.0, 100.0);
            double ym = c.uniform(-100.0, 100.0);
            raw[i] = pack(kind.size, xm, ym, sx, sy, r, false);
        }
        MemorySegment xs = c.rows(n, i -> raw[i]);
        MemorySegment out = c.allocate((long) n * PROBABILITY * kind.size);
        List<T[]> inputs = Arrays.stream(raw).map(row -> FieldTimeParity.read(kind, row, GIVEN)).toList();
        for (int m = 0; m < OREKIT_METHODS.length; m++) {
            final int methodId = m;
            ShortTermEncounter2DPOCMethod orekit = OREKIT_METHODS[m];
            // Alfano2005 is heavier per call; use 100 items so timing finishes quickly
            int count = m == 4 ? 100 : n;
            EnvironmentCheck.speed(METHOD_NAMES[m] + ", " + kind.name, count, () -> {
                double sum = 0;
                for (int i = 0; i < count; i++) {
                    T[] v = inputs.get(i);
                    try { sum += orekit.compute(v[0], v[1], v[2], v[3], v[4]).getValue().getReal(); } catch (RuntimeException e) { }
                }
                if (sum == -999) throw new IllegalStateException();
            }, () -> {
                try {
                    int err = (int) METHOD.invokeExact(kind.code, methodId, (long) count, xs, out);
                    if (err != 0) throw new IllegalStateException("method " + methodId);
                } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            });
        }
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 300;
        FieldCollisionParity p = new FieldCollisionParity();
        for (FieldKind<?> kind : kinds()) {
            p.compareErf(kind, Math.max(n, 200));
            p.compareMethods(kind, n);
        }
        if (args.length == 0) {
            for (FieldKind<?> kind : List.of(FieldKind.plain(), FieldKind.gradient(3, 6), FieldKind.first(), FieldKind.second())) {
                if (kind.name.startsWith(KIND)) p.speed(kind);
            }
        }
        p.c.finish();
    }
}
