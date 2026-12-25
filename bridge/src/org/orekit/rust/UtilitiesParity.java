package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.UnivariateFunction;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.analysis.solvers.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.rust.RustUtilities.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

/** Compares motions of frames, ways through points, trends and the normalization of gravity fields with Orekit, bit for bit. */
public final class UtilitiesParity {
    static long compared, failures;
    static final Map<String, Long> SEEN = new TreeMap<>();

    static void check(String what, double[] want, double[] got) {
        compared += want == null ? 1 : want.length;
        SEEN.merge(what + (want == null ? ", refused" : ""), 1L, Long::sum);
        if (want == null && got == null || want != null && got != null && Arrays.equals(want, got)) return;
        if (failures++ < 20) System.out.printf("  %s: Orekit %s%n    Rust %s%n", what, Arrays.toString(want), Arrays.toString(got));
    }

    static void report(String name, long before) {
        System.out.printf("%-4s %s: %s%n", failures == before ? "PASS" : "FAIL", name, SEEN);
        SEEN.clear();
    }

    static Vector3D vector(SplittableRandom r, double scale) {
        return switch (r.nextInt(8)) {
            case 0 -> Vector3D.ZERO;
            case 1 -> new Vector3D(r.nextInt(3) - 1, r.nextInt(3) - 1, r.nextInt(3) - 1).scalarMultiply(scale);
            default -> new Vector3D(scale * (r.nextDouble() - 0.5), scale * (r.nextDouble() - 0.5), scale * (r.nextDouble() - 0.5));
        };
    }

    static PVCoordinates state(SplittableRandom r) { return new PVCoordinates(vector(r, 10), vector(r, 1), vector(r, 0.1)); }

    static AngularCoordinates motion(SplittableRandom r) {
        Rotation q = r.nextInt(8) == 0 ? Rotation.IDENTITY : new Rotation(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, true);
        return new AngularCoordinates(q, vector(r, Math.pow(10, -4 * r.nextDouble())), vector(r, Math.pow(10, -6 * r.nextDouble())));
    }

    static double[] write(PVCoordinates... all) {
        return Arrays.stream(all).flatMap(p -> Stream.of(p.getPosition(), p.getVelocity(), p.getAcceleration())).flatMapToDouble(v -> Arrays.stream(v.toArray())).toArray();
    }

    static double[] orNull(java.util.function.Supplier<double[]> f) { try { return f.get(); } catch (RuntimeException e) { return null; } }

    static void motions(int n) {
        SplittableRandom r = Seeds.random(1);
        double[] none = new double[18];
        for (int i = 0; i < n; i++) {
            AngularCoordinates a = motion(r), b = motion(r);
            double[] one = RustUtilities.write(a), other = RustUtilities.write(b);
            double t = r.nextInt(10) == 0 ? 0 : (r.nextDouble() - 0.5) * Math.pow(10, 4 * r.nextDouble()), sign = r.nextBoolean() ? 1 : -1;
            PVCoordinates u = state(r), v = state(r), u2 = state(r);
            check("shifted", RustUtilities.write(a.shiftedBy(t)), RustUtilities.motion(Operation.SHIFT, one, none, t));
            check("added", RustUtilities.write(a.addOffset(b)), RustUtilities.motion(Operation.AFTER, one, other, 0));
            check("subtracted", RustUtilities.write(a.subtractOffset(b)), RustUtilities.motion(Operation.WITHOUT, one, other, 0));
            check("reversed", RustUtilities.write(a.revert()), RustUtilities.motion(Operation.REVERT, one, none, 0));
            check("applied", write(a.applyTo(u)), RustUtilities.motion(Operation.APPLY, one, write(u), 0));
            double[] rodrigues = Arrays.stream(a.getModifiedRodrigues(sign)).flatMapToDouble(Arrays::stream).toArray();
            check("Rodrigues", rodrigues, RustUtilities.motion(Operation.TO_RODRIGUES, one, none, sign));
            double[] p = write(new PVCoordinates(u.getPosition().scalarMultiply(0.2), u.getVelocity(), u.getAcceleration()));
            check("from Rodrigues", RustUtilities.write(AngularCoordinates.createFromModifiedRodrigues(new double[][] {Arrays.copyOf(p, 3), Arrays.copyOfRange(p, 3, 6), Arrays.copyOfRange(p, 6, 9)})),
                RustUtilities.motion(Operation.FROM_RODRIGUES, p, none, 0));
            check("rate", AngularCoordinates.estimateRate(a.getRotation(), b.getRotation(), t).toArray(), RustUtilities.motion(Operation.RATE, one, other, t));
            // also opposite directions, for which Orekit has another formula
            PVCoordinates w = i % 5 == 0 ? new PVCoordinates(u.getPosition().scalarMultiply(-1 - r.nextInt(3)), v.getVelocity(), v.getAcceleration()) : v;
            check(i % 5 == 0 ? "opposite vectors" : "vectors", orNull(() -> RustUtilities.write(new AngularCoordinates(u, w))), RustUtilities.motion(Operation.BETWEEN_VECTORS, write(u), write(w), 0));
            // pairs that belong together, and others
            PVCoordinates[] to = i % 3 == 0 ? new PVCoordinates[] {v, state(r)} : new PVCoordinates[] {a.applyTo(u), a.applyTo(u2)};
            double tolerance = i % 3 == 0 && i % 2 == 0 ? 10 : 1e-9;
            check("pairs", orNull(() -> RustUtilities.write(new AngularCoordinates(u, u2, to[0], to[1], tolerance))), RustUtilities.motion(Operation.BETWEEN_PAIRS, write(u, u2), write(to), tolerance));
        }
        report("motions", 0);
    }

    static GeodeticPoint point(SplittableRandom r, GeodeticPoint last) {
        double latitude = Math.asin(2 * r.nextDouble() - 1), longitude = 2 * Math.PI * r.nextDouble() - Math.PI, altitude = 20000 * r.nextDouble();
        if (last != null) switch (r.nextInt(8)) {
            case 0 -> latitude = last.getLatitude();
            case 1 -> longitude = last.getLongitude();
            case 2 -> latitude = last.getLatitude() + 1e-6 * (2 * r.nextDouble() - 1);
            case 3 -> { latitude = last.getLatitude() + 0.1 * r.nextDouble(); longitude = last.getLongitude() + 0.1 * r.nextDouble(); }
            case 4 -> { if (r.nextInt(5) == 0) return last; }
            case 5 -> altitude = last.getAltitude();
            default -> { }
        }
        if (r.nextInt(12) == 0) latitude = 0;
        if (r.nextInt(40) == 0) latitude = r.nextBoolean() ? Math.PI / 2 : -Math.PI / 2;
        return new GeodeticPoint(latitude, longitude, altitude);
    }

    static void ways(int n) {
        long before = failures;
        SplittableRandom r = Seeds.random(2);
        Frame itrf = new Frame(FramesFactory.getGCRF(), Transform.IDENTITY, "Earth", true);
        for (int i = 0; i < n; i++) {
            var earth = i % 9 == 0 ? new OneAxisEllipsoid(3396190, 0.00589, itrf) : new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, i % 7 == 0 ? 0 : Constants.WGS84_EARTH_FLATTENING, itrf);
            Way way = Way.values()[i % 3];
            WaypointPVBuilder builder = builder(way, earth);
            boolean before2 = r.nextBoolean(), after = r.nextBoolean();
            if (before2) builder.constantBefore();
            if (after) builder.constantAfter();
            AbsoluteDate start = AbsoluteDate.J2000_EPOCH.shiftedBy(1e8 * r.nextDouble());
            List<AbsoluteDate> dates = new ArrayList<>(), at = new ArrayList<>();
            List<GeodeticPoint> points = new ArrayList<>();
            int size = 1 + r.nextInt(5);
            for (int k = 0; k < size; k++) {
                // not always in order, and some dates twice
                dates.add(k > 0 && r.nextInt(8) == 0 ? dates.get(r.nextInt(k)) : start.shiftedBy(r.nextInt(4) == 0 ? r.nextInt(10000) : 10000 * r.nextDouble()));
                points.add(point(r, k == 0 ? null : points.get(k - 1)));
                builder.addWaypoint(points.get(k), dates.get(k));
            }
            for (AbsoluteDate d : dates) for (long k = -1; k <= 1; k++) at.add(d.shiftedBy(new org.orekit.time.TimeOffset(0, k)));
            for (int k = 0; k < 20; k++) at.add(start.shiftedBy(12000 * r.nextDouble() - 1000));
            along(way, builder, earth, itrf, before2, after, dates, points, at);
        }
        // along the meridian of 180 degrees, whose longitude changes each time that it is brought to the usual range
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
        for (int i = 0; i < 90; i++) {
            Way way = Way.values()[i % 3];
            double side = Math.PI;
            for (int k = 0; k < i / 3 % 5; k++) side = Math.nextDown(side);
            double longitude = i % 2 == 0 ? side : -side;
            List<GeodeticPoint> points = List.of(new GeodeticPoint(0.1 * (i / 6) - 0.7, longitude, 10 * i), new GeodeticPoint(0.6 - 0.09 * (i / 6), longitude, 1000));
            List<AbsoluteDate> dates = List.of(AbsoluteDate.J2000_EPOCH, AbsoluteDate.J2000_EPOCH.shiftedBy(600)), at = DoubleStream.iterate(0, t -> t <= 600, t -> t + 37.5).mapToObj(dates.getFirst()::shiftedBy).toList();
            WaypointPVBuilder builder = builder(way, earth);
            for (int k = 0; k < 2; k++) builder.addWaypoint(points.get(k), dates.get(k));
            along(way, builder, earth, itrf, false, false, dates, points, at);
        }
        report("ways", before);
    }

    static WaypointPVBuilder builder(Way way, OneAxisEllipsoid earth) {
        return switch (way) {
            case CARTESIAN -> WaypointPVBuilder.cartesianBuilder(earth);
            case LOXODROME -> WaypointPVBuilder.loxodromeBuilder(earth);
            case GREAT_CIRCLE -> WaypointPVBuilder.greatCircleBuilder(earth);
        };
    }

    static void along(Way way, WaypointPVBuilder builder, OneAxisEllipsoid earth, Frame itrf, boolean before2, boolean after, List<AbsoluteDate> dates, List<GeodeticPoint> points, List<AbsoluteDate> at) {
        String name = way.toString().toLowerCase();
        PVCoordinatesProvider want;
        try { want = builder.build(); } catch (RuntimeException e) { want = null; }
        double[] got = orNull(() -> RustUtilities.waypoints(earth, way, before2, after, dates, points, at));
        if (want == null || got == null) { check(name, want == null ? null : new double[0], got); return; }
        for (int k = 0; k < at.size(); k++) {
            final int j = k;
            final PVCoordinatesProvider w = want;
            double[] mine = Arrays.copyOfRange(got, 6 * k, 6 * k + 6), theirs = orNull(() -> Arrays.copyOf(write(w.getPVCoordinates(at.get(j), itrf)), 6));
            check(name, theirs, Double.isNaN(mine[0]) && theirs == null ? null : mine);
        }
    }

    static void trends(int n) {
        long before = failures;
        SplittableRandom r = Seeds.random(3);
        for (int i = 0; i < n; i++) {
            int degree = r.nextInt(4), harmonics = r.nextInt(4), size = i % 20 == 0 ? r.nextInt(3) : 5 + r.nextInt(60);
            double span = i % 4 == 0 ? 10 : 1e5;
            double[] rates = r.doubles(harmonics, 0.5, 40).map(x -> x / span).toArray();
            // two equal ones cannot be told apart
            if (harmonics > 1 && i % 15 == 0) rates[1] = rates[0];
            double[] truth = r.doubles(degree + 1 + 2 * harmonics, -5, 5).toArray(), guess = i % 3 == 0 ? new double[truth.length] : r.doubles(truth.length, -5, 5).toArray();
            for (int k = 0; k <= degree; k++) truth[k] /= Math.pow(span, k);
            AbsoluteDate reference = AbsoluteDate.J2000_EPOCH.shiftedBy(1e8 * r.nextDouble());
            Trend real = new Trend(degree, rates, reference, truth);
            List<AbsoluteDate> dates = r.doubles(size, -0.2 * span, span).mapToObj(reference::shiftedBy).toList();
            double[] values = real.values(degree, harmonics, dates), weights = r.doubles(size, 0.1, 3).toArray();
            double noise = i % 5 == 0 ? 0 : Math.pow(10, -6 * r.nextDouble()), rms = r.nextInt(3) == 0 ? 2 * noise : 0;
            int iterations = r.nextInt(4) == 0 ? 1 + r.nextInt(4) : Integer.MAX_VALUE;
            SecularAndHarmonic want = new SecularAndHarmonic(degree, rates);
            want.resetFitting(reference, guess);
            want.setConvergenceRMS(rms);
            want.setMaxIter(iterations);
            double[] observed = new double[size];
            for (int k = 0; k < size; k++) {
                observed[k] = values[3 * k] + noise * (r.nextDouble() - 0.5);
                if (i % 2 == 0) { weights[k] = 1; want.addPoint(dates.get(k), observed[k]); } else want.addWeightedPoint(dates.get(k), observed[k], weights[k]);
            }
            double[] fitted = orNull(() -> { want.fit(); return want.getFittedParameters(); });
            Trend got = new Trend(degree, rates, reference, guess).fit(dates, observed, weights, rms, iterations).orElse(null);
            check("fits", fitted, got == null ? null : got.coefficients());
            if (fitted == null || got == null) continue;
            int d = r.nextInt(degree + 1), h = r.nextInt(harmonics + 1);
            List<AbsoluteDate> at = r.doubles(5, -span, 2 * span).mapToObj(reference::shiftedBy).toList();
            check("mean values", DoubleStream.concat(at.stream().flatMapToDouble(t -> DoubleStream.of(want.meanValue(t, d, h), want.meanDerivative(t, d, h), want.meanSecondDerivative(t, d, h))),
                DoubleStream.of(want.getHarmonicAmplitude())).toArray(), got.values(d, h, at));
            check("osculating values", DoubleStream.concat(at.stream().flatMapToDouble(t -> DoubleStream.of(want.osculatingValue(t), want.osculatingDerivative(t), want.osculatingSecondDerivative(t))),
                DoubleStream.of(want.getHarmonicAmplitude())).toArray(), got.values(degree, harmonics, at));
            int combined = r.nextInt(4);
            double step = span / (5 + r.nextInt(30));
            AbsoluteDate since = reference.shiftedBy(span * r.nextDouble()), start = at.get(0), end = start.shiftedBy(span * r.nextDouble());
            check("polynomials", orNull(() -> want.approximateAsPolynomialOnly(combined, since, d, h, start, end, step)), got.polynomial(combined, since, d, h, start, end, step).orElse(null));
            // without a point there is nothing to fit
            if (i % 100 == 0) check("polynomials", orNull(() -> want.approximateAsPolynomialOnly(combined, since, d, h, start, start, step)), got.polynomial(combined, since, d, h, start, start, step).orElse(null));
        }
        report("trends", before);
    }

    static double[][] triangle(int degree, int order) {
        double[][] t = new double[degree + 1][];
        for (int i = 0; i <= degree; i++) t[i] = new double[Math.min(i, order) + 1];
        return t;
    }

    static void normalization(int n) {
        long before = failures;
        SplittableRandom r = Seeds.random(4);
        for (int i = 0; i < n / 10; i++) {
            int degree = 2 + r.nextInt(i % 10 == 0 ? 120 : 30), order = r.nextInt(degree + 1);
            double[][] c = triangle(degree, order), s = triangle(degree, order);
            for (int k = 0; k <= degree; k++) for (int m = 0; m < c[k].length; m++) { c[k][m] = 1e-5 * (r.nextDouble() - 0.5); s[k][m] = 1e-5 * (r.nextDouble() - 0.5); }
            double[] flat = flat(degree, order, (k, m) -> new double[] {c[k][m], s[k][m]});
            check("plain ones", orNull(() -> {
                var field = GravityFieldFactory.getUnnormalizedProvider(GravityFieldFactory.getNormalizedProvider(6378136, 3.986e14, TideSystem.UNKNOWN, c, s)).onDate(AbsoluteDate.J2000_EPOCH);
                return flat(degree, order, (k, m) -> new double[] {field.getUnnormalizedCnm(k, m), field.getUnnormalizedSnm(k, m)});
            }), RustUtilities.normalized(false, degree, order, flat));
            check("normalized ones", orNull(() -> {
                var field = GravityFieldFactory.getNormalizedProvider(GravityFieldFactory.getUnnormalizedProvider(6378136, 3.986e14, TideSystem.UNKNOWN, c, s)).onDate(AbsoluteDate.J2000_EPOCH);
                return flat(degree, order, (k, m) -> new double[] {field.getNormalizedCnm(k, m), field.getNormalizedSnm(k, m)});
            }), RustUtilities.normalized(true, degree, order, flat));
        }
        report("gravity coefficients", before);
    }

    static double[] flat(int degree, int order, java.util.function.BiFunction<Integer, Integer, double[]> cs) {
        return IntStream.rangeClosed(0, degree).boxed().flatMap(k -> IntStream.rangeClosed(0, Math.min(k, order)).mapToObj(m -> cs.apply(k, m))).flatMapToDouble(Arrays::stream).toArray();
    }

    static <T extends CalculusFieldElement<T>> T numbers(int what, T a, T b, T c, T d, double e) {
        return switch (what) {
            case 0 -> a.add(b); case 1 -> a.subtract(b); case 2 -> a.negate(); case 3 -> a.multiply(e); case 4 -> a.multiply(b); case 5 -> a.divide(b); case 6 -> a.divide(e);
            case 7 -> a.linearCombination(a, b, c, d); case 8 -> a.square(); case 9 -> a.sqrt(); case 10 -> a.reciprocal(); case 11 -> a.atan(); case 12 -> a.atan2(b);
            case 13 -> a.sinCos().sin(); case 14 -> a.sinCos().cos(); case 15 -> a.copySign(e); case 16 -> a.scalb((int) e); case 17 -> a.linearCombination(a, b, c, d, a, c);
            case 18 -> a.asin(); case 19 -> a.acos();
            case 20, 21, 22 -> new FieldRotation<>(a, b, c, d, false).applyTo(new FieldVector3D<>(b.add(d), c, a)).toArray()[what - 20];
            case 23, 24, 25, 26 -> {
                var r = new FieldAngularCoordinates<>(new FieldRotation<>(a, b, c, d, false), new FieldVector3D<>(d, a, c), FieldVector3D.getZero(a.getField())).shiftedBy(b).getRotation();
                yield switch (what) { case 23 -> r.getQ0(); case 24 -> r.getQ1(); case 25 -> r.getQ2(); default -> r.getQ3(); };
            }
            case 30 -> a.tan(); case 31 -> a.pow((int) e); case 32 -> a.pow(e); case 33 -> a.sinh(); case 34 -> a.sinhCosh().cosh(); default -> a.asinh();
        };
    }

    /** Numbers with derivatives by time and by parameters, each function with many numbers, some of them zero. */
    static void numbers(int n) {
        long before = failures;
        SplittableRandom r = Seeds.random(6);
        for (int i = 0; i < 20 * n; i++) {
            boolean partial = i % 2 == 0;
            int what = r.nextInt(partial ? 33 : 27);
            if (what >= 27) what += 3;
            double[] x = new double[12];
            for (int j = 0; j < 12; j++) x[j] = r.nextInt(12) == 0 ? r.nextBoolean() ? 0.0 : -0.0 : 2 * r.nextDouble() - 1;
            if (what == 9 || what == 32) x[0] = Math.abs(x[0]);
            double e = what == 16 || what == 31 ? r.nextInt(-5, 8) : what == 32 && r.nextInt(5) == 0 ? r.nextInt(3) : 4 * r.nextDouble() - 1.5;
            double[] want;
            if (partial) {
                Gradient[] g = IntStream.range(0, 4).mapToObj(j -> new Gradient(x[3 * j], x[3 * j + 1], x[3 * j + 2])).toArray(Gradient[]::new);
                Gradient y = numbers(what, g[0], g[1], g[2], g[3], e);
                want = new double[] {y.getValue(), y.getPartialDerivative(0), y.getPartialDerivative(1)};
            } else {
                UnivariateDerivative2[] g = IntStream.range(0, 4).mapToObj(j -> new UnivariateDerivative2(x[3 * j], x[3 * j + 1], x[3 * j + 2])).toArray(UnivariateDerivative2[]::new);
                UnivariateDerivative2 y = numbers(what, g[0], g[1], g[2], g[3], e);
                want = new double[] {y.getValue(), y.getFirstDerivative(), y.getSecondDerivative()};
            }
            check("function " + what + (partial ? " with partial derivatives" : " with time derivatives"), want, RustUtilities.numbers(partial, what, x, e));
        }
        report("numbers with derivatives", before);
    }

    /** The solver that events use and the search for an interval, with functions that are easy, flat, steep or have no zero. */
    static void roots(int n) {
        long before = failures;
        SplittableRandom r = Seeds.random(7);
        for (int i = 0; i < 10 * n; i++) {
            int way = i % 3, kind = r.nextInt(4), calls = r.nextInt(4) == 0 ? r.nextInt(1, 12) : 100;
            double[] shape = {2 * r.nextDouble() - 1, 2 * r.nextDouble() - 1, 2 * r.nextDouble() - 1, 2 * r.nextDouble() - 1};
            if (kind == 1 && r.nextBoolean()) for (int k = 1; k < 3; k++) shape[k] *= Math.pow(10, -170 * r.nextDouble());
            if (kind == 3) shape[1] *= Math.pow(10, -8 * r.nextDouble());
            double low = -3 * r.nextDouble(), high = 3 * r.nextDouble();
            if (r.nextInt(20) == 0) { if (r.nextBoolean()) low = shape[way == 2 ? 3 : 0]; else high = shape[way == 2 ? 3 : 0]; }
            // one end stays in place for more than 32 steps
            boolean slow = kind == 1 && r.nextInt(4) == 0;
            if (slow) {
                boolean up = r.nextBoolean();
                shape[0] = (up ? 1 : -1) * Math.pow(10, -20 - 200 * r.nextDouble());
                if (up) low = 0; else high = 0;
            }
            double[] limits = {low, high};
            double[] accuracy = {way == 2 ? 0.01 + r.nextDouble() : r.nextInt(8) == 0 ? 0 : Math.pow(10, -16 * r.nextDouble()), r.nextInt(3) == 0 ? 0 : Math.pow(10, -16 * r.nextDouble()), r.nextInt(3) == 0 ? 0 : Math.pow(10, -18 * r.nextDouble())};
            if (slow) Arrays.fill(accuracy, way == 2 ? accuracy[0] : 0);
            UnivariateFunction f = x -> switch (kind) {
                case 0 -> shape[0] + x * (shape[1] + x * (shape[2] + x * shape[3]));
                case 1 -> x < shape[0] ? shape[1] : shape[2];
                case 2 -> shape[1] + 1 / (x - shape[0]);
                default -> { double y = x - shape[0], z = y * y * y; yield z * z * z - shape[1]; }
            };
            check((way == 0 ? "zero" : way == 1 ? "interval" : "search") + " of function " + kind, orNull(() -> switch (way) {
                case 0 -> new double[] {new BracketingNthOrderBrentSolver(accuracy[1], accuracy[0], accuracy[2], 5).solve(calls, f, limits[0], limits[1], AllowedSolution.ANY_SIDE), 0, 0, 0};
                case 1 -> {
                    var found = new BracketingNthOrderBrentSolver(0, accuracy[0], 0, 5).solveInterval(calls, f, limits[0], limits[1]);
                    yield new double[] {found.getLeftAbscissa(), found.getLeftValue(), found.getRightAbscissa(), found.getRightValue()};
                }
                default -> Arrays.copyOf(UnivariateSolverUtils.bracket(f, shape[3], limits[0], limits[1], accuracy[0], 1, calls), 4);
            }), RustUtilities.root(way, kind, shape, limits, accuracy, calls));
        }
        report("zeros of functions", before);
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20_000;
        Setup.orekitData();
        if (args.length < 2 || args[1].contains("m")) motions(n);
        if (args.length < 2 || args[1].contains("w")) ways(n);
        if (args.length < 2 || args[1].contains("t")) trends(n);
        normalization(n);
        numbers(n);
        roots(n);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
