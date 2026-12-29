package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.*;
import org.hipparchus.analysis.polynomials.SmoothStepFactory;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.*;
import org.orekit.errors.OrekitIllegalArgumentException;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** The part of {@link FieldOrbitParity} about orbits with derivatives. */
final class FieldOrbitCases {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_orbit_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle ORBITS = Native.bind("orekit_rs_field_orbits", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = count(0), RESULTS = count(1), CHOICES = count(2), ORBIT = 27;
    static final OrbitParamsType[] SETS = {OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL};
    static final PositionAngleType[] ANGLES = {PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE};
    private static final Frame FRAME = FramesFactory.getGCRF();
    private static final double EARTH = Constants.EIGEN5C_EARTH_MU;

    private final EnvironmentCheck c;
    private final FieldTimeParity p;

    FieldOrbitCases(FieldOrbitParity p) { this.c = p.c; this.p = p.p; }

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** What an item is about besides its numbers: how the orbit is made, its elements and angle, others, two dates and times. */
    private record Item(double[] x, int[] choices, AbsoluteDate date, AbsoluteDate other, TimeOffset exact, double seconds) { }

    static <T extends CalculusFieldElement<T>> void orNothing(Results<T> r, int n, Runnable run) {
        r.orNothing(n, () -> { try { run.run(); } catch (OrekitIllegalArgumentException e) { throw new org.orekit.errors.OrekitException(e.getSpecifier(), e.getParts()); } });
    }

    /** What the supplier gives, or null where Orekit throws an exception. */
    static <R> R orNull(Supplier<R> s) {
        try { return s.get(); } catch (org.orekit.errors.OrekitException | OrekitIllegalArgumentException | org.hipparchus.exception.MathRuntimeException e) { return null; }
    }

    private static PositionAngleType angle(Object orbit) { return orbit instanceof PositionAngleBased<?> o ? o.getCachedPositionAngleType() : PositionAngleType.MEAN; }

    <T extends CalculusFieldElement<T>> void describe(Results<T> r, AbsoluteDate date, Supplier<FieldOrbit<T>> make) {
        FieldOrbit<T> orbit = orNull(make);
        if (orbit == null) { orNothing(r, ORBIT, () -> { throw new org.orekit.errors.OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR); }); return; }
        r.put(10.0 * Arrays.asList(SETS).indexOf(orbit.getType()) + angle(orbit).ordinal());
        T[] y = MathArrays.buildArray(r.kind.field, 6), d = MathArrays.buildArray(r.kind.field, 6);
        orbit.getType().mapOrbitToArray(orbit, angle(orbit), y, orbit instanceof FieldCartesianOrbit<?> ? d : null);
        r.all.addAll(Arrays.asList(y));
        if (orbit instanceof FieldKeplerianOrbit<T> k) r.all.addAll(List.of(k.getADot(), k.getEDot(), k.getIDot(), k.getPeriapsisArgumentDot(), k.getRightAscensionOfAscendingNodeDot(), k.getAnomalyDot(angle(k))));
        else if (orbit instanceof FieldCircularOrbit<T> k) r.all.addAll(List.of(k.getADot(), k.getCircularExDot(), k.getCircularEyDot(), k.getIDot(), k.getRightAscensionOfAscendingNodeDot(), k.getAlphaDot(angle(k))));
        else if (orbit instanceof FieldEquinoctialOrbit<T> k) r.all.addAll(List.of(k.getADot(), k.getEquinoctialExDot(), k.getEquinoctialEyDot(), k.getHxDot(), k.getHyDot(), k.getLDot(angle(k))));
        else r.all.addAll(Arrays.asList(d));
        r.put(orbit.hasNonKeplerianAcceleration() ? 1 : 0);
        r.put(orbit.getDate().durationFrom(date));
        orNothing(r, 3, () -> r.vector(orbit.getPosition()));
        orNothing(r, 9, () -> r.place(orbit.getPVCoordinates()));
    }

    private <T extends CalculusFieldElement<T>> void getAll(Results<T> r, FieldOrbit<T> o) {
        if (o == null) { for (int i = 0; i < 20; i++) r.put(Double.NaN); return; }
        for (Supplier<T> s : List.<Supplier<T>>of(o::getA, o::getADot, o::getE, o::getEDot, o::getI, o::getIDot, o::getEquinoctialEx, o::getEquinoctialExDot, o::getEquinoctialEy, o::getEquinoctialEyDot,
            o::getHx, o::getHxDot, o::getHy, o::getHyDot, o::getLM, o::getLMDot, o::getLE, o::getLEDot, o::getLv, o::getLvDot)) orNothing(r, 1, () -> r.put(s.get()));
    }

    /** The orbit with rates and another kind of angle than that of its elements. */
    private static <T extends CalculusFieldElement<T>> FieldOrbit<T> make(int set, T[] y, T[] d, PositionAngleType angle, PositionAngleType kept, FieldAbsoluteDate<T> at, T mu) {
        return switch (set) {
            case 1 -> new FieldKeplerianOrbit<>(new FieldKeplerianParameters<>(y[0], y[1], y[2], y[3], y[4], y[5], angle), d[0], d[1], d[2], d[3], d[4], d[5], kept, FRAME, at, mu);
            case 2 -> new FieldCircularOrbit<>(y[0], y[1], y[2], y[3], y[4], y[5], d[0], d[1], d[2], d[3], d[4], d[5], angle, kept, FRAME, at, mu);
            case 3 -> new FieldEquinoctialOrbit<>(y[0], y[1], y[2], y[3], y[4], y[5], d[0], d[1], d[2], d[3], d[4], d[5], angle, kept, FRAME, at, mu);
            default -> SETS[set].mapArrayToOrbit(y, d, angle, at, mu, FRAME);
        };
    }

    static <T extends CalculusFieldElement<T>> FieldOrbit<T> through(int set, TimeStampedFieldPVCoordinates<T> pv, T mu, Frame frame) {
        return switch (set) {
            case 1 -> new FieldKeplerianOrbit<>(pv, frame, mu);
            case 2 -> new FieldCircularOrbit<>(pv, frame, mu);
            case 3 -> new FieldEquinoctialOrbit<>(pv, frame, mu);
            default -> new FieldCartesianOrbit<>(pv, frame, mu);
        };
    }

    private static <T extends CalculusFieldElement<T>> FieldOrbit<T> through(int set, TimeStampedFieldPVCoordinates<T> pv, T mu) { return through(set, pv, mu, FRAME); }

    /** The elements with another kind of angle. */
    private static <T extends CalculusFieldElement<T>> List<T> turned(int set, T[] y, PositionAngleType from, PositionAngleType to) {
        T x = switch (set) {
            case 1 -> new FieldKeplerianParameters<>(y[0], y[1], y[2], y[3], y[4], y[5], from).withPositionAngleType(to).anomaly();
            case 2 -> new FieldCircularParameters<>(y[0], y[1], y[2], y[3], y[4], y[5], from).withPositionAngleType(to).latitudeArgument();
            case 3 -> new FieldEquinoctialParameters<>(y[0], y[1], y[2], y[3], y[4], y[5], from).withPositionAngleType(to).longitudeArgument();
            default -> y[5];
        };
        return List.of(y[0], y[1], y[2], y[3], y[4], x);
    }

    private static <T extends CalculusFieldElement<T>> List<T> elements(int set, PositionAngleType angle, TimeStampedFieldPVCoordinates<T> pv, T mu) {
        if (set == 1) {
            FieldKeplerianParameters<T> k = new FieldKeplerianParametersConverter<>(mu).toParameters(pv, angle);
            return List.of(k.a(), k.e(), k.i(), k.pa(), k.raan(), k.anomaly());
        }
        if (set == 2) {
            FieldCircularParameters<T> k = new FieldCircularOrbit<>(new FieldPVCoordinates<>(pv.getPosition(), pv.getVelocity()), FRAME, pv.getDate(), mu).getCircularParameters().withPositionAngleType(angle);
            return List.of(k.a(), k.ex(), k.ey(), k.i(), k.raan(), k.latitudeArgument());
        }
        if (set == 3) {
            FieldEquinoctialParameters<T> k = new FieldEquinoctialParametersConverter<>(mu).toParameters(pv, angle);
            return List.of(k.a(), k.ex(), k.ey(), k.hx(), k.hy(), k.longitudeArgument());
        }
        List<T> all = new ArrayList<>(Arrays.asList(pv.getPosition().toArray()));
        all.addAll(Arrays.asList(pv.getVelocity().toArray()));
        return all;
    }

    private <T extends CalculusFieldElement<T>> double[] orbits(FieldKind<T> kind, Item item) {
        Numbers<T> in = new Numbers<>(kind, item.x);
        T[] y = in.some(6), d = in.some(6);
        FieldPVCoordinates<T> place = in.place();
        T[] others = in.some(6);
        T mu = in.next(), gm = in.next(), dt = in.next(), shift = in.next(), otherShift = in.next();
        int[] k = item.choices;
        PositionAngleType angle = ANGLES[k[2]], otherAngle = ANGLES[k[4]];
        AbsoluteDate date = item.date;
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, date, shift);
        TimeStampedFieldPVCoordinates<T> stamped = new TimeStampedFieldPVCoordinates<>(at, place);
        FieldOrbit<T> orbit = orNull(() -> switch (k[0]) {
            case 0 -> SETS[k[1]].mapArrayToOrbit(y, null, angle, at, mu, FRAME);
            case 1 -> SETS[k[1]].mapArrayToOrbit(y, d, angle, at, mu, FRAME);
            case 2 -> through(k[1], stamped, mu);
            case 3 -> SETS[k[3]].convertToFieldOrbit(kind.field, SETS[k[1]].mapArrayToOrbit(plain(y), plain(d), angle, date, mu.getReal(), FRAME));
            default -> make(k[1], y, d, angle, otherAngle, at, mu);
        });
        Results<T> r = new Results<>(kind);
        describe(r, date, () -> orbit);
        orNothing(r, 6, () -> r.all.addAll(elements(k[1], angle, stamped, mu)));
        if (orbit == null) { while (r.all.size() < RESULTS) r.put(Double.NaN); return r.row(RESULTS); }
        getAll(r, orbit);
        for (PositionAngleType to : ANGLES) for (boolean rate : new boolean[] {false, true}) orNothing(r, 1, () -> {
            if (orbit instanceof FieldKeplerianOrbit<T> o) r.put(rate ? o.getAnomalyDot(to) : o.getAnomaly(to));
            else if (orbit instanceof FieldCircularOrbit<T> o) r.put(rate ? o.getAlphaDot(to) : o.getAlpha(to));
            else if (orbit instanceof FieldEquinoctialOrbit<T> o) r.put(rate ? o.getLDot(to) : o.getL(to));
            else r.put(Double.NaN);
        });
        r.put(orbit.getKeplerianMeanMotion()); r.put(orbit.getMeanAnomalyDotWrtA()); r.put(orbit.getKeplerianPeriod());
        orNothing(r, 1, () -> r.put(orbit.getPeriapsisRadius()));
        orNothing(r, 1, () -> r.put(orbit.getApoapsisRadius()));
        for (PositionAngleType to : ANGLES) for (boolean back : new boolean[] {false, true}) orNothing(r, 36, () -> {
            T[][] j = MathArrays.buildArray(kind.field, 6, 6);
            if (back) orbit.getJacobianWrtParameters(to, j); else orbit.getJacobianWrtCartesian(to, j);
            for (T[] row : j) r.all.addAll(Arrays.asList(row));
        });
        for (OrbitParamsType set : SETS) describe(r, date, () -> set.convertType(orbit));
        FieldOrbit<T> cartesian = orNull(() -> OrbitParamsType.CARTESIAN.convertType(orbit));
        getAll(r, cartesian);
        describe(r, date, () -> SETS[k[3]].convertType(Objects.requireNonNullElseGet(cartesian, () -> { throw new org.orekit.errors.OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR); })));
        describe(r, date, () -> orbit.shiftedBy(item.seconds));
        describe(r, date, () -> orbit.shiftedBy(dt));
        describe(r, date, () -> orbit.shiftedBy(item.exact));
        FieldAbsoluteDate<T> then = FieldCoordinateCases.at(kind, item.other, otherShift);
        orNothing(r, 9, () -> r.place(orbit.getPVCoordinates(then, FRAME)));
        orNothing(r, 3, () -> r.vector(orbit.getPosition(then, FRAME)));
        boolean elements = orbit instanceof PositionAngleBased<?>;
        describe(r, date, () -> elements ? with(orbit, o -> o.withCachedPositionAngleType(otherAngle)) : orbit);
        describe(r, date, () -> elements ? with(orbit, PositionAngleBased::withKeplerianRates)
            : new FieldCartesianOrbit<>(new FieldPVCoordinates<>(orbit.getPosition(), orbit.getVelocity()), FRAME, orbit.getDate(), orbit.getMu()));
        describe(r, date, () -> SETS[k[3]].normalize(orbit, SETS[k[3]].mapArrayToOrbit(others, null, otherAngle, at, mu, FRAME)));
        for (PositionAngleType to : ANGLES) orNothing(r, 6, () -> { T[] rates = others.clone(); orbit.addKeplerContribution(to, gm, rates); r.all.addAll(Arrays.asList(rates)); });
        orNothing(r, 14, () -> {
            Orbit o = orbit.toOrbit();
            double[] v = new double[6], w = new double[6];
            o.getType().mapOrbitToArray(o, angle(o), v, w);
            for (double number : v) r.put(number);
            for (double number : w) r.put(number);
            r.put(o.getMu()); r.put(orbit.getDate().durationFrom(o.getDate()));
        });
        describe(r, date, () -> orbit.inFrame(FRAME));
        for (PositionAngleType to : ANGLES) { orNothing(r, 6, () -> r.all.addAll(turned(k[1], others, angle, to))); orNothing(r, 6, () -> r.all.addAll(turned(k[3], others, otherAngle, to))); }
        return r.row(RESULTS);
    }

    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> FieldOrbit<T> with(FieldOrbit<T> orbit, Function<PositionAngleBased<?>, Object> f) { return (FieldOrbit<T>) f.apply((PositionAngleBased<?>) orbit); }

    private static <T extends CalculusFieldElement<T>> double[] plain(T[] x) { return Arrays.stream(x).mapToDouble(CalculusFieldElement::getReal).toArray(); }

    private double pick(double... all) { return all[c.random.nextInt(all.length)]; }

    /** An angle anywhere, near half and whole turns, or none. */
    private double turn() {
        return switch (c.random.nextInt(8)) {
            case 0 -> pick(0.0, -0.0);
            case 1 -> { double x = FastMath.PI * c.random.nextInt(-4, 5) / 2; yield pick(x, FastMath.nextUp(x), FastMath.nextDown(x), x + 1e-9, x - 1e-12); }
            case 2 -> c.uniform(-1e3, 1e3);
            case 3 -> Math.pow(10, c.uniform(-20, -1)) * pick(1, -1);
            default -> c.uniform(-FastMath.PI, FastMath.PI);
        };
    }

    /** Elements of a set, for orbits of every shape and direction. */
    double[] elements(int set, PositionAngleType angle, double mu) {
        boolean open = c.random.nextInt(set < 2 ? 4 : 25) == 0;
        double e = open ? 1 + Math.pow(10, c.uniform(-6, 1)) : switch (c.random.nextInt(8)) {
            case 0 -> 0.0;
            case 1 -> Math.pow(10, c.uniform(-18, -3));
            case 2 -> 1 - Math.pow(10, c.uniform(-9, -1));
            case 3 -> 0.1;
            default -> c.uniform(0, 1);
        };
        double a = Math.pow(10, c.uniform(6.8, 9)) * (open ? -1 : 1) * Math.cbrt(mu / EARTH), i = switch (c.random.nextInt(8)) {
            case 0 -> pick(0.0, -0.0);
            case 1 -> pick(FastMath.PI, FastMath.PI - 1e-11, FastMath.PI - 1e-9, FastMath.PI + 1e-11);
            case 2 -> pick(FastMath.PI / 2, FastMath.toRadians(98.7));
            // squares of the smaller ones are among the smallest numbers there are
            case 3 -> Math.pow(10, c.random.nextInt(3) == 0 ? c.uniform(-163, -153) : c.uniform(-16, -2));
            default -> c.uniform(0, FastMath.PI);
        };
        double w = turn(), node = turn(), x = turn();
        if (open && angle == PositionAngleType.TRUE) x = c.uniform(-1, 1) * FastMath.acos(-1 / e) * (c.random.nextInt(9) == 0 ? 1.2 : 0.99);
        else if (open) x = c.random.nextInt(4) == 0 ? pick(0.0, -0.0, 1e-9, -1e-5) : c.uniform(-5, 5);
        // where Kepler's equation may not be solved
        else if (e > 0.99 && c.random.nextBoolean()) x = pick(1, -1) * Math.pow(10, c.uniform(-9, 0));
        // where only the rate of the angle may not be found
        if (!open && set == 3 && angle == PositionAngleType.MEAN && c.random.nextInt(4) == 0) { e = 1 - Math.pow(10, c.uniform(-9, -7)); x = pick(1, -1) * Math.pow(10, c.uniform(-12, -7)); }
        if (c.random.nextInt(60) == 0) e = -e;
        if (c.random.nextInt(60) == 0) a = -a;
        double h = FastMath.tan(i / 2);
        return switch (set) {
            case 1 -> new double[] {a, e, i, w, node, x};
            case 2 -> new double[] {a, e * FastMath.cos(w), e * FastMath.sin(w), i, node, w + x};
            case 3 -> new double[] {a, e * FastMath.cos(w + node), e * FastMath.sin(w + node), h * FastMath.cos(node), h * FastMath.sin(node), w + node + x};
            default -> {
                double[] y = elements(1, angle, mu);
                PVCoordinates pv = orNull(() -> new KeplerianOrbit(y[0], y[1], y[2], y[3], y[4], y[5], angle, FRAME, AbsoluteDate.J2000_EPOCH, mu).getPVCoordinates());
                yield pv == null ? elements(0, angle, mu) : motion(pv.getPosition(), pv.getVelocity());
            }
        };
    }

    private static double[] motion(Vector3D p, Vector3D v) { return new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()}; }

    /** Position and velocity, some of them on straight lines or with zeros of either sign, and an acceleration: none, the attraction alone, or with other forces. */
    private double[] place(double mu) {
        double[] y = Arrays.copyOf(elements(0, ANGLES[c.random.nextInt(3)], mu), 9);
        if (c.random.nextInt(6) == 0) y[2] = y[5] = pick(0.0, -0.0);
        if (c.random.nextInt(12) == 0) { int k = c.random.nextInt(3); y[k] = y[k + 3] = pick(0.0, -0.0); }
        if (c.random.nextInt(40) == 0) { double f = pick(1e-4, -1e-3, 0); for (int k = 0; k < 3; k++) y[k + 3] = f * y[k]; }
        if (c.random.nextInt(100) == 0) for (int k = 0; k < 3; k++) y[k] = pick(0.0, -0.0);
        Vector3D q = new Vector3D(y[0], y[1], y[2]), a = q.scalarMultiply(-mu / (q.getNorm2Sq() * q.getNorm()));
        double size = a.getNorm();
        int how = c.random.nextInt(6);
        for (int k = 0; k < 3; k++) y[6 + k] = switch (how) {
            case 0 -> pick(0.0, -0.0);
            case 1 -> a.toArray()[k];
            case 2 -> a.toArray()[k] + size * 1e-9 * c.uniform(-1, 1);
            case 3 -> c.uniform(-10, 10);
            default -> a.toArray()[k] + size * Math.pow(10, c.uniform(-8, 0)) * c.uniform(-1, 1);
        };
        return y;
    }

    /** Rates of elements: those of two-body motion, nearly so, or with other forces. */
    double[] rates(int set, PositionAngleType angle, double[] y, double mu) {
        if (set == 0) return Arrays.copyOfRange(accelerated(y, mu), 3, 9);
        double[] d = still(set, angle, y, mu);
        int how = c.random.nextInt(6);
        if (how == 0) return d;
        if (how == 1) { d[5] += 1e-15 * c.uniform(-3, 3); return d; }
        double size = Math.pow(10, c.uniform(-9, -4));
        for (int k = 0; k < 6; k++) if (how > 2 || c.random.nextInt(3) == 0) d[k] += size * c.uniform(-1, 1) * (k == 0 ? 1e6 : 1);
        return d;
    }

    /** Those of two-body motion. */
    double[] still(int set, PositionAngleType angle, double[] y, double mu) {
        double[] d = new double[6];
        orNull(() -> { SETS[set].mapOrbitToArray(SETS[set].mapArrayToOrbit(y, null, angle, AbsoluteDate.J2000_EPOCH, mu, FRAME), angle, new double[6], d); return d; });
        return d;
    }

    private double[] accelerated(double[] y, double mu) {
        double[] z = place(mu);
        System.arraycopy(y, 0, z, 0, 6);
        if (c.random.nextInt(3) != 0) return z;
        Vector3D q = new Vector3D(y[0], y[1], y[2]), a = q.scalarMultiply(-mu / (q.getNorm2Sq() * q.getNorm()));
        for (int k = 0; k < 3; k++) z[6 + k] = a.toArray()[k] * (1 + 1e-3 * c.uniform(-1, 1));
        return z;
    }

    private static final MethodHandle ELEMENTS = Native.bind("orekit_rs_orbit_elements", FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final int PLAIN = 64;

    private static Orbit make(int[] k, double[] x) {
        PositionAngleType angle = ANGLES[k[1]], kept = ANGLES[k[2]];
        AbsoluteDate at = AbsoluteDate.J2000_EPOCH;
        return switch (k[0]) {
            case 1 -> new KeplerianOrbit(new KeplerianParameters(x[0], x[1], x[2], x[3], x[4], x[5], angle), x[6], x[7], x[8], x[9], x[10], x[11], kept, FRAME, at, x[12]);
            case 2 -> new CircularOrbit(x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8], x[9], x[10], x[11], angle, kept, FRAME, at, x[12]);
            case 3 -> new EquinoctialOrbit(x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8], x[9], x[10], x[11], angle, kept, FRAME, at, x[12]);
            default -> new CartesianOrbit(new PVCoordinates(new Vector3D(x[0], x[1], x[2]), new Vector3D(x[3], x[4], x[5]), new Vector3D(x[9], x[10], x[11])), FRAME, at, x[12]);
        };
    }

    private static void all(List<Double> r, Supplier<Double> s) { Double x = orNull(s); r.add(x == null ? Double.NaN : x); }

    private static void getAll(List<Double> r, Orbit o) {
        if (o == null) { for (int i = 0; i < 20; i++) r.add(Double.NaN); return; }
        for (Supplier<Double> s : List.<Supplier<Double>>of(o::getA, o::getADot, o::getE, o::getEDot, o::getI, o::getIDot, o::getEquinoctialEx, o::getEquinoctialExDot, o::getEquinoctialEy, o::getEquinoctialEyDot,
            o::getHx, o::getHxDot, o::getHy, o::getHyDot, o::getLM, o::getLMDot, o::getLE, o::getLEDot, o::getLv, o::getLvDot)) all(r, s);
    }

    /** Orbits without derivatives, whose elements and rates of all kinds Orekit gives too. */
    void plain(int n) {
        int[][] choices = new int[n][];
        double[][] x = new double[n][];
        MemorySegment k = c.arena.allocate(12L * n, 8), out = c.allocate((long) PLAIN * n);
        for (int i = 0; i < n; i++) {
            choices[i] = new int[] {c.random.nextInt(4), c.random.nextInt(3), c.random.nextInt(3)};
            MemorySegment.copy(choices[i], 0, k, JAVA_INT, 12L * i, 3);
            double mu = c.random.nextInt(12) == 0 ? pick(1.32712440018e20, 4.9e12, 1) : EARTH;
            double[] y = elements(choices[i][0], ANGLES[choices[i][1]], mu);
            x[i] = Arrays.copyOf(y, 13);
            System.arraycopy(rates(choices[i][0], ANGLES[choices[i][1]], y, mu), 0, x[i], 6, 6);
            x[i][12] = mu;
        }
        try { ELEMENTS.invokeExact((long) n, k, c.rows(n, i -> x[i]), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        c.compare("orbits without derivatives, elements of all kinds", n, out, i -> {
            List<Double> r = new ArrayList<>();
            Orbit o = orNull(() -> make(choices[i], x[i]));
            if (o == null) { double[] none = new double[PLAIN]; Arrays.fill(none, Double.NaN); return none; }
            double[] y = new double[6], d = new double[6];
            o.getType().mapOrbitToArray(o, angle(o), y, d);
            for (double[] v : new double[][] {y, d}) for (double number : v) r.add(number);
            r.add(o.hasNonKeplerianAcceleration() ? 1.0 : 0.0);
            r.add(o.getMu());
            PVCoordinates pv = orNull(o::getPVCoordinates);
            for (int j = 0; j < 3; j++) for (int m = 0; m < 3; m++) r.add(pv == null ? Double.NaN : (j == 0 ? pv.getPosition() : j == 1 ? pv.getVelocity() : pv.getAcceleration()).toArray()[m]);
            getAll(r, o);
            getAll(r, orNull(() -> OrbitParamsType.CARTESIAN.convertType(o)));
            all(r, () -> new org.orekit.propagation.events.NodeDetector(o, FRAME).getDetectionSettings().getMaxCheckInterval().currentInterval(null, true));
            return r.stream().mapToDouble(Double::doubleValue).toArray();
        });
    }

    private static final MethodHandle DIFFERENCES = Native.bind("orekit_rs_orbit_differences", FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    /** Derivatives by finite differences (Differentiation.differentiate for functions of a state and of a parameter). */
    void differences(int n) {
        int[][] choices = new int[n][];
        double[][] x = new double[n][];
        MemorySegment k = c.arena.allocate(24L * n, 8), out = c.allocate(43L * n);
        for (int i = 0; i < n; i++) {
            int set = c.random.nextInt(4);
            PositionAngleType angle = ANGLES[c.random.nextInt(3)];
            choices[i] = new int[] {set, Arrays.asList(ANGLES).indexOf(angle), c.random.nextInt(3), c.random.nextInt(4), c.random.nextInt(3), i % 20 == 0 ? c.random.nextInt(3) : 2 + c.random.nextInt(8)};
            MemorySegment.copy(choices[i], 0, k, JAVA_INT, 24L * i, 6);
            double[] y = elements(set, angle, EARTH);
            x[i] = Arrays.copyOf(y, 14);
            if (c.random.nextBoolean()) System.arraycopy(rates(set, angle, y, EARTH), 0, x[i], 6, 6);
            x[i][12] = EARTH;
            x[i][13] = Math.pow(10, c.uniform(-3, 4)) * (i % 50 == 1 ? -1 : 1);
        }
        try { DIFFERENCES.invokeExact((long) n, k, c.rows(n, i -> x[i]), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        c.compare("finite differences", n, out, i -> {
            double[] r = new double[43];
            Arrays.fill(r, Double.NaN);
            Orbit o = orNull(() -> make(choices[i], x[i]));
            if (o == null) return r;
            StateFunction f = s -> {
                PVCoordinates pv = s.getPVCoordinates();
                return new double[] {pv.getPosition().getX(), pv.getPosition().getY(), pv.getPosition().getZ(), pv.getVelocity().getX(), pv.getVelocity().getY(), pv.getVelocity().getZ(), s.getOrbit().getA()};
            };
            double[][] rows = orNull(() -> Differentiation.differentiate(f, 7, new org.orekit.attitudes.FrameAlignedProvider(FRAME), SETS[choices[i][3]], ANGLES[choices[i][4]], x[i][13], choices[i][5]).value(new org.orekit.propagation.SpacecraftState(o)));
            if (rows != null) for (int j = 0; j < 7; j++) System.arraycopy(rows[j], 0, r, 6 * j, 6);
            var driver = new org.orekit.utils.drivers.ParameterDriver("x", o.getA(), 1.0, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, TimeInterval.UNLIMITED);
            org.orekit.utils.drivers.ParameterFunction g = (d, date) -> d.getValue() * d.getValue() * d.getValue() - 2.0 / d.getValue();
            Double slope = orNull(() -> Differentiation.differentiate(g, choices[i][5], x[i][13]).value(driver, o.getDate()));
            if (slope != null) r[42] = slope;
            return r;
        });
    }

    private static final MethodHandle BLENDED = Native.bind("orekit_rs_blended_orbits", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, JAVA_DOUBLE, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    /** Orbits between two others that go on by themselves (OrbitBlender, FieldOrbitBlender with propagators of two-body motion). */
    <T extends CalculusFieldElement<T>> void blended(FieldKind<T> kind, int n) {
        int size = kind == null ? 1 : kind.size, results = kind == null ? 9 : ORBIT;
        double[][] x = new double[n][15 * size];
        AbsoluteDate[][] dates = new AbsoluteDate[n][3];
        int[] steps = new int[n];
        MemorySegment d = c.allocate(6L * n), s = c.arena.allocate(4L * n, 8), out = c.allocate((long) results * size * n);
        for (int i = 0; i < n; i++) {
            double span = Math.pow(10, c.uniform(1, 5));
            dates[i][0] = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e8, 1e8));
            dates[i][1] = dates[i][0].shiftedBy(span);
            dates[i][2] = dates[i][0].shiftedBy(span * (i % 9 == 0 ? c.random.nextInt(2) : c.uniform(-0.05, 1.05)));
            for (int k = 0; k < 3; k++) FieldCoordinateCases.write(d, 6L * i + 2 * k, dates[i][k]);
            s.setAtIndex(JAVA_INT, i, steps[i] = c.random.nextInt(-1, 5));
            // the dates of the orbits have no derivatives, with which Orekit's propagator never arrives (F415)
            double[] a = elements(0, PositionAngleType.MEAN, EARTH), b = a.clone(), given = new double[15];
            for (int k = 0; k < 6; k++) b[k] *= 1 + 1e-3 * c.uniform(-1, 1);
            for (int k = 0; k < 3; k++) given[k] = c.random.nextInt(3) == 0 ? 0 : c.uniform(-1, 1) * 0.1;
            System.arraycopy(a, 0, given, 3, 6);
            System.arraycopy(b, 0, given, 9, 6);
            double slope = Math.pow(10, c.uniform(-6, 0));
            for (int j = 0; j < 15; j++) for (int m = 0; m < size; m++) x[i][j * size + m] = m == 0 ? given[j] : j < 2 || c.random.nextInt(5) == 0 ? 0 : c.uniform(-1, 1) * slope * (Math.abs(given[j]) + 1e-3);
        }
        try { BLENDED.invokeExact(kind == null ? -1 : kind.code, (long) n, EARTH, d, s, c.rows(n, i -> x[i]), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        c.compare("orbits between two others, " + (kind == null ? "without derivatives" : kind.name), n, out, i -> {
            if (kind == null) {
                double[] y = x[i], row = new double[9];
                Arrays.fill(row, Double.NaN);
                Orbit o = orNull(() -> {
                    List<Orbit> two = new ArrayList<>();
                    for (int k = 0; k < 2; k++) two.add(new CartesianOrbit(new PVCoordinates(new Vector3D(y[3 + 6 * k], y[4 + 6 * k], y[5 + 6 * k]), new Vector3D(y[6 + 6 * k], y[7 + 6 * k], y[8 + 6 * k])), FRAME, dates[i][k].shiftedBy(y[k]), EARTH));
                    var step = steps[i] < 0 ? SmoothStepFactory.getQuadratic() : SmoothStepFactory.getGeneralOrder(steps[i]);
                    return new org.orekit.propagation.OrbitBlender(step, new org.orekit.propagation.analytical.KeplerianPropagator(two.getFirst()), FRAME).interpolate(dates[i][2].shiftedBy(y[2]), two);
                });
                PVCoordinates pv = o == null ? null : orNull(o::getPVCoordinates);
                if (pv != null) for (int m = 0; m < 9; m++) row[m] = (m < 3 ? pv.getPosition() : m < 6 ? pv.getVelocity() : pv.getAcceleration()).toArray()[m % 3];
                return row;
            }
            Numbers<T> in = new Numbers<>(kind, x[i]);
            Results<T> r = new Results<>(kind);
            T[] shifts = in.some(3);
            T mu = kind.field.getZero().newInstance(EARTH);
            List<FieldPVCoordinates<T>> places = List.of(new FieldPVCoordinates<>(in.vector(), in.vector()), new FieldPVCoordinates<>(in.vector(), in.vector()));
            describe(r, dates[i][2], () -> {
                List<FieldOrbit<T>> two = new ArrayList<>();
                for (int k = 0; k < 2; k++) two.add(new FieldCartesianOrbit<>(places.get(k), FRAME, FieldCoordinateCases.at(kind, dates[i][k], shifts[k]), mu));
                var step = steps[i] < 0 ? SmoothStepFactory.getQuadratic(kind.field) : SmoothStepFactory.getFieldGeneralOrder(kind.field, steps[i]);
                return new org.orekit.propagation.FieldOrbitBlender<>(step, new org.orekit.propagation.analytical.FieldKeplerianPropagator<>(two.getFirst()), FRAME).interpolate(FieldCoordinateCases.at(kind, dates[i][2], shifts[2]), two);
            });
            return r.row(ORBIT);
        });
    }

    private double[] numbers(FieldKind<?> kind, int i, int[] k) {
        double mu = c.random.nextInt(12) == 0 ? pick(1.32712440018e20, 4.9e12, 1) : EARTH;
        double[] y = elements(k[1], ANGLES[k[2]], mu), v = new double[GIVEN];
        System.arraycopy(y, 0, v, 0, 6);
        System.arraycopy(rates(k[1], ANGLES[k[2]], y, mu), 0, v, 6, 6);
        System.arraycopy(place(mu), 0, v, 12, 9);
        System.arraycopy(elements(k[3], ANGLES[k[4]], mu), 0, v, 21, 6);
        double[] times = {mu, mu * c.uniform(0.9, 1.1), i % 9 == 0 ? pick(0.0, -0.0) : p.special(i % 2 == 0 ? 1e2 : 1e5), p.special(1e3), p.special(1e3)};
        System.arraycopy(times, 0, v, 27, 5);
        if (i % 97 == 5) v[c.random.nextInt(27)] = Double.NaN;
        double[] x = new double[GIVEN * kind.size];
        double slope = Math.pow(10, c.uniform(-6, 1));
        boolean still = i % 11 == 0, whole = i % 5 == 0;
        int signs = c.random.nextInt(4);
        for (int j = 0; j < GIVEN; j++) for (int s = 0; s < kind.size; s++) {
            double size = (Math.abs(v[j]) + (j == 27 ? 0 : 1e-3)) * slope;
            // the time and what both dates are shifted by may have no derivatives
            boolean none = still || j >= 27 && i % 3 == 0 || !whole && c.random.nextInt(6) == 0;
            x[j * kind.size + s] = s == 0 ? v[j] : none ? switch (signs) { case 0 -> -0.0; case 1 -> pick(0.0, -0.0); default -> 0.0; } : c.uniform(-size, size);
        }
        // a node that turns back as the satellite goes on, in nearly no inclination: what is left of the derivatives of the place are the smallest numbers there are
        if (k[1] == 2 && c.random.nextInt(8) == 0) {
            for (int j : new int[] {1, 2}) x[j * kind.size] = 0;
            x[3 * kind.size] = Math.pow(10, c.uniform(-163, -158));
            for (int s = 1; s < kind.size; s++) {
                for (int j = 0; j < 4; j++) x[j * kind.size + s] = 0;
                x[5 * kind.size + s] = -(x[4 * kind.size + s] = c.uniform(-1, 1));
            }
        }
        return x;
    }

    private Item item(FieldKind<?> kind, int i) {
        int[] k = {i % 5, c.random.nextInt(4), c.random.nextInt(3), c.random.nextInt(4), c.random.nextInt(3)};
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e9, 1e9));
        double[] x = numbers(kind, i, k);
        AbsoluteDate other = date;
        if (i % 7 != 0) other = date.shiftedBy(c.uniform(-1e4, 1e4));
        // both dates the same
        else System.arraycopy(x, 30 * kind.size, x, 31 * kind.size, kind.size);
        TimeOffset exact = i % 13 == 0 ? TimeOffset.ZERO : new TimeOffset(c.random.nextLong(-10_000, 10_000), c.random.nextLong(1_000_000_000_000_000_000L));
        return new Item(x, k, date, other, exact, i % 17 == 0 ? 0 : p.special(1e4));
    }

    private MemorySegment[] segments(FieldKind<?> kind, List<Item> items) {
        int n = items.size();
        MemorySegment dates = c.allocate(6L * n), choices = c.arena.allocate(4L * CHOICES * n, 8), seconds = c.allocate(n);
        for (int i = 0; i < n; i++) {
            Item item = items.get(i);
            FieldCoordinateCases.write(dates, 6L * i, item.date); FieldCoordinateCases.write(dates, 6L * i + 2, item.other); FieldCoordinateCases.write(dates, 6L * i + 4, item.exact);
            for (int j = 0; j < CHOICES; j++) choices.setAtIndex(JAVA_INT, (long) CHOICES * i + j, item.choices[j]);
            seconds.setAtIndex(JAVA_DOUBLE, i, item.seconds);
        }
        return new MemorySegment[] {c.rows(n, i -> items.get(i).x), dates, choices, seconds, c.allocate((long) n * RESULTS * kind.size)};
    }

    private static void call(FieldKind<?> kind, long n, MemorySegment[] s) {
        try { ORBITS.invokeExact(kind.code, n, s[0], s[1], s[2], s[3], s[4]); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    <T extends CalculusFieldElement<T>> void compare(FieldKind<T> kind, int n) {
        List<Item> items = new ArrayList<>();
        for (int i = 0; i < n; i++) items.add(item(kind, i));
        MemorySegment[] s = segments(kind, items);
        call(kind, n, s);
        c.compare("orbits, " + kind.name, n, s[4], i -> orbits(kind, items.get(i)));
    }

    <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) {
        int n = 200;
        List<Item> items = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            int[] k = {i % 2, i % 4, i % 3, (i + 1) % 4, (i + 1) % 3};
            double[] y = new double[GIVEN];
            double[] e = {7e6 + 1e4 * i, 0.01, 1, 2, 3, 0.1 * i};
            for (int half = 0; half < 2; half++) {
                double[] z = switch (k[1 + 2 * half]) {
                    case 0 -> { PVCoordinates pv = new KeplerianOrbit(e[0], e[1], e[2], e[3], e[4], e[5], PositionAngleType.TRUE, FRAME, AbsoluteDate.J2000_EPOCH, EARTH).getPVCoordinates(); yield motion(pv.getPosition(), pv.getVelocity()); }
                    case 1 -> e;
                    case 2 -> new double[] {e[0], 0.006, 0.008, 1, 3, 2 + e[5]};
                    default -> new double[] {e[0], 0.006, 0.008, 0.3, -0.2, 5 + e[5]};
                };
                System.arraycopy(z, 0, y, 21 * half, 6);
                if (half == 0) System.arraycopy(rates(k[1], ANGLES[k[2]], z, EARTH), 0, y, 6, 6);
            }
            System.arraycopy(place(EARTH), 0, y, 12, 9);
            y[27] = y[28] = EARTH; y[29] = 100;
            double[] x = new double[GIVEN * kind.size];
            for (int j = 0; j < x.length; j++) x[j] = j % kind.size == 0 ? y[j / kind.size] : 1e-3 * y[j / kind.size] * c.uniform(-1, 1);
            items.add(new Item(x, k, AbsoluteDate.J2000_EPOCH, AbsoluteDate.J2000_EPOCH.shiftedBy(50.0), new TimeOffset(10.0), 60));
        }
        MemorySegment[] s = segments(kind, items);
        EnvironmentCheck.speed("everything about orbits, " + kind.name, n, () -> { double sum = 0; for (Item item : items) sum += orbits(kind, item)[0]; if (sum == 1) throw new IllegalStateException(); }, () -> call(kind, n, s));
    }
}
