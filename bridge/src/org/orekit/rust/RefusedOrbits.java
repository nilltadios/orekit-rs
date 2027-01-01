package org.orekit.rust;

import java.util.Map;
import java.util.function.BiConsumer;
import org.hipparchus.Field;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** The parts of {@link RefusalsParity} about orbits. */
final class RefusedOrbits {
    private static final Frame FRAME = FramesFactory.getGCRF();
    private static final AbsoluteDate DATE = AbsoluteDate.J2000_EPOCH;
    private static final OrbitParamsType[] SETS = FieldOrbitCases.SETS;
    private static final PositionAngleType[] ANGLES = FieldOrbitCases.ANGLES;
    private static final Field<Binary64> FIELD = Binary64Field.getInstance();

    private RefusedOrbits() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        parts.put("orbits", (p, n) -> { for (int i = 0; i < n; i++) one(p, false); });
        parts.put("orbits with derivatives", (p, n) -> { for (int i = 0; i < n; i++) one(p, true); });
    }

    /** Elements of an orbit, of which many do not fit together. */
    static double[] elements(RefusalsParity.Part p, int set) {
        double a = p.within(6.5e6, 5e7), angle = p.one(6) ? p.within(-1e17, 1e17) : p.within(-7, 7), e = p.one(3) ? p.within(-0.2, 2) : p.within(0, 0.9);
        if (p.one(4)) a = -a;
        if (p.one(40)) angle = Double.NaN;
        if (p.one(60)) a = 0;
        double first = p.within(-4, 4), second = p.within(-4, 4), i = p.one(20) ? Math.PI : p.one(20) ? 0 : p.within(0, 3);
        return switch (set) {
            case 1 -> new double[] {a, a < 0 && !p.one(4) ? 1 + Math.abs(e) : e, i, first, second, angle};
            case 2 -> new double[] {a, e * Math.cos(first), e * Math.sin(first), i, second, angle};
            case 3 -> new double[] {a, e * Math.cos(first), e * Math.sin(first), second / 4, first / 4, angle};
            default -> {
                double[] y = place(p);
                yield new double[] {y[0], y[1], y[2], y[3], y[4], y[5]};
            }
        };
    }

    /** Position, velocity and acceleration: on a closed or an open orbit, straight up, at rest or at the center. */
    static double[] place(RefusalsParity.Part p) {
        Vector3D x = new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5)).scalarMultiply(p.within(6.5e6, 5e7));
        Vector3D v = new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5)).scalarMultiply(p.one(3) ? p.within(8e3, 2e4) : p.within(1e3, 7e3));
        switch (p.below(12)) {
            case 0 -> v = x.scalarMultiply(0.001 / 1024);
            case 1 -> v = Vector3D.ZERO;
            case 2 -> { if (p.one(2)) x = Vector3D.ZERO; }
            default -> { }
        }
        Vector3D a = p.one(2) ? Vector3D.ZERO : new Vector3D(-Constants.EIGEN5C_EARTH_MU / Math.pow(x.getNorm(), 3), x).add(new Vector3D(p.within(-1e-3, 1e-3), p.within(-1e-3, 1e-3), 0));
        return new double[] {x.getX(), x.getY(), x.getZ(), v.getX(), v.getY(), v.getZ(), a.getX(), a.getY(), a.getZ()};
    }

    private static Vector3D vector(double[] x, int i) { return new Vector3D(x[i], x[i + 1], x[i + 2]); }
    private static FieldVector3D<Binary64> field(double[] x, int i) { return new FieldVector3D<>(FIELD, vector(x, i)); }

    private static void one(RefusalsParity.Part p, boolean field) {
        int set = p.below(4), kind = p.below(3);
        boolean place = p.one(2);
        double[] x = place ? place(p) : elements(p, set);
        double mu = Constants.EIGEN5C_EARTH_MU;
        int what = p.below(field ? 10 : 8), other = p.below(4), angle = p.below(3), element = p.below(9);
        double dt = p.one(10) ? 0 : p.one(5) ? p.within(-1e18, 1e18) : p.within(-1e5, 1e5);
        Object[] wish = switch (what) { case 1 -> new Object[] {what, other, angle}; case 2 -> new Object[] {what, dt}; case 4, 5 -> new Object[] {what, element}; case 6, 7, 9 -> new Object[] {what, angle}; default -> new Object[] {what}; };
        if (!field) p.ask(place ? "place" : "orbit", () -> {
            Orbit o = place ? through(set, x, mu) : SETS[set].mapArrayToOrbit(x, null, ANGLES[kind], DATE, mu, FRAME);
            act(o, what, other, angle, element, dt);
        }, set, kind, x, mu, wish[0], rest(wish));
        else p.ask(place ? "field place" : "field orbit", () -> {
            FieldOrbit<Binary64> o;
            if (place) o = through(set, new FieldPVCoordinates<>(field(x, 0), field(x, 3), field(x, 6)), new Binary64(mu));
            else {
                Binary64[] y = new Binary64[6];
                for (int i = 0; i < 6; i++) y[i] = new Binary64(x[i]);
                o = SETS[set].mapArrayToOrbit(y, null, ANGLES[kind], FieldAbsoluteDate.getJ2000Epoch(FIELD), new Binary64(mu), FRAME);
            }
            act(o, what, other, angle, element, dt);
        }, set, kind, x, mu, wish[0], rest(wish));
    }

    /** The numbers after the first one. */
    private static Object rest(Object[] wish) {
        if (wish.length == 2 && wish[1] instanceof Double x) return new double[] {x};
        return java.util.Arrays.stream(wish).skip(1).mapToInt(n -> (Integer) n).toArray();
    }

    private static Orbit through(int set, double[] x, double mu) {
        PVCoordinates pv = new PVCoordinates(vector(x, 0), vector(x, 3), vector(x, 6));
        return switch (set) { case 1 -> new KeplerianOrbit(pv, FRAME, DATE, mu); case 2 -> new CircularOrbit(pv, FRAME, DATE, mu); case 3 -> new EquinoctialOrbit(pv, FRAME, DATE, mu); default -> new CartesianOrbit(pv, FRAME, DATE, mu); };
    }

    private static FieldOrbit<Binary64> through(int set, FieldPVCoordinates<Binary64> pv, Binary64 mu) {
        FieldAbsoluteDate<Binary64> date = FieldAbsoluteDate.getJ2000Epoch(FIELD);
        return switch (set) { case 1 -> new FieldKeplerianOrbit<>(pv, FRAME, date, mu); case 2 -> new FieldCircularOrbit<>(pv, FRAME, date, mu); case 3 -> new FieldEquinoctialOrbit<>(pv, FRAME, date, mu);
            default -> new FieldCartesianOrbit<>(pv, FRAME, date, mu); };
    }

    private static void act(Orbit o, int what, int other, int angle, int element, double dt) {
        PositionAngleType type = ANGLES[angle];
        switch (what) {
            case 1 -> SETS[other].convertType(o);
            case 2 -> o.shiftedBy(dt).getPVCoordinates();
            case 3 -> o.getPVCoordinates();
            case 4 -> { switch (element) { case 0 -> o.getE(); case 1 -> o.getI(); case 2 -> o.getEquinoctialEx(); case 3 -> o.getEquinoctialEy(); case 4 -> o.getHx(); case 5 -> o.getHy(); case 6 -> o.getLM(); case 7 -> o.getLE(); default -> o.getLv(); } }
            case 5 -> { switch (element) { case 0 -> o.getEDot(); case 1 -> o.getIDot(); case 2 -> o.getEquinoctialExDot(); case 3 -> o.getEquinoctialEyDot(); case 4 -> o.getHxDot(); case 5 -> o.getHyDot(); case 6 -> o.getLMDot(); case 7 -> o.getLEDot();
                default -> o.getLvDot(); } }
            case 6 -> { switch (o) { case KeplerianOrbit k -> k.getAnomaly(type); case CircularOrbit k -> k.getAlpha(type); case EquinoctialOrbit k -> k.getL(type); default -> throw new NullPointerException(); } }
            case 7 -> o.getJacobianWrtCartesian(type, new double[6][6]);
            default -> { }
        }
    }

    private static void act(FieldOrbit<Binary64> o, int what, int other, int angle, int element, double dt) {
        PositionAngleType type = ANGLES[angle];
        switch (what) {
            case 1 -> SETS[other].convertType(o);
            case 2 -> o.shiftedBy(dt).getPVCoordinates();
            case 3 -> o.getPVCoordinates();
            case 4 -> { switch (element) { case 0 -> o.getE(); case 1 -> o.getI(); case 2 -> o.getEquinoctialEx(); case 3 -> o.getEquinoctialEy(); case 4 -> o.getHx(); case 5 -> o.getHy(); case 6 -> o.getLM(); case 7 -> o.getLE(); default -> o.getLv(); } }
            case 5 -> { switch (element) { case 0 -> o.getEDot(); case 1 -> o.getIDot(); case 2 -> o.getEquinoctialExDot(); case 3 -> o.getEquinoctialEyDot(); case 4 -> o.getHxDot(); case 5 -> o.getHyDot(); case 6 -> o.getLMDot(); case 7 -> o.getLEDot();
                default -> o.getLvDot(); } }
            case 6 -> { switch (o) { case FieldKeplerianOrbit<Binary64> k -> k.getAnomaly(type); case FieldCircularOrbit<Binary64> k -> k.getAlpha(type); case FieldEquinoctialOrbit<Binary64> k -> k.getL(type); default -> throw new NullPointerException(); } }
            case 7 -> o.getJacobianWrtCartesian(type, MathArrays.buildArray(FIELD, 6, 6));
            case 8 -> o.getApoapsisRadius();
            case 9 -> o.getJacobianWrtParameters(type, MathArrays.buildArray(FIELD, 6, 6));
            default -> { }
        }
    }
}
