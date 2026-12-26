package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.hipparchus.util.MathArrays;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.control.relative.FieldRelativeManeuverComputer;
import org.orekit.control.relative.forced.*;
import org.orekit.control.relative.natural.*;
import org.orekit.control.relative.theories.*;
import org.orekit.forces.maneuvers.FieldImpulseManeuver;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.propagation.events.FieldApsideDetector;
import org.orekit.propagation.events.FieldDateDetector;
import org.orekit.propagation.events.FieldEventDetector;
import org.orekit.propagation.relative.FieldAbstractRelativeProvider;
import org.orekit.propagation.relative.clohessywiltshire.FieldClohessyWiltshireProvider;
import org.orekit.propagation.relative.maneuver.*;
import org.orekit.propagation.relative.yamanakaankersen.FieldYamanakaAnkersenProvider;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares relative maneuvers with derivatives, forced trajectories, maneuver computer, and
 * natural circumnavigation against Orekit bit for bit across all {@link FieldKind}s, including
 * hyperbolic and exactly circular targets, signed zeros, equal dates, refused inputs, and all
 * stored fields (central attraction, exact dates, frames/LOFs, orbit types/elements, isp, vExhaust).
 */
public final class FieldRelativeManeuverParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_relative_maneuver_count",
        FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle MANEUVER = Native.bind("orekit_rs_field_relative_maneuver",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FORCED = Native.bind("orekit_rs_field_forced_motion",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle COMPUTER = Native.bind("orekit_rs_field_maneuver_computer",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle NATURAL = Native.bind("orekit_rs_field_natural_circumnavigation",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private static final int MAN_GIVEN = count(0), MAN_DATES = count(1), MAN_INTS = count(2);
    private static final int MAN_OUT_INTS = count(3), MAN_OUT_DATES = count(4), MAN_RESULTS = count(5);
    private static final int MAX_WP = count(6);
    private static final int FORCED_GIVEN = count(7), FORCED_DATES = count(8), FORCED_INTS = count(9);
    private static final int FORCED_OUT_INTS = count(10), FORCED_OUT_DATES = count(11), FORCED_RESULTS = count(12);
    private static final int MAX_MAN = count(13);
    private static final int COMP_GIVEN = count(14), COMP_DATES = count(15), COMP_INTS = count(16);
    private static final int COMP_OUT_INTS = count(17), COMP_OUT_DATES = count(18), COMP_RESULTS = count(19);
    private static final int NAT_GIVEN = count(20), NAT_DATES = count(21), NAT_INTS = count(22);
    private static final int NAT_OUT_INTS = count(23), NAT_OUT_DATES = count(24), NAT_RESULTS = count(25);

    private static final LOFType[] LOFS = LOFType.values();
    private static final OrbitParamsType[] SETS = {OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL};
    private static final PositionAngleType[] ANGLES = {PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE};
    private static final double MU = Constants.EIGEN5C_EARTH_MU;
    private static final Frame GCRF = FramesFactory.getGCRF();
    private static final Frame EME2000 = FramesFactory.getEME2000();
    private static final String KIND = System.getProperty("kind", "");

    private final EnvironmentCheck c = new EnvironmentCheck(103);

    private void report(String name, long values, long bad) {
        c.failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, values, bad);
    }

    private static int count(int what) {
        try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private static List<FieldKind<?>> kinds() {
        return FieldKind.all().stream().filter(k -> k.name.startsWith(KIND)).toList();
    }

    private static Frame frameOf(int id) {
        return switch (id) {
            case 0 -> GCRF;
            case 1 -> EME2000;
            default -> FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        };
    }

    private static int frameIdOf(Frame f) {
        if (f == GCRF) return 0;
        if (f == EME2000) return 1;
        return 2;
    }

    private static int attitudeFrameId(FrameAlignedProvider p) {
        if (p.getAttitudeRotation(null, AbsoluteDate.J2000_EPOCH, GCRF).getAngle() == 0.0) return 0;
        if (p.getAttitudeRotation(null, AbsoluteDate.J2000_EPOCH, EME2000).getAngle() == 0.0) return 1;
        return 2;
    }

    private static int lofCode(LOF lof) {
        for (int i = 0; i < LOFS.length; i++) if (LOFS[i] == lof) return i;
        return -1;
    }

    private static int setCode(OrbitParamsType t) {
        return switch (t) {
            case CARTESIAN -> 0;
            case KEPLERIAN -> 1;
            case CIRCULAR -> 2;
            case EQUINOCTIAL -> 3;
        };
    }

    private static int angleCode(PositionAngleType a) {
        return switch (a) {
            case MEAN -> 0;
            case ECCENTRIC -> 1;
            case TRUE -> 2;
        };
    }

    private static long[] dateParts(AbsoluteDate d) {
        return new long[] {d.getSeconds(), d.getAttoSeconds()};
    }

    /** Speed of the exhaust as Orekit stores it, without a way to ask for it. */
    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> T exhaust(FieldImpulseManeuver<T> m) {
        try {
            var field = FieldImpulseManeuver.class.getDeclaredField("vExhaust");
            field.setAccessible(true);
            return (T) field.get(m);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    private static <T extends CalculusFieldElement<T>> T fieldShift(FieldAbsoluteDate<T> d) {
        return d.durationFrom(new FieldAbsoluteDate<>(d.getField(), d.toAbsoluteDate()));
    }

    private void fillNumber(double[] buf, int idx, int size, double val, double dScale, boolean zeroDerivs) {
        buf[idx * size] = val;
        if (!zeroDerivs) {
            for (int d = 1; d < size; d++) {
                buf[idx * size + d] = c.random.nextInt(5) == 0 ? (c.random.nextBoolean() ? 0.0 : -0.0) : c.uniform(-dScale, dScale);
            }
        }
    }

    private double signedZero() {
        return c.random.nextBoolean() ? 0.0 : -0.0;
    }

    private static <T extends CalculusFieldElement<T>> T[] readArr(FieldKind<T> kind, double[] x, int offset, int len) {
        T[] out = MathArrays.buildArray(kind.field, len);
        for (int i = 0; i < len; i++) out[i] = kind.read(x, (offset + i) * kind.size);
        return out;
    }

    private static <T extends CalculusFieldElement<T>> FieldVector3D<T> readVec(FieldKind<T> kind, double[] x, int offset) {
        return new FieldVector3D<>(kind.read(x, offset * kind.size), kind.read(x, (offset + 1) * kind.size), kind.read(x, (offset + 2) * kind.size));
    }

    private static <T extends CalculusFieldElement<T>> TimeStampedFieldPVCoordinates<T> readStamped(
        FieldKind<T> kind, double[] x, int offset, AbsoluteDate baseDate) {
        T shift = kind.read(x, offset * kind.size);
        FieldAbsoluteDate<T> at = new FieldAbsoluteDate<>(kind.field, baseDate).shiftedBy(shift);
        return new TimeStampedFieldPVCoordinates<>(at, readVec(kind, x, offset + 1), readVec(kind, x, offset + 4), readVec(kind, x, offset + 7));
    }

    private static <T extends CalculusFieldElement<T>> FieldOrbit<T> buildOrbit(
        FieldKind<T> kind, double[] x, int offset, AbsoluteDate date, Frame frame, int way, int set, int angle) {
        T[] values = readArr(kind, x, offset, 6);
        T[] rates = readArr(kind, x, offset + 6, 6);
        T mu = kind.read(x, (offset + 12) * kind.size);
        T shift = kind.read(x, (offset + 13) * kind.size);
        FieldAbsoluteDate<T> at = new FieldAbsoluteDate<>(kind.field, date).shiftedBy(shift);
        OrbitParamsType type = SETS[set];
        PositionAngleType ang = ANGLES[angle];
        if (way == 0) {
            if (set == 0) {
                FieldPVCoordinates<T> pv = new FieldPVCoordinates<>(
                    new FieldVector3D<>(values[0], values[1], values[2]),
                    new FieldVector3D<>(values[3], values[4], values[5]));
                return new FieldCartesianOrbit<>(pv, frame, at, mu);
            }
            return type.mapArrayToOrbit(values, null, ang, at, mu, frame);
        } else if (way == 1) {
            if (set == 0) {
                FieldPVCoordinates<T> pv = new FieldPVCoordinates<>(
                    new FieldVector3D<>(values[0], values[1], values[2]),
                    new FieldVector3D<>(values[3], values[4], values[5]),
                    new FieldVector3D<>(rates[3], rates[4], rates[5]));
                return new FieldCartesianOrbit<>(pv, frame, at, mu);
            }
            return type.mapArrayToOrbit(values, rates, ang, at, mu, frame);
        } else {
            TimeStampedFieldPVCoordinates<T> pv = new TimeStampedFieldPVCoordinates<>(at,
                new FieldVector3D<>(values[0], values[1], values[2]),
                new FieldVector3D<>(values[3], values[4], values[5]),
                new FieldVector3D<>(rates[3], rates[4], rates[5]));
            return switch (set) {
                case 1 -> new FieldKeplerianOrbit<>(pv, frame, mu);
                case 2 -> new FieldCircularOrbit<>(pv, frame, mu);
                case 3 -> new FieldEquinoctialOrbit<>(pv, frame, mu);
                default -> new FieldCartesianOrbit<>(pv, frame, mu);
            };
        }
    }

    private void packOrbit(double[] row, int offset, int size, int way, int set, int angle,
                           double a, double e, double inc, double pa, double raan, double nu,
                           double mu, boolean forced, boolean zeroDateDeriv, boolean exactCircular) {
        AbsoluteDate refDate = AbsoluteDate.J2000_EPOCH;
        KeplerianOrbit kep = new KeplerianOrbit(a, e, inc, pa, raan, nu, PositionAngleType.TRUE, GCRF, refDate, mu);
        Orbit o = SETS[set].convertType(kep);
        double[] vals = new double[6];
        double[] rates = new double[6];
        if (way == 2 || set == 0) {
            PVCoordinates pv = kep.getPVCoordinates();
            vals = new double[] {pv.getPosition().getX(), pv.getPosition().getY(), pv.getPosition().getZ(),
                pv.getVelocity().getX(), pv.getVelocity().getY(), pv.getVelocity().getZ()};
            Vector3D acc = forced ? pv.getAcceleration().add(new Vector3D(c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3)))
                                  : Vector3D.ZERO;
            rates = new double[] {pv.getVelocity().getX(), pv.getVelocity().getY(), pv.getVelocity().getZ(),
                acc.getX(), acc.getY(), acc.getZ()};
        } else {
            o.getType().mapOrbitToArray(o, ANGLES[angle], vals, rates);
            if (exactCircular) {
                if (set == 1) vals[1] = 0.0;
                else if (set == 2 || set == 3) { vals[1] = 0.0; vals[2] = 0.0; }
            }
            if (forced) {
                rates[0] += c.uniform(-1e-2, 1e-2);
                rates[1] += c.uniform(-1e-8, 1e-8);
                rates[5] += c.uniform(-1e-7, 1e-7);
            }
        }
        for (int k = 0; k < 6; k++) {
            double dScale = (way == 2 || set == 0) ? (k < 3 ? 10.0 : 0.05) : (k == 0 ? 10.0 : 1e-6);
            boolean zeroD = exactCircular && ((set == 1 && k == 1) || ((set == 2 || set == 3) && (k == 1 || k == 2)));
            fillNumber(row, offset + k, size, vals[k], dScale, zeroD);
            fillNumber(row, offset + 6 + k, size, rates[k], dScale * 1e-3, !forced);
        }
        fillNumber(row, offset + 12, size, mu, 1e5, c.random.nextBoolean());
        fillNumber(row, offset + 13, size, zeroDateDeriv ? signedZero() : 0.0, 1e-2, zeroDateDeriv);
    }

    private void packStamped(double[] row, int offset, int size, Vector3D p, Vector3D v, Vector3D a, boolean zeroDateDeriv, boolean zeroVecDerivs) {
        fillNumber(row, offset, size, zeroDateDeriv ? signedZero() : 0.0, 1e-2, zeroDateDeriv);
        double[] pa = p.toArray(), va = v.toArray(), aa = a.toArray();
        for (int k = 0; k < 3; k++) {
            fillNumber(row, offset + 1 + k, size, pa[k], 1.0, zeroVecDerivs);
            fillNumber(row, offset + 4 + k, size, va[k], 1e-2, zeroVecDerivs);
            fillNumber(row, offset + 7 + k, size, aa[k], 1e-4, zeroVecDerivs || a.getNorm2Sq() == 0.0);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putVec(List<T> out, FieldVector3D<T> v) {
        out.add(v.getX()); out.add(v.getY()); out.add(v.getZ());
    }

    private static <T extends CalculusFieldElement<T>> void putNan(List<T> out, FieldKind<T> kind, int n) {
        T nan = kind.field.getZero().newInstance(Double.NaN);
        for (int i = 0; i < n; i++) out.add(nan);
    }

    private static <T extends CalculusFieldElement<T>> void putStamped(
        List<T> out, long[] dates, int dateSlot, TimeStampedFieldPVCoordinates<T> s) {
        long[] dp = dateParts(s.getDate().toAbsoluteDate());
        dates[dateSlot * 2] = dp[0];
        dates[dateSlot * 2 + 1] = dp[1];
        out.add(fieldShift(s.getDate()));
        putVec(out, s.getPosition());
        putVec(out, s.getVelocity());
        putVec(out, s.getAcceleration());
    }

    private static <T extends CalculusFieldElement<T>> void putStampedNan(
        List<T> out, FieldKind<T> kind, long[] dates, int dateSlot) {
        dates[dateSlot * 2] = 0;
        dates[dateSlot * 2 + 1] = 0;
        putNan(out, kind, 10);
    }

    /** Writes setCode, angleCode, exact date parts, plus 17 field scalars (shift, mu, 6 elements, PV+acc). */
    private static <T extends CalculusFieldElement<T>> void putOrbit(
        List<T> out, FieldKind<T> kind, int[] ints, int setIdx, int angIdx, long[] dates, int dateSlot, FieldOrbit<T> o) {
        OrbitParamsType type = o.getType();
        ints[setIdx] = setCode(type);
        long[] dp = dateParts(o.getDate().toAbsoluteDate());
        dates[dateSlot * 2] = dp[0];
        dates[dateSlot * 2 + 1] = dp[1];
        out.add(fieldShift(o.getDate()));
        out.add(o.getMu());
        if (type == OrbitParamsType.CARTESIAN) {
            ints[angIdx] = -1;
            FieldPVCoordinates<T> pv = o.getPVCoordinates();
            putVec(out, pv.getPosition());
            putVec(out, pv.getVelocity());
        } else {
            PositionAngleType ang = ((PositionAngleBased<?>) o).getCachedPositionAngleType();
            ints[angIdx] = angleCode(ang);
            T[] vals = MathArrays.buildArray(kind.field, 6);
            type.mapOrbitToArray(o, ang, vals, null);
            for (int k = 0; k < 6; k++) out.add(vals[k]);
        }
        try {
            FieldPVCoordinates<T> pv = o.getPVCoordinates();
            putVec(out, pv.getPosition());
            putVec(out, pv.getVelocity());
            putVec(out, pv.getAcceleration());
        } catch (RuntimeException e) {
            putNan(out, kind, 9);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putOrbitNan(
        List<T> out, FieldKind<T> kind, int[] ints, int setIdx, int angIdx, long[] dates, int dateSlot) {
        ints[setIdx] = -1;
        ints[angIdx] = -1;
        dates[dateSlot * 2] = 0;
        dates[dateSlot * 2 + 1] = 0;
        putNan(out, kind, 17);
    }

    /** Packs a forced motion payload (80 scalars at payloadOff, 8 dates at dateOff) and returns ints {kind, natLof, pA, pB, flag}. */
    private int[] packForcedMotion(double[] x, int payloadOff, int size, long[] dates, int dateOff,
                                   AbsoluteDate[] motionDates, int caseIdx, double targetMeanMotion,
                                   int maxWpLimit, boolean includeRefused) {
        int kind = caseIdx % 4;
        AbsoluteDate d0 = new AbsoluteDate(2024, 1 + (caseIdx % 12), 1 + (caseIdx % 27), caseIdx % 24, (caseIdx * 7) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
        for (int k = 0; k < 8; k++) {
            motionDates[k] = d0;
            long[] dp = dateParts(d0);
            dates[(dateOff + k) * 2] = dp[0];
            dates[(dateOff + k) * 2 + 1] = dp[1];
        }
        boolean edge = includeRefused && caseIdx < 24;
        switch (kind) {
            case 0 -> { // FieldCircularMotion
                boolean zeroDeriv = caseIdx % 3 == 0;
                double radius = c.uniform(10.0, 2000.0);
                double inc = (caseIdx % 8 == 0) ? signedZero() : c.uniform(-2.5, 2.5);
                double raan = (caseIdx % 12 == 0) ? signedZero() : c.uniform(-Math.PI, Math.PI);
                double dur = c.uniform(300.0, 12000.0);
                double startAng = (caseIdx % 16 == 0) ? signedZero() : c.uniform(-Math.PI, Math.PI);
                int pts = c.random.nextInt(1, Math.min(7, maxWpLimit));
                int revs = c.random.nextInt(1, Math.max(2, Math.min(4, (maxWpLimit - 1) / Math.max(1, pts) + 1)));
                if (1 + pts * revs > maxWpLimit) revs = 1;
                if (maxWpLimit > 13 && caseIdx >= 40 && caseIdx % 8 == 4) { pts = 13; revs = 1; } // the first number whose part of a turn depends on the order of rounding
                int retro = c.random.nextBoolean() ? 1 : 0;
                if (edge) {
                    switch (caseIdx / 4) {
                        case 0 -> radius = signedZero();    // refused: radius <= 0
                        case 1 -> radius = -50.0;           // refused: radius < 0
                        case 2 -> dur = signedZero();       // refused: duration <= 0
                        case 3 -> pts = 0;                  // refused: points < 1
                        case 4 -> revs = 0;                 // refused: revs < 1
                        default -> { pts = 1; revs = 2; inc = -0.0; raan = -0.0; startAng = -0.0; } // edge valid
                    }
                }
                fillNumber(x, payloadOff, size, zeroDeriv ? signedZero() : 0.0, 1e-2, zeroDeriv);
                for (int k = 0; k < 3; k++) {
                    double v = (caseIdx % 8 == 0 && k == 2) ? signedZero() : c.uniform(-500, 500);
                    fillNumber(x, payloadOff + 1 + k, size, v, 0.5, false);
                }
                fillNumber(x, payloadOff + 4, size, radius, 0.5, false);
                fillNumber(x, payloadOff + 5, size, inc, 1e-4, caseIdx % 16 == 0);
                fillNumber(x, payloadOff + 6, size, raan, 1e-4, false);
                fillNumber(x, payloadOff + 7, size, dur, 0.5, false);
                fillNumber(x, payloadOff + 8, size, startAng, 1e-4, false);
                switch (caseIdx) { // not numbers, or not finite
                    case 24 -> x[(payloadOff + 4) * size] = Double.NaN;
                    case 28 -> x[(payloadOff + 6) * size + size - 1] = Double.POSITIVE_INFINITY;
                    case 32 -> x[(payloadOff + 7) * size + size - 1] = Double.NaN;
                    case 36 -> x[(payloadOff + 5) * size + size - 1] = Double.NaN;
                    default -> { }
                }
                return new int[] {0, 2, pts, revs, retro};
            }
            case 1 -> { // FieldLinearMotion
                int natLof = caseIdx % LOFS.length;
                int nPts = c.random.nextInt(1, Math.min(10, maxWpLimit + 1));
                double dt = c.uniform(60.0, 5000.0);
                if (edge) {
                    switch (caseIdx / 4) {
                        case 0 -> nPts = 0;                 // refused: nPts < 1
                        case 1 -> { nPts = 1; dt = 0.0; }   // edge: nPts == 1 + equal dates
                        case 2 -> { nPts = 4; dt = 0.0; }   // edge: equal dates
                        default -> { nPts = 3; }
                    }
                }
                AbsoluteDate d1 = d0.shiftedBy(dt);
                motionDates[1] = d1;
                long[] dp1 = dateParts(d1);
                dates[(dateOff + 1) * 2] = dp1[0];
                dates[(dateOff + 1) * 2 + 1] = dp1[1];
                Vector3D p0 = (edge && caseIdx / 4 == 3) ? new Vector3D(-0.0, 0.0, -0.0)
                    : new Vector3D(c.uniform(-2000, 2000), c.uniform(-2000, 2000), c.uniform(-2000, 2000));
                Vector3D p1 = (edge && caseIdx / 4 == 3) ? new Vector3D(0.0, -0.0, 0.0)
                    : new Vector3D(c.uniform(-2000, 2000), c.uniform(-2000, 2000), c.uniform(-2000, 2000));
                Vector3D v0 = new Vector3D(c.uniform(-3, 3), c.uniform(-3, 3), c.uniform(-3, 3));
                Vector3D v1 = new Vector3D(c.uniform(-3, 3), c.uniform(-3, 3), c.uniform(-3, 3));
                Vector3D a0 = caseIdx % 2 == 0 ? new Vector3D(c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3)) : Vector3D.ZERO;
                Vector3D a1 = caseIdx % 3 == 0 ? new Vector3D(c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3)) : Vector3D.ZERO;
                packStamped(x, payloadOff, size, p0, v0, a0, caseIdx % 2 == 0, false);
                packStamped(x, payloadOff + 10, size, p1, v1, a1, caseIdx % 2 == 1, false);
                return new int[] {1, natLof, nPts, 0, 0};
            }
            case 2 -> { // FieldTearDropMotion
                double man = (c.random.nextBoolean() ? 1.0 : -1.0) * c.uniform(50.0, 2000.0);
                double ratio = switch (caseIdx % 6) {
                    case 0 -> 1.0 - FastMath.pow(10.0, c.uniform(-10, -1));
                    case 1 -> -FastMath.pow(10.0, c.uniform(-2, 3));
                    case 2 -> signedZero();
                    default -> c.uniform(-3.0, 0.9);
                };
                double turn = man * ratio;
                int nOrb = c.random.nextInt(1, Math.min(5, maxWpLimit));
                double tol = c.random.nextBoolean() ? 1e-12 : 1e-6;
                int maxIt = 1000;
                if (edge) {
                    switch (caseIdx / 4) {
                        case 0 -> man = signedZero();        // refused: maneuver == 0
                        case 1 -> nOrb = 0;                  // refused: count < 1
                        case 2 -> turn = man * 1.05;         // refused: same sign & |turn| >= |man|
                        case 3 -> turn = man;                // refused: |turn| == |man|
                        case 4 -> { maxIt = 1; tol = 1e-15; }// refused: max iterations exceeded
                        default -> { turn = signedZero(); }  // edge valid: turn = ±0.0
                    }
                }
                fillNumber(x, payloadOff, size, targetMeanMotion, 1e-8, false);
                fillNumber(x, payloadOff + 1, size, turn, 0.5, false);
                fillNumber(x, payloadOff + 2, size, man, 0.5, false);
                fillNumber(x, payloadOff + 3, size, caseIdx % 2 == 0 ? signedZero() : 0.0, 1e-2, caseIdx % 2 == 0);
                fillNumber(x, payloadOff + 4, size, tol, 0.0, true);
                if (caseIdx == 26) x[(payloadOff + 1) * size + size - 1] = Double.NaN;
                if (caseIdx == 30 || caseIdx == 34) x[(payloadOff + (caseIdx == 30 ? 1 : 2)) * size] = Double.NaN; // a distance that is not a number
                return new int[] {2, 2, nOrb, maxIt, 0};
            }
            default -> { // FieldCustomMotion
                int natLof = caseIdx % LOFS.length;
                int cnt = c.random.nextInt(2, Math.min(8, maxWpLimit) + 1);
                if (edge) {
                    switch (caseIdx / 4) {
                        case 0 -> cnt = 0; // empty list! valid for CustomMotion, refused by forcedManeuvers
                        case 1 -> cnt = 1; // 1 waypoint -> 0 maneuvers!
                        default -> cnt = 3;
                    }
                }
                AbsoluteDate cur = d0;
                for (int k = 0; k < cnt; k++) {
                    if (k > 0) {
                        double step = (edge && caseIdx / 4 == 2 && k == 1) ? 0.0 : c.uniform(100.0, 3000.0);
                        cur = cur.shiftedBy(step);
                    }
                    motionDates[k] = cur;
                    long[] dp = dateParts(cur);
                    dates[(dateOff + k) * 2] = dp[0];
                    dates[(dateOff + k) * 2 + 1] = dp[1];
                    Vector3D pos = (edge && caseIdx / 4 == 3)
                        ? new Vector3D(signedZero(), c.uniform(-100, 100), signedZero())
                        : new Vector3D(c.uniform(-2000, 2000), c.uniform(-2000, 2000), c.uniform(-2000, 2000));
                    Vector3D vel = new Vector3D(c.uniform(-5, 5), c.uniform(-5, 5), c.uniform(-5, 5));
                    Vector3D acc = new Vector3D(c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3));
                    packStamped(x, payloadOff + k * 10, size, pos, vel, acc, k % 2 == 0, false);
                }
                return new int[] {3, natLof, cnt, 0, 0};
            }
        }
    }

    private static <T extends CalculusFieldElement<T>> FieldForcedMotion<T> buildForcedMotion(
        FieldKind<T> kind, int motionKind, int natLofCode, int pA, int pB, int flag,
        double[] itemX, int payloadOff, AbsoluteDate[] motionDates) {
        return switch (motionKind) {
            case 0 -> {
                T shift = kind.read(itemX, payloadOff * kind.size);
                FieldAbsoluteDate<T> start = new FieldAbsoluteDate<>(kind.field, motionDates[0]).shiftedBy(shift);
                yield new FieldCircularMotion<>(
                    start,
                    readVec(kind, itemX, payloadOff + 1),
                    kind.read(itemX, (payloadOff + 4) * kind.size),
                    kind.read(itemX, (payloadOff + 5) * kind.size),
                    kind.read(itemX, (payloadOff + 6) * kind.size),
                    kind.read(itemX, (payloadOff + 7) * kind.size),
                    pA, pB,
                    kind.read(itemX, (payloadOff + 8) * kind.size),
                    flag != 0);
            }
            case 1 -> new FieldLinearMotion<>(
                readStamped(kind, itemX, payloadOff, motionDates[0]),
                pA,
                readStamped(kind, itemX, payloadOff + 10, motionDates[1]),
                LOFS[natLofCode]);
            case 2 -> {
                T mm = kind.read(itemX, payloadOff * kind.size);
                T turn = kind.read(itemX, (payloadOff + 1) * kind.size);
                T man = kind.read(itemX, (payloadOff + 2) * kind.size);
                T shift = kind.read(itemX, (payloadOff + 3) * kind.size);
                double tol = kind.read(itemX, (payloadOff + 4) * kind.size).getReal();
                FieldAbsoluteDate<T> inj = new FieldAbsoluteDate<>(kind.field, motionDates[0]).shiftedBy(shift);
                yield new FieldTearDropMotion<>(mm, turn, man, pA, inj).withTolerance(tol).withMaxIterations(pB);
            }
            default -> {
                List<TimeStampedFieldPVCoordinates<T>> list = new ArrayList<>(pA);
                for (int k = 0; k < pA; k++) list.add(readStamped(kind, itemX, payloadOff + k * 10, motionDates[k]));
                yield new FieldCustomMotion<>(list, LOFS[natLofCode]);
            }
        };
    }

    /** Generates target orbital parameters covering elliptical, exactly circular, and hyperbolic regimes. */
    private double[] drawTargetParams(int i, boolean allowHyperbolic) {
        boolean hyper = allowHyperbolic && (i % 7 == 0);
        boolean exactCirc = !hyper && (i % 5 == 0);
        double a, e, nu;
        if (hyper) {
            a = -c.uniform(8.0e6, 3.0e7);
            e = c.uniform(1.15, 2.5);
            double maxNu = FastMath.acos(-1.0 / e) * 0.65;
            nu = c.uniform(-maxNu, maxNu);
        } else if (exactCirc) {
            a = c.uniform(6.9e6, 4.2e7);
            e = 0.0;
            nu = c.uniform(-Math.PI, Math.PI);
        } else {
            a = c.uniform(6.9e6, 4.2e7);
            e = c.uniform(0.001, 0.72);
            nu = c.uniform(-Math.PI, Math.PI);
        }
        double inc = c.uniform(0.1, 2.7);
        double pa = c.uniform(-Math.PI, Math.PI);
        double raan = c.uniform(-Math.PI, Math.PI);
        double mu = MU * (1.0 + c.uniform(-1e-3, 1e-3));
        return new double[] {a, e, inc, pa, raan, nu, mu, exactCirc ? 1.0 : 0.0, hyper ? 1.0 : 0.0};
    }

    // ---- Section 1: FieldClohessyWiltshireManeuver & FieldYamanakaAnkersenManeuver ----
    private <T extends CalculusFieldElement<T>> void compareManeuvers(FieldKind<T> kind, int n) throws Throwable {
        double[] x = new double[n * MAN_GIVEN * kind.size];
        long[] dates = new long[n * MAN_DATES * 2];
        int[] ints = new int[n * MAN_INTS];
        AbsoluteDate[][] absDates = new AbsoluteDate[n][MAN_DATES];

        for (int i = 0; i < n; i++) {
            int theory = i % 2;
            int initMode = i % 3; // 0 = LOF, 1 = inertial, 2 = 1-arg unset chaser
            double[] tp = drawTargetParams(i, true);
            boolean exactCirc = tp[7] > 0.5, hyper = tp[8] > 0.5;
            double a = tp[0], e = tp[1], inc = tp[2], pa = tp[3], raan = tp[4], nu = tp[5], mu = tp[6];

            AbsoluteDate d0 = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 5) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            double chDt = (i % 4 == 0) ? 0.0 : c.uniform(-2000, 2000);
            double manDt = (i % 5 == 0) ? chDt : c.uniform(-3000, 3000);
            double afterDt = manDt + ((i % 6 == 0) ? 0.0 : c.uniform(-3000, 3000));
            // init target date: forward, backward, or exact equal date (tests >= 0.0!)
            double initDt = switch (i % 3) {
                case 0 -> 100.0;
                case 1 -> -100.0;
                default -> 0.0;
            };
            AbsoluteDate dc = d0.shiftedBy(chDt);
            AbsoluteDate dm = d0.shiftedBy(manDt);
            AbsoluteDate dInitT = dm.shiftedBy(initDt);
            AbsoluteDate da = d0.shiftedBy(afterDt);
            absDates[i] = new AbsoluteDate[] {d0, dc, dm, dInitT, da};
            for (int k = 0; k < MAN_DATES; k++) {
                long[] dp = dateParts(absDates[i][k]);
                dates[(i * MAN_DATES + k) * 2] = dp[0];
                dates[(i * MAN_DATES + k) * 2 + 1] = dp[1];
            }

            KeplerianOrbit k0 = new KeplerianOrbit(a, e, inc, pa, raan, nu, PositionAngleType.TRUE, GCRF, d0, mu);
            KeplerianOrbit km = (KeplerianOrbit) k0.shiftedBy(manDt);
            KeplerianOrbit ka = (KeplerianOrbit) k0.shiftedBy(afterDt);
            boolean stateCirc = exactCirc;
            if (i % 5 == 2 && !hyper) { // a state that is not on the orbit given for the target
                km = new KeplerianOrbit(km.getA() * 1.0001, km.getE() * 0.999, inc, pa, raan, km.getTrueAnomaly() + 0.01, PositionAngleType.TRUE, GCRF, dm, mu);
            } else if (i % 21 == 7) { // an ellipse on the far side, whose anomaly the hyperbola of the target does not have
                km = new KeplerianOrbit(1e7, 0.1, inc, pa, raan, 3.0, PositionAngleType.TRUE, GCRF, dm, mu);
                stateCirc = false;
            }

            int tSet = hyper ? (i % 2) : (i % 4);
            int mSet = hyper ? ((i + 1) % 2) : ((i + 1) % 4);
            int aSet = hyper ? (i % 2) : ((i + 2) % 4);
            int tWay = i % 3, mWay = (i + 1) % 3, aWay = (i + 2) % 3;
            int tAng = (i / 4) % 3, mAng = (i / 3) % 3, aAng = (i / 2) % 3;

            int base = i * MAN_GIVEN;
            packOrbit(x, base, kind.size, tWay, tSet, tAng, a, e, inc, pa, raan, nu, mu, i % 9 == 0, i % 2 == 0, exactCirc);

            Vector3D chP = (i % 8 == 0) ? new Vector3D(signedZero(), -0.0, 0.0)
                : new Vector3D(c.uniform(-3000, 3000), c.uniform(-3000, 3000), c.uniform(-3000, 3000));
            Vector3D chV = (i % 8 == 0) ? new Vector3D(0.0, signedZero(), -0.0)
                : new Vector3D(c.uniform(-5, 5), c.uniform(-5, 5), c.uniform(-5, 5));
            if (initMode == 1) {
                PVCoordinates tpv = k0.getPVCoordinates(dc, GCRF);
                chP = tpv.getPosition().add(chP);
                chV = tpv.getVelocity().add(chV);
            }
            packStamped(x, base + 14, kind.size, chP, chV, Vector3D.ZERO, i % 3 == 0, false);
            packOrbit(x, base + 24, kind.size, mWay, mSet, mAng, km.getA(), km.getE(), inc, pa, raan, km.getTrueAnomaly(), mu, false, i % 2 == 1, stateCirc);
            for (int k = 0; k < 3; k++) {
                double dv = (i % 8 == 0) ? signedZero() : c.uniform(-10.0, 10.0);
                fillNumber(x, base + 38 + k, kind.size, dv, 0.05, i % 8 == 0 && k == 0);
            }
            if (i % 40 == 33) x[(base + 38) * kind.size + kind.size - 1] = Double.NaN;
            fillNumber(x, base + 41, kind.size, initDt == 0.0 ? signedZero() : 0.0, 1e-2, initDt == 0.0);
            packOrbit(x, base + 42, kind.size, aWay, aSet, aAng, ka.getA(), ka.getE(), inc, pa, raan, ka.getTrueAnomaly(), mu, false, i % 3 == 1, exactCirc);

            int io = i * MAN_INTS;
            ints[io] = theory; ints[io + 1] = initMode;
            ints[io + 2] = tWay; ints[io + 3] = tSet; ints[io + 4] = tAng;
            ints[io + 5] = mWay; ints[io + 6] = mSet; ints[io + 7] = mAng;
            ints[io + 8] = aWay; ints[io + 9] = aSet; ints[io + 10] = aAng;
        }

        int[] gotInts = new int[n * MAN_OUT_INTS];
        long[] gotDates = new long[n * MAN_OUT_DATES * 2];
        double[] gotX = new double[n * MAN_RESULTS * kind.size];
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, dates);
            MemorySegment si = ar.allocateFrom(JAVA_INT, ints);
            MemorySegment soi = ar.allocate(JAVA_INT, gotInts.length);
            MemorySegment sod = ar.allocate(JAVA_LONG, gotDates.length);
            MemorySegment sox = ar.allocate(JAVA_DOUBLE, gotX.length);
            MANEUVER.invokeExact(kind.code, (long) n, sx, sd, si, soi, sod, sox);
            MemorySegment.copy(soi, JAVA_INT, 0, gotInts, 0, gotInts.length);
            MemorySegment.copy(sod, JAVA_LONG, 0, gotDates, 0, gotDates.length);
            MemorySegment.copy(sox, JAVA_DOUBLE, 0, gotX, 0, gotX.length);
        }

        long bad = 0;
        long totalVals = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(x, i * MAN_GIVEN * kind.size, (i + 1) * MAN_GIVEN * kind.size);
            int io = i * MAN_INTS;
            int theory = ints[io], initMode = ints[io + 1];
            int[] wantInts = new int[MAN_OUT_INTS];
            long[] wantDates = new long[MAN_OUT_DATES * 2];
            List<T> wantList = new ArrayList<>(MAN_RESULTS);

            FieldAbstractRelativeProvider<T> prov = null;
            FieldAbstractRelativeManeuver<T, ?> man = null;
            FieldSpacecraftState<T> postState = null;
            FieldOrbit<T> afterOrbit = null;
            try {
                FieldOrbit<T> t0 = buildOrbit(kind, itemX, 0, absDates[i][0], GCRF, ints[io + 2], ints[io + 3], ints[io + 4]);
                TimeStampedFieldPVCoordinates<T> ch = readStamped(kind, itemX, 14, absDates[i][1]);
                FieldOrbit<T> ms = buildOrbit(kind, itemX, 24, absDates[i][2], GCRF, ints[io + 5], ints[io + 6], ints[io + 7]);
                FieldVector3D<T> dv = readVec(kind, itemX, 38);
                T initShift = kind.read(itemX, 41 * kind.size);
                FieldAbsoluteDate<T> initTargetDate = new FieldAbsoluteDate<>(kind.field, absDates[i][3]).shiftedBy(initShift);
                afterOrbit = buildOrbit(kind, itemX, 42, absDates[i][4], GCRF, ints[io + 8], ints[io + 9], ints[io + 10]);

                FieldEventDetector<T> trig = new FieldDateDetector<>(ms.getDate());
                if (theory == 0) {
                    FieldClohessyWiltshireProvider<T> p = switch (initMode) {
                        case 0 -> new FieldClohessyWiltshireProvider<>(t0, ch);
                        case 1 -> new FieldClohessyWiltshireProvider<>(t0, ch, GCRF);
                        default -> new FieldClohessyWiltshireProvider<>(t0);
                    };
                    prov = p;
                    man = new FieldClohessyWiltshireManeuver<>(trig, dv, p);
                } else {
                    FieldYamanakaAnkersenProvider<T> p = switch (initMode) {
                        case 0 -> new FieldYamanakaAnkersenProvider<>(t0, ch);
                        case 1 -> new FieldYamanakaAnkersenProvider<>(t0, ch, GCRF);
                        default -> new FieldYamanakaAnkersenProvider<>(t0);
                    };
                    prov = p;
                    man = new FieldYamanakaAnkersenManeuver<>(trig, dv, p);
                }
                FieldSpacecraftState<T> s0 = new FieldSpacecraftState<>(ms);
                s0 = s0.addAdditionalData(prov.getName(), prov.getAdditionalData(s0));
                man.init(s0, initTargetDate);
                postState = man.getHandler().resetState(man, s0);
            } catch (RuntimeException ignored) { }

            if (postState != null) {
                wantInts[0] = 1;
                wantInts[1] = man.getForward() ? 1 : 0;
                wantInts[2] = lofCode(prov.getLOF());
                putVec(wantList, man.getDeltaV());
                T[] add = postState.getAdditionalState(prov.getName());
                for (int k = 0; k < 6; k++) wantList.add(add[k]);
                putStamped(wantList, wantDates, 0, prov.getInitialChaserPVTLof());
                putOrbit(wantList, kind, wantInts, 3, 4, wantDates, 1, prov.getTargetOrbit());
                if (afterOrbit != null) {
                    FieldSpacecraftState<T> afterState = new FieldSpacecraftState<>(afterOrbit);
                    try {
                        TimeStampedFieldPVCoordinates<T> ex = prov.extractChaserPVT(afterState);
                        wantInts[5] = 1;
                        putStamped(wantList, wantDates, 2, ex);
                    } catch (RuntimeException e) {
                        wantInts[5] = 0;
                        putStampedNan(wantList, kind, wantDates, 2);
                    }
                    try {
                        TimeStampedFieldPVCoordinates<T> ex = prov.extractChaserPVT(afterState, GCRF);
                        wantInts[6] = 1;
                        putStamped(wantList, wantDates, 3, ex);
                    } catch (RuntimeException e) {
                        wantInts[6] = 0;
                        putStampedNan(wantList, kind, wantDates, 3);
                    }
                } else {
                    wantInts[5] = 0; wantInts[6] = 0;
                    putStampedNan(wantList, kind, wantDates, 2);
                    putStampedNan(wantList, kind, wantDates, 3);
                }
            } else {
                wantInts[2] = -1; wantInts[3] = -1; wantInts[4] = -1;
                putNan(wantList, kind, MAN_RESULTS);
            }

            for (int j = 0; j < MAN_OUT_INTS; j++) {
                totalVals++;
                if (wantInts[j] != gotInts[i * MAN_OUT_INTS + j]) {
                    if (bad++ < 5) System.out.printf("  Man %s case %d int[%d]: Orekit %d, Rust %d%n",
                        kind.name, i, j, wantInts[j], gotInts[i * MAN_OUT_INTS + j]);
                }
            }
            for (int j = 0; j < MAN_OUT_DATES * 2; j++) {
                totalVals++;
                if (wantDates[j] != gotDates[i * MAN_OUT_DATES * 2 + j]) {
                    if (bad++ < 5) System.out.printf("  Man %s case %d date[%d]: Orekit %d, Rust %d%n",
                        kind.name, i, j, wantDates[j], gotDates[i * MAN_OUT_DATES * 2 + j]);
                }
            }
            double[] want = kind.row(wantList);
            int rowOff = i * MAN_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                totalVals++;
                if (!MathParity.same(want[j], gotX[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  Man %s case %d (th %d mode %d) slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, theory, initMode, j / kind.size, j % kind.size, want[j], gotX[rowOff + j]);
                }
            }
        }
        report("FieldCW & FieldYA Maneuvers, " + kind.name, totalVals, bad);
    }

    // ---- Section 2: Forced Motions (Circular, Linear, TearDrop, Custom) + waypoints(outputLof, target) ----
    private <T extends CalculusFieldElement<T>> void compareForcedMotions(FieldKind<T> kind, int n) throws Throwable {
        double[] x = new double[n * FORCED_GIVEN * kind.size];
        long[] dates = new long[n * FORCED_DATES * 2];
        int[] ints = new int[n * FORCED_INTS];
        AbsoluteDate[] targetDates = new AbsoluteDate[n];
        AbsoluteDate[][] motionDates = new AbsoluteDate[n][8];

        for (int i = 0; i < n; i++) {
            double[] tp = drawTargetParams(i, true);
            boolean exactCirc = tp[7] > 0.5, hyper = tp[8] > 0.5;
            double a = tp[0], e = tp[1], inc = tp[2], pa = tp[3], raan = tp[4], nu = tp[5], mu = tp[6];
            AbsoluteDate td = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 3) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            targetDates[i] = td;
            long[] tdp = dateParts(td);
            dates[i * FORCED_DATES * 2] = tdp[0];
            dates[i * FORCED_DATES * 2 + 1] = tdp[1];

            int tSet = hyper ? (i % 2) : (i % 4);
            int tWay = i % 3, tAng = (i / 4) % 3;
            int base = i * FORCED_GIVEN;
            packOrbit(x, base, kind.size, tWay, tSet, tAng, a, e, inc, pa, raan, nu, mu, i % 8 == 0, i % 2 == 0, exactCirc);

            double mm = FastMath.sqrt(mu / FastMath.abs(a)) / FastMath.abs(a);
            int[] mp = packForcedMotion(x, base + 14, kind.size, dates, i * FORCED_DATES + 1, motionDates[i], i, mm, MAX_WP, true);
            int outLof = (i % 5 == 0) ? mp[1] : ((i * 3 + 1) % LOFS.length);

            int io = i * FORCED_INTS;
            ints[io] = mp[0]; ints[io + 1] = mp[1]; ints[io + 2] = outLof;
            ints[io + 3] = mp[2]; ints[io + 4] = mp[3]; ints[io + 5] = mp[4];
            ints[io + 6] = tWay; ints[io + 7] = tSet; ints[io + 8] = tAng; ints[io + 9] = 0;
        }

        int[] gotInts = new int[n * FORCED_OUT_INTS];
        long[] gotDates = new long[n * FORCED_OUT_DATES * 2];
        double[] gotX = new double[n * FORCED_RESULTS * kind.size];
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, dates);
            MemorySegment si = ar.allocateFrom(JAVA_INT, ints);
            MemorySegment soi = ar.allocate(JAVA_INT, gotInts.length);
            MemorySegment sod = ar.allocate(JAVA_LONG, gotDates.length);
            MemorySegment sox = ar.allocate(JAVA_DOUBLE, gotX.length);
            FORCED.invokeExact(kind.code, (long) n, sx, sd, si, soi, sod, sox);
            MemorySegment.copy(soi, JAVA_INT, 0, gotInts, 0, gotInts.length);
            MemorySegment.copy(sod, JAVA_LONG, 0, gotDates, 0, gotDates.length);
            MemorySegment.copy(sox, JAVA_DOUBLE, 0, gotX, 0, gotX.length);
        }

        long bad = 0, totalVals = 0;
        int refused = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(x, i * FORCED_GIVEN * kind.size, (i + 1) * FORCED_GIVEN * kind.size);
            int io = i * FORCED_INTS;
            int[] wantInts = {0, -1, -1, 0};
            long[] wantDates = new long[FORCED_OUT_DATES * 2];
            List<T> wantList = new ArrayList<>(FORCED_RESULTS);

            FieldOrbit<T> target = null;
            try { target = buildOrbit(kind, itemX, 0, targetDates[i], GCRF, ints[io + 6], ints[io + 7], ints[io + 8]); }
            catch (RuntimeException ignored) { }

            FieldForcedMotion<T> motion = null;
            try {
                motion = buildForcedMotion(kind, ints[io], ints[io + 1], ints[io + 3], ints[io + 4], ints[io + 5], itemX, 14, motionDates[i]);
            } catch (RuntimeException ignored) { }

            if (motion != null) {
                wantInts[1] = lofCode(motion.getLOF());
                if (motion instanceof FieldTearDropMotion<T> td) {
                    try { wantList.add(td.computeRelativeOrbitalPeriod()); }
                    catch (RuntimeException e) { putNan(wantList, kind, 1); }
                } else {
                    putNan(wantList, kind, 1);
                }
                List<TimeStampedFieldPVCoordinates<T>> wps = null;
                try { wps = motion.waypoints(); } catch (RuntimeException ignored) { }
                if (wps != null) {
                    wantInts[0] = 1;
                    wantInts[2] = wps.size();
                    for (int k = 0; k < MAX_WP; k++) {
                        if (k < wps.size()) putStamped(wantList, wantDates, k, wps.get(k));
                        else putStampedNan(wantList, kind, wantDates, k);
                    }
                    List<TimeStampedFieldPVCoordinates<T>> conv = null;
                    if (target != null) {
                        try { conv = motion.waypoints(LOFS[ints[io + 2]], target); } catch (RuntimeException ignored) { }
                    }
                    if (conv != null) {
                        wantInts[3] = 1;
                        for (int k = 0; k < MAX_WP; k++) {
                            if (k < conv.size()) putStamped(wantList, wantDates, MAX_WP + k, conv.get(k));
                            else putStampedNan(wantList, kind, wantDates, MAX_WP + k);
                        }
                    } else {
                        wantInts[3] = 0;
                        for (int k = 0; k < MAX_WP; k++) putStampedNan(wantList, kind, wantDates, MAX_WP + k);
                    }
                } else {
                    refused++;
                    putNan(wantList, kind, 2 * MAX_WP * 10);
                }
                if (motion instanceof FieldCircularMotion<T> circle) {
                    putVec(wantList, circle.circularPosition(kind.read(itemX, (14 + 4) * kind.size), kind.read(itemX, (14 + 8) * kind.size)));
                } else putNan(wantList, kind, 3);
            } else {
                refused++;
                putNan(wantList, kind, FORCED_RESULTS);
            }

            for (int j = 0; j < FORCED_OUT_INTS; j++) {
                totalVals++;
                if (wantInts[j] != gotInts[i * FORCED_OUT_INTS + j]) {
                    if (bad++ < 5) System.out.printf("  Forced %s case %d (mk %d) int[%d]: Orekit %d, Rust %d%n",
                        kind.name, i, ints[io], j, wantInts[j], gotInts[i * FORCED_OUT_INTS + j]);
                }
            }
            for (int j = 0; j < FORCED_OUT_DATES * 2; j++) {
                totalVals++;
                if (wantDates[j] != gotDates[i * FORCED_OUT_DATES * 2 + j]) {
                    if (bad++ < 5) System.out.printf("  Forced %s case %d (mk %d) date[%d]: Orekit %d, Rust %d%n",
                        kind.name, i, ints[io], j, wantDates[j], gotDates[i * FORCED_OUT_DATES * 2 + j]);
                }
            }
            double[] want = kind.row(wantList);
            int rowOff = i * FORCED_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                totalVals++;
                if (!MathParity.same(want[j], gotX[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  Forced %s case %d (mk %d) slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, ints[io], j / kind.size, j % kind.size, want[j], gotX[rowOff + j]);
                }
            }
        }
        report("FieldForcedMotions (" + refused + " refused), " + kind.name, totalVals, bad);
    }

    // ---- Section 3: FieldRelativeManeuverComputer (forcedManeuvers + convertToImpulseManeuver) ----
    private record CompBatch(double[] x, long[] dates, int[] ints, AbsoluteDate[] tDates, AbsoluteDate[] pDates, AbsoluteDate[][] mDates) { }

    private CompBatch makeComputerBatch(int size, int n, boolean includeEdges) {
        double[] x = new double[n * COMP_GIVEN * size];
        long[] dates = new long[n * COMP_DATES * 2];
        int[] ints = new int[n * COMP_INTS];
        AbsoluteDate[] tDates = new AbsoluteDate[n];
        AbsoluteDate[] pDates = new AbsoluteDate[n];
        AbsoluteDate[][] mDates = new AbsoluteDate[n][8];

        for (int i = 0; i < n; i++) {
            int theory = i % 2;
            double[] tp = drawTargetParams(i, includeEdges);
            boolean exactCirc = tp[7] > 0.5, hyper = tp[8] > 0.5;
            double a = tp[0], e = tp[1], inc = tp[2], pa = tp[3], raan = tp[4], nu = tp[5], mu = tp[6];
            AbsoluteDate td = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 11) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            AbsoluteDate pd = td.shiftedBy(c.uniform(-5000, 5000));
            tDates[i] = td; pDates[i] = pd;
            long[] tdp = dateParts(td), pdp = dateParts(pd);
            dates[(i * COMP_DATES) * 2] = tdp[0]; dates[(i * COMP_DATES) * 2 + 1] = tdp[1];
            dates[(i * COMP_DATES + 1) * 2] = pdp[0]; dates[(i * COMP_DATES + 1) * 2 + 1] = pdp[1];

            int tSet = hyper ? (i % 2) : (i % 4), tWay = i % 3, tAng = (i / 4) % 3;
            int pSet = (i + 1) % 4, pWay = (i + 1) % 3, pAng = (i / 3) % 3;
            int base = i * COMP_GIVEN;
            packOrbit(x, base, size, tWay, tSet, tAng, a, e, inc, pa, raan, nu, mu, false, i % 2 == 0, exactCirc);
            // Distinct initial orbit on the provider to verify FieldYATheory mutates it and FieldCWTheory preserves it
            packOrbit(x, base + 14, size, pWay, pSet, pAng, 8.5e6 + i * 100.0, 0.05, 0.7, 0.4, 1.1, 0.3, MU * 0.999, false, true, false);
            for (int k = 0; k < 3; k++) {
                double v = (includeEdges && i % 8 == 0) ? signedZero() : c.uniform(-5.0, 5.0);
                fillNumber(x, base + 28 + k, size, v, 0.02, false);
            }
            fillNumber(x, base + 31, size, c.uniform(150.0, 450.0), 1.0, i % 3 == 0);

            double mm = FastMath.sqrt(mu / FastMath.abs(a)) / FastMath.abs(a);
            int[] mp = packForcedMotion(x, base + 32, size, dates, i * COMP_DATES + 2, mDates[i], i, mm, MAX_MAN + 1, includeEdges);
            int lofIn = (i % 4 == 0) ? (theory == 0 ? 2 : 6) : ((i * 5 + 1) % LOFS.length);

            int frameId = (i % 2 == 0) ? 0 : 1; // GCRF or EME2000
            int pseudoInertial = 1;
            int trigTest = 0;
            if (includeEdges) {
                if (i == 26 || i == 27) { frameId = 2; pseudoInertial = 0; }      // ITRF (non-pseudo-inertial) refused!
                else if (i == 28 || i == 29) { trigTest = 1; }                    // 2-date detector refused!
                else if (i == 30 || i == 31) { trigTest = 2; }                    // non-date detector refused!
            }

            int io = i * COMP_INTS;
            ints[io] = theory; ints[io + 1] = lofIn;
            ints[io + 2] = mp[0]; ints[io + 3] = mp[1]; ints[io + 4] = mp[2]; ints[io + 5] = mp[3]; ints[io + 6] = mp[4];
            ints[io + 7] = tWay; ints[io + 8] = tSet; ints[io + 9] = tAng;
            ints[io + 10] = pWay; ints[io + 11] = pSet; ints[io + 12] = pAng;
            ints[io + 13] = pseudoInertial; ints[io + 14] = frameId; ints[io + 15] = trigTest;
        }
        return new CompBatch(x, dates, ints, tDates, pDates, mDates);
    }

    private <T extends CalculusFieldElement<T>> void compareComputer(FieldKind<T> kind, int n) throws Throwable {
        CompBatch b = makeComputerBatch(kind.size, n, true);
        int[] gotInts = new int[n * COMP_OUT_INTS];
        long[] gotDates = new long[n * COMP_OUT_DATES * 2];
        double[] gotX = new double[n * COMP_RESULTS * kind.size];
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, b.x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, b.dates);
            MemorySegment si = ar.allocateFrom(JAVA_INT, b.ints);
            MemorySegment soi = ar.allocate(JAVA_INT, gotInts.length);
            MemorySegment sod = ar.allocate(JAVA_LONG, gotDates.length);
            MemorySegment sox = ar.allocate(JAVA_DOUBLE, gotX.length);
            COMPUTER.invokeExact(kind.code, (long) n, sx, sd, si, soi, sod, sox);
            MemorySegment.copy(soi, JAVA_INT, 0, gotInts, 0, gotInts.length);
            MemorySegment.copy(sod, JAVA_LONG, 0, gotDates, 0, gotDates.length);
            MemorySegment.copy(sox, JAVA_DOUBLE, 0, gotX, 0, gotX.length);
        }

        long bad = 0, totalVals = 0;
        int forcedRefused = 0, impRefused = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(b.x, i * COMP_GIVEN * kind.size, (i + 1) * COMP_GIVEN * kind.size);
            int io = i * COMP_INTS;
            int theory = b.ints[io], lofIn = b.ints[io + 1];
            int frameId = b.ints[io + 14], trigTest = b.ints[io + 15];
            Frame orbitFrame = frameId == 2 ? GCRF : frameOf(frameId);
            Frame convFrame = frameOf(frameId);

            int[] wantInts = new int[COMP_OUT_INTS];
            Arrays.fill(wantInts, -1);
            wantInts[0] = 0; wantInts[4] = 0;
            long[] wantDates = new long[COMP_OUT_DATES * 2];
            List<T> wantList = new ArrayList<>(COMP_RESULTS);

            FieldOrbit<T> target = null, provInit = null;
            FieldAbstractRelativeProvider<T> prov = null;
            FieldRPOTheory<T> rpo = null;
            try { target = buildOrbit(kind, itemX, 0, b.tDates[i], orbitFrame, b.ints[io + 7], b.ints[io + 8], b.ints[io + 9]); }
            catch (RuntimeException ignored) { }
            try {
                provInit = buildOrbit(kind, itemX, 14, b.pDates[i], orbitFrame, b.ints[io + 10], b.ints[io + 11], b.ints[io + 12]);
                if (theory == 0) {
                    FieldClohessyWiltshireProvider<T> p = new FieldClohessyWiltshireProvider<>(provInit);
                    prov = p; rpo = new FieldCWTheory<>(p);
                } else {
                    FieldYamanakaAnkersenProvider<T> p = new FieldYamanakaAnkersenProvider<>(provInit);
                    prov = p; rpo = new FieldYATheory<>(p);
                }
            } catch (RuntimeException ignored) { }

            FieldVector3D<T> initV = readVec(kind, itemX, 28);
            T isp = kind.read(itemX, 31 * kind.size);

            List<FieldRelativeManeuver<T>> mans = null;
            if (target != null && rpo != null) {
                try {
                    FieldForcedMotion<T> motion = buildForcedMotion(kind, b.ints[io + 2], b.ints[io + 3], b.ints[io + 4], b.ints[io + 5], b.ints[io + 6], itemX, 32, b.mDates[i]);
                    mans = FieldRelativeManeuverComputer.forcedManeuvers(initV, LOFS[lofIn], target, rpo, motion);
                } catch (RuntimeException ignored) { }
            }

            if (prov != null) {
                putOrbit(wantList, kind, wantInts, 2, 3, wantDates, 0, prov.getTargetOrbit());
            } else {
                putOrbitNan(wantList, kind, wantInts, 2, 3, wantDates, 0);
            }

            if (mans != null) {
                wantInts[0] = 1;
                wantInts[1] = mans.size();
                for (int k = 0; k < MAX_MAN; k++) {
                    if (k < mans.size()) {
                        FieldRelativeManeuver<T> m = mans.get(k);
                        wantInts[6 + k] = lofCode(m.getRelativeProvider().getLOF());
                        FieldAbsoluteDate<T> md = ((FieldDateDetector<T>) m.getDetector()).getDates().getFirst().getDate();
                        long[] dp = dateParts(md.toAbsoluteDate());
                        wantDates[(1 + k) * 2] = dp[0]; wantDates[(1 + k) * 2 + 1] = dp[1];
                        wantList.add(fieldShift(md));
                        putVec(wantList, m.getDeltaV());
                    } else {
                        putNan(wantList, kind, 4);
                    }
                }
                List<FieldRelativeManeuver<T>> toConv = new ArrayList<>(mans);
                if (!toConv.isEmpty() && (trigTest == 1 || trigTest == 2)) {
                    FieldRelativeManeuver<T> m0 = toConv.get(0);
                    FieldAbsoluteDate<T> d0 = ((FieldDateDetector<T>) m0.getDetector()).getDates().getFirst().getDate();
                    FieldEventDetector<T> badTrig = (trigTest == 1)
                        ? new FieldDateDetector<>(kind.field, d0, d0.shiftedBy(10.0))
                        : new FieldApsideDetector<>(kind.field.getOne().multiply(5400.0));
                    toConv.set(0, rpo.getManeuver(badTrig, m0.getDeltaV()));
                }
                List<FieldImpulseManeuver<T>> imps = null;
                try {
                    imps = FieldRelativeManeuverComputer.convertToImpulseManeuver(toConv, convFrame, target, isp);
                } catch (RuntimeException ignored) { }
                if (imps != null) {
                    wantInts[4] = 1;
                    wantInts[5] = imps.size();
                    for (int k = 0; k < MAX_MAN; k++) {
                        if (k < imps.size()) {
                            FieldImpulseManeuver<T> im = imps.get(k);
                            wantInts[6 + MAX_MAN + k] = attitudeFrameId((FrameAlignedProvider) im.getAttitudeOverride());
                            FieldAbsoluteDate<T> id = ((FieldDateDetector<T>) im.getTrigger()).getDates().getFirst().getDate();
                            long[] dp = dateParts(id.toAbsoluteDate());
                            wantDates[(1 + MAX_MAN + k) * 2] = dp[0]; wantDates[(1 + MAX_MAN + k) * 2 + 1] = dp[1];
                            wantList.add(fieldShift(id));
                            putVec(wantList, im.getFieldImpulseProvider().getImpulse(null, true));
                            wantList.add(im.getIsp());
                            wantList.add(exhaust(im));
                        } else {
                            putNan(wantList, kind, 6);
                        }
                    }
                } else {
                    impRefused++;
                    wantInts[4] = 0; wantInts[5] = -1;
                    putNan(wantList, kind, MAX_MAN * 6);
                }
            } else {
                forcedRefused++;
                putNan(wantList, kind, MAX_MAN * 4 + MAX_MAN * 6);
            }

            for (int j = 0; j < COMP_OUT_INTS; j++) {
                totalVals++;
                if (wantInts[j] != gotInts[i * COMP_OUT_INTS + j]) {
                    if (bad++ < 5) System.out.printf("  Comp %s case %d (th %d mk %d tt %d) int[%d]: Orekit %d, Rust %d%n",
                        kind.name, i, theory, b.ints[io + 2], trigTest, j, wantInts[j], gotInts[i * COMP_OUT_INTS + j]);
                }
            }
            for (int j = 0; j < COMP_OUT_DATES * 2; j++) {
                totalVals++;
                if (wantDates[j] != gotDates[i * COMP_OUT_DATES * 2 + j]) {
                    if (bad++ < 5) System.out.printf("  Comp %s case %d date[%d]: Orekit %d, Rust %d%n",
                        kind.name, i, j, wantDates[j], gotDates[i * COMP_OUT_DATES * 2 + j]);
                }
            }
            double[] want = kind.row(wantList);
            int rowOff = i * COMP_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                totalVals++;
                if (!MathParity.same(want[j], gotX[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  Comp %s case %d (th %d mk %d) slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, theory, b.ints[io + 2], j / kind.size, j % kind.size, want[j], gotX[rowOff + j]);
                }
            }
        }
        report("FieldRelativeManeuverComputer (" + forcedRefused + " forced/" + impRefused + " imp refused), " + kind.name, totalVals, bad);
    }

    // ---- Section 4: FieldCWNaturalCircumnavigation & FieldCoEllipticNaturalCircumnavigation ----
    private <T extends CalculusFieldElement<T>> void compareNatural(FieldKind<T> kind, int n) throws Throwable {
        double[] x = new double[n * NAT_GIVEN * kind.size];
        long[] dates = new long[n * NAT_DATES * 2];
        int[] ints = new int[n * NAT_INTS];
        AbsoluteDate[][] absDates = new AbsoluteDate[n][NAT_DATES];

        for (int i = 0; i < n; i++) {
            int natKind = i % 2; // 0 = CW, 1 = CoElliptic
            double[] tp = drawTargetParams(i, true);
            boolean exactCirc = tp[7] > 0.5, hyper = tp[8] > 0.5;
            double a = tp[0], e = tp[1], inc = tp[2], pa = tp[3], raan = tp[4], nu = tp[5], mu = tp[6];
            if (natKind == 1 && i < 20) {
                // Force coverage of all 4 quadrants and exact boundaries for CoElliptic
                inc = c.uniform(0.2, 2.5);
                pa = 0;
            }
            // a phase of half a turn and a node at -0: only the sign of zero tells the formulas of the second and third quadrant apart
            boolean half = i == 29 || i == 31;
            if (half) { inc = c.uniform(0.2, 2.5); pa = 0; raan = -0.0; }
            AbsoluteDate td = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 9) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            if (i == 37 || i == 39) inc = 0; // along the equator, with and without a distance across
            AbsoluteDate sd = (i % 4 == 0) ? td : td.shiftedBy(c.uniform(-3000, 3000));
            absDates[i] = new AbsoluteDate[] {td, sd};
            for (int k = 0; k < NAT_DATES; k++) {
                long[] dp = dateParts(absDates[i][k]);
                dates[(i * NAT_DATES + k) * 2] = dp[0]; dates[(i * NAT_DATES + k) * 2 + 1] = dp[1];
            }

            int tSet = (natKind == 1) ? 1 : (hyper ? (i % 2) : (i % 4));
            int tWay = (natKind == 1) ? (i % 2) : (i % 3); // CoElliptic needs FieldKeplerianOrbit
            int tAng = (i / 2) % 3;
            int outLof = (i % 5 == 0) ? 2 : ((i * 7 + 1) % LOFS.length);
            int frameId = (i % 3 == 0) ? 1 : 0; // EME2000 or GCRF

            int base = i * NAT_GIVEN;
            packOrbit(x, base, kind.size, tWay, tSet, tAng, a, e, inc, pa, raan, nu, mu, false, i % 2 == 0, exactCirc);

            if (natKind == 0) {
                double dist = (i == 0 || i == 2) ? signedZero() : c.uniform(-5000, 5000);
                // i == 4, 6 explicitly test inclination == +0.0 and -0.0 WITH non-zero derivatives (NEW-11!)
                double incl = switch (i) {
                    case 4 -> 0.0;
                    case 6 -> -0.0;
                    case 8 -> Math.PI / 3.0;
                    case 10 -> -Math.PI / 3.0;
                    default -> (i % 6 == 0) ? signedZero() : c.uniform(-1.45, 1.45);
                };
                fillNumber(x, base + 14, kind.size, (i % 4 == 0) ? signedZero() : 0.0, 1e-2, i % 4 == 0);
                fillNumber(x, base + 15, kind.size, dist, 1.0, false);
                fillNumber(x, base + 16, kind.size, incl, 1e-3, i % 12 == 0); // non-zero derivs on i=4,6!
                if (i == 22 || i == 26) x[(base + 16) * kind.size + (i == 22 ? 0 : kind.size - 1)] = Double.NaN;
                fillNumber(x, base + 17, kind.size, 0.0, 0.0, true);
                fillNumber(x, base + 18, kind.size, 0.0, 0.0, true);
                fillNumber(x, base + 19, kind.size, 0.0, 0.0, true);
            } else {
                // CoElliptic: include negative b causing chaserE < 0 refusal, signed zeros, and all 4 quadrant boundaries
                double bSemi = (i == 1 || i == 3) ? -Math.abs(a) * (e + 0.05) : (i == 5 ? signedZero() : c.uniform(0.0, 5000.0));
                double across = (i % 6 == 1) ? signedZero() : c.uniform(-3000, 3000);
                double along = (i % 8 == 1) ? signedZero() : c.uniform(-3000, 3000);
                double drift = (i % 10 == 1) ? signedZero() : c.uniform(-2000, 2000);
                if (half) across = i == 29 ? 800 : -800;
                double phase = half ? Math.PI : (i < 20) ? ((i / 2) * (Math.PI / 4.0) - pa) : c.uniform(-7.0, 7.0);
                fillNumber(x, base + 14, kind.size, bSemi, 1.0, false);
                fillNumber(x, base + 15, kind.size, across, 1.0, false);
                fillNumber(x, base + 16, kind.size, along, 1.0, false);
                fillNumber(x, base + 17, kind.size, drift, 1.0, false);
                fillNumber(x, base + 18, kind.size, phase, 1e-4, false);
                if (i == 23 || i == 27) x[(base + 18) * kind.size + (i == 23 ? 0 : kind.size - 1)] = Double.NaN;
                fillNumber(x, base + 19, kind.size, 0.0, 0.0, true);
            }

            int io = i * NAT_INTS;
            ints[io] = natKind; ints[io + 1] = outLof;
            ints[io + 2] = tWay; ints[io + 3] = tSet; ints[io + 4] = tAng;
            ints[io + 5] = frameId;
        }

        int[] gotInts = new int[n * NAT_OUT_INTS];
        long[] gotDates = new long[n * NAT_OUT_DATES * 2];
        double[] gotX = new double[n * NAT_RESULTS * kind.size];
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, dates);
            MemorySegment si = ar.allocateFrom(JAVA_INT, ints);
            MemorySegment soi = ar.allocate(JAVA_INT, gotInts.length);
            MemorySegment sod = ar.allocate(JAVA_LONG, gotDates.length);
            MemorySegment sox = ar.allocate(JAVA_DOUBLE, gotX.length);
            NATURAL.invokeExact(kind.code, (long) n, sx, sd, si, soi, sod, sox);
            MemorySegment.copy(soi, JAVA_INT, 0, gotInts, 0, gotInts.length);
            MemorySegment.copy(sod, JAVA_LONG, 0, gotDates, 0, gotDates.length);
            MemorySegment.copy(sox, JAVA_DOUBLE, 0, gotX, 0, gotX.length);
        }

        long bad = 0, totalVals = 0;
        int refused = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(x, i * NAT_GIVEN * kind.size, (i + 1) * NAT_GIVEN * kind.size);
            int io = i * NAT_INTS;
            int natKind = ints[io], outLof = ints[io + 1], frameId = ints[io + 5];
            Frame frame = frameOf(frameId);

            int[] wantInts = {0, -1, -1, -1, 0};
            long[] wantDates = new long[NAT_OUT_DATES * 2];
            List<T> wantList = new ArrayList<>(NAT_RESULTS);

            FieldNaturalCircumnavigation<T> nat = null;
            try {
                FieldOrbit<T> target = buildOrbit(kind, itemX, 0, absDates[i][0], frame, ints[io + 2], ints[io + 3], ints[io + 4]);
                if (natKind == 0) {
                    T shift = kind.read(itemX, 14 * kind.size);
                    FieldAbsoluteDate<T> start = new FieldAbsoluteDate<>(kind.field, absDates[i][1]).shiftedBy(shift);
                    nat = new FieldCWNaturalCircumnavigation<>(target, start, kind.read(itemX, 15 * kind.size), kind.read(itemX, 16 * kind.size));
                } else {
                    nat = new FieldCoEllipticNaturalCircumnavigation<>(
                        (FieldKeplerianOrbit<T>) target,
                        kind.read(itemX, 14 * kind.size),
                        kind.read(itemX, 15 * kind.size),
                        kind.read(itemX, 16 * kind.size),
                        kind.read(itemX, 17 * kind.size),
                        kind.read(itemX, 18 * kind.size));
                }
            } catch (RuntimeException ignored) { }

            if (nat != null) {
                wantInts[0] = 1;
                FieldOrbit<T> chaser = nat.getChaserOrbit();
                wantInts[3] = frameIdOf(chaser.getFrame());
                putOrbit(wantList, kind, wantInts, 1, 2, wantDates, 0, chaser);
                try {
                    TimeStampedFieldPVCoordinates<T> rel = nat.getChaserRelativePVCoordinates(LOFS[outLof]);
                    wantInts[4] = 1;
                    putStamped(wantList, wantDates, 1, rel);
                } catch (RuntimeException e) {
                    wantInts[4] = 0;
                    putStampedNan(wantList, kind, wantDates, 1);
                }
            } else {
                refused++;
                putNan(wantList, kind, NAT_RESULTS);
            }

            for (int j = 0; j < NAT_OUT_INTS; j++) {
                totalVals++;
                if (wantInts[j] != gotInts[i * NAT_OUT_INTS + j]) {
                    if (bad++ < 5) System.out.printf("  Nat %s case %d (nk %d) int[%d]: Orekit %d, Rust %d%n",
                        kind.name, i, natKind, j, wantInts[j], gotInts[i * NAT_OUT_INTS + j]);
                }
            }
            for (int j = 0; j < NAT_OUT_DATES * 2; j++) {
                totalVals++;
                if (wantDates[j] != gotDates[i * NAT_OUT_DATES * 2 + j]) {
                    if (bad++ < 5) System.out.printf("  Nat %s case %d (nk %d) date[%d]: Orekit %d, Rust %d%n",
                        kind.name, i, natKind, j, wantDates[j], gotDates[i * NAT_OUT_DATES * 2 + j]);
                }
            }
            double[] want = kind.row(wantList);
            int rowOff = i * NAT_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                totalVals++;
                if (!MathParity.same(want[j], gotX[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  Nat %s case %d (nk %d) slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, natKind, j / kind.size, j % kind.size, want[j], gotX[rowOff + j]);
                }
            }
        }
        report("FieldNaturalCircumnavigation (" + refused + " refused), " + kind.name, totalVals, bad);
    }

    // ---- Section 5: Speed benchmark ----
    private <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) throws Throwable {
        int n = 40;
        CompBatch b = makeComputerBatch(kind.size, n, false);
        // Make all cases valid 5-point circular motions for clean timing
        List<FieldOrbit<T>> targets = new ArrayList<>(n);
        List<FieldForcedMotion<T>> motions = new ArrayList<>(n);
        List<FieldVector3D<T>> initVs = new ArrayList<>(n);
        List<T> isps = new ArrayList<>(n);
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(b.x, i * COMP_GIVEN * kind.size, (i + 1) * COMP_GIVEN * kind.size);
            int io = i * COMP_INTS;
            Frame f = frameOf(b.ints[io + 14]);
            targets.add(buildOrbit(kind, itemX, 0, b.tDates[i], f, b.ints[io + 7], b.ints[io + 8], b.ints[io + 9]));
            motions.add(buildForcedMotion(kind, b.ints[io + 2], b.ints[io + 3], b.ints[io + 4], b.ints[io + 5], b.ints[io + 6], itemX, 32, b.mDates[i]));
            initVs.add(readVec(kind, itemX, 28));
            isps.add(kind.read(itemX, 31 * kind.size));
        }

        int reps = kind.code == 0 ? 10 : 3;
        double sink = 0;
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, b.x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, b.dates);
            MemorySegment si = ar.allocateFrom(JAVA_INT, b.ints);
            MemorySegment soi = ar.allocate(JAVA_INT, (long) n * COMP_OUT_INTS);
            MemorySegment sod = ar.allocate(JAVA_LONG, (long) n * COMP_OUT_DATES * 2);
            MemorySegment sox = ar.allocate(JAVA_DOUBLE, (long) n * COMP_RESULTS * kind.size);

            for (int w = 0; w < 2; w++) {
                for (int i = 0; i < n; i++) {
                    int io = i * COMP_INTS;
                    FieldOrbit<T> t = targets.get(i);
                    FieldRPOTheory<T> rpo = b.ints[io] == 0
                        ? new FieldCWTheory<>(new FieldClohessyWiltshireProvider<>(t))
                        : new FieldYATheory<>(new FieldYamanakaAnkersenProvider<>(t));
                    try {
                        var mans = FieldRelativeManeuverComputer.forcedManeuvers(initVs.get(i), LOFS[b.ints[io + 1]], t, rpo, motions.get(i));
                        var imps = FieldRelativeManeuverComputer.convertToImpulseManeuver(mans, t.getFrame(), t, isps.get(i));
                        if (!imps.isEmpty()) sink += imps.get(0).getFieldImpulseProvider().getImpulse(null, true).getX().getReal();
                    } catch (RuntimeException ignored) { }
                }
                COMPUTER.invokeExact(kind.code, (long) n, sx, sd, si, soi, sod, sox);
            }
            long t0 = System.nanoTime();
            for (int rep = 0; rep < reps; rep++) {
                for (int i = 0; i < n; i++) {
                    int io = i * COMP_INTS;
                    FieldOrbit<T> t = targets.get(i);
                    FieldRPOTheory<T> rpo = b.ints[io] == 0
                        ? new FieldCWTheory<>(new FieldClohessyWiltshireProvider<>(t))
                        : new FieldYATheory<>(new FieldYamanakaAnkersenProvider<>(t));
                    try {
                        var mans = FieldRelativeManeuverComputer.forcedManeuvers(initVs.get(i), LOFS[b.ints[io + 1]], t, rpo, motions.get(i));
                        var imps = FieldRelativeManeuverComputer.convertToImpulseManeuver(mans, t.getFrame(), t, isps.get(i));
                        if (!imps.isEmpty()) sink += imps.get(0).getFieldImpulseProvider().getImpulse(null, true).getX().getReal();
                    } catch (RuntimeException ignored) { }
                }
            }
            long javaNs = System.nanoTime() - t0;
            t0 = System.nanoTime();
            for (int rep = 0; rep < reps; rep++) {
                COMPUTER.invokeExact(kind.code, (long) n, sx, sd, si, soi, sod, sox);
            }
            long rustNs = System.nanoTime() - t0;
            if (sink == Double.NEGATIVE_INFINITY) System.out.println(sink);
            System.out.printf("SPEED ManeuverComputer (%s): Orekit %.0f ns, Rust %.0f ns (%.1fx)%n",
                kind.name, (double) javaNs / (n * reps), (double) rustNs / (n * reps), (double) javaNs / rustNs);
        }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 80;
        Setup.orekitData();
        FieldRelativeManeuverParity p = new FieldRelativeManeuverParity();
        for (FieldKind<?> kind : kinds()) {
            p.compareManeuvers(kind, n);
            p.compareForcedMotions(kind, n);
            p.compareComputer(kind, n);
            p.compareNatural(kind, n);
        }
        if (args.length == 0 && !"false".equals(System.getProperty("speed"))) {
            for (FieldKind<?> kind : kinds()) {
                if (kind.code == 0 || kind.code == 3 || kind.code == 5 || kind.code == 6) {
                    p.speed(kind);
                }
            }
        }
        p.c.finish();
    }
}
