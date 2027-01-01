package org.orekit.rust;

import java.util.*;
import java.util.function.BiConsumer;
import org.hipparchus.analysis.integration.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.*;
import org.hipparchus.util.*;
import org.orekit.frames.*;
import org.orekit.frames.encounter.EncounterLOFType;
import org.orekit.orbits.*;
import org.orekit.propagation.covariance.*;
import org.orekit.ssa.collision.shorttermencounter.probability.twod.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** The parts of {@link RefusalsParity} about encounters of two satellites. */
final class RefusedEncounters {
    private static final Frame FRAME = FramesFactory.getGCRF();
    private static final AbsoluteDate DATE = AbsoluteDate.J2000_EPOCH;
    private static final double MU = Constants.EIGEN5C_EARTH_MU;
    private static final OrbitParamsType[] SETS = FieldOrbitCases.SETS;
    private static final PositionAngleType[] ANGLES = FieldOrbitCases.ANGLES;
    private static final Binary64Field FIELD = Binary64Field.getInstance();

    private RefusedEncounters() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        parts.put("encounters", (p, n) -> { for (int i = 0; i < n; i++) one(p, false); });
        parts.put("encounters with derivatives", (p, n) -> { for (int i = 0; i < n; i++) one(p, true); });
    }

    /** What a covariance is about: elements, a local orbital frame, or the frame of an encounter. */
    private record About(int kind, int first, int second) {
        int[] words() { return kind == 0 ? new int[] {0, first, second} : new int[] {kind, first}; }

        StateCovariance covariance(RealMatrix m) {
            return kind == 0 ? new StateCovariance(m, DATE, FRAME, SETS[first], ANGLES[second]) : new StateCovariance(m, DATE, LOFType.values()[first]);
        }

        FieldStateCovariance<Binary64> covariance(RealMatrix m, FieldAbsoluteDate<Binary64> date, FieldOrbit<Binary64> other) {
            FieldMatrix<Binary64> c = MatrixUtils.createFieldMatrix(FIELD, 6, 6);
            for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) c.setEntry(i, j, new Binary64(m.getEntry(i, j)));
            if (kind == 0) return new FieldStateCovariance<>(c, date, FRAME, SETS[first], ANGLES[second]);
            return new FieldStateCovariance<>(c, date, kind == 1 ? LOFType.values()[first] : EncounterLOFType.values()[first].getFrame(other.getPVCoordinates()));
        }
    }

    private static About about(RefusalsParity.Part p, boolean field) {
        if (field && p.one(5)) return new About(2, p.below(2), 0);
        return p.one(2) ? new About(0, p.one(2) ? 0 : p.below(4), p.below(3)) : new About(1, p.below(LOFType.values().length), 0);
    }

    private static Vector3D vector(RefusalsParity.Part p, double size) { return new Vector3D(p.within(-size, size), p.within(-size, size), p.within(-size, size)); }

    /** The diagonal of a covariance, and one element beside it with the one across. */
    private static double[] errors(RefusalsParity.Part p) {
        double s = Math.pow(10, p.one(8) ? p.within(-7, -4) : p.within(0, 4)), v = s / 1000;
        double[] c = {s * s, s * s * p.within(0.01, 1), s * s, v * v, v * v, v * v, 0, 0};
        if (p.one(2)) c[6] = c[7] = p.within(-1.2, 1.2) * Math.sqrt(c[0] * c[1]);
        if (p.one(10)) c[7] += 1e-3 * c[0];
        if (p.one(20)) c[p.below(3)] = p.one(2) ? 0 : p.one(2) ? Double.NaN : -s;
        return c;
    }

    private static RealMatrix matrix(double[] c) {
        RealMatrix m = MatrixUtils.createRealDiagonalMatrix(Arrays.copyOf(c, 6)), all = MatrixUtils.createRealMatrix(6, 6);
        for (int i = 0; i < 6; i++) all.setEntry(i, i, m.getEntry(i, i));
        all.setEntry(0, 1, c[6]);
        all.setEntry(1, 0, c[7]);
        return all;
    }

    private static void one(RefusalsParity.Part p, boolean field) {
        // whole numbers, so that what should be parallel is
        Vector3D x = round(vector(p, 8e6)), v = round(vector(p, 7e3)), y = x.add(round(vector(p, Math.pow(10, p.within(0, 4))))), w = round(vector(p, 7e3));
        switch (p.below(14)) {
            case 0 -> y = x;
            case 1 -> w = v;
            case 2 -> w = v.add(y.subtract(x).scalarMultiply(0.5));
            case 3 -> w = v.scalarMultiply(p.one(2) ? -1 : 2);
            case 4 -> v = x.scalarMultiply(1 / 1024.0);
            case 5 -> w = y.scalarMultiply(1 / 1024.0);
            case 6 -> v = Vector3D.ZERO;
            case 7 -> { x = new Vector3D(x.getX(), x.getY(), 0); v = new Vector3D(v.getX(), v.getY(), 0); }
            case 8 -> { if (p.one(3)) x = Vector3D.ZERO; else w = Vector3D.ZERO; }
            default -> { }
        }
        double radius = p.one(10) ? -1 : p.one(10) ? 0 : Math.pow(10, p.within(-1, 4)), zero = p.one(4) ? 0 : ShortTermEncounter2DPOCMethod.DEFAULT_ZERO_THRESHOLD;
        int plane = p.below(2), what = p.below(field ? 16 : 10), set = p.below(4), angle = p.below(3), lof = p.below(LOFType.values().length), then = p.below(10);
        double[] first = errors(p), second = errors(p);
        About a = about(p, field), b = about(p, field);
        double dt = !p.one(5) ? 0 : p.one(2) ? 1e-7 : p.within(-1, 1), tolerance = p.one(5) ? 2 : 1e-6;
        int method = p.below(4), fewest = p.one(12) ? p.below(3) - 1 : p.one(2) ? 5 : 2, most = p.one(12) ? p.below(80) : p.one(3) ? 6 : 30, evaluations = p.one(20) ? -1 : p.one(3) ? 40 : 50000;
        Vector3D x1 = x, v1 = v, x2 = y, v2 = w;
        Object[] given = {MU, radius, zero, plane, x1, v1, first, a.words(), x2, v2, second, b.words()};
        if (!field) p.ask("encounter", () -> act(new ShortTermEncounter2DDefinition(orbit(x1, v1), a.covariance(matrix(first)), orbit(x2, v2), b.covariance(matrix(second)), radius, EncounterLOFType.values()[plane], 1e-6), what, zero),
            with(given, what));
        else p.ask("field encounter", () -> {
            FieldAbsoluteDate<Binary64> d1 = FieldAbsoluteDate.getJ2000Epoch(FIELD), d2 = d1.shiftedBy(new Binary64(dt));
            FieldOrbit<Binary64> o1 = orbit(x1, v1, d1), o2 = orbit(x2, v2, d2);
            FieldStateCovariance<Binary64> c1 = a.covariance(matrix(first), d1, o2), c2 = b.covariance(matrix(second), d2, o1);
            var e = new FieldShortTermEncounter2DDefinition<>(o1, c1, o2, c2, new Binary64(radius), EncounterLOFType.values()[plane], tolerance);
            switch (what) {
                case 6 -> e.computeCoppolaEncounterDuration();
                case 7 -> e.computeSquaredMahalanobisDistance(zero);
                case 8 -> e.computeReferenceInertialToCollisionPlaneProjectionMatrix();
                case 9 -> e.computeMissDistance();
                case 10 -> e.computeOtherPositionInCollisionPlane();
                case 11 -> new Patera2005().compute(e, switch (method) {
                    case 0 -> new FieldTrapezoidIntegrator<>(FIELD, 1e-6, 1e-15, fewest, most);
                    case 1 -> new FieldSimpsonIntegrator<>(FIELD, 1e-6, 1e-15, fewest, most);
                    case 2 -> new FieldMidPointIntegrator<>(FIELD, 1e-6, 1e-15, fewest, most);
                    default -> new FieldRombergIntegrator<>(FIELD, 1e-6, 1e-15, fewest, most);
                }, evaluations, zero);
                case 12 -> act(e.toEncounter(), then, zero);
                case 13 -> c1.changeCovarianceType(o1, SETS[set], ANGLES[angle]);
                case 14 -> c1.changeCovarianceFrame(o1, FRAME);
                case 15 -> c1.changeCovarianceFrame(o1, LOFType.values()[lof]);
                default -> RustCollision.METHODS.get(what).getMethod().compute(e, zero);
            }
        }, with(given, dt, tolerance, what, switch (what) { case 11 -> new int[] {method, fewest, most, evaluations}; case 12 -> new int[] {then}; case 13 -> new int[] {set, angle}; case 15 -> new int[] {lof}; default -> new int[0]; }));
    }

    private static Object[] with(Object[] given, Object... more) {
        Object[] all = Arrays.copyOf(given, given.length + more.length);
        System.arraycopy(more, 0, all, given.length, more.length);
        return all;
    }

    private static Vector3D round(Vector3D v) { return new Vector3D(Math.rint(v.getX()), Math.rint(v.getY()), Math.rint(v.getZ())); }
    private static Orbit orbit(Vector3D x, Vector3D v) { return new CartesianOrbit(new PVCoordinates(x, v), FRAME, DATE, MU); }
    private static FieldOrbit<Binary64> orbit(Vector3D x, Vector3D v, FieldAbsoluteDate<Binary64> date) { return new FieldCartesianOrbit<>(new FieldPVCoordinates<>(FIELD, new PVCoordinates(x, v)), FRAME, date, new Binary64(MU)); }

    private static void act(ShortTermEncounter2DDefinition e, int what, double zero) {
        switch (what) {
            case 6 -> e.computeCoppolaEncounterDuration();
            case 7 -> e.computeSquaredMahalanobisDistance(zero);
            case 8 -> e.computeReferenceInertialToCollisionPlaneProjectionMatrix();
            case 9 -> new Patera2005().compute(e, new TrapezoidIntegrator(5, 64), 64, zero);
            default -> RustCollision.METHODS.get(what).getMethod().compute(e, zero);
        }
    }
}
