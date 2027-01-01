package org.orekit.rust;

import java.util.*;
import java.util.function.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.*;
import org.hipparchus.util.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.covariance.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** The parts of {@link RefusalsParity} about covariances in other frames, variables and at other dates, and about states between others. */
final class RefusedCovariances {
    private static final Frame FRAME = FramesFactory.getGCRF(), TURNING = new Frame(FRAME, Transform.IDENTITY, "turning", false);
    private static final AbsoluteDate START = AbsoluteDate.J2000_EPOCH;
    private static final double MU = Constants.EIGEN5C_EARTH_MU;
    private static final Binary64Field FIELD = Binary64Field.getInstance();
    private static final FieldAbsoluteDate<Binary64> FIELD_START = FieldAbsoluteDate.getJ2000Epoch(FIELD);

    private RefusedCovariances() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        parts.put("covariances", (p, n) -> { for (int i = 0; i < n; i++) changed(p, false); });
        parts.put("covariances with derivatives", (p, n) -> { for (int i = 0; i < n; i++) changed(p, true); });
        parts.put("states between others", (p, n) -> { for (int i = 0; i < n; i++) between(p); });
    }

    /** A local orbital frame, or elements in a frame, which turns or not. */
    private record About(LOFType local, boolean turning, OrbitParamsType set, PositionAngleType angle) {
        int[] words() { return local != null ? new int[] {1, local.ordinal()} : new int[] {0, turning ? 1 : 0, List.of(FieldOrbitCases.SETS).indexOf(set), List.of(FieldOrbitCases.ANGLES).indexOf(angle)}; }
        Frame frame() { return turning ? TURNING : FRAME; }
    }

    private static About about(RefusalsParity.Part p) {
        if (p.one(3)) return new About(LOFType.values()[p.below(LOFType.values().length)], false, null, null);
        boolean turning = p.one(3);
        return new About(null, turning, turning && !p.one(4) ? OrbitParamsType.CARTESIAN : FieldOrbitCases.SETS[p.below(4)], FieldOrbitCases.ANGLES[p.below(3)]);
    }

    /** A change of the frame, to another date, or of the variables. */
    private record Change(int kind, About to, double dt) { }

    /** Velocity at a place, now and then too fast to stay, or along the place. */
    private static Vector3D velocity(RefusalsParity.Part p, Vector3D x) {
        double fast = Math.sqrt(MU / x.getNorm()) * (p.one(5) ? p.within(1.5, 2) : p.within(0.8, 1.1));
        Vector3D side = Vector3D.crossProduct(x, new Vector3D(p.within(-1, 1), p.within(-1, 1), p.within(-1, 1))).normalize();
        return p.one(20) ? x.scalarMultiply(1 / 1024.0) : side.scalarMultiply(fast);
    }

    private static Vector3D place(RefusalsParity.Part p) { return new Vector3D(Math.rint(p.within(5e6, 1e7)), Math.rint(p.within(-1e7, 1e7)), Math.rint(p.within(-1e7, 1e7))); }

    private static void changed(RefusalsParity.Part p, boolean field) {
        Vector3D x = place(p), v = velocity(p, x);
        double[] c = {1e4, 2e4, 3e4, 1e-2, 2e-2, 3e-2};
        About first = about(p);
        List<Change> changes = new ArrayList<>();
        int n = 1 + p.below(3);
        List<Object> given = new ArrayList<>(List.of(MU, x, v, c, first.words(), n));
        for (int i = 0; i < n; i++) {
            Change change = new Change(p.below(field ? 2 : 3), about(p), p.one(20) ? Double.NaN : p.within(-5000, 5000));
            changes.add(change);
            given.add(change.kind);
            if (change.kind == 0) given.add(change.to.words());
            else if (change.kind == 1) given.add(change.dt);
            else given.add(new int[] {List.of(FieldOrbitCases.SETS).indexOf(wanted(change).set), List.of(FieldOrbitCases.ANGLES).indexOf(wanted(change).angle)});
        }
        RealMatrix matrix = MatrixUtils.createRealDiagonalMatrix(c);
        if (!field) p.ask("covariance", () -> {
            Orbit o = new CartesianOrbit(new PVCoordinates(x, v), FRAME, START, MU);
            StateCovariance now = first.local != null ? new StateCovariance(matrix, START, first.local) : new StateCovariance(matrix, START, first.frame(), first.set, first.angle);
            for (Change change : changes) {
                if (change.kind == 0) now = change.to.local != null ? now.changeCovarianceFrame(o, change.to.local) : now.changeCovarianceFrame(o, change.to.frame());
                else if (change.kind == 2) now = now.changeCovarianceType(o, wanted(change).set, wanted(change).angle);
                else {
                    StateCovariance later = now.shiftedBy(o, change.dt);
                    now = later.getLOF() != null ? new StateCovariance(later.getMatrix(), START, later.getLOF()) : new StateCovariance(later.getMatrix(), START, later.getFrame(), later.getOrbitParamsType(), later.getPositionAngleType());
                }
            }
        }, given.toArray());
        else p.ask("field covariance", () -> {
            FieldOrbit<Binary64> o = new FieldCartesianOrbit<>(new FieldPVCoordinates<>(FIELD, new PVCoordinates(x, v)), FRAME, FIELD_START, new Binary64(MU));
            FieldMatrix<Binary64> m = MatrixUtils.createFieldMatrix(FIELD, 6, 6);
            for (int i = 0; i < 6; i++) m.setEntry(i, i, new Binary64(c[i]));
            FieldStateCovariance<Binary64> now = first.local != null ? new FieldStateCovariance<>(m, FIELD_START, first.local) : new FieldStateCovariance<>(m, FIELD_START, first.frame(), first.set, first.angle);
            for (Change change : changes) {
                if (change.kind == 0) now = change.to.local != null ? now.changeCovarianceFrame(o, change.to.local) : now.changeCovarianceFrame(o, change.to.frame());
                else {
                    FieldStateCovariance<Binary64> later = now.shiftedBy(FIELD, o, new Binary64(change.dt));
                    now = later.getLOF() != null ? new FieldStateCovariance<>(later.getMatrix(), FIELD_START, later.getLOF())
                        : new FieldStateCovariance<>(later.getMatrix(), FIELD_START, later.getFrame(), later.getOrbitParamsType(), later.getPositionAngleType());
                }
            }
        }, given.toArray());
    }

    private static About wanted(Change c) { return c.to.local != null ? new About(null, false, OrbitParamsType.KEPLERIAN, PositionAngleType.MEAN) : c.to; }

    private static void between(RefusalsParity.Part p) {
        OrbitParamsType set = FieldOrbitCases.SETS[p.below(4)];
        int points = 1 + p.below(4), heavy = p.one(3) ? 1 + p.below(4) : 0, n = Math.max(points, heavy) + p.below(5) - 1;
        double near = p.one(2) ? 0.1 : 100, all = p.one(2) ? 0.1 : 100, about = p.one(2) ? 0.1 : 100;
        List<Object> given = new ArrayList<>(List.of(List.of(FieldOrbitCases.SETS).indexOf(set), 0, points, near, all, heavy));
        if (heavy > 0) given.add(about);
        given.add(n);
        double[] dates = new double[n], mu = new double[n];
        Vector3D[] x = new Vector3D[n], v = new Vector3D[n];
        boolean fast = p.one(20);
        for (int i = 0; i < n; i++) {
            dates[i] = i == 0 ? 0 : p.one(12) ? dates[i - 1] : dates[i - 1] + Math.rint(p.within(1, 100));
            mu[i] = p.one(12) ? MU * 1.01 : MU;
            x[i] = new Vector3D(7e6 + i, -1e6 * i, 2e6);
            v[i] = new Vector3D(10 * i, fast ? 12000 : 7000, 1000);
            given.addAll(List.of(dates[i], mu[i], x[i], v[i]));
        }
        double end = n > 0 ? dates[n - 1] : 0, date = p.one(4) ? dates.length > 0 ? dates[p.below(n)] : 0 : p.within(-60, end + 60);
        given.add(date);
        p.ask("between", () -> {
            List<SpacecraftState> states = new ArrayList<>();
            for (int i = 0; i < n; i++) states.add(new SpacecraftState(set.convertType(new CartesianOrbit(new PVCoordinates(x[i], v[i]), FRAME, START.shiftedBy(dates[i]), mu[i]))));
            new SpacecraftStateInterpolator(points, all, FRAME, new OrbitHermiteInterpolator(points, near, FRAME, CartesianDerivativesFilter.USE_PVA), null,
                heavy == 0 ? null : new TimeStampedDoubleHermiteInterpolator(heavy, about), null, null).interpolate(START.shiftedBy(date), states);
        }, given.toArray());
    }
}
