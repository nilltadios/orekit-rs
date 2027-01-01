package org.orekit.rust;

import java.util.*;
import java.util.function.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.MatrixUtils;
import org.hipparchus.util.*;
import org.orekit.attitudes.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.covariance.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** The parts of {@link RefusalsParity} about tables of attitudes, of states and of their covariances, about ephemerides one after the other, and about theories and states with derivatives. */
final class RefusedTables {
    private static final Frame FRAME = FramesFactory.getGCRF();
    private static final AbsoluteDate START = AbsoluteDate.J2000_EPOCH;
    private static final double MU = Constants.EIGEN5C_EARTH_MU;

    private static final FieldAbsoluteDate<Binary64> FIELD_START = FieldAbsoluteDate.getJ2000Epoch(Binary64Field.getInstance());
    private static final Frame OTHER = new Frame(FRAME, Transform.IDENTITY, "other", true);
    private static final double RADIUS = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS;
    private static final double[] C = {Constants.EIGEN5C_EARTH_C20, Constants.EIGEN5C_EARTH_C30, Constants.EIGEN5C_EARTH_C40, Constants.EIGEN5C_EARTH_C50, Constants.EIGEN5C_EARTH_C60};

    private RefusedTables() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        parts.put("tables", (p, n) -> {
            p.ask("joined tables", () -> new AggregateBoundedPropagator(List.of()));
            for (int i = 0; i < n; i++) { if (p.one(2)) attitudes(p); else states(p); }
        });
        parts.put("theories and states with derivatives", (p, n) -> { for (int i = 0; i < n; i++) { if (p.one(5)) state(p); else theory(p); } });
    }

    /** At least one attitude, which Orekit needs to find the dates. */
    private static void attitudes(RefusalsParity.Part p) {
        int many = 1 + p.below(6), samples = p.below(8);
        p.ask("attitude table", () -> {
            List<TimeStampedAngularCoordinates> rows = new ArrayList<>();
            for (int i = 0; i < many; i++) rows.add(new TimeStampedAngularCoordinates(START.shiftedBy(i), Rotation.IDENTITY, Vector3D.ZERO, Vector3D.ZERO));
            new TabulatedProvider(FRAME, rows, samples, AngularDerivativesFilter.USE_R);
        }, many, samples);
    }

    /** States, perhaps none, and covariances, some of them for other dates or too many or too few. */
    private static void states(RefusalsParity.Part p) {
        int many = p.below(6), points = 1 + p.below(4), matrices = p.one(3) ? many + 1 + p.below(3) : p.one(3) ? p.below(7) : many, nodes = 1 + p.below(4);
        boolean with = matrices > 0;
        double near = 1e3;
        p.ask("states with covariances", () -> {
            List<SpacecraftState> states = new ArrayList<>();
            List<StateCovariance> covariances = new ArrayList<>();
            for (int i = 0; i < many; i++) states.add(new SpacecraftState(new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 7e3 * i, 0), new Vector3D(-8 * i, 7.5e3, 0)), FRAME, START.shiftedBy(i), MU)));
            for (int i = 0; i < matrices; i++) covariances.add(new StateCovariance(MatrixUtils.createRealIdentityMatrix(6), START.shiftedBy(i), FRAME, OrbitParamsType.CARTESIAN, PositionAngleType.MEAN));
            var orbits = new OrbitHermiteInterpolator(nodes, near, FRAME, CartesianDerivativesFilter.USE_PV);
            new Ephemeris(states, new SpacecraftStateInterpolator(points, near, FRAME, FRAME), covariances, !with ? null
                : new StateCovarianceKeplerianHermiteInterpolator(nodes, near, orbits, CartesianDerivativesFilter.USE_P, FRAME, OrbitParamsType.CARTESIAN, PositionAngleType.MEAN));
        }, many, points, matrices, nodes, near);
    }

    /** Near the surface, the equator and the inclinations that the theories do not allow, or too far from a circle. */
    private static void theory(RefusalsParity.Part p) {
        boolean first = p.one(2);
        double a = p.within(6.3e6, 9e6), e = p.one(3) ? p.within(0.08, 0.13) : p.one(8) ? p.within(0.5, 0.99) : p.within(0, 0.02), turn = p.within(-3, 3), i = switch (p.below(4)) {
            case 0 -> p.within(0, 2e-5);
            case 1 -> Math.asin(Math.sqrt(0.8)) + p.within(-2e-3, 2e-3);
            default -> p.within(0.1, 3);
        };
        double[] values = {a, e * Math.cos(turn), e * Math.sin(turn), i, p.within(-3, 3), p.within(-3, 3)};
        p.ask("mean orbit with derivatives", () -> {
            Binary64[] x = Arrays.stream(values).mapToObj(Binary64::new).toArray(Binary64[]::new);
            var orbit = new FieldCircularOrbit<>(x[0], x[1], x[2], x[3], x[4], x[5], PositionAngleType.TRUE, FRAME, FIELD_START, new Binary64(MU));
            if (first) new FieldEcksteinHechlerPropagator<>(orbit, RADIUS, new Binary64(MU), C[0], C[1], C[2], C[3], C[4]);
            else new FieldBrouwerLyddanePropagator<>(orbit, RADIUS, new Binary64(MU), C[0], C[1], C[2], C[3], 0);
        }, first, MU, RADIUS, C, values);
    }

    /** An orbit and an attitude at other dates or in other frames. */
    private static void state(RefusalsParity.Part p) {
        double late = p.one(3) ? 0 : p.within(-2e-7, 2e-7);
        boolean other = p.one(3);
        p.ask("state with derivatives", () -> {
            var orbit = new FieldCartesianOrbit<>(FIELD_START.getField(), new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 7.5e3, 0)), FRAME, START, MU));
            var still = new Attitude(START.shiftedBy(late), other ? OTHER : FRAME, AngularCoordinates.IDENTITY);
            new FieldSpacecraftState<>(orbit, new FieldAttitude<>(FIELD_START.getField(), still));
        }, late, other);
    }
}
