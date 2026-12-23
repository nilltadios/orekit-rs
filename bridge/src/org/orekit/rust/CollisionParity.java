package org.orekit.rust;

import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.geometry.euclidean.twod.Vector2D;
import org.hipparchus.linear.*;
import org.hipparchus.util.FastMath;
import org.orekit.frames.*;
import org.orekit.frames.encounter.EncounterLOFType;
import org.orekit.orbits.*;
import org.orekit.propagation.covariance.StateCovariance;
import org.orekit.rust.RustCollision.Pair;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.ssa.collision.shorttermencounter.probability.twod.*;
import org.orekit.ssa.metrics.ProbabilityOfCollision;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares probabilities of collision with Orekit, bit for bit. */
public final class CollisionParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = Constants.EIGEN5C_EARTH_MU;

    static StateCovariance covariance(RealMatrix m, AbsoluteDate date, Representation about) {
        return about.frame() == null ? new StateCovariance(m, date, GCRF, about.type(), about.angle()) : new StateCovariance(m, date, about.frame());
    }

    static double[] orekit(Pair p, AbsoluteDate date, EncounterLOFType plane, Representation first, Representation second) {
        double[] out = new double[22];
        Arrays.fill(out, Double.NaN);
        try {
            var e = new ShortTermEncounter2DDefinition(new CartesianOrbit(p.first(), GCRF, date, MU), covariance(p.firstCovariance(), date, first),
                new CartesianOrbit(p.second(), GCRF, date, MU), covariance(p.secondCovariance(), date, second), p.radius(), plane, 1e-6);
            Vector2D position = e.computeOtherPositionInRotatedCollisionPlane(ShortTermEncounter2DPOCMethod.DEFAULT_ZERO_THRESHOLD);
            RealMatrix d = e.computeProjectedAndDiagonalizedCombinedPositionalCovarianceMatrix();
            System.arraycopy(new double[] {position.getX(), position.getY(), FastMath.sqrt(d.getEntry(0, 0)), FastMath.sqrt(d.getEntry(1, 1))}, 0, out, 0, 4);
            for (int k = 0; k < 6; k++) {
                try {
                    ProbabilityOfCollision c = RustCollision.METHODS.get(k).getMethod().compute(e, ShortTermEncounter2DPOCMethod.DEFAULT_ZERO_THRESHOLD);
                    System.arraycopy(new double[] {c.getValue(), c.getLowerLimit(), c.getUpperLimit()}, 0, out, 4 + 3 * k, 3);
                } catch (RuntimeException x) { }
            }
        } catch (RuntimeException x) { }
        return out;
    }

    static RealMatrix matrix(SplittableRandom r, double[] sigma) {
        double[][] a = new double[6][6];
        for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) a[i][j] = sigma[i] * (2 * r.nextDouble() - 1);
        RealMatrix m = MatrixUtils.createRealMatrix(a);
        return m.multiplyTransposed(m);
    }

    static Vector3D vector(SplittableRandom r, double size) { return new Vector3D(size * (2 * r.nextDouble() - 1), size * (2 * r.nextDouble() - 1), size * (2 * r.nextDouble() - 1)); }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var rtn = new Representation(LOFType.QSW_INERTIAL);
        var cartesian = new Representation(OrbitParamsType.CARTESIAN, PositionAngleType.MEAN);
        var keplerian = new Representation(OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE);
        Representation[][] kinds = {{rtn, rtn}, {cartesian, cartesian}, {new Representation(LOFType.TNW_INERTIAL), new Representation(LOFType.TNW)}, {new Representation(LOFType.LVLH), cartesian},
            {keplerian, rtn}, {rtn, keplerian}};
        long failures = 0;
        for (Representation[] kind : kinds) for (EncounterLOFType plane : EncounterLOFType.values()) {
            SplittableRandom r = new SplittableRandom(31 * Arrays.asList(kinds).indexOf(kind) + plane.ordinal());
            List<Pair> pairs = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                CartesianOrbit orbit = PropagationParity.orbit(r, date, MU);
                PVCoordinates a = orbit.getPVCoordinates();
                // from hits to far misses, small and large errors and radii
                Vector3D miss = i % 20 == 0 ? Vector3D.ZERO : vector(r, Math.pow(10, 4 * r.nextDouble()));
                PVCoordinates b = new PVCoordinates(a.getPosition().add(miss), new Vector3D(1, a.getVelocity(), i % 3 == 0 ? 0.01 : 1, vector(r, 5000)));
                RealMatrix[] m = new RealMatrix[2];
                for (int k = 0; k < 2; k++) {
                    double s = Math.pow(10, 4 * r.nextDouble() - 0.5);
                    // equal in all directions, so that no axis is a principal one
                    if (i % 10 == 7) m[k] = MatrixUtils.createRealIdentityMatrix(6).scalarMultiply(s * s);
                    else m[k] = matrix(r, kind[k] == keplerian ? new double[] {s, s / 7e6, s / 7e6, s / 7e6, s / 7e6, s / 7e6} : new double[] {s, s * r.nextDouble(), s, s / 1000, s / 1000, s / 1000});
                }
                if (i % 50 == 49) m[0].addToEntry(0, 1, 1e-3 * m[0].getEntry(0, 0));
                pairs.add(new Pair(a, m[0], b, m[1], Math.pow(10, 3 * r.nextDouble() - 0.5)));
            }
            double[][] got = RustCollision.probabilities(MU, plane, kind[0], kind[1], pairs);
            long bad = 0;
            int[] none = new int[7];
            for (int i = 0; i < n; i++) {
                double[] want = orekit(pairs.get(i), date, plane, kind[0], kind[1]);
                if (Double.isNaN(want[0])) none[6]++; else for (int k = 0; k < 6; k++) if (Double.isNaN(want[4 + 3 * k])) none[k]++;
                for (int j = 0; j < 22; j++) if (want[j] != got[i][j] && !(Double.isNaN(want[j]) && Double.isNaN(got[i][j])) && bad++ < 5)
                    System.out.printf("  %s %s %d, value %d: Orekit %s, Rust %s%n", kind[0], plane, i, j, want[j], got[i][j]);
            }
            System.out.printf("%-4s covariances in %s and %s, %s: %,d pairs, %,d values differ (no probability by method %s, no encounter %d)%n", bad == 0 ? "PASS" : "FAIL",
                kind[0].frame() == null ? kind[0].type() : kind[0].frame(), kind[1].frame() == null ? kind[1].type() : kind[1].frame(), plane, n, bad, Arrays.toString(Arrays.copyOf(none, 6)), none[6]);
            failures += bad;
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
