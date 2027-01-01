package org.orekit.rust;

import java.util.*;
import java.util.function.DoubleSupplier;
import org.hipparchus.analysis.integration.TrapezoidIntegrator;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.geometry.euclidean.twod.Vector2D;
import org.hipparchus.linear.*;
import org.hipparchus.util.FastMath;
import org.orekit.errors.*;
import org.orekit.files.ccsds.ndm.cdm.*;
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

    /** A method of one's own on Orekit's base class, which only takes down what it is given. */
    static final class Own extends AbstractShortTermEncounter2DPOCMethod {
        double[] given;
        Own() { super("own"); }
        @Override public ProbabilityOfCollision compute(double x, double y, double sigmaX, double sigmaY, double radius) {
            given = new double[] {x, y, sigmaX, sigmaY};
            return new ProbabilityOfCollision(0, "own", false);
        }
        @Override public <T extends org.hipparchus.CalculusFieldElement<T>> org.orekit.ssa.metrics.FieldProbabilityOfCollision<T> compute(T x, T y, T sigmaX, T sigmaY, T radius) { throw new UnsupportedOperationException(); }
        @Override public ShortTermEncounter2DPOCMethodType getType() { return null; }

        ShortTermEncounter2DDefinition definition(Cdm m, double radius, EncounterLOFType plane) {
            var context = m.getDataContext();
            var relative = m.getRelativeMetadata();
            return new ShortTermEncounter2DDefinition(getObjectOrbitFromCdm(relative, m.getDataObject1(), m.getMetadataObject1(), context), getObjectStateCovarianceFromCdm(relative, m.getDataObject1()),
                getObjectOrbitFromCdm(relative, m.getDataObject2(), m.getMetadataObject2(), context), getObjectStateCovarianceFromCdm(relative, m.getDataObject2()), radius, plane, 1e-6);
        }
    }

    static double number(DoubleSupplier f) { try { return f.getAsDouble(); } catch (RuntimeException e) { return Double.NaN; } }

    /** What RustCollision.Encounter holds. */
    static double[] encounter(ShortTermEncounter2DDefinition e, double zero, int evaluations) {
        Own own = new Own();
        try { own.compute(e, zero); } catch (RuntimeException x) { }
        double[] o = own.given == null ? new double[] {Double.NaN, Double.NaN, Double.NaN, Double.NaN} : own.given;
        double[][] m = {{Double.NaN, Double.NaN, Double.NaN}, {Double.NaN, Double.NaN, Double.NaN}};
        try { m = e.computeReferenceInertialToCollisionPlaneProjectionMatrix().getData(); } catch (RuntimeException x) { }
        return new double[] {o[0], o[1], o[2], o[3], number(e::computeMissDistance), number(() -> e.computeSquaredMahalanobisDistance(zero)), number(e::computeCoppolaEncounterDuration),
            number(() -> new Patera2005().compute(e, new TrapezoidIntegrator(5, 64), evaluations, zero).getValue()), m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2]};
    }

    static long differ(String what, double[] want, RustCollision.Encounter e) {
        double[] got = {e.x(), e.y(), e.sigmaX(), e.sigmaY(), e.missDistance(), e.squaredMahalanobisDistance(), e.duration(), e.patera(),
            e.projection()[0][0], e.projection()[0][1], e.projection()[0][2], e.projection()[1][0], e.projection()[1][1], e.projection()[1][2]};
        long bad = 0;
        for (int j = 0; j < want.length; j++) if (!MathParity.same(want[j], got[j])) { if (bad++ == 0) System.out.printf("  %s, value %d: Orekit %s, Rust %s%n", what, j, want[j], got[j]); }
        return bad;
    }

    /** Those of Orekit's tests, and random ones in the frames that a message may have. */
    static long messages(int n) throws Throwable {
        SplittableRandom r = Seeds.random(9);
        List<CcsdsParity.Input> files = new ArrayList<>(CcsdsParity.files().stream().filter(f -> f.kind() == RustCcsds.Kind.CDM).toList());
        int given = files.size();
        String[] frames = {"GCRF", "EME2000", "ITRF", "ITRF-97", "ITRF2000", "ITRF2008", "ITRF2014", "ITRF1993", "WGS84", "GTOD", "GRC", "TOD", "TEME", "J2000", "ICRF", "MCI"};
        for (int i = 0; i < n; i++) {
            AbsoluteDate date = new AbsoluteDate(2003 + r.nextInt(18), 1 + r.nextInt(12), 1 + r.nextInt(28), r.nextInt(24), r.nextInt(60), 59.999 * r.nextDouble(), TimeScalesFactory.getUTC());
            String frame = frames[r.nextInt(frames.length)], other = i % 5 == 0 ? frames[r.nextInt(frames.length)] : frame;
            PVCoordinates a = PropagationParity.orbit(r, date, MU).getPVCoordinates();
            PVCoordinates b = new PVCoordinates(a.getPosition().add(vector(r, Math.pow(10, 4 * r.nextDouble()))), a.getVelocity().add(vector(r, 5000)));
            StringBuilder text = new StringBuilder("CCSDS_CDM_VERS = 1.0\nCREATION_DATE = 2010-03-12T22:31:12.000\nORIGINATOR = A\nMESSAGE_ID = 1\nTCA = " + date.toString(TimeScalesFactory.getUTC()).replace("Z", "").replace("+00:00", "") + "\nMISS_DISTANCE = 1 [m]\n");
            for (int k = 0; k < 2; k++) {
                PVCoordinates pv = k == 0 ? a : b;
                text.append("OBJECT = OBJECT").append(k + 1).append("\nOBJECT_DESIGNATOR = 1\nCATALOG_NAME = S\nOBJECT_NAME = S\nINTERNATIONAL_DESIGNATOR = 1997-030E\nEPHEMERIS_NAME = E\nCOVARIANCE_METHOD = CALCULATED\nMANEUVERABLE = YES\n");
                if (r.nextInt(4) == 0) text.append("ORBIT_CENTER = ").append(r.nextInt(3) == 0 ? "NOWHERE" : "EARTH").append("\n");
                text.append("REF_FRAME = ").append(k == 0 ? frame : other).append("\n");
                double[] p = pv.getPosition().scalarMultiply(1e-3).toArray(), v = pv.getVelocity().scalarMultiply(1e-3).toArray();
                for (int j = 0; j < 3; j++) text.append("XYZ".charAt(j)).append(" = ").append(p[j]).append(" [km]\n");
                for (int j = 0; j < 3; j++) text.append("XYZ".charAt(j)).append("_DOT = ").append(v[j]).append(" [km/s]\n");
                double s = Math.pow(10, 4 * r.nextDouble() - 0.5);
                RealMatrix c = matrix(r, new double[] {s, s * r.nextDouble(), s, s / 1000, s / 1000, s / 1000});
                String[] names = {"R", "T", "N", "RDOT", "TDOT", "NDOT"};
                for (int j = 0; j < 6; j++) for (int l = 0; l <= j; l++)
                    text.append("C").append(names[j]).append("_").append(names[l]).append(" = ").append(c.getEntry(j, l)).append(j < 3 ? " [m**2]" : l < 3 ? " [m**2/s]" : " [m**2/s**2]").append("\n");
            }
            files.add(new CcsdsParity.Input(RustCcsds.Kind.CDM, "random " + i, text.toString().getBytes()));
        }
        EarthFramesParity.Exact exact = new EarthFramesParity.Exact(IERSConventions.IERS_2010, false, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));
        long bad = 0, compared = 0, unread = 0, refused = 0, mixed = 0;
        for (int i = 0; i < files.size(); i++) {
            CcsdsParity.Input f = files.get(i);
            Cdm m;
            RustCcsds message;
            // whether both read a message is the business of CcsdsParity
            try { m = (Cdm) CcsdsParity.java(f); message = CcsdsParity.rust(f); } catch (OrekitException | OrekitIllegalArgumentException | java.io.IOException e) { if (i >= given) throw e; unread++; continue; }
            EncounterLOFType plane = EncounterLOFType.values()[i % 2];
            double radius = Math.pow(10, 3 * r.nextDouble() - 0.5);
            try (message) {
                RustCollision.Message got = RustCollision.encounter(CcsdsParity.ctx, message, plane, radius, ShortTermEncounter2DPOCMethod.DEFAULT_ZERO_THRESHOLD, 50000);
                RustErrors.Error told = got == null ? RustErrors.last(CcsdsParity.ctx, f.name()) : null;
                Frame[] inertial = new Frame[2];
                ShortTermEncounter2DDefinition e;
                try {
                    int k = 0;
                    for (CdmMetadata d : List.of(m.getMetadataObject1(), m.getMetadataObject2())) {
                        Frame old = d.getRefFrame().asFrame().orElseThrow();
                        inertial[k++] = old.isPseudoInertial() ? old : GCRF;
                        // without interpolation
                        if (!old.isPseudoInertial()) d.setRefFrame(new org.orekit.files.ccsds.definitions.FrameFacade(new Frame(GCRF, exact.transform(GCRF, old, m.getRelativeMetadata().getTca()), "exact"), null, null, null, "exact"));
                    }
                    e = new Own().definition(m, radius, plane);
                } catch (RuntimeException x) {
                    if (got != null) { System.out.println("  " + f.name() + ": only Orekit refuses it, " + x); bad++; } else refused++;
                    String difference = RustErrors.difference(RustErrors.why(x), told);
                    if (difference != null) { System.out.println("  " + f.name() + ": " + difference); bad++; }
                    continue;
                }
                if (inertial[0] != inertial[1]) { if (got != null) bad++; else mixed++; continue; }
                if (got == null) { System.out.println("  " + f.name() + ": only Rust refuses it"); bad++; continue; }
                compared++;
                bad += differ(f.name() + " " + m.getMetadataObject1().getRefFrame().getName(), encounter(e, ShortTermEncounter2DPOCMethod.DEFAULT_ZERO_THRESHOLD, 50000), got.encounter());
                PVCoordinates[] want = {e.getReferenceAtTCA().getPVCoordinates(), e.getOtherAtTCA().getPVCoordinates()}, have = {got.first(), got.second()};
                for (int k = 0; k < 2; k++) if (!want[k].getPosition().equals(have[k].getPosition()) || !want[k].getVelocity().equals(have[k].getVelocity())) { if (bad++ < 5) System.out.println("  " + f.name() + ": " + want[k] + " " + have[k]); }
            }
        }
        System.out.printf("%-4s conjunction data messages: %,d compared, %d not read, %d refused by both, %d left out with objects in different inertial frames, %,d differ%n", bad == 0 ? "PASS" : "FAIL", compared, unread, refused, mixed, bad);
        return bad;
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
            SplittableRandom r = Seeds.random(31 * Arrays.asList(kinds).indexOf(kind) + plane.ordinal());
            List<Pair> pairs = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                CartesianOrbit orbit = PropagationParity.orbit(r, date, MU);
                PVCoordinates a = orbit.getPVCoordinates();
                // from hits to far misses, small and large errors and radii
                Vector3D miss = i % 20 == 0 ? Vector3D.ZERO : vector(r, Math.pow(10, 4 * r.nextDouble()));
                PVCoordinates b = new PVCoordinates(a.getPosition().add(miss), new Vector3D(1, a.getVelocity(), i % 3 == 0 ? 0.01 : 1, vector(r, 5000)));
                RealMatrix[] m = new RealMatrix[2];
                for (int k = 0; k < 2; k++) {
                    // some so small that they count as nothing
                    double s = Math.pow(10, 4 * r.nextDouble() - (i % 50 == 13 ? 8 : 0.5));
                    // equal in all directions, so that no axis is a principal one
                    if (i % 10 == 7) m[k] = MatrixUtils.createRealIdentityMatrix(6).scalarMultiply(s * s);
                    else m[k] = matrix(r, kind[k] == keplerian ? new double[] {s, s / 7e6, s / 7e6, s / 7e6, s / 7e6, s / 7e6} : new double[] {s, s * r.nextDouble(), s, s / 1000, s / 1000, s / 1000});
                }
                if (i % 50 == 49) m[0].addToEntry(0, 1, 1e-3 * m[0].getEntry(0, 0));
                double radius = Math.pow(10, 3 * r.nextDouble() - 0.5);
                if (Seeds.ODD) {
                    b = new PVCoordinates(Seeds.odd(r, b.getPosition()), Seeds.odd(r, b.getVelocity()));
                    radius = Seeds.odd(r, radius);
                    for (RealMatrix c : m) if (r.nextInt(4) == 0) for (int j = 0; j < 6; j++) for (int l = 0; l <= j; l++) { double x = Seeds.odd(r, c.getEntry(j, l)); c.setEntry(j, l, x); c.setEntry(l, j, x); }
                }
                pairs.add(new Pair(a, m[0], b, m[1], radius));
            }
            // elements of an orbit above the equator have no covariance, but the satellites a distance
            PVCoordinates level = new PVCoordinates(new Vector3D(7e6, 1e5, 0), new Vector3D(-100, 7500, 0));
            RealMatrix errors = MatrixUtils.createRealIdentityMatrix(6);
            pairs.add(new Pair(level, errors, new PVCoordinates(new Vector3D(7e6, 1e5, 40), new Vector3D(-100, 0, 7500)), errors, 5));
            double[][] got = RustCollision.probabilities(MU, plane, kind[0], kind[1], pairs);
            long bad = 0;
            int[] none = new int[7];
            for (int i = 0; i < pairs.size(); i++) {
                double[] want = orekit(pairs.get(i), date, plane, kind[0], kind[1]);
                if (Double.isNaN(want[0])) none[6]++; else for (int k = 0; k < 6; k++) if (Double.isNaN(want[4 + 3 * k])) none[k]++;
                for (int j = 0; j < 22; j++) if (Double.doubleToLongBits(want[j]) != Double.doubleToLongBits(got[i][j]) && bad++ < 5)
                    System.out.printf("  %s %s %d, value %d: Orekit %s, Rust %s%n", kind[0], plane, i, j, want[j], got[i][j]);
            }
            System.out.printf("%-4s covariances in %s and %s, %s: %,d pairs, %,d values differ (no probability by method %s, no encounter %d)%n", bad == 0 ? "PASS" : "FAIL",
                kind[0].frame() == null ? kind[0].type() : kind[0].frame(), kind[1].frame() == null ? kind[1].type() : kind[1].frame(), plane, pairs.size(), bad, Arrays.toString(Arrays.copyOf(none, 6)), none[6]);
            failures += bad;

            double zero = new double[] {ShortTermEncounter2DPOCMethod.DEFAULT_ZERO_THRESHOLD, 0, 1e2, 1e6}[(int) (Arrays.asList(kinds).indexOf(kind) + plane.ordinal()) % 4];
            int evaluations = new int[] {50000, 100, 64}[Arrays.asList(kinds).indexOf(kind) % 3];
            var passages = RustCollision.encounters(MU, plane, kind[0], kind[1], zero, evaluations, pairs);
            bad = 0;
            int durations = 0, integrals = 0;
            for (int i = 0; i < pairs.size(); i++) {
                Pair p = pairs.get(i);
                double[] want = encounter(new ShortTermEncounter2DDefinition(new CartesianOrbit(p.first(), GCRF, date, MU), covariance(p.firstCovariance(), date, kind[0]),
                    new CartesianOrbit(p.second(), GCRF, date, MU), covariance(p.secondCovariance(), date, kind[1]), p.radius(), plane, 1e-6), zero, evaluations);
                if (!Double.isNaN(want[6])) durations++;
                if (!Double.isNaN(want[7])) integrals++;
                bad += differ("pair " + i, want, passages.get(i));
            }
            System.out.printf("%-4s encounters with zero up to %s m^2 and %,d evaluations: %,d pairs, %,d durations, %,d integrals, %,d values differ%n", bad == 0 ? "PASS" : "FAIL", zero, evaluations, pairs.size(), durations, integrals, bad);
            failures += bad;
        }
        try (RustContext ctx = RustEarthFrames.context(java.nio.file.Path.of(System.getProperty("orekit.data")), IERSConventions.IERS_2010, false)) {
            CcsdsParity.ctx = ctx;
            failures += messages(n);
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
