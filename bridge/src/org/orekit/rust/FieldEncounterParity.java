package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import java.util.function.Supplier;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.integration.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.euclidean.twod.FieldVector2D;
import org.hipparchus.geometry.euclidean.twod.Vector2D;
import org.hipparchus.linear.*;
import org.hipparchus.util.FastMath;
import org.hipparchus.util.MathArrays;
import org.orekit.errors.*;
import org.orekit.files.ccsds.definitions.FrameFacade;
import org.orekit.files.ccsds.ndm.cdm.*;
import org.orekit.frames.*;
import org.orekit.frames.encounter.*;
import org.orekit.orbits.*;
import org.orekit.propagation.covariance.FieldStateCovariance;
import org.orekit.ssa.collision.shorttermencounter.probability.twod.*;
import org.orekit.ssa.metrics.FieldProbabilityOfCollision;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares field local orbital frames ({@code LOFType}), encounter frames ({@code DefaultEncounterLOF},
 * {@code ValsecchiEncounterFrame}), {@code FieldStateCovariance} conversions, {@code FieldShortTermEncounter2DDefinition},
 * probabilities from encounters and probabilities from CDMs with derivatives against Orekit bit for bit across all
 * {@link FieldKind}s, then times encounters and CDMs against Orekit.
 */
public final class FieldEncounterParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_encounter_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle FIELD_LOF = Native.bind("orekit_rs_field_lof",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIELD_COV = Native.bind("orekit_rs_field_covariance",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIELD_ENC = Native.bind("orekit_rs_field_encounters",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIELD_ENC_PLAIN = Native.bind("orekit_rs_field_encounter_to_plain",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIELD_ENC_METHOD = Native.bind("orekit_rs_field_encounter_method",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIELD_CDM = Native.bind("orekit_rs_field_cdm_encounter",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_INT,
            JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIELD_CDM_METHOD = Native.bind("orekit_rs_field_cdm_method",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));

    private static final int LOF_GIVEN = count(0), LOF_RESULTS = count(1), LOF_INTS = count(2);
    private static final int COV_GIVEN = count(3), COV_RESULTS = count(4), COV_INTS = count(5);
    private static final int ENC_GIVEN = count(6), ENC_RESULTS = count(7), ENC_DOUBLES = count(8), ENC_INTS = count(9);
    private static final int CDM_RESULTS = count(10);

    private static final LOFType[] LOFS = LOFType.values();
    private static final EncounterLOFType[] PLANES = {EncounterLOFType.DEFAULT, EncounterLOFType.VALSECCHI};
    private static final OrbitParamsType[] SETS = {OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL};
    private static final PositionAngleType[] ANGLES = {PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE};
    private static final String[] METHOD_NAMES = {"Chan1997", "Alfriend1999", "Alfriend1999Max", "Laas2015", "Alfano2005", "Patera2005"};
    private static final ShortTermEncounter2DPOCMethod[] OREKIT_METHODS = {
        new Chan1997(), new Alfriend1999(), new Alfriend1999Max(), new Laas2015(), new Alfano2005(), new Patera2005()
    };

    private static final double MU = Constants.EIGEN5C_EARTH_MU;
    private static final Frame GCRF = FramesFactory.getGCRF();
    private static final String KIND = System.getProperty("kind", "");

    private final EnvironmentCheck c = new EnvironmentCheck(73);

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

    private static long[] dateParts(AbsoluteDate d) {
        return new long[] {d.getSeconds(), d.getAttoSeconds()};
    }

    private static <T extends CalculusFieldElement<T>> T[] readArr(FieldKind<T> kind, double[] x, int offset, int len) {
        T[] out = MathArrays.buildArray(kind.field, len);
        for (int i = 0; i < len; i++) out[i] = kind.read(x, (offset + i) * kind.size);
        return out;
    }

    private static <T extends CalculusFieldElement<T>> FieldVector3D<T> readVec(FieldKind<T> kind, double[] x, int offset) {
        return new FieldVector3D<>(kind.read(x, offset * kind.size), kind.read(x, (offset + 1) * kind.size), kind.read(x, (offset + 2) * kind.size));
    }

    private static <T extends CalculusFieldElement<T>> FieldPVCoordinates<T> readPV(FieldKind<T> kind, double[] x, int offset) {
        return new FieldPVCoordinates<>(readVec(kind, x, offset), readVec(kind, x, offset + 3), readVec(kind, x, offset + 6));
    }

    private static <T extends CalculusFieldElement<T>> FieldMatrix<T> readMat(FieldKind<T> kind, double[] x, int offset, int rows, int cols) {
        T[][] data = MathArrays.buildArray(kind.field, rows, cols);
        for (int r = 0; r < rows; r++) for (int col = 0; col < cols; col++)
            data[r][col] = kind.read(x, (offset + r * cols + col) * kind.size);
        return new Array2DRowFieldMatrix<>(kind.field, data, false);
    }

    private static <T extends CalculusFieldElement<T>> void putVec(List<T> out, FieldVector3D<T> v) {
        out.add(v.getX()); out.add(v.getY()); out.add(v.getZ());
    }

    private static <T extends CalculusFieldElement<T>> void putRot(List<T> out, FieldRotation<T> q) {
        out.add(q.getQ0()); out.add(q.getQ1()); out.add(q.getQ2()); out.add(q.getQ3());
    }

    private static <T extends CalculusFieldElement<T>> void putTransform(List<T> out, FieldKind<T> kind, Supplier<FieldTransform<T>> f) {
        try {
            FieldTransform<T> t = f.get();
            out.add(kind.field.getOne());
            putVec(out, t.getTranslation());
            putVec(out, t.getVelocity());
            putVec(out, t.getAcceleration());
            putRot(out, t.getRotation());
            putVec(out, t.getRotationRate());
            putVec(out, t.getRotationAcceleration());
        } catch (RuntimeException e) {
            out.add(kind.field.getZero());
            putNan(out, kind, 19);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putRotOpt(List<T> out, FieldKind<T> kind, Supplier<FieldRotation<T>> f) {
        try {
            FieldRotation<T> q = f.get();
            out.add(kind.field.getOne());
            putRot(out, q);
        } catch (RuntimeException e) {
            out.add(kind.field.getZero());
            putNan(out, kind, 4);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putMatOpt(List<T> out, FieldKind<T> kind, int rows, int cols, Supplier<FieldMatrix<T>> f) {
        try {
            FieldMatrix<T> m = f.get();
            out.add(kind.field.getOne());
            for (int r = 0; r < rows; r++) for (int col = 0; col < cols; col++) out.add(m.getEntry(r, col));
        } catch (RuntimeException e) {
            out.add(kind.field.getZero());
            putNan(out, kind, rows * cols);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putOneOpt(List<T> out, FieldKind<T> kind, Supplier<T> f) {
        try {
            T v = f.get();
            out.add(kind.field.getOne());
            out.add(v);
        } catch (RuntimeException e) {
            out.add(kind.field.getZero());
            putNan(out, kind, 1);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putProbOpt(List<T> out, FieldKind<T> kind, Supplier<FieldProbabilityOfCollision<T>> f) {
        try {
            FieldProbabilityOfCollision<T> p = f.get();
            out.add(kind.field.getOne());
            out.add(p.getValue());
            out.add(p.getLowerLimit());
            out.add(p.getUpperLimit());
        } catch (RuntimeException e) {
            out.add(kind.field.getZero());
            putNan(out, kind, 3);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putNan(List<T> out, FieldKind<T> kind, int n) {
        T nan = kind.field.getZero().newInstance(Double.NaN);
        for (int i = 0; i < n; i++) out.add(nan);
    }

    private static <T extends CalculusFieldElement<T>> FieldUnivariateIntegrator<T> makeIntegrator(
        FieldKind<T> kind, int intKind, double relAcc, double absAcc, int minIt, int maxIt) {
        return switch (intKind) {
            case 0 -> new FieldTrapezoidIntegrator<>(kind.field, relAcc, absAcc, minIt, maxIt);
            case 1 -> new FieldSimpsonIntegrator<>(kind.field, relAcc, absAcc, minIt, maxIt);
            case 2 -> new FieldMidPointIntegrator<>(kind.field, relAcc, absAcc, minIt, maxIt);
            case 3 -> new FieldRombergIntegrator<>(kind.field, relAcc, absAcc, minIt, maxIt);
            default -> throw new IllegalArgumentException("integrator " + intKind);
        };
    }

    private static <T extends CalculusFieldElement<T>> FieldOrbit<T> buildOrbit(
        FieldKind<T> kind, double[] x, int offset, AbsoluteDate date, int way, int set, int angle) {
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
                return new FieldCartesianOrbit<>(pv, GCRF, at, mu);
            }
            return type.mapArrayToOrbit(values, null, ang, at, mu, GCRF);
        } else if (way == 1) {
            if (set == 0) {
                FieldPVCoordinates<T> pv = new FieldPVCoordinates<>(
                    new FieldVector3D<>(values[0], values[1], values[2]),
                    new FieldVector3D<>(values[3], values[4], values[5]),
                    new FieldVector3D<>(rates[3], rates[4], rates[5]));
                return new FieldCartesianOrbit<>(pv, GCRF, at, mu);
            }
            return type.mapArrayToOrbit(values, rates, ang, at, mu, GCRF);
        } else {
            TimeStampedFieldPVCoordinates<T> pv = new TimeStampedFieldPVCoordinates<>(at,
                new FieldVector3D<>(values[0], values[1], values[2]),
                new FieldVector3D<>(values[3], values[4], values[5]),
                new FieldVector3D<>(rates[3], rates[4], rates[5]));
            return switch (set) {
                case 1 -> new FieldKeplerianOrbit<>(pv, GCRF, mu);
                case 2 -> new FieldCircularOrbit<>(pv, GCRF, mu);
                case 3 -> new FieldEquinoctialOrbit<>(pv, GCRF, mu);
                default -> new FieldCartesianOrbit<>(pv, GCRF, mu);
            };
        }
    }

    private static <T extends CalculusFieldElement<T>> FieldStateCovariance<T> buildCov(
        FieldKind<T> kind, double[] x, int offset, FieldAbsoluteDate<T> epoch, int covKind, int setOrLof, int angle,
        FieldOrbit<T> otherOrbit) {
        FieldMatrix<T> mat = readMat(kind, x, offset, 6, 6);
        if (covKind == 0) {
            return new FieldStateCovariance<>(mat, epoch, GCRF, SETS[setOrLof], ANGLES[angle]);
        } else if (covKind == 2) {
            return new FieldStateCovariance<>(mat, epoch, PLANES[setOrLof].getFrame(otherOrbit.getPVCoordinates()));
        } else {
            return new FieldStateCovariance<>(mat, epoch, LOFS[setOrLof]);
        }
    }

    private void fillNumber(double[] buf, int idx, int size, double val, double dScale, boolean zeroDerivs) {
        buf[idx * size] = val;
        if (!zeroDerivs) {
            for (int d = 1; d < size; d++) {
                buf[idx * size + d] = c.random.nextInt(5) == 0 ? 0.0 : c.uniform(-dScale, dScale);
            }
        }
    }

    private double[] randomSymCov(double posSigma, double velSigma, boolean isotropic) {
        double[] out = new double[36];
        if (isotropic) {
            for (int i = 0; i < 3; i++) out[i * 6 + i] = posSigma * posSigma;
            for (int i = 3; i < 6; i++) out[i * 6 + i] = velSigma * velSigma;
            return out;
        }
        double[][] a = new double[6][6];
        double[] scales = {posSigma, posSigma * c.uniform(0.1, 1.5), posSigma * c.uniform(0.1, 1.5), velSigma, velSigma, velSigma};
        for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) a[i][j] = scales[i] * c.uniform(-1, 1);
        for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) {
            double s = 0;
            for (int k = 0; k < 6; k++) s += a[i][k] * a[j][k];
            out[i * 6 + j] = s;
        }
        return out;
    }

    private void packOrbit(double[] row, int offset, int size, int way, int set, int angle,
                           boolean circular, boolean forced, boolean zeroDateDeriv, Vector3D p, Vector3D v) {
        AbsoluteDate refDate = AbsoluteDate.J2000_EPOCH;
        CartesianOrbit cart = new CartesianOrbit(new PVCoordinates(p, v), GCRF, refDate, MU);
        Orbit o = SETS[set].convertType(cart);
        double[] vals = new double[6];
        double[] rates = new double[6];
        if (way == 2 || set == 0) {
            vals = new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()};
            Vector3D acc = forced ? cart.getPVCoordinates().getAcceleration().add(new Vector3D(c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3)))
                                  : Vector3D.ZERO;
            rates = new double[] {v.getX(), v.getY(), v.getZ(), acc.getX(), acc.getY(), acc.getZ()};
        } else {
            o.getType().mapOrbitToArray(o, ANGLES[angle], vals, rates);
            if (circular && set == 1) vals[1] = 1e-5;
            if (forced) {
                rates[0] += c.uniform(-1e-2, 1e-2);
                rates[1] += c.uniform(-1e-8, 1e-8);
                rates[5] += c.uniform(-1e-7, 1e-7);
            }
        }
        for (int k = 0; k < 6; k++) {
            double dScale = (way == 2 || set == 0) ? (k < 3 ? 10.0 : 0.05) : (k == 0 ? 10.0 : 1e-6);
            fillNumber(row, offset + k, size, vals[k], dScale, false);
            fillNumber(row, offset + 6 + k, size, rates[k], dScale * 1e-3, !forced);
        }
        fillNumber(row, offset + 12, size, MU, 1e5, c.random.nextBoolean());
        fillNumber(row, offset + 13, size, 0.0, 1e-3, zeroDateDeriv);
    }

    private void packCov(double[] row, int offset, int size, double[] baseMat, double dScale, boolean zeroDerivs) {
        for (int i = 0; i < 6; i++) {
            for (int j = 0; j < 6; j++) {
                int idx = i * 6 + j;
                row[(offset + idx) * size] = baseMat[idx];
                if (!zeroDerivs) {
                    for (int d = 1; d < size; d++) {
                        // Keep derivative symmetric as well
                        if (j < i) {
                            row[(offset + idx) * size + d] = row[(offset + j * 6 + i) * size + d];
                        } else {
                            row[(offset + idx) * size + d] = c.random.nextInt(4) == 0 ? 0.0 : c.uniform(-dScale, dScale);
                        }
                    }
                }
            }
        }
    }

    private Vector3D randomPos(boolean polar, boolean equatorial) {
        if (polar) return new Vector3D(0.0, 0.0, c.uniform(6.6e6, 9e6) * (c.random.nextBoolean() ? 1 : -1));
        if (equatorial) return new Vector3D(c.uniform(6.6e6, 9e6), c.uniform(-5e6, 5e6), 0.0);
        double r = c.uniform(6.7e6, 4.2e7);
        double u = c.uniform(-1, 1), phi = c.uniform(0, 2 * Math.PI);
        double s = Math.sqrt(1 - u * u);
        return new Vector3D(r * s * Math.cos(phi), r * s * Math.sin(phi), r * u);
    }

    private Vector3D randomVel(Vector3D p, boolean circular, boolean equatorial) {
        double r = p.getNorm();
        double vCirc = Math.sqrt(MU / r);
        if (equatorial) {
            Vector3D t = Vector3D.PLUS_K.crossProduct(p).normalize();
            return t.scalarMultiply(vCirc * (circular ? 1.0 : c.uniform(0.95, 1.15)));
        }
        Vector3D axis = new Vector3D(c.uniform(-1, 1), c.uniform(-1, 1), c.uniform(-1, 1));
        Vector3D t = axis.crossProduct(p);
        if (t.getNorm() < 1e-6) t = Vector3D.PLUS_I.crossProduct(p);
        t = t.normalize();
        if (circular) return t.scalarMultiply(vCirc);
        Vector3D rad = p.normalize();
        return t.scalarMultiply(vCirc * c.uniform(0.85, 1.15)).add(rad.scalarMultiply(vCirc * c.uniform(-0.25, 0.25)));
    }

    // ---- Section 1: Field LOF & Encounter frames ----
    private <T extends CalculusFieldElement<T>> void compareLof(FieldKind<T> kind, int n) throws Throwable {
        double[] x = new double[n * LOF_GIVEN * kind.size];
        int[] ints = new int[n * LOF_INTS];
        for (int i = 0; i < n; i++) {
            int base = i * LOF_GIVEN;
            boolean polar = i == 0 || i == 1;
            boolean equatorial = i == 2 || i == 3;
            boolean zeroAcc = i % 3 == 0;
            boolean zeroMiss = i == 4 || i == 5;
            boolean parallelVel = i == 6 || i == 7;
            Vector3D p = randomPos(polar, equatorial);
            Vector3D v = randomVel(p, i % 4 == 0, equatorial);
            double r = p.getNorm();
            Vector3D a = zeroAcc ? Vector3D.ZERO : p.scalarMultiply(-MU / (r * r * r))
                .add(i % 5 == 0 ? new Vector3D(c.uniform(-0.1, 0.1), c.uniform(-0.1, 0.1), c.uniform(-0.1, 0.1)) : Vector3D.ZERO);
            // a zero with a sign is another number for Binary64
            if (i % 12 == 3) a = new Vector3D(-0.0, i % 24 == 3 ? 0.0 : -0.0, 0.0);
            // standing above a pole, where only the position defines the axes
            boolean standing = i == 10 || i == 22;
            if (standing) {
                p = new Vector3D(i == 10 ? -0.0 : 0.0, 0.0, 7e6);
                v = new Vector3D(0, 0, 100);
                a = new Vector3D(0, 0, -8);
            }
            // above a pole with derivatives that point elsewhere: there is no east
            boolean leaving = i == 11 || i == 23;
            if (leaving) p = new Vector3D(0, 0, 7e6);
            Vector3D p2 = zeroMiss ? p : p.add(new Vector3D(c.uniform(-1000, 1000), c.uniform(-1000, 1000), c.uniform(-1000, 1000)));
            Vector3D v2 = parallelVel ? v.scalarMultiply(1.1) : v.add(new Vector3D(c.uniform(-6000, 6000), c.uniform(-6000, 6000), c.uniform(-6000, 6000)));
            Vector3D a2 = Vector3D.ZERO;

            double[] pArr = p.toArray(), vArr = v.toArray(), aArr = a.toArray();
            double[] p2Arr = p2.toArray(), v2Arr = v2.toArray(), a2Arr = a2.toArray();
            for (int k = 0; k < 3; k++) {
                fillNumber(x, base + k, kind.size, pArr[k], 10.0, (polar || standing) && k < 2);
                fillNumber(x, base + 3 + k, kind.size, vArr[k], 0.1, standing && k < 2);
                fillNumber(x, base + 6 + k, kind.size, aArr[k], 1e-4, zeroAcc || standing && k < 2);
                fillNumber(x, base + 9 + k, kind.size, p2Arr[k], 10.0, zeroMiss);
                fillNumber(x, base + 12 + k, kind.size, v2Arr[k], 0.1, false);
                fillNumber(x, base + 15 + k, kind.size, a2Arr[k], 1e-4, true);
                fillNumber(x, base + 18 + k, kind.size, c.uniform(-100, 100), 1.0, false);
            }
            for (int k = 0; k < 9; k++) fillNumber(x, base + 21 + k, kind.size, c.uniform(-50, 50), 1.0, false);

            int lofA = polar || standing || leaving ? (i == 0 || standing || i == 11 ? 15 : 16) : (equatorial ? 12 : i % LOFS.length);
            int lofB = i % 7 == 0 ? lofA : (lofA + 1 + (i % (LOFS.length - 1))) % LOFS.length;
            int plane = i % 2;
            ints[i * LOF_INTS] = lofA;
            ints[i * LOF_INTS + 1] = lofB;
            ints[i * LOF_INTS + 2] = plane;
        }

        double[] got = new double[n * LOF_RESULTS * kind.size];
        try (Arena a = Arena.ofConfined()) {
            MemorySegment sx = a.allocateFrom(JAVA_DOUBLE, x);
            MemorySegment si = a.allocateFrom(JAVA_INT, ints);
            MemorySegment so = a.allocate(JAVA_DOUBLE, got.length);
            FIELD_LOF.invokeExact(kind.code, (long) n, sx, si, so);
            MemorySegment.copy(so, JAVA_DOUBLE, 0, got, 0, got.length);
        }

        FieldAbsoluteDate<T> date = FieldAbsoluteDate.getJ2000Epoch(kind.field);
        long bad = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(x, i * LOF_GIVEN * kind.size, (i + 1) * LOF_GIVEN * kind.size);
            FieldPVCoordinates<T> origin = readPV(kind, itemX, 0);
            FieldPVCoordinates<T> other = readPV(kind, itemX, 9);
            FieldVector3D<T> vec3 = readVec(kind, itemX, 18);
            FieldMatrix<T> mat3 = readMat(kind, itemX, 21, 3, 3);
            LOFType lofA = LOFS[ints[i * LOF_INTS]];
            LOFType lofB = LOFS[ints[i * LOF_INTS + 1]];
            EncounterLOF enc = PLANES[ints[i * LOF_INTS + 2]].getFrame(other);

            List<T> wantList = new ArrayList<>(LOF_RESULTS);
            putRotOpt(wantList, kind, () -> lofA.rotationFromInertial(kind.field, origin));
            putTransform(wantList, kind, () -> lofA.transformFromInertial(date, origin));
            putTransform(wantList, kind, () -> LOF.transformFromLOFInToLOFOut(lofA, lofB, date, origin));
            putRotOpt(wantList, kind, () -> enc.rotationFromInertial(kind.field, origin));
            putTransform(wantList, kind, () -> enc.transformFromInertial(date, origin));
            putTransform(wantList, kind, () -> LOF.transformFromLOFInToLOFOut(lofA, enc, date, origin));
            FieldMatrix<T> proj = enc.computeProjectionMatrix(kind.field);
            for (int r = 0; r < 2; r++) for (int col = 0; col < 3; col++) wantList.add(proj.getEntry(r, col));
            FieldVector2D<T> pv2 = enc.projectOntoCollisionPlane(vec3);
            wantList.add(pv2.getX()); wantList.add(pv2.getY());
            FieldMatrix<T> pm2 = enc.projectOntoCollisionPlane(mat3);
            for (int r = 0; r < 2; r++) for (int col = 0; col < 2; col++) wantList.add(pm2.getEntry(r, col));

            double[] want = kind.row(wantList);
            int rowOff = i * LOF_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                if (!MathParity.same(want[j], got[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  LOF %s case %d (%s->%s, plane %d) slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, lofA, lofB, ints[i * LOF_INTS + 2], j / kind.size, j % kind.size, want[j], got[rowOff + j]);
                }
            }
        }
        report("field LOF & encounter frames, " + kind.name, (long) n * LOF_RESULTS * kind.size, bad);
    }

    // ---- Section 2: FieldStateCovariance ----
    private <T extends CalculusFieldElement<T>> void compareCovariance(FieldKind<T> kind, int n) throws Throwable {
        double[] x = new double[n * COV_GIVEN * kind.size];
        long[] dates = new long[n * 2];
        int[] ints = new int[n * COV_INTS];
        AbsoluteDate[] absDates = new AbsoluteDate[n];

        for (int i = 0; i < n; i++) {
            AbsoluteDate d = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 7) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            absDates[i] = d;
            long[] dp = dateParts(d);
            dates[i * 2] = dp[0]; dates[i * 2 + 1] = dp[1];

            int base = i * COV_GIVEN;
            int way = i % 3;
            int set = i % 4;
            int angle = (i / 4) % 3;
            boolean circular = i % 9 == 0;
            boolean forced = i % 5 == 0;
            Vector3D p = randomPos(false, false);
            Vector3D v = randomVel(p, circular, false);
            packOrbit(x, base, kind.size, way, set, angle, circular, forced, i % 2 == 0, p, v);

            int srcKind = i % 2; // 0 = inertial, 1 = LOF
            int srcSetOrLof = srcKind == 0 ? (i / 2) % 4 : (i / 2) % LOFS.length;
            int srcAngle = (i / 8) % 3;
            int tgtSet = (i / 3) % 4;
            int tgtAngle = (i / 12) % 3;
            // the variables that it has already
            if (i % 14 == 4) { tgtSet = srcSetOrLof; tgtAngle = srcAngle; }
            int tgtLof = i % 6 == 3 ? srcSetOrLof : (i * 5 + 3) % LOFS.length;
            int plane = i % 2;

            double posS = srcKind == 0 && srcSetOrLof != 0 ? 1e-4 : c.uniform(5.0, 200.0);
            double velS = srcKind == 0 && srcSetOrLof != 0 ? 1e-5 : c.uniform(0.01, 2.0);
            packCov(x, base + 14, kind.size, randomSymCov(posS, velS, i % 11 == 0), posS * 1e-2, false);
            // a zero with a sign, which only a product loses
            if (i % 6 == 3 || i % 14 == 4) for (int entry : new int[] {1, 6}) x[(base + 14 + entry) * kind.size] = -0.0;

            Vector3D p2 = p.add(new Vector3D(c.uniform(-500, 500), c.uniform(-500, 500), c.uniform(-500, 500)));
            Vector3D v2 = v.add(new Vector3D(c.uniform(-5000, 5000), c.uniform(-5000, 5000), c.uniform(-5000, 5000)));
            double[] p2a = p2.toArray(), v2a = v2.toArray();
            for (int k = 0; k < 3; k++) {
                fillNumber(x, base + 50 + k, kind.size, p2a[k], 5.0, false);
                fillNumber(x, base + 53 + k, kind.size, v2a[k], 0.1, false);
                // an unknown acceleration, which the frame of the encounter does not need
                fillNumber(x, base + 56 + k, kind.size, i % 10 == 7 ? Double.NaN : 0.0, 0.0, true);
            }

            ints[i * COV_INTS] = way;
            ints[i * COV_INTS + 1] = set;
            ints[i * COV_INTS + 2] = angle;
            ints[i * COV_INTS + 3] = srcKind;
            ints[i * COV_INTS + 4] = srcSetOrLof;
            ints[i * COV_INTS + 5] = srcAngle;
            ints[i * COV_INTS + 6] = tgtSet;
            ints[i * COV_INTS + 7] = tgtAngle;
            ints[i * COV_INTS + 8] = tgtLof;
            ints[i * COV_INTS + 9] = plane;
        }

        double[] got = new double[n * COV_RESULTS * kind.size];
        try (Arena a = Arena.ofConfined()) {
            MemorySegment sx = a.allocateFrom(JAVA_DOUBLE, x);
            MemorySegment sd = a.allocateFrom(JAVA_LONG, dates);
            MemorySegment si = a.allocateFrom(JAVA_INT, ints);
            MemorySegment so = a.allocate(JAVA_DOUBLE, got.length);
            FIELD_COV.invokeExact(kind.code, (long) n, sx, sd, si, so);
            MemorySegment.copy(so, JAVA_DOUBLE, 0, got, 0, got.length);
        }

        long bad = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(x, i * COV_GIVEN * kind.size, (i + 1) * COV_GIVEN * kind.size);
            int io = i * COV_INTS;
            List<T> wantList = new ArrayList<>(COV_RESULTS);
            FieldOrbit<T> orbit = null;
            try { orbit = buildOrbit(kind, itemX, 0, absDates[i], ints[io], ints[io + 1], ints[io + 2]); } catch (RuntimeException ignored) { }
            if (orbit == null) {
                for (int k = 0; k < COV_RESULTS / 37; k++) { wantList.add(kind.field.getZero()); putNan(wantList, kind, 36); }
            } else {
                FieldOrbit<T> orb = orbit;
                FieldStateCovariance<T> cov = buildCov(kind, itemX, 14, orb.getDate(), ints[io + 3], ints[io + 4], ints[io + 5], orb);
                FieldPVCoordinates<T> otherPv = readPV(kind, itemX, 50);
                OrbitParamsType tgtType = SETS[ints[io + 6]];
                PositionAngleType tgtAngle = ANGLES[ints[io + 7]];
                LOFType tgtLof = LOFS[ints[io + 8]];
                EncounterLOF enc = PLANES[ints[io + 9]].getFrame(otherPv);

                putMatOpt(wantList, kind, 6, 6, () -> cov.changeCovarianceType(orb, tgtType, tgtAngle).getMatrix());
                putMatOpt(wantList, kind, 6, 6, () -> cov.changeCovarianceFrame(orb, tgtLof).getMatrix());
                FieldStateCovariance<T>[] inEncHolder = new FieldStateCovariance[1];
                putMatOpt(wantList, kind, 6, 6, () -> {
                    inEncHolder[0] = cov.changeCovarianceFrame(orb, enc);
                    return inEncHolder[0].getMatrix();
                });
                putMatOpt(wantList, kind, 6, 6, () -> cov.changeCovarianceFrame(orb, GCRF).getMatrix());
                putMatOpt(wantList, kind, 6, 6, () -> {
                    if (inEncHolder[0] == null) throw new IllegalStateException();
                    return inEncHolder[0].changeCovarianceFrame(orb, tgtLof).getMatrix();
                });
                // to the frame in which it is, which changes nothing, to an equal one, which rounds, and to that of the other plane
                EncounterLOF equal = PLANES[ints[io + 9]].getFrame(otherPv), turned = PLANES[1 - ints[io + 9]].getFrame(otherPv);
                for (EncounterLOF to : List.of(enc, equal, turned)) putMatOpt(wantList, kind, 6, 6, () -> {
                    if (inEncHolder[0] == null) throw new IllegalStateException();
                    return inEncHolder[0].changeCovarianceFrame(orb, to).getMatrix();
                });
            }
            double[] want = kind.row(wantList);
            int rowOff = i * COV_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                if (!MathParity.same(want[j], got[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  Cov %s case %d slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, j / kind.size, j % kind.size, want[j], got[rowOff + j]);
                }
            }
        }
        report("FieldStateCovariance, " + kind.name, (long) n * COV_RESULTS * kind.size, bad);
    }

    // ---- Section 3: FieldShortTermEncounter2DDefinition + probabilities ----
    private record EncBatch(double[] x, long[] dates, double[] doubles, int[] ints, AbsoluteDate[] refDates, AbsoluteDate[] othDates) { }

    private EncBatch makeEncounters(int size, int n) {
        double[] x = new double[n * ENC_GIVEN * size];
        long[] dates = new long[n * 4];
        double[] doubles = new double[n * ENC_DOUBLES];
        int[] ints = new int[n * ENC_INTS];
        AbsoluteDate[] refDates = new AbsoluteDate[n], othDates = new AbsoluteDate[n];

        int[] covLofs = {3, 1, 0, 4, 6, 10, 13, 12}; // QSW_INERTIAL, TNW_INERTIAL, TNW, LVLH, LVLH_CCSDS, VNC, NTW, EQW

        for (int i = 0; i < n; i++) {
            AbsoluteDate d1 = new AbsoluteDate(2024, 3, 1 + (i % 25), i % 24, (i * 11) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            double tcaTol = i == 8 ? 1e-3 : 1e-6;
            double dtTca = switch (i) {
                case 7 -> 5e-7;   // inside 1e-6 tolerance
                case 8 -> 5e-4;   // inside 1e-3, outside 1e-6 -> toEncounter() throws (F373)
                case 9 -> 2e-6;   // outside 1e-6 -> constructor throws
                default -> 0.0;
            };
            AbsoluteDate d2 = d1.shiftedBy(dtTca);
            refDates[i] = d1; othDates[i] = d2;
            long[] dp1 = dateParts(d1), dp2 = dateParts(d2);
            dates[i * 4] = dp1[0]; dates[i * 4 + 1] = dp1[1];
            dates[i * 4 + 2] = dp2[0]; dates[i * 4 + 3] = dp2[1];

            int base = i * ENC_GIVEN;
            boolean circular = i % 7 == 0;
            boolean forced = i % 8 == 3;
            boolean zeroMiss = i == 0 || i == 1;
            boolean isotropic = i == 2 || i == 3;
            boolean tinyCov = i == 4;
            boolean hugeRatio = i == 5;
            boolean largeRadius = i == 6;

            Vector3D p1 = randomPos(false, false);
            Vector3D v1 = randomVel(p1, circular, false);
            Vector3D miss = zeroMiss ? Vector3D.ZERO : new Vector3D(c.uniform(-1, 1), c.uniform(-1, 1), c.uniform(-1, 1)).normalize()
                .scalarMultiply(Math.pow(10, c.uniform(0, 3.2)));
            Vector3D p2 = p1.add(miss);
            Vector3D v2 = randomVel(p2, circular, false);
            if (v2.subtract(v1).getNorm() < 500.0) v2 = v2.negate();
            // one velocity, one place, or both: no plane of the collision, but a miss distance
            boolean sameVelocity = i % 30 == 10 || i % 30 == 25, samePlace = i % 30 == 20 || i % 30 == 25;
            if (sameVelocity) v2 = v1;
            if (samePlace) p2 = p1;

            int refWay = i % 3, refSet = i % 4, refAng = (i / 4) % 3;
            int othWay = (i + 1) % 3, othSet = (i + 2) % 4, othAng = (i / 3) % 3;
            if (sameVelocity || samePlace) { refWay = othWay = 2; refSet = othSet = 0; }
            // a derivative (or plain coordinate) that is not a number or infinite, at dates with and without derivatives
            boolean undefined = i % 30 == 12 || i % 30 == 13, infinite = i % 30 == 18 || i % 30 == 19;
            if (undefined || infinite) { othWay = 2; othSet = 0; }
            packOrbit(x, base, size, refWay, refSet, refAng, circular, forced, i % 3 != 0, p1, v1);
            packOrbit(x, base + 50, size, othWay, othSet, othAng, circular, forced && i % 2 == 0, i % 3 != 0, p2, v2);

            if (undefined || infinite) x[(base + 50) * size + size - 1] = infinite ? Double.POSITIVE_INFINITY : Double.NaN;
            if ((undefined || infinite) && i % 3 == 0 && size > 1) x[(base + 63) * size + size - 1] = 1e-4;

            // Covariance representations (including LOF and inertial Cartesian/Keplerian/Circular/Equinoctial)
            int refCovKind = i % 3 == 0 ? 0 : 1;
            int refCovSetOrLof = refCovKind == 0 ? (i / 3) % 4 : covLofs[i % covLofs.length];
            int refCovAng = i % 3;
            int othCovKind = i % 4 == 0 ? 0 : 1;
            int othCovSetOrLof = othCovKind == 0 ? (i / 4) % 4 : covLofs[(i + 3) % covLofs.length];
            int othCovAng = (i + 1) % 3;
            // covariances in the frame of an encounter with the other satellite
            if (i % 10 == 9 || i % 20 == 14) { refCovKind = 2; refCovSetOrLof = i / 10 % 2; }
            if (i % 10 == 4) { othCovKind = 2; othCovSetOrLof = i / 20 % 2; }
            if (isotropic || tinyCov || hugeRatio) {
                refCovKind = 1; refCovSetOrLof = 3; // QSW_INERTIAL
                othCovKind = 1; othCovSetOrLof = 3;
            }

            boolean without = i % 30 == 16; // satellites known without an error
            double[] c1, c2;
            if (without) {
                c1 = new double[36]; c2 = new double[36];
            } else if (tinyCov) {
                c1 = randomSymCov(1e-7, 1e-9, true);
                c2 = randomSymCov(1e-7, 1e-9, true);
            } else if (isotropic) {
                c1 = randomSymCov(50.0, 0.5, true);
                c2 = randomSymCov(50.0, 0.5, true);
            } else if (hugeRatio) {
                c1 = new double[36]; c2 = new double[36];
                c1[0] = 1.0; c1[7] = 1e6; c1[14] = 1e4; c1[21] = 1; c1[28] = 1; c1[35] = 1;
                c2[0] = 1.0; c2[7] = 1e6; c2[14] = 1e4; c2[21] = 1; c2[28] = 1; c2[35] = 1;
            } else {
                double s1 = refCovKind == 0 && refCovSetOrLof != 0 ? 1e-4 : Math.pow(10, c.uniform(0.5, 2.8));
                double s2 = othCovKind == 0 && othCovSetOrLof != 0 ? 1e-4 : Math.pow(10, c.uniform(0.5, 2.8));
                c1 = randomSymCov(s1, s1 * 1e-3, false);
                c2 = randomSymCov(s2, s2 * 1e-3, false);
            }
            packCov(x, base + 14, size, c1, tinyCov ? 1e-16 : 0.1, isotropic && i == 2 || without);
            packCov(x, base + 64, size, c2, tinyCov ? 1e-16 : 0.1, isotropic && i == 2 || without);

            double r1 = largeRadius ? 40.0 : Math.pow(10, c.uniform(-0.5, 1.5));
            double r2 = largeRadius ? 35.0 : Math.pow(10, c.uniform(-0.5, 1.5));
            fillNumber(x, base + 100, size, r1, 0.1, false);
            fillNumber(x, base + 101, size, r2, 0.1, false);

            int plane = i % 2;
            double zeroTol = switch (i % 5) {
                case 0 -> 1e-15;
                case 1 -> 0.0;
                case 2 -> 1e2;
                case 3 -> 1e9; // forces |cross| <= zeroTol branch!
                default -> 1e-15;
            };
            double laasAcc = i % 4 == 0 ? 1e-12 : 1e-30;
            int laasTerms = i % 4 == 0 ? 500 : 37_000;
            int intKind = i % 4;
            int minIt = (intKind == 1 && i == 13) ? 1 : 3;
            int maxIt = intKind == 3 ? 32 : 64;
            double relAcc = intKind == 2 ? 1e-4 : 1e-6;
            double absAcc = 1e-15;
            int maxEval = i % 11 == 0 ? 100 : 50_000;

            int doff = i * ENC_DOUBLES;
            doubles[doff] = tcaTol; doubles[doff + 1] = zeroTol; doubles[doff + 2] = laasAcc;
            doubles[doff + 3] = relAcc; doubles[doff + 4] = absAcc;

            int io = i * ENC_INTS;
            ints[io] = refWay; ints[io + 1] = refSet; ints[io + 2] = refAng;
            ints[io + 3] = refCovKind; ints[io + 4] = refCovSetOrLof; ints[io + 5] = refCovAng;
            ints[io + 6] = othWay; ints[io + 7] = othSet; ints[io + 8] = othAng;
            ints[io + 9] = othCovKind; ints[io + 10] = othCovSetOrLof; ints[io + 11] = othCovAng;
            ints[io + 12] = plane; ints[io + 13] = laasTerms; ints[io + 14] = intKind;
            ints[io + 15] = minIt; ints[io + 16] = maxIt; ints[io + 17] = maxEval;
        }
        return new EncBatch(x, dates, doubles, ints, refDates, othDates);
    }

    private <T extends CalculusFieldElement<T>> void compareEncounters(FieldKind<T> kind, int n) throws Throwable {
        EncBatch b = makeEncounters(kind.size, n);
        double[] got = new double[n * ENC_RESULTS * kind.size];
        double[] gotPlain = new double[n * 14];
        try (Arena a = Arena.ofConfined()) {
            MemorySegment sx = a.allocateFrom(JAVA_DOUBLE, b.x);
            MemorySegment sd = a.allocateFrom(JAVA_LONG, b.dates);
            MemorySegment sdb = a.allocateFrom(JAVA_DOUBLE, b.doubles);
            MemorySegment si = a.allocateFrom(JAVA_INT, b.ints);
            MemorySegment so = a.allocate(JAVA_DOUBLE, got.length);
            MemorySegment sp = a.allocate(JAVA_DOUBLE, gotPlain.length);
            FIELD_ENC.invokeExact(kind.code, (long) n, sx, sd, sdb, si, so);
            FIELD_ENC_PLAIN.invokeExact(kind.code, (long) n, sx, sd, sdb, si, sp);
            MemorySegment.copy(so, JAVA_DOUBLE, 0, got, 0, got.length);
            MemorySegment.copy(sp, JAVA_DOUBLE, 0, gotPlain, 0, gotPlain.length);
        }

        long bad = 0, badPlain = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(b.x, i * ENC_GIVEN * kind.size, (i + 1) * ENC_GIVEN * kind.size);
            int doff = i * ENC_DOUBLES, io = i * ENC_INTS;
            double tcaTol = b.doubles[doff], zeroTol = b.doubles[doff + 1], laasAcc = b.doubles[doff + 2];
            double relAcc = b.doubles[doff + 3], absAcc = b.doubles[doff + 4];
            int planeCode = b.ints[io + 12], laasTerms = b.ints[io + 13], intKind = b.ints[io + 14];
            int minIt = b.ints[io + 15], maxIt = b.ints[io + 16], maxEval = b.ints[io + 17];

            List<T> wantList = new ArrayList<>(ENC_RESULTS);
            FieldShortTermEncounter2DDefinition<T> def = null;
            try {
                FieldOrbit<T> refO = buildOrbit(kind, itemX, 0, b.refDates[i], b.ints[io], b.ints[io + 1], b.ints[io + 2]);
                FieldOrbit<T> othO = buildOrbit(kind, itemX, 50, b.othDates[i], b.ints[io + 6], b.ints[io + 7], b.ints[io + 8]);
                FieldStateCovariance<T> refC = buildCov(kind, itemX, 14, refO.getDate(), b.ints[io + 3], b.ints[io + 4], b.ints[io + 5], othO);
                FieldStateCovariance<T> othC = buildCov(kind, itemX, 64, othO.getDate(), b.ints[io + 9], b.ints[io + 10], b.ints[io + 11], refO);
                T r1 = kind.read(itemX, 100 * kind.size), r2 = kind.read(itemX, 101 * kind.size);
                def = new FieldShortTermEncounter2DDefinition<>(refO, refC, r1, othO, othC, r2, PLANES[planeCode], tcaTol);
            } catch (RuntimeException ignored) { }

            if (def == null) {
                wantList.add(kind.field.getZero());
                putNan(wantList, kind, ENC_RESULTS - 1);
            } else {
                FieldShortTermEncounter2DDefinition<T> d = def;
                wantList.add(kind.field.getOne());
                wantList.add(d.getTca().durationFrom(b.refDates[i]));
                try {
                    FieldPVCoordinates<T> rel = d.computeOtherRelativeToReferencePVInReferenceInertial();
                    wantList.add(kind.field.getOne());
                    putVec(wantList, rel.getPosition()); putVec(wantList, rel.getVelocity());
                } catch (RuntimeException e) { wantList.add(kind.field.getZero()); putNan(wantList, kind, 6); }
                putMatOpt(wantList, kind, 2, 3, d::computeReferenceInertialToCollisionPlaneProjectionMatrix);
                putMatOpt(wantList, kind, 6, 6, () -> d.computeCombinedCovarianceInReferenceTNW().getMatrix());
                putMatOpt(wantList, kind, 6, 6, () -> d.computeCombinedCovarianceInEncounterFrame().getMatrix());
                putMatOpt(wantList, kind, 2, 2, d::computeProjectedCombinedPositionalCovarianceMatrix);
                putMatOpt(wantList, kind, 2, 2, d::computeProjectedAndDiagonalizedCombinedPositionalCovarianceMatrix);
                try {
                    FieldVector2D<T> p = d.computeOtherPositionInCollisionPlane();
                    wantList.add(kind.field.getOne()); wantList.add(p.getX()); wantList.add(p.getY());
                } catch (RuntimeException e) { wantList.add(kind.field.getZero()); putNan(wantList, kind, 2); }
                try {
                    FieldVector2D<T> p = d.computeOtherPositionInRotatedCollisionPlane(zeroTol);
                    wantList.add(kind.field.getOne()); wantList.add(p.getX()); wantList.add(p.getY());
                } catch (RuntimeException e) { wantList.add(kind.field.getZero()); putNan(wantList, kind, 2); }
                putOneOpt(wantList, kind, d::computeMissDistance);
                putOneOpt(wantList, kind, () -> d.computeSquaredMahalanobisDistance(zeroTol));
                putOneOpt(wantList, kind, () -> d.computeMahalanobisDistance(zeroTol));
                putOneOpt(wantList, kind, d::computeCoppolaEncounterDuration);
                for (ShortTermEncounter2DPOCMethod m : OREKIT_METHODS) {
                    putProbOpt(wantList, kind, () -> m.compute(d, zeroTol));
                }
                putProbOpt(wantList, kind, () -> new Laas2015(laasAcc, laasTerms).compute(d, zeroTol));
                putProbOpt(wantList, kind, () -> new Patera2005().compute(d, makeIntegrator(kind, intKind, relAcc, absAcc, minIt, maxIt), maxEval, zeroTol));
            }

            double[] want = kind.row(wantList);
            int rowOff = i * ENC_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                if (!MathParity.same(want[j], got[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  Encounter %s case %d (plane %d) slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, planeCode, j / kind.size, j % kind.size, want[j], got[rowOff + j]);
                }
            }

            // Also compare toEncounter() (plain ShortTermEncounter2DDefinition)
            double[] wantPlain = new double[14];
            Arrays.fill(wantPlain, Double.NaN);
            wantPlain[0] = 0.0;
            if (def != null) {
                try {
                    ShortTermEncounter2DDefinition pe = def.toEncounter();
                    wantPlain[0] = 1.0;
                    try {
                        Vector2D pos = pe.computeOtherPositionInRotatedCollisionPlane(zeroTol);
                        RealMatrix diag = pe.computeProjectedAndDiagonalizedCombinedPositionalCovarianceMatrix();
                        wantPlain[1] = pos.getX(); wantPlain[2] = pos.getY();
                        wantPlain[3] = FastMath.sqrt(diag.getEntry(0, 0)); wantPlain[4] = FastMath.sqrt(diag.getEntry(1, 1));
                    } catch (RuntimeException ignored) { }
                    wantPlain[5] = pe.computeMissDistance();
                    try { wantPlain[6] = pe.computeSquaredMahalanobisDistance(zeroTol); } catch (RuntimeException ignored) { }
                    try { wantPlain[7] = pe.computeCoppolaEncounterDuration(); } catch (RuntimeException ignored) { }
                    try {
                        double[][] projection = pe.computeReferenceInertialToCollisionPlaneProjectionMatrix().getData();
                        for (int j = 0; j < 6; j++) wantPlain[8 + j] = projection[j / 3][j % 3];
                    } catch (RuntimeException ignored) { }
                } catch (RuntimeException ignored) { }
            }
            for (int j = 0; j < 14; j++) {
                if (!MathParity.same(wantPlain[j], gotPlain[i * 14 + j])) {
                    if (badPlain++ < 5) System.out.printf("  toEncounter %s case %d slot %d: Orekit %s, Rust %s%n",
                        kind.name, i, j, wantPlain[j], gotPlain[i * 14 + j]);
                }
            }
        }
        report("FieldShortTermEncounter2D + methods, " + kind.name, (long) n * ENC_RESULTS * kind.size, bad);
        report("FieldShortTermEncounter2D.toEncounter, " + kind.name, (long) n * 14, badPlain);
    }

    // ---- Section 4: Field CDM probabilities ----
    private static final class CdmHelper extends AbstractShortTermEncounter2DPOCMethod {
        CdmHelper() { super("helper"); }
        @Override public org.orekit.ssa.metrics.ProbabilityOfCollision compute(double x, double y, double sx, double sy, double r) { throw new UnsupportedOperationException(); }
        @Override public <T extends CalculusFieldElement<T>> FieldProbabilityOfCollision<T> compute(T x, T y, T sx, T sy, T r) { throw new UnsupportedOperationException(); }
        @Override public ShortTermEncounter2DPOCMethodType getType() { return null; }

        <T extends CalculusFieldElement<T>> FieldShortTermEncounter2DDefinition<T> definition(
            FieldKind<T> kind, Cdm cdm, T r1, T r2, EncounterLOFType plane) {
            var rel = cdm.getRelativeMetadata();
            var ctx = cdm.getDataContext();
            Orbit o1 = getObjectOrbitFromCdm(rel, cdm.getDataObject1(), cdm.getMetadataObject1(), ctx);
            Orbit o2 = getObjectOrbitFromCdm(rel, cdm.getDataObject2(), cdm.getMetadataObject2(), ctx);
            FieldOrbit<T> fo1 = o1.getType().convertToFieldOrbit(kind.field, o1);
            FieldOrbit<T> fo2 = o2.getType().convertToFieldOrbit(kind.field, o2);
            FieldStateCovariance<T> fc1 = Fieldifier.fieldify(kind.field, getObjectStateCovarianceFromCdm(rel, cdm.getDataObject1()));
            FieldStateCovariance<T> fc2 = Fieldifier.fieldify(kind.field, getObjectStateCovarianceFromCdm(rel, cdm.getDataObject2()));
            return new FieldShortTermEncounter2DDefinition<>(fo1, fc1, r1, fo2, fc2, r2, plane, DEFAULT_TCA_DIFFERENCE_TOLERANCE);
        }
    }

    private List<CcsdsParity.Input> buildCdmInputs(int extraRandom) throws Throwable {
        List<CcsdsParity.Input> files = new ArrayList<>(CcsdsParity.files().stream().filter(f -> f.kind() == RustCcsds.Kind.CDM).toList());
        String[] frames = {"GCRF", "EME2000", "ITRF", "ITRF-97", "ITRF2000", "ITRF2008", "ITRF2014", "WGS84", "GTOD", "GRC", "TOD", "TEME", "J2000", "ICRF", "MCI"};
        SplittableRandom r = new SplittableRandom(19);
        for (int i = 0; i < extraRandom; i++) {
            AbsoluteDate date = new AbsoluteDate(2005 + r.nextInt(16), 1 + r.nextInt(12), 1 + r.nextInt(28), r.nextInt(24), r.nextInt(60), 59.999 * r.nextDouble(), TimeScalesFactory.getUTC());
            String frame = frames[r.nextInt(frames.length)], other = i % 5 == 0 ? frames[r.nextInt(frames.length)] : frame;
            PVCoordinates a = PropagationParity.orbit(r, date, MU).getPVCoordinates();
            PVCoordinates b = new PVCoordinates(a.getPosition().add(CollisionParity.vector(r, Math.pow(10, 3.5 * r.nextDouble()))),
                a.getVelocity().add(CollisionParity.vector(r, 5000)));
            StringBuilder text = new StringBuilder("CCSDS_CDM_VERS = 1.0\nCREATION_DATE = 2010-03-12T22:31:12.000\nORIGINATOR = A\nMESSAGE_ID = 1\nTCA = "
                + date.toString(TimeScalesFactory.getUTC()).replace("Z", "").replace("+00:00", "") + "\nMISS_DISTANCE = 1 [m]\n");
            for (int k = 0; k < 2; k++) {
                PVCoordinates pv = k == 0 ? a : b;
                text.append("OBJECT = OBJECT").append(k + 1).append("\nOBJECT_DESIGNATOR = 1\nCATALOG_NAME = S\nOBJECT_NAME = S\nINTERNATIONAL_DESIGNATOR = 1997-030E\nEPHEMERIS_NAME = E\nCOVARIANCE_METHOD = CALCULATED\nMANEUVERABLE = YES\n");
                if (r.nextInt(4) == 0) text.append("ORBIT_CENTER = ").append(List.of("NOWHERE", "EARTH", "MOON").get(r.nextInt(3))).append("\n");
                text.append("REF_FRAME = ").append(k == 0 ? frame : other).append("\n");
                double[] p = pv.getPosition().scalarMultiply(1e-3).toArray(), v = pv.getVelocity().scalarMultiply(1e-3).toArray();
                for (int j = 0; j < 3; j++) text.append("XYZ".charAt(j)).append(" = ").append(p[j]).append(" [km]\n");
                for (int j = 0; j < 3; j++) text.append("XYZ".charAt(j)).append("_DOT = ").append(v[j]).append(" [km/s]\n");
                double s = Math.pow(10, 3.5 * r.nextDouble() - 0.3);
                RealMatrix cov = CollisionParity.matrix(r, new double[] {s, s * r.nextDouble(), s, s / 1000, s / 1000, s / 1000});
                String[] names = {"R", "T", "N", "RDOT", "TDOT", "NDOT"};
                for (int j = 0; j < 6; j++) for (int l = 0; l <= j; l++)
                    text.append("C").append(names[j]).append("_").append(names[l]).append(" = ").append(cov.getEntry(j, l))
                        .append(j < 3 ? " [m**2]" : l < 3 ? " [m**2/s]" : " [m**2/s**2]").append("\n");
            }
            files.add(new CcsdsParity.Input(RustCcsds.Kind.CDM, "random " + i, text.toString().getBytes()));
        }
        return files;
    }

    private <T extends CalculusFieldElement<T>> void compareCdms(
        FieldKind<T> kind, RustContext ctx, List<CcsdsParity.Input> files, int givenCount, EarthFramesParity.Exact exact) throws Throwable {
        CdmHelper helper = new CdmHelper();
        long bad = 0, compared = 0;
        for (int i = 0; i < files.size(); i++) {
            CcsdsParity.Input f = files.get(i);
            Cdm m;
            RustCcsds msg;
            try {
                m = (Cdm) CcsdsParity.java(f);
                msg = CcsdsParity.rust(f);
            } catch (OrekitException | OrekitIllegalArgumentException | java.io.IOException e) {
                if (i >= givenCount) throw e;
                continue;
            }
            int planeCode = i % 2;
            double zeroTol = i % 3 == 0 ? 1e-15 : (i % 3 == 1 ? 0.0 : 1e2);
            int intKind = i % 4, minIt = 3, maxIt = intKind == 3 ? 32 : 64, maxEval = 50_000;
            double relAcc = intKind == 2 ? 1e-4 : 1e-6, absAcc = 1e-15;
            double[] radiiBuf = new double[2 * kind.size];
            fillNumber(radiiBuf, 0, kind.size, Math.pow(10, c.uniform(-0.3, 1.5)), 0.1, false);
            fillNumber(radiiBuf, 1, kind.size, Math.pow(10, c.uniform(-0.3, 1.5)), 0.1, false);
            T r1 = kind.read(radiiBuf, 0), r2 = kind.read(radiiBuf, kind.size);
            T rSum = r1.add(r2);

            try (msg) {
                double[] got = new double[CDM_RESULTS * kind.size];
                int rc;
                try (Arena a = Arena.ofConfined()) {
                    MemorySegment sr = a.allocateFrom(JAVA_DOUBLE, radiiBuf);
                    // a message that names no center means the Earth; the other number is for a center without a body
                    MemorySegment sm = a.allocateFrom(JAVA_DOUBLE, List.of(m.getMetadataObject1(), m.getMetadataObject2()).stream()
                        .mapToDouble(md -> md.getOrbitCenter().flatMap(center -> center.getBody()).map(body -> body.getGM()).orElse(-1.0)).toArray());
                    MemorySegment so = a.allocate(JAVA_DOUBLE, got.length);
                    rc = (int) FIELD_CDM.invokeExact(ctx.handle, msg.handle, kind.code, planeCode, zeroTol,
                        intKind, minIt, maxIt, relAcc, absAcc, maxEval, sm, sr, so);
                    MemorySegment.copy(so, JAVA_DOUBLE, 0, got, 0, got.length);
                }

                RustErrors.Error told = rc == 0 ? null : RustErrors.last(ctx, f.name());
                Frame[] inertial = new Frame[2];
                FieldShortTermEncounter2DDefinition<T> def;
                try {
                    int k = 0;
                    for (CdmMetadata md : List.of(m.getMetadataObject1(), m.getMetadataObject2())) {
                        Frame old = md.getRefFrame().asFrame().orElseThrow();
                        inertial[k++] = old.isPseudoInertial() ? old : GCRF;
                        if (!old.isPseudoInertial()) {
                            md.setRefFrame(new FrameFacade(new Frame(GCRF, exact.transform(GCRF, old, m.getRelativeMetadata().getTca()), "exact"), null, null, null, "exact"));
                        }
                    }
                    def = helper.definition(kind, m, r1, r2, PLANES[planeCode]);
                } catch (RuntimeException x) {
                    if (rc == 0) { if (bad++ < 5) System.out.println("  CDM " + kind.name + " " + f.name() + ": only Orekit refuses it: " + x); }
                    String difference = RustErrors.difference(RustErrors.why(x), told);
                    if (difference != null && bad++ < 5) System.out.println("  CDM " + kind.name + " " + f.name() + ": " + difference);
                    continue;
                }
                if (inertial[0] != inertial[1]) {
                    if (rc == 0) { if (bad++ < 5) System.out.println("  CDM " + kind.name + " " + f.name() + ": mixed inertial accepted by Rust"); }
                    continue;
                }
                if (rc != 0) {
                    if (bad++ < 5) System.out.println("  CDM " + kind.name + " " + f.name() + ": only Rust refuses it");
                    continue;
                }

                List<T> wantList = new ArrayList<>(CDM_RESULTS);
                wantList.add(kind.field.getOne());
                wantList.add(def.getReferenceAtTCA().getMu()); wantList.add(def.getOtherAtTCA().getMu());
                try {
                    FieldVector2D<T> pos = def.computeOtherPositionInRotatedCollisionPlane(zeroTol);
                    FieldMatrix<T> diag = def.computeProjectedAndDiagonalizedCombinedPositionalCovarianceMatrix();
                    wantList.add(kind.field.getOne());
                    wantList.add(pos.getX()); wantList.add(pos.getY());
                    wantList.add(diag.getEntry(0, 0).sqrt()); wantList.add(diag.getEntry(1, 1).sqrt());
                } catch (RuntimeException e) { wantList.add(kind.field.getZero()); putNan(wantList, kind, 4); }
                putOneOpt(wantList, kind, def::computeMissDistance);
                putOneOpt(wantList, kind, () -> def.computeSquaredMahalanobisDistance(zeroTol));
                putOneOpt(wantList, kind, def::computeCoppolaEncounterDuration);

                // For Default plane, call Orekit's direct compute(Cdm, T, double) and Patera compute(Cdm, T, T, integrator, ...)
                if (planeCode == 0) {
                    for (ShortTermEncounter2DPOCMethod meth : OREKIT_METHODS) {
                        putProbOpt(wantList, kind, () -> meth.compute(m, rSum, zeroTol));
                    }
                    putProbOpt(wantList, kind, () -> new Patera2005().compute(m, r1, r2,
                        makeIntegrator(kind, intKind, relAcc, absAcc, minIt, maxIt), maxEval, zeroTol));
                } else {
                    for (ShortTermEncounter2DPOCMethod meth : OREKIT_METHODS) {
                        putProbOpt(wantList, kind, () -> meth.compute(def, zeroTol));
                    }
                    putProbOpt(wantList, kind, () -> new Patera2005().compute(def,
                        makeIntegrator(kind, intKind, relAcc, absAcc, minIt, maxIt), maxEval, zeroTol));
                }

                compared++;
                double[] want = kind.row(wantList);
                for (int j = 0; j < want.length; j++) {
                    if (!MathParity.same(want[j], got[j])) {
                        if (bad++ < 5) System.out.printf("  CDM %s %s slot %d.%d: Orekit %s, Rust %s%n",
                            kind.name, f.name(), j / kind.size, j % kind.size, want[j], got[j]);
                    }
                }
            }
        }
        report("field CDM probabilities, " + kind.name, compared * CDM_RESULTS * kind.size, bad);
    }

    // ---- Section 5: Timing vs Orekit ----
    private <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind, RustContext ctx, CcsdsParity.Input cdmInput) throws Throwable {
        int n = 40;
        EncBatch b = makeEncounters(kind.size, n);
        // Make sure all benchmark encounters are well-formed (no refusal, default plane, QSW_INERTIAL, well-conditioned)
        for (int i = 0; i < n; i++) {
            b.dates[i * 4 + 2] = b.dates[i * 4];
            b.dates[i * 4 + 3] = b.dates[i * 4 + 1];
            b.othDates[i] = b.refDates[i];
            b.ints[i * ENC_INTS + 12] = 0;
            b.doubles[i * ENC_DOUBLES] = 1e-6;
            b.doubles[i * ENC_DOUBLES + 1] = 1e-15;
        }
        List<FieldOrbit<T>> refOrbits = new ArrayList<>(n), othOrbits = new ArrayList<>(n);
        List<FieldStateCovariance<T>> refCovs = new ArrayList<>(n), othCovs = new ArrayList<>(n);
        List<T> r1s = new ArrayList<>(n), r2s = new ArrayList<>(n);
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(b.x, i * ENC_GIVEN * kind.size, (i + 1) * ENC_GIVEN * kind.size);
            int io = i * ENC_INTS;
            FieldOrbit<T> rO = buildOrbit(kind, itemX, 0, b.refDates[i], b.ints[io], b.ints[io + 1], b.ints[io + 2]);
            FieldOrbit<T> oO = buildOrbit(kind, itemX, 50, b.othDates[i], b.ints[io + 6], b.ints[io + 7], b.ints[io + 8]);
            refOrbits.add(rO); othOrbits.add(oO);
            refCovs.add(buildCov(kind, itemX, 14, rO.getDate(), b.ints[io + 3], b.ints[io + 4], b.ints[io + 5], oO));
            othCovs.add(buildCov(kind, itemX, 64, oO.getDate(), b.ints[io + 9], b.ints[io + 10], b.ints[io + 11], rO));
            r1s.add(kind.read(itemX, 100 * kind.size)); r2s.add(kind.read(itemX, 101 * kind.size));
        }

        double[] out = new double[n * 4 * kind.size];
        try (Arena a = Arena.ofConfined()) {
            MemorySegment sx = a.allocateFrom(JAVA_DOUBLE, b.x);
            MemorySegment sd = a.allocateFrom(JAVA_LONG, b.dates);
            MemorySegment sdb = a.allocateFrom(JAVA_DOUBLE, b.doubles);
            MemorySegment si = a.allocateFrom(JAVA_INT, b.ints);
            MemorySegment so = a.allocate(JAVA_DOUBLE, out.length);
            for (int m : new int[] {0, 1, 3, 5}) { // Chan1997, Alfriend1999, Laas2015, Patera2005
                ShortTermEncounter2DPOCMethod om = OREKIT_METHODS[m];
                int reps = m <= 1 ? 8 : 3;
                double sink = 0;
                for (int w = 0; w < 2; w++) {
                    for (int i = 0; i < n; i++) {
                        try {
                            var def = new FieldShortTermEncounter2DDefinition<>(refOrbits.get(i), refCovs.get(i), r1s.get(i), othOrbits.get(i), othCovs.get(i), r2s.get(i), EncounterLOFType.DEFAULT, 1e-6);
                            sink += om.compute(def, 1e-15).getValue().getReal();
                        } catch (RuntimeException ignored) { }
                    }
                    int rc = (int) FIELD_ENC_METHOD.invokeExact(kind.code, m, (long) n, sx, sd, sdb, si, so);
                    if (rc != 0) throw new IllegalStateException();
                }
                long t0 = System.nanoTime();
                for (int rep = 0; rep < reps; rep++) {
                    for (int i = 0; i < n; i++) {
                        try {
                            var def = new FieldShortTermEncounter2DDefinition<>(refOrbits.get(i), refCovs.get(i), r1s.get(i), othOrbits.get(i), othCovs.get(i), r2s.get(i), EncounterLOFType.DEFAULT, 1e-6);
                            sink += om.compute(def, 1e-15).getValue().getReal();
                        } catch (RuntimeException ignored) { }
                    }
                }
                long javaNs = System.nanoTime() - t0;
                t0 = System.nanoTime();
                for (int rep = 0; rep < reps; rep++) {
                    int rc = (int) FIELD_ENC_METHOD.invokeExact(kind.code, m, (long) n, sx, sd, sdb, si, so);
                    if (rc != 0) throw new IllegalStateException();
                }
                long rustNs = System.nanoTime() - t0;
                if (sink == Double.NEGATIVE_INFINITY) System.out.println(sink);
                System.out.printf("SPEED encounter %-11s (%s): Orekit %.0f ns, Rust %.0f ns (%.1fx)%n",
                    METHOD_NAMES[m], kind.name, (double) javaNs / (n * reps), (double) rustNs / (n * reps), (double) javaNs / rustNs);
            }
        }

        // CDM timing on one CDM with Chan1997
        Cdm cdm = (Cdm) CcsdsParity.java(cdmInput);
        try (RustCcsds msg = CcsdsParity.rust(cdmInput); Arena a = Arena.ofConfined()) {
            double[] rBuf = new double[kind.size];
            fillNumber(rBuf, 0, kind.size, 15.0, 0.1, false);
            T rVal = kind.read(rBuf, 0);
            MemorySegment sr = a.allocateFrom(JAVA_DOUBLE, rBuf);
            MemorySegment so = a.allocate(JAVA_DOUBLE, 4 * kind.size);
            Chan1997 chan = new Chan1997();
            int reps = 60;
            double sink = 0;
            for (int w = 0; w < 10; w++) {
                sink += chan.compute(cdm, rVal, 1e-15).getValue().getReal();
                int rc = (int) FIELD_CDM_METHOD.invokeExact(ctx.handle, msg.handle, kind.code, 0, sr, so);
                if (rc != 0) throw new IllegalStateException();
            }
            long t0 = System.nanoTime();
            for (int rep = 0; rep < reps; rep++) sink += chan.compute(cdm, rVal, 1e-15).getValue().getReal();
            long javaNs = System.nanoTime() - t0;
            t0 = System.nanoTime();
            for (int rep = 0; rep < reps; rep++) {
                int rc = (int) FIELD_CDM_METHOD.invokeExact(ctx.handle, msg.handle, kind.code, 0, sr, so);
                if (rc != 0) throw new IllegalStateException();
            }
            long rustNs = System.nanoTime() - t0;
            if (sink == Double.NEGATIVE_INFINITY) System.out.println(sink);
            System.out.printf("SPEED CDM Chan1997          (%s): Orekit %.0f ns, Rust %.0f ns (%.1fx)%n",
                kind.name, (double) javaNs / reps, (double) rustNs / reps, (double) javaNs / rustNs);
        }
    }

    public static void main(String[] args) throws Throwable {
        int nLof = args.length > 0 ? Integer.parseInt(args[0]) : 80;
        int nCov = args.length > 0 ? Math.max(20, Integer.parseInt(args[0]) / 2) : 60;
        int nEnc = args.length > 0 ? Math.max(20, Integer.parseInt(args[0]) / 2) : 60;
        int nCdm = args.length > 0 ? Math.max(8, Integer.parseInt(args[0]) / 4) : 25;
        Setup.orekitData();
        FieldEncounterParity p = new FieldEncounterParity();
        List<CcsdsParity.Input> cdmFiles = p.buildCdmInputs(nCdm);
        int givenCdms = cdmFiles.size() - nCdm;
        EarthFramesParity.Exact exact = new EarthFramesParity.Exact(
            IERSConventions.IERS_2010, false, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));

        try (RustContext ctx = RustEarthFrames.context(Path.of(System.getProperty("orekit.data")), IERSConventions.IERS_2010, false)) {
            CcsdsParity.ctx = ctx;
            for (FieldKind<?> kind : kinds()) {
                p.compareLof(kind, nLof);
                p.compareCovariance(kind, nCov);
                p.compareEncounters(kind, nEnc);
                p.compareCdms(kind, ctx, cdmFiles, givenCdms, exact);
            }
            if (args.length == 0) {
                // Pick a valid CDM for timing
                CcsdsParity.Input benchCdm = null;
                Chan1997 checkChan = new Chan1997();
                try (Arena probeArena = Arena.ofConfined()) {
                    MemorySegment sr = probeArena.allocateFrom(JAVA_DOUBLE, 15.0);
                    MemorySegment so = probeArena.allocate(JAVA_DOUBLE, 4);
                    for (int i = givenCdms; i < cdmFiles.size(); i++) {
                        try (RustCcsds rMsg = CcsdsParity.rust(cdmFiles.get(i))) {
                            Cdm probe = (Cdm) CcsdsParity.java(cdmFiles.get(i));
                            checkChan.compute(probe, 15.0);
                            if ((int) FIELD_CDM_METHOD.invokeExact(ctx.handle, rMsg.handle, 0, 0, sr, so) == 0) {
                                benchCdm = cdmFiles.get(i);
                                break;
                            }
                        } catch (RuntimeException ignored) { }
                    }
                }
                if (benchCdm == null) throw new IllegalStateException("no valid CDM for timing");
                for (FieldKind<?> kind : kinds()) {
                    if (kind.code == 0 || kind.code == 3 || kind.code == 5 || kind.code == 6) {
                        p.speed(kind, ctx, benchCdm);
                    }
                }
            }
        }
        p.c.finish();
    }
}
