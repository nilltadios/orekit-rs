package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.FieldMatrix;
import org.hipparchus.util.FastMath;
import org.hipparchus.util.MathArrays;
import org.orekit.control.heuristics.lambert.FieldLambertBoundaryVelocities;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.propagation.relative.FieldAbstractRelativeProvider;
import org.orekit.propagation.relative.clohessywiltshire.*;
import org.orekit.propagation.relative.yamanakaankersen.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares field relative motion (Clohessy-Wiltshire and Yamanaka-Ankersen equations, matrices,
 * providers, and rendezvous solvers) with Orekit bit for bit across all {@link FieldKind}s,
 * then times providers and rendezvous against Orekit.
 */
public final class FieldRelativeMotionParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_relative_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle CW_MAT = Native.bind("orekit_rs_field_cw_matrices",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle YA_MAT = Native.bind("orekit_rs_field_ya_matrices",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PROVIDER = Native.bind("orekit_rs_field_relative_provider",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle RENDEZVOUS = Native.bind("orekit_rs_field_relative_rendezvous",
        FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle BENCH_PROV = Native.bind("orekit_rs_field_relative_bench_provider",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private static final int CW_MAT_GIVEN = count(0), CW_MAT_RESULTS = count(1);
    private static final int YA_MAT_GIVEN = count(2), YA_MAT_RESULTS = count(3);
    private static final int PROV_GIVEN = count(4), PROV_RESULTS = count(5), PROV_INTS = count(6);
    private static final int RDV_GIVEN = count(7), RDV_RESULTS = count(8), RDV_INTS = count(9);

    private static final LOFType[] LOFS = LOFType.values();
    private static final OrbitParamsType[] SETS = {OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL};
    private static final PositionAngleType[] ANGLES = {PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE};
    private static final double MU = Constants.EIGEN5C_EARTH_MU;
    private static final Frame GCRF = FramesFactory.getGCRF();
    private static final String KIND = System.getProperty("kind", "");

    private final EnvironmentCheck c = new EnvironmentCheck(97);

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

    private void fillNumber(double[] buf, int idx, int size, double val, double dScale, boolean zeroDerivs) {
        buf[idx * size] = val;
        if (!zeroDerivs) {
            for (int d = 1; d < size; d++) {
                buf[idx * size + d] = c.random.nextInt(5) == 0 ? 0.0 : c.uniform(-dScale, dScale);
            }
        }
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

    private void packOrbit(double[] row, int offset, int size, int way, int set, int angle,
                           double a, double e, double inc, double pa, double raan, double nu,
                           boolean forced, boolean zeroDateDeriv) {
        AbsoluteDate refDate = AbsoluteDate.J2000_EPOCH;
        KeplerianOrbit kep = new KeplerianOrbit(a, e, inc, pa, raan, nu, PositionAngleType.TRUE, GCRF, refDate, MU);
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
        fillNumber(row, offset + 13, size, 0.0, 1e-2, zeroDateDeriv);
    }

    private void packStamped(double[] row, int offset, int size, Vector3D p, Vector3D v, Vector3D a, boolean zeroDateDeriv) {
        fillNumber(row, offset, size, 0.0, 1e-2, zeroDateDeriv);
        double[] pa = p.toArray(), va = v.toArray(), aa = a.toArray();
        for (int k = 0; k < 3; k++) {
            fillNumber(row, offset + 1 + k, size, pa[k], 1.0, false);
            fillNumber(row, offset + 4 + k, size, va[k], 1e-2, false);
            fillNumber(row, offset + 7 + k, size, aa[k], 1e-4, a.getNorm2Sq() == 0.0);
        }
    }

    private static <T extends CalculusFieldElement<T>> void putMat(List<T> out, FieldMatrix<T> m, int rows, int cols) {
        for (int r = 0; r < rows; r++) for (int col = 0; col < cols; col++) out.add(m.getEntry(r, col));
    }

    private static <T extends CalculusFieldElement<T>> void putVec(List<T> out, FieldVector3D<T> v) {
        out.add(v.getX()); out.add(v.getY()); out.add(v.getZ());
    }

    private static <T extends CalculusFieldElement<T>> void putNan(List<T> out, FieldKind<T> kind, int n) {
        T nan = kind.field.getZero().newInstance(Double.NaN);
        for (int i = 0; i < n; i++) out.add(nan);
    }

    // ---- Section 1: FieldClohessyWiltshireEquations + Matrices ----
    private <T extends CalculusFieldElement<T>> void compareCwMatrices(FieldKind<T> kind, int n) throws Throwable {
        double[] x = new double[n * CW_MAT_GIVEN * kind.size];
        long[] dates = new long[n * 2];
        AbsoluteDate[] absDates = new AbsoluteDate[n];
        for (int i = 0; i < n; i++) {
            AbsoluteDate d = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 7) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            absDates[i] = d;
            long[] dp = dateParts(d);
            dates[i * 2] = dp[0]; dates[i * 2 + 1] = dp[1];

            int base = i * CW_MAT_GIVEN;
            double a = c.uniform(6.7e6, 4.2e7);
            double mm = FastMath.sqrt(MU / (a * a * a));
            double period = 2.0 * Math.PI / mm;
            double dt = switch (i) {
                case 0 -> 0.0;
                case 1 -> period / 2.0;
                case 2 -> period;
                case 3 -> -period / 4.0;
                default -> c.uniform(-2 * period, 2 * period);
            };
            fillNumber(x, base, kind.size, dt, 0.5, i == 0);
            fillNumber(x, base + 1, kind.size, mm, 1e-8, false);
            fillNumber(x, base + 2, kind.size, 0.0, 1e-2, i % 2 == 0);
            for (int k = 0; k < 3; k++) {
                fillNumber(x, base + 3 + k, kind.size, c.uniform(-1e4, 1e4), 1.0, false);
                fillNumber(x, base + 6 + k, kind.size, c.uniform(-10, 10), 1e-2, false);
            }
        }
        double[] got = new double[n * CW_MAT_RESULTS * kind.size];
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, dates);
            MemorySegment so = ar.allocate(JAVA_DOUBLE, got.length);
            CW_MAT.invokeExact(kind.code, (long) n, sx, sd, so);
            MemorySegment.copy(so, JAVA_DOUBLE, 0, got, 0, got.length);
        }
        FieldClohessyWiltshireEquations<T> eq = new FieldClohessyWiltshireEquations<>();
        long bad = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(x, i * CW_MAT_GIVEN * kind.size, (i + 1) * CW_MAT_GIVEN * kind.size);
            T dt = kind.read(itemX, 0);
            T mm = kind.read(itemX, kind.size);
            T shift = kind.read(itemX, 2 * kind.size);
            FieldAbsoluteDate<T> baseDate = new FieldAbsoluteDate<>(kind.field, absDates[i]);
            TimeStampedFieldPVCoordinates<T> pvt = new TimeStampedFieldPVCoordinates<>(
                baseDate.shiftedBy(shift), new FieldPVCoordinates<>(readVec(kind, itemX, 3), readVec(kind, itemX, 6)));
            FieldClohessyWiltshireMatrices<T> m = eq.computeMatrices(dt, mm);
            TimeStampedFieldPVCoordinates<T> out = m.transform(pvt);

            List<T> wantList = new ArrayList<>(CW_MAT_RESULTS);
            putMat(wantList, m.getPhiRR(), 3, 3);
            putMat(wantList, m.getPhiRV(), 3, 3);
            putMat(wantList, m.getPhiVR(), 3, 3);
            putMat(wantList, m.getPhiVV(), 3, 3);
            putVec(wantList, out.getPosition());
            putVec(wantList, out.getVelocity());
            wantList.add(out.getDate().durationFrom(baseDate));

            double[] want = kind.row(wantList);
            int rowOff = i * CW_MAT_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                if (!MathParity.same(want[j], got[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  CW mat %s case %d slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, j / kind.size, j % kind.size, want[j], got[rowOff + j]);
                }
            }
        }
        report("FieldClohessyWiltshireMatrices, " + kind.name, (long) n * CW_MAT_RESULTS * kind.size, bad);
    }

    // ---- Section 2: FieldYamanakaAnkersenEquations + Matrices ----
    private <T extends CalculusFieldElement<T>> void compareYaMatrices(FieldKind<T> kind, int n) throws Throwable {
        double[] x = new double[n * YA_MAT_GIVEN * kind.size];
        long[] dates = new long[n * 2];
        AbsoluteDate[] absDates = new AbsoluteDate[n];
        for (int i = 0; i < n; i++) {
            AbsoluteDate d = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 11) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            absDates[i] = d;
            long[] dp = dateParts(d);
            dates[i * 2] = dp[0]; dates[i * 2 + 1] = dp[1];

            int base = i * YA_MAT_GIVEN;
            double a = c.uniform(7.0e6, 4.5e7);
            double e = switch (i) {
                case 0 -> 0.0;
                case 1 -> 1e-5;
                case 2 -> 0.85;
                default -> c.uniform(0.001, 0.8);
            };
            double nu0 = c.uniform(-Math.PI, Math.PI);
            double dt = switch (i) {
                case 0 -> 0.0;
                case 1 -> -1200.0;
                default -> c.uniform(-2e4, 2e4);
            };
            KeplerianOrbit k0 = new KeplerianOrbit(a, e, 0.7, 0.3, 0.5, nu0, PositionAngleType.TRUE, GCRF, d, MU);
            double nu = ((KeplerianOrbit) k0.shiftedBy(dt)).getTrueAnomaly();
            fillNumber(x, base, kind.size, dt, 0.5, i == 0);
            fillNumber(x, base + 1, kind.size, a, 10.0, false);
            fillNumber(x, base + 2, kind.size, e, 1e-6, i == 0);
            fillNumber(x, base + 3, kind.size, nu0, 1e-5, false);
            fillNumber(x, base + 4, kind.size, nu, 1e-5, false);
            fillNumber(x, base + 5, kind.size, MU, 1e5, i % 2 == 0);
            fillNumber(x, base + 6, kind.size, 0.0, 1e-2, i % 2 == 0);
            for (int k = 0; k < 3; k++) {
                fillNumber(x, base + 7 + k, kind.size, c.uniform(-1e4, 1e4), 1.0, false);
                fillNumber(x, base + 10 + k, kind.size, c.uniform(-10, 10), 1e-2, false);
            }
        }
        double[] got = new double[n * YA_MAT_RESULTS * kind.size];
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, dates);
            MemorySegment so = ar.allocate(JAVA_DOUBLE, got.length);
            YA_MAT.invokeExact(kind.code, (long) n, sx, sd, so);
            MemorySegment.copy(so, JAVA_DOUBLE, 0, got, 0, got.length);
        }
        FieldYamanakaAnkersenEquations<T> eq = new FieldYamanakaAnkersenEquations<>();
        long bad = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(x, i * YA_MAT_GIVEN * kind.size, (i + 1) * YA_MAT_GIVEN * kind.size);
            T dt = kind.read(itemX, 0);
            T a = kind.read(itemX, kind.size);
            T e = kind.read(itemX, 2 * kind.size);
            T nu0 = kind.read(itemX, 3 * kind.size);
            T nu = kind.read(itemX, 4 * kind.size);
            T mu = kind.read(itemX, 5 * kind.size);
            T shift = kind.read(itemX, 6 * kind.size);
            FieldAbsoluteDate<T> baseDate = new FieldAbsoluteDate<>(kind.field, absDates[i]);
            TimeStampedFieldPVCoordinates<T> pvt = new TimeStampedFieldPVCoordinates<>(
                baseDate.shiftedBy(shift), new FieldPVCoordinates<>(readVec(kind, itemX, 7), readVec(kind, itemX, 10)));
            FieldYamanakaAnkersenMatrices<T> m = eq.computeMatrices(dt, a, e, nu0, nu, mu);
            TimeStampedFieldPVCoordinates<T> out = m.transform(pvt, nu0, nu, e, a, mu);

            List<T> wantList = new ArrayList<>(YA_MAT_RESULTS);
            putMat(wantList, m.getInPlaneMatrix(), 4, 4);
            putMat(wantList, m.getOutPlaneMatrix(), 2, 2);
            putVec(wantList, out.getPosition());
            putVec(wantList, out.getVelocity());
            wantList.add(out.getDate().durationFrom(baseDate));

            double[] want = kind.row(wantList);
            int rowOff = i * YA_MAT_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                if (!MathParity.same(want[j], got[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  YA mat %s case %d slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, j / kind.size, j % kind.size, want[j], got[rowOff + j]);
                }
            }
        }
        report("FieldYamanakaAnkersenMatrices, " + kind.name, (long) n * YA_MAT_RESULTS * kind.size, bad);
    }

    // ---- Section 3: FieldClohessyWiltshireProvider + FieldYamanakaAnkersenProvider ----
    private <T extends CalculusFieldElement<T>> void compareProviders(FieldKind<T> kind, int n) throws Throwable {
        double[] x = new double[n * PROV_GIVEN * kind.size];
        long[] dates = new long[n * 8];
        int[] ints = new int[n * PROV_INTS];
        AbsoluteDate[][] absDates = new AbsoluteDate[n][4];

        for (int i = 0; i < n; i++) {
            int theory = i % 2;
            int inertial = (i / 2) % 2;
            int op = switch (i % 8) {
                case 2, 3 -> 1; // setTargetOrbit
                case 5 -> 2;    // YA setTargetTrueAnomaly
                case 6, 7 -> i % 16 >= 14 ? 4 : 3; // 1-arg constructor, + setInitialChaserPVTLof for 3
                default -> 0;
            };
            if (theory == 0 && op == 2) op = 0;
            if (op >= 3) inertial = 0;

            AbsoluteDate d0 = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 5) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            double chaserDt = (i % 4 == 0) ? 0.0 : c.uniform(-3000, 3000);
            double queryDt = (i % 5 == 0) ? chaserDt : chaserDt + c.uniform(-1e4, 1e4);
            AbsoluteDate dc = d0.shiftedBy(chaserDt);
            AbsoluteDate du = d0.shiftedBy(c.uniform(-1000, 1000));
            AbsoluteDate dq = d0.shiftedBy(queryDt);
            absDates[i] = new AbsoluteDate[] {d0, dc, du, dq};
            for (int k = 0; k < 4; k++) {
                long[] dp = dateParts(absDates[i][k]);
                dates[i * 8 + k * 2] = dp[0];
                dates[i * 8 + k * 2 + 1] = dp[1];
            }

            double a = c.uniform(6.9e6, 4.2e7);
            double e = theory == 0 ? (i % 6 == 0 ? 0.0 : c.uniform(1e-4, 0.05)) : c.uniform(0.001, 0.75);
            double inc = c.uniform(0.05, 2.8);
            boolean flat = i % 11 == 4; // both satellites in the plane z = 0, where zeros have signs
            if (flat) inc = 0;
            double pa = c.uniform(-Math.PI, Math.PI);
            double raan = c.uniform(-Math.PI, Math.PI);
            double nu = c.uniform(-Math.PI, Math.PI);
            boolean open = i % 16 == 9 || i % 16 == 10, round = i % 16 == 13;
            if (open) { a = -a; e = c.uniform(1.1, 2.0); nu = c.uniform(-1.0, 1.0); }
            if (round) e = 0.0;
            KeplerianOrbit k0 = new KeplerianOrbit(a, e, inc, pa, raan, nu, PositionAngleType.TRUE, GCRF, d0, MU);
            KeplerianOrbit ku = (KeplerianOrbit) k0.shiftedBy(du.durationFrom(d0));
            KeplerianOrbit kq = (KeplerianOrbit) k0.shiftedBy(dq.durationFrom(d0));

            int sets = open ? 2 : 4;
            int t0Way = i % 3, t0Set = i % sets, t0Ang = (i / 4) % 3;
            int upWay = (i + 1) % 3, upSet = (i + 1) % sets, upAng = (i / 3) % 3;
            int qWay = (i + 2) % 3, qSet = (i + 2) % sets, qAng = (i / 2) % 3;
            boolean forced = i % 7 == 0;
            int base = i * PROV_GIVEN;
            packOrbit(x, base, kind.size, t0Way, t0Set, t0Ang, a, e, inc, pa, raan, nu, forced, i % 2 == 0);

            Vector3D chP = new Vector3D(c.uniform(-5000, 5000), c.uniform(-5000, 5000), c.uniform(-5000, 5000));
            Vector3D chV = new Vector3D(c.uniform(-5, 5), c.uniform(-5, 5), c.uniform(-5, 5));
            if (flat) {
                double up = i % 2 == 0 ? -0.0 : 0.0, along = i % 3 == 0 ? -0.0 : 0.0; // across the orbit: z of QSW, y of LVLH_CCSDS
                chP = theory == 0 || inertial == 1 ? new Vector3D(chP.getX(), chP.getY(), up) : new Vector3D(chP.getX(), up, chP.getZ());
                chV = theory == 0 || inertial == 1 ? new Vector3D(chV.getX(), chV.getY(), along) : new Vector3D(chV.getX(), along, chV.getZ());
            }
            Vector3D chA = i % 4 == 0 ? new Vector3D(c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3)) : Vector3D.ZERO;
            if (inertial != 0) {
                PVCoordinates tpv = k0.getPVCoordinates(dc, GCRF);
                chP = tpv.getPosition().add(chP);
                chV = tpv.getVelocity().add(chV);
            }
            packStamped(x, base + 14, kind.size, chP, chV, chA, i % 3 == 0);
            packOrbit(x, base + 24, kind.size, upWay, upSet, upAng, ku.getA() * 1.001, open ? ku.getE() + 0.002 : Math.min(0.8, ku.getE() + 0.002), inc, pa, raan, ku.getTrueAnomaly(), false, i % 2 == 1);
            packOrbit(x, base + 38, kind.size, qWay, qSet, qAng, kq.getA(), kq.getE(), inc, pa, raan, kq.getTrueAnomaly(), forced && i % 2 == 0, i % 3 == 1);
            fillNumber(x, base + 52, kind.size, c.uniform(-Math.PI, Math.PI), 1e-4, false);

            int io = i * PROV_INTS;
            ints[io] = theory; ints[io + 1] = inertial; ints[io + 2] = op;
            ints[io + 3] = t0Way; ints[io + 4] = t0Set; ints[io + 5] = t0Ang;
            ints[io + 6] = upWay; ints[io + 7] = upSet; ints[io + 8] = upAng;
            ints[io + 9] = qWay; ints[io + 10] = qSet; ints[io + 11] = qAng;
        }

        double[] got = new double[n * PROV_RESULTS * kind.size];
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, dates);
            MemorySegment si = ar.allocateFrom(JAVA_INT, ints);
            MemorySegment so = ar.allocate(JAVA_DOUBLE, got.length);
            PROVIDER.invokeExact(kind.code, (long) n, sx, sd, si, so);
            MemorySegment.copy(so, JAVA_DOUBLE, 0, got, 0, got.length);
        }

        long bad = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(x, i * PROV_GIVEN * kind.size, (i + 1) * PROV_GIVEN * kind.size);
            int io = i * PROV_INTS;
            int theory = ints[io], inertial = ints[io + 1], op = ints[io + 2];
            List<T> wantList = new ArrayList<>(PROV_RESULTS);
            FieldAbstractRelativeProvider<T> prov = null;
            FieldOrbit<T> query = null;
            try {
                FieldOrbit<T> t0 = buildOrbit(kind, itemX, 0, absDates[i][0], ints[io + 3], ints[io + 4], ints[io + 5]);
                TimeStampedFieldPVCoordinates<T> ch = readStamped(kind, itemX, 14, absDates[i][1]);
                FieldOrbit<T> up = op == 1 ? buildOrbit(kind, itemX, 24, absDates[i][2], ints[io + 6], ints[io + 7], ints[io + 8]) : null;
                query = buildOrbit(kind, itemX, 38, absDates[i][3], ints[io + 9], ints[io + 10], ints[io + 11]);
                T extraNu = kind.read(itemX, 52 * kind.size);
                if (theory == 0) {
                    FieldClohessyWiltshireProvider<T> p;
                    if (op >= 3) {
                        p = new FieldClohessyWiltshireProvider<>(t0);
                        if (op == 3) p.setInitialChaserPVTLof(ch);
                    } else if (inertial != 0) {
                        p = new FieldClohessyWiltshireProvider<>(t0, ch, GCRF);
                    } else {
                        p = new FieldClohessyWiltshireProvider<>(t0, ch);
                    }
                    if (op == 1) p.setTargetOrbit(up);
                    prov = p;
                } else {
                    FieldYamanakaAnkersenProvider<T> p;
                    if (op >= 3) {
                        p = new FieldYamanakaAnkersenProvider<>(t0);
                        if (op == 3) p.setInitialChaserPVTLof(ch);
                    } else if (inertial != 0) {
                        p = new FieldYamanakaAnkersenProvider<>(t0, ch, GCRF);
                    } else {
                        p = new FieldYamanakaAnkersenProvider<>(t0, ch);
                    }
                    if (op == 1) p.setTargetOrbit(up);
                    else if (op == 2) p.setTargetTrueAnomaly(extraNu);
                    prov = p;
                }
            } catch (RuntimeException ignored) { }

            if (prov == null || query == null) {
                wantList.add(kind.field.getZero());
                putNan(wantList, kind, PROV_RESULTS - 1);
            } else {
                FieldAbsoluteDate<T> chBase = new FieldAbsoluteDate<>(kind.field, absDates[i][1]);
                FieldAbsoluteDate<T> qBase = new FieldAbsoluteDate<>(kind.field, absDates[i][3]);
                TimeStampedFieldPVCoordinates<T> init = prov.getInitialChaserPVTLof();
                wantList.add(kind.field.getOne());
                putVec(wantList, init.getPosition());
                putVec(wantList, init.getVelocity());
                putVec(wantList, init.getAcceleration());
                wantList.add(init.getDate().durationFrom(chBase));
                FieldSpacecraftState<T> state = new FieldSpacecraftState<>(query);
                try {
                    TimeStampedFieldPVCoordinates<T> ex = prov.extractChaserPVT(state);
                    wantList.add(kind.field.getOne());
                    putVec(wantList, ex.getPosition());
                    putVec(wantList, ex.getVelocity());
                    putVec(wantList, ex.getAcceleration());
                    wantList.add(ex.getDate().durationFrom(qBase));
                } catch (RuntimeException e) {
                    wantList.add(kind.field.getZero());
                    putNan(wantList, kind, 10);
                }
                try {
                    TimeStampedFieldPVCoordinates<T> ex = prov.extractChaserPVT(state, GCRF);
                    wantList.add(kind.field.getOne());
                    putVec(wantList, ex.getPosition());
                    putVec(wantList, ex.getVelocity());
                    putVec(wantList, ex.getAcceleration());
                    wantList.add(ex.getDate().durationFrom(qBase));
                } catch (RuntimeException e) {
                    wantList.add(kind.field.getZero());
                    putNan(wantList, kind, 10);
                }
            }

            double[] want = kind.row(wantList);
            int rowOff = i * PROV_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                if (!MathParity.same(want[j], got[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  Prov %s case %d (theory %d inertial %d op %d) slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, theory, inertial, op, j / kind.size, j % kind.size, want[j], got[rowOff + j]);
                }
            }
        }
        report("FieldCW & FieldYA Providers, " + kind.name, (long) n * PROV_RESULTS * kind.size, bad);
    }

    // ---- Section 4: FieldClohessyWiltshireRendezVous + FieldYamanakaAnkersenRendezVous ----
    private record RdvBatch(double[] x, long[] dates, int[] ints, AbsoluteDate[][] absDates) { }

    private RdvBatch makeRendezVous(int size, int n, boolean includeSingular) {
        double[] x = new double[n * RDV_GIVEN * size];
        long[] dates = new long[n * 6];
        int[] ints = new int[n * RDV_INTS];
        AbsoluteDate[][] absDates = new AbsoluteDate[n][3];

        for (int i = 0; i < n; i++) {
            int theory = i % 2;
            int lofCode = switch (i % 6) {
                case 0 -> theory == 0 ? 2 : 6; // native LOF (QSW or LVLH_CCSDS)
                default -> i % LOFS.length;
            };
            AbsoluteDate d0 = new AbsoluteDate(2024, 1 + (i % 12), 1 + (i % 27), i % 24, (i * 13) % 60, c.uniform(0, 59), TimeScalesFactory.getUTC());
            double a = c.uniform(6.9e6, 4.2e7);
            double e = theory == 0 ? (i % 5 == 0 ? 0.0 : c.uniform(1e-4, 0.04)) : c.uniform(0.001, 0.75);
            double inc = c.uniform(0.1, 2.7);
            double pa = c.uniform(-Math.PI, Math.PI);
            double raan = c.uniform(-Math.PI, Math.PI);
            double nu = c.uniform(-Math.PI, Math.PI);
            double period = 2.0 * Math.PI * FastMath.sqrt(a * a * a / MU);

            double tInitOff = i % 4 == 0 ? 0.0 : c.uniform(-2000, 2000);
            double dt;
            if (includeSingular && i < 10) {
                dt = switch (i) {
                    case 0, 1 -> 0.0;                 // exact zero duration (CW & YA singular)
                    case 2 -> period / 2.0;           // CW half-period
                    case 3 -> period / 2.0;           // YA half-period
                    case 4 -> period;                 // CW full period
                    case 5 -> period;                 // YA full period
                    case 6, 7 -> -period / 3.0;       // negative transfer duration
                    default -> c.uniform(100, period * 0.45);
                };
            } else {
                dt = c.uniform(120, period * 0.42);
            }
            AbsoluteDate dInit = d0.shiftedBy(tInitOff);
            AbsoluteDate dFinal = dInit.shiftedBy(dt);
            absDates[i] = new AbsoluteDate[] {d0, dInit, dFinal};
            for (int k = 0; k < 3; k++) {
                long[] dp = dateParts(absDates[i][k]);
                dates[i * 6 + k * 2] = dp[0];
                dates[i * 6 + k * 2 + 1] = dp[1];
            }

            boolean open = includeSingular && (i % 16 == 11 || i % 16 == 12);
            if (open) { a = -a; e = c.uniform(1.1, 2.0); nu = c.uniform(-0.8, 0.8); }
            if (includeSingular && i % 16 == 15) e = 0.0;
            int way = i % 3, set = i % (open ? 2 : 4), ang = (i / 4) % 3;
            boolean forced = i % 8 == 0;
            boolean zeroShift = includeSingular && i < 6;
            int base = i * RDV_GIVEN;
            packOrbit(x, base, size, way, set, ang, a, e, inc, pa, raan, nu, forced, zeroShift || i % 2 == 0);
            packStamped(x, base + 14, size,
                new Vector3D(c.uniform(-5000, 5000), c.uniform(-5000, 5000), c.uniform(-5000, 5000)),
                new Vector3D(c.uniform(-5, 5), c.uniform(-5, 5), c.uniform(-5, 5)),
                Vector3D.ZERO, zeroShift || i % 3 == 0);
            packStamped(x, base + 24, size,
                new Vector3D(c.uniform(-5000, 5000), c.uniform(-5000, 5000), c.uniform(-5000, 5000)),
                new Vector3D(c.uniform(-5, 5), c.uniform(-5, 5), c.uniform(-5, 5)),
                Vector3D.ZERO, zeroShift || i % 3 == 1);

            int io = i * RDV_INTS;
            ints[io] = theory; ints[io + 1] = lofCode;
            ints[io + 2] = way; ints[io + 3] = set; ints[io + 4] = ang;
        }
        return new RdvBatch(x, dates, ints, absDates);
    }

    private <T extends CalculusFieldElement<T>> void compareRendezVous(FieldKind<T> kind, int n) throws Throwable {
        RdvBatch b = makeRendezVous(kind.size, n, true);
        double[] got = new double[n * RDV_RESULTS * kind.size];
        try (Arena ar = Arena.ofConfined()) {
            MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, b.x);
            MemorySegment sd = ar.allocateFrom(JAVA_LONG, b.dates);
            MemorySegment si = ar.allocateFrom(JAVA_INT, b.ints);
            MemorySegment so = ar.allocate(JAVA_DOUBLE, got.length);
            RENDEZVOUS.invokeExact(kind.code, (long) n, sx, sd, si, so);
            MemorySegment.copy(so, JAVA_DOUBLE, 0, got, 0, got.length);
        }

        FieldClohessyWiltshireRendezVous<T> cwRdv = new FieldClohessyWiltshireRendezVous<>();
        FieldYamanakaAnkersenRendezVous<T> yaRdv = new FieldYamanakaAnkersenRendezVous<>();
        long bad = 0;
        int refused = 0;
        for (int i = 0; i < n; i++) {
            double[] itemX = Arrays.copyOfRange(b.x, i * RDV_GIVEN * kind.size, (i + 1) * RDV_GIVEN * kind.size);
            int io = i * RDV_INTS;
            int theory = b.ints[io], lofCode = b.ints[io + 1];
            List<T> wantList = new ArrayList<>(RDV_RESULTS);
            try {
                FieldOrbit<T> target = buildOrbit(kind, itemX, 0, b.absDates[i][0], b.ints[io + 2], b.ints[io + 3], b.ints[io + 4]);
                TimeStampedFieldPVCoordinates<T> init = readStamped(kind, itemX, 14, b.absDates[i][1]);
                TimeStampedFieldPVCoordinates<T> fin = readStamped(kind, itemX, 24, b.absDates[i][2]);
                FieldLambertBoundaryVelocities<T> v = theory == 0
                    ? cwRdv.computeRendezVous(init, fin, LOFS[lofCode], target)
                    : yaRdv.computeRendezVous(init, fin, LOFS[lofCode], target);
                wantList.add(kind.field.getOne());
                putVec(wantList, v.getInitialVelocity());
                putVec(wantList, v.getTerminalVelocity());
            } catch (RuntimeException e) {
                refused++;
                wantList.add(kind.field.getZero());
                putNan(wantList, kind, 6);
            }
            double[] want = kind.row(wantList);
            int rowOff = i * RDV_RESULTS * kind.size;
            for (int j = 0; j < want.length; j++) {
                if (!MathParity.same(want[j], got[rowOff + j])) {
                    if (bad++ < 5) System.out.printf("  Rdv %s case %d (theory %d lof %s) slot %d.%d: Orekit %s, Rust %s%n",
                        kind.name, i, theory, LOFS[lofCode], j / kind.size, j % kind.size, want[j], got[rowOff + j]);
                }
            }
        }
        report("FieldCW & FieldYA RendezVous (" + refused + " refused), " + kind.name, (long) n * RDV_RESULTS * kind.size, bad);
    }

    // ---- Section 5: Speed benchmarks ----
    private <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) throws Throwable {
        int n = 200;
        AbsoluteDate d0 = AbsoluteDate.J2000_EPOCH;
        long[] baseDate = dateParts(d0);
        double[] targetX = new double[14 * kind.size];
        packOrbit(targetX, 0, kind.size, 0, 1, 2, 1.0e7, 0.2, 0.8, 0.3, 0.5, 0.4, false, true);
        double[] chaserX = new double[10 * kind.size];
        packStamped(chaserX, 0, kind.size, new Vector3D(100, -500, 40), new Vector3D(0.1, -0.2, 0.05), Vector3D.ZERO, true);
        double[] dts = new double[n];
        for (int i = 0; i < n; i++) dts[i] = 10.0 * (i + 1);

        FieldOrbit<T> jTarget = buildOrbit(kind, targetX, 0, d0, 0, 1, 2);
        TimeStampedFieldPVCoordinates<T> jChaser = readStamped(kind, chaserX, 0, d0);

        try (Arena ar = Arena.ofConfined()) {
            MemorySegment stx = ar.allocateFrom(JAVA_DOUBLE, targetX);
            MemorySegment sbd = ar.allocateFrom(JAVA_LONG, baseDate);
            MemorySegment scx = ar.allocateFrom(JAVA_DOUBLE, chaserX);
            MemorySegment sdts = ar.allocateFrom(JAVA_DOUBLE, dts);
            MemorySegment sout = ar.allocate(JAVA_DOUBLE, (long) n * 6 * kind.size);

            for (int theory = 0; theory < 2; theory++) {
                String label = theory == 0 ? "CW provider" : "YA provider";
                int reps = kind.code == 0 ? 15 : 5;
                double sink = 0;
                for (int w = 0; w < 2; w++) {
                    FieldAbstractRelativeProvider<T> jp = theory == 0
                        ? new FieldClohessyWiltshireProvider<>(jTarget, jChaser)
                        : new FieldYamanakaAnkersenProvider<>(jTarget, jChaser);
                    for (int i = 0; i < n; i++) {
                        sink += jp.extractChaserPVT(new FieldSpacecraftState<>(jTarget.shiftedBy(dts[i])), GCRF).getPosition().getX().getReal();
                    }
                    int rc = (int) BENCH_PROV.invokeExact(kind.code, theory, (long) n, stx, sbd, scx, sdts, sout);
                    if (rc != 0) throw new IllegalStateException();
                }
                long t0 = System.nanoTime();
                for (int rep = 0; rep < reps; rep++) {
                    FieldAbstractRelativeProvider<T> jp = theory == 0
                        ? new FieldClohessyWiltshireProvider<>(jTarget, jChaser)
                        : new FieldYamanakaAnkersenProvider<>(jTarget, jChaser);
                    for (int i = 0; i < n; i++) {
                        sink += jp.extractChaserPVT(new FieldSpacecraftState<>(jTarget.shiftedBy(dts[i])), GCRF).getPosition().getX().getReal();
                    }
                }
                long javaNs = System.nanoTime() - t0;
                t0 = System.nanoTime();
                for (int rep = 0; rep < reps; rep++) {
                    int rc = (int) BENCH_PROV.invokeExact(kind.code, theory, (long) n, stx, sbd, scx, sdts, sout);
                    if (rc != 0) throw new IllegalStateException();
                }
                long rustNs = System.nanoTime() - t0;
                if (sink == Double.NEGATIVE_INFINITY) System.out.println(sink);
                System.out.printf("SPEED %-14s (%s): Orekit %.0f ns, Rust %.0f ns (%.1fx)%n",
                    label, kind.name, (double) javaNs / (n * reps), (double) rustNs / (n * reps), (double) javaNs / rustNs);
            }
        }

        // Rendezvous timing (CW and YA separately, 100 transfers each)
        int nr = 100;
        for (int theory = 0; theory < 2; theory++) {
            RdvBatch b = makeRendezVous(kind.size, nr, false);
            for (int i = 0; i < nr; i++) {
                b.ints[i * RDV_INTS] = theory;
                b.ints[i * RDV_INTS + 1] = theory == 0 ? 2 : 6; // native LOF
            }
            List<FieldOrbit<T>> targets = new ArrayList<>(nr);
            List<TimeStampedFieldPVCoordinates<T>> inits = new ArrayList<>(nr);
            List<TimeStampedFieldPVCoordinates<T>> fins = new ArrayList<>(nr);
            for (int i = 0; i < nr; i++) {
                double[] itemX = Arrays.copyOfRange(b.x, i * RDV_GIVEN * kind.size, (i + 1) * RDV_GIVEN * kind.size);
                int io = i * RDV_INTS;
                targets.add(buildOrbit(kind, itemX, 0, b.absDates[i][0], b.ints[io + 2], b.ints[io + 3], b.ints[io + 4]));
                inits.add(readStamped(kind, itemX, 14, b.absDates[i][1]));
                fins.add(readStamped(kind, itemX, 24, b.absDates[i][2]));
            }
            FieldClohessyWiltshireRendezVous<T> cw = new FieldClohessyWiltshireRendezVous<>();
            FieldYamanakaAnkersenRendezVous<T> ya = new FieldYamanakaAnkersenRendezVous<>();
            LOFType lof = LOFS[theory == 0 ? 2 : 6];
            String label = theory == 0 ? "CW rendezvous" : "YA rendezvous";
            int reps = kind.code == 0 ? 20 : 6;
            double sink = 0;
            try (Arena ar = Arena.ofConfined()) {
                MemorySegment sx = ar.allocateFrom(JAVA_DOUBLE, b.x);
                MemorySegment sd = ar.allocateFrom(JAVA_LONG, b.dates);
                MemorySegment si = ar.allocateFrom(JAVA_INT, b.ints);
                MemorySegment so = ar.allocate(JAVA_DOUBLE, (long) nr * RDV_RESULTS * kind.size);
                for (int w = 0; w < 2; w++) {
                    for (int i = 0; i < nr; i++) {
                        var v = theory == 0 ? cw.computeRendezVous(inits.get(i), fins.get(i), lof, targets.get(i))
                            : ya.computeRendezVous(inits.get(i), fins.get(i), lof, targets.get(i));
                        sink += v.getInitialVelocity().getX().getReal();
                    }
                    RENDEZVOUS.invokeExact(kind.code, (long) nr, sx, sd, si, so);
                }
                long t0 = System.nanoTime();
                for (int rep = 0; rep < reps; rep++) {
                    for (int i = 0; i < nr; i++) {
                        var v = theory == 0 ? cw.computeRendezVous(inits.get(i), fins.get(i), lof, targets.get(i))
                            : ya.computeRendezVous(inits.get(i), fins.get(i), lof, targets.get(i));
                        sink += v.getInitialVelocity().getX().getReal();
                    }
                }
                long javaNs = System.nanoTime() - t0;
                t0 = System.nanoTime();
                for (int rep = 0; rep < reps; rep++) {
                    RENDEZVOUS.invokeExact(kind.code, (long) nr, sx, sd, si, so);
                }
                long rustNs = System.nanoTime() - t0;
                if (sink == Double.NEGATIVE_INFINITY) System.out.println(sink);
                System.out.printf("SPEED %-14s (%s): Orekit %.0f ns, Rust %.0f ns (%.1fx)%n",
                    label, kind.name, (double) javaNs / (nr * reps), (double) rustNs / (nr * reps), (double) javaNs / rustNs);
            }
        }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 120;
        Setup.orekitData();
        FieldRelativeMotionParity p = new FieldRelativeMotionParity();
        for (FieldKind<?> kind : kinds()) {
            p.compareCwMatrices(kind, n);
            p.compareYaMatrices(kind, n);
            p.compareProviders(kind, n);
            p.compareRendezVous(kind, n);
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
