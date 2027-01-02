package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.frames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares the exact GCRF/ITRF transform and UT1, GMST with Orekit, bit for bit, with and without tides. */
public final class FrameParity {
    /** TEME to GCRF and to ITRF: rotation, angular velocity and states. */
    static long teme(RustContext ctx, Arena arena, ExactEarth exact, List<AbsoluteDate> dates, Vector3D[][] in) {
        int n = dates.size();
        long failures = 0;
        Frame teme = FramesFactory.getTEME(), gcrf = FramesFactory.getGCRF();
        MemorySegment e = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_DOUBLE, 7L * n), moved = arena.allocate(JAVA_DOUBLE, 6L * n);
        for (var change : new RustFrames.Change[] {RustFrames.Change.TEME_TO_GCRF, RustFrames.Change.TEME_TO_ITRF}) {
            RustFrames.transforms(ctx, change, n, e, out, 4);
            for (int i = 0; i < n; i++) for (int j = 0; j < 6; j++) moved.setAtIndex(JAVA_DOUBLE, 6L * i + j, in[i][j / 3].toArray()[j % 3]);
            RustFrames.apply(out, n, 1, moved, 4);
            int[] bad = new int[2];
            String[] first = {"", ""};
            IntStream.range(0, n).parallel().forEach(i -> {
                Transform t = FramesFactory.getNonInterpolatingTransform(teme, gcrf, dates.get(i));
                if (change == RustFrames.Change.TEME_TO_ITRF) t = new Transform(dates.get(i), t, exact.getTransform(dates.get(i)));
                Rotation q = t.getRotation();
                double[] w = t.getRotationRate().toArray(), want = {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), w[0], w[1], w[2]};
                PVCoordinates pv = t.transformPVCoordinates(new PVCoordinates(in[i][0], in[i][1]));
                double[] p = pv.getPosition().toArray(), v = pv.getVelocity().toArray();
                synchronized (bad) {
                    for (int j = 0; j < 7; j++) if (!MathParity.identical(want[j], out.getAtIndex(JAVA_DOUBLE, 7L * i + j)) && bad[0]++ == 0)
                        first[0] = " first: " + dates.get(i) + " value " + j + " java=" + want[j] + " rust=" + out.getAtIndex(JAVA_DOUBLE, 7L * i + j);
                    for (int j = 0; j < 6; j++) if (!MathParity.identical(j < 3 ? p[j] : v[j - 3], moved.getAtIndex(JAVA_DOUBLE, 6L * i + j))) bad[1]++;
                }
            });
            failures += bad[0] + bad[1];
            System.out.printf("%-4s %s: %,d dates, %,d rotation and rate values differ, %,d state values differ%s%n", bad[0] + bad[1] == 0 ? "PASS" : "FAIL", change, n, bad[0], bad[1], first[0]);
        }
        return failures;
    }

    /** Dates of each year when sidereal time is half a day from TAI, so that its offset changes its sign. */
    static List<AbsoluteDate> halfDays(TimeScale gmst) {
        List<AbsoluteDate> dates = new ArrayList<>();
        AbsoluteDate from = new AbsoluteDate(1963, 1, 1, TimeScalesFactory.getTAI());
        for (int day = 0; day < 22000; day++) {
            AbsoluteDate low = from.shiftedBy(86400.0 * day), high = low.shiftedBy(86400.0);
            if (gmst.offsetFromTAI(low).getSeconds() < gmst.offsetFromTAI(high).getSeconds()) continue;
            while (high.durationFrom(low) > 1.0e-3) {
                AbsoluteDate middle = low.shiftedBy(0.5 * high.durationFrom(low));
                if (gmst.offsetFromTAI(middle).getSeconds() > 0) low = middle; else high = middle;
            }
            for (int k = -5; k < 45; k++) dates.add(low.shiftedBy(10.1 * k));
        }
        return dates;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20000;
        Path data = Setup.orekitData();
        UTCScale utc = TimeScalesFactory.getUTC();
        long failures = 0;
        for (boolean tides : new boolean[] {false, true}) {
            Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, !tides);
            ExactEarth exact = new ExactEarth(tides);
            SplittableRandom r = Seeds.random(tides ? 2 : 1);
            List<AbsoluteDate> dates = new ArrayList<>();
            AbsoluteDate start = new AbsoluteDate(1965, 1, 1, utc), span = new AbsoluteDate(2035, 1, 1, utc);
            for (int i = 0; i < n; i++) switch (i % 4) {
                case 0 -> dates.add(new AbsoluteDate(new DateComponents(DateComponents.MODIFIED_JULIAN_EPOCH, 41680 + r.nextInt(20120)), utc)); // 0h UTC
                case 1 -> { // around leap seconds
                    var leaps = utc.getUTCTAIOffsets();
                    dates.add(leaps.get(14 + r.nextInt(leaps.size() - 14)).getDate().shiftedBy((r.nextDouble() * 2 - 1) * (i % 8 == 1 ? 3 : 3 * 86400)));
                }
                case 2 -> dates.add(new AbsoluteDate(1973, 1, 2, utc).shiftedBy(r.nextDouble() * 55 * 365.25 * 86400));
                default -> dates.add(start.shiftedBy(r.nextDouble() * span.durationFrom(start)));
            }
            double[][] want = new double[n][];
            Vector3D[][] in = new Vector3D[n][];
            for (int i = 0; i < n; i++) in[i] = new Vector3D[] {
                new Vector3D(7e6 + 3e7 * r.nextDouble(), new Vector3D(r.nextDouble() * 6.28, r.nextDouble() * 3 - 1.5)), new Vector3D(7000 * r.nextDouble() - 3000, 5000 * r.nextDouble(), -4000 * r.nextDouble())};
            IntStream.range(0, n).parallel().forEach(i -> {
                Transform t = exact.getTransform(dates.get(i));
                Rotation q = t.getRotation();
                Vector3D w = t.getRotationRate();
                PVCoordinates f = t.transformPVCoordinates(new PVCoordinates(in[i][0], in[i][1]));
                PVCoordinates b = t.getInverse().transformPVCoordinates(new PVCoordinates(in[i][0], in[i][1]));
                want[i] = new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), w.getX(), w.getY(), w.getZ(),
                    f.getPosition().getX(), f.getPosition().getY(), f.getPosition().getZ(), f.getVelocity().getX(), f.getVelocity().getY(), f.getVelocity().getZ(),
                    b.getPosition().getX(), b.getPosition().getY(), b.getPosition().getZ(), b.getVelocity().getX(), b.getVelocity().getY(), b.getVelocity().getZ()};
            });
            try (RustContext ctx = new RustContext(data, tides); Arena arena = Arena.ofShared()) {
                MemorySegment e = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_DOUBLE, 7L * n);
                RustFrames.transforms(ctx, RustFrames.Change.GCRF_TO_ITRF, n, e, out, 4);
                MemorySegment[] moved = new MemorySegment[2];
                for (int k = 0; k < 2; k++) {
                    moved[k] = arena.allocate(JAVA_DOUBLE, 6L * n);
                    for (int i = 0; i < n; i++) for (int j = 0; j < 6; j++) moved[k].setAtIndex(JAVA_DOUBLE, 6L * i + j, in[i][j / 3].toArray()[j % 3]);
                    MemorySegment t = arena.allocate(JAVA_DOUBLE, 7L * n);
                    RustFrames.transforms(ctx, RustFrames.Change.values()[k], n, e, t, 4);
                    RustFrames.apply(t, n, 1, moved[k], 1);
                }
                {
                    double worst = 0;
                    for (int i = 0; i < Math.min(400, n); i++) worst = Math.max(worst, Rotation.distance(
                        FramesFactory.getNonInterpolatingTransform(gcrf, itrf, dates.get(i)).getRotation(), new Rotation(want[i][0], want[i][1], want[i][2], want[i][3], false)));
                    System.out.printf("INFO FramesFactory.getNonInterpolatingTransform differs by up to %.1e rad on 400 dates%n", worst);
                }
                String[] names = {"rotation", "angular velocity", "GCRF->ITRF state", "ITRF->GCRF state"};
                int[] from = {0, 4, 7, 13, 19};
                for (int g = 0; g < 4; g++) {
                    long bad = 0;
                    double worst = 0;
                    String first = "";
                    for (int i = 0; i < n; i++) for (int j = from[g]; j < from[g + 1]; j++) {
                        double got = j < 7 ? out.getAtIndex(JAVA_DOUBLE, 7L * i + j) : moved[(j - 7) / 6].getAtIndex(JAVA_DOUBLE, 6L * i + (j - 7) % 6);
                        if (!MathParity.identical(got, want[i][j])) {
                            worst = Math.max(worst, Math.abs(got - want[i][j]));
                            if (bad++ == 0) first = "  first: " + dates.get(i).toString(utc) + " value " + j + " java=" + want[i][j] + " rust=" + got;
                        }
                    }
                    failures += bad;
                    System.out.printf("%-4s %-13s %-18s %,d dates, %,d values differ%s%s%n", bad == 0 ? "PASS" : "FAIL",
                        tides ? "with tides" : "without tides", names[g], n, bad, bad == 0 ? "" : ", worst " + worst, first);
                }
                if (!tides) failures += teme(ctx, arena, exact, dates, in);
                failures += TimeParity.compare(ctx, 8, "UT1", exact.ut1, dates);
                if (!tides) failures += TimeParity.compare(ctx, 9, "GMST", TimeScalesFactory.getGMST(IERSConventions.IERS_2010, true), dates);
                if (!tides) failures += TimeParity.compare(ctx, 9, "GMST", TimeScalesFactory.getGMST(IERSConventions.IERS_2010, true), halfDays(TimeScalesFactory.getGMST(IERSConventions.IERS_2010, true)));
            }
        }
        System.out.println(failures == 0 ? "ALL IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
