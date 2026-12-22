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
    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20000;
        Path data = Setup.orekitData();
        UTCScale utc = TimeScalesFactory.getUTC();
        long failures = 0;
        for (boolean tides : new boolean[] {false, true}) {
            Frame gcrf = FramesFactory.getGCRF(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, !tides);
            ExactEarth exact = new ExactEarth(tides);
            SplittableRandom r = new SplittableRandom(tides ? 2 : 1);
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
            try (RustContext ctx = new RustContext(data, tides); Arena arena = Arena.ofConfined()) {
                MemorySegment e = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_DOUBLE, 7L * n);
                RustFrames.gcrfToItrf(ctx, n, e, out, 4);
                MemorySegment[] moved = new MemorySegment[2];
                for (int k = 0; k < 2; k++) {
                    moved[k] = arena.allocate(JAVA_DOUBLE, 6L * n);
                    for (int i = 0; i < n; i++) for (int j = 0; j < 6; j++) moved[k].setAtIndex(JAVA_DOUBLE, 6L * i + j, in[i][j / 3].toArray()[j % 3]);
                    RustFrames.transform(ctx, n, e, moved[k], k == 1);
                }
                {
                    double worst = 0;
                    for (int i = 0; i < 400; i++) worst = Math.max(worst, Rotation.distance(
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
                        if (got != want[i][j]) {
                            worst = Math.max(worst, Math.abs(got - want[i][j]));
                            if (bad++ == 0) first = "  first: " + dates.get(i).toString(utc) + " value " + j + " java=" + want[i][j] + " rust=" + got;
                        }
                    }
                    failures += bad;
                    System.out.printf("%-4s %-13s %-18s %,d dates, %,d values differ%s%s%n", bad == 0 ? "PASS" : "FAIL",
                        tides ? "with tides" : "without tides", names[g], n, bad, bad == 0 ? "" : ", worst " + worst, first);
                }
                failures += TimeParity.compare(ctx, 8, "UT1", exact.ut1, dates);
                if (!tides) failures += TimeParity.compare(ctx, 9, "GMST", TimeScalesFactory.getGMST(IERSConventions.IERS_2010, true), dates);
            }
        }
        System.out.println(failures == 0 ? "ALL IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
