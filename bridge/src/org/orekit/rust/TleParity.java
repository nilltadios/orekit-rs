package org.orekit.rust;

import java.io.File;
import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import org.orekit.data.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Compares SGP4/SDP4 positions and velocities with Orekit, bit for bit. */
public final class TleParity {
    public static void main(String[] args) throws Throwable {
        int perKind = args.length > 0 ? Integer.parseInt(args[0]) : 1500, n = 40;
        Path data = Path.of(System.getProperty("orekit.data"));
        DataContext.getDefault().getDataProvidersManager().addProvider(new DirectoryCrawler(new File(data.toString())));
        UTCScale utc = TimeScalesFactory.getUTC();
        Frame teme = FramesFactory.getTEME();
        long failures = 0;
        try (RustContext ctx = new RustContext(data)) {
            for (int kind = 0; kind < Satellites.KINDS.length; kind++) {
                SplittableRandom r = new SplittableRandom(kind);
                List<TLE> tles = new ArrayList<>();
                if (kind == 0) tles = Satellites.bundled(utc); else for (int i = 0; i < perKind; i++) tles.add(Satellites.random(kind, r, utc));
                long bad = 0, rejected = 0, deep = 0, points = 0;
                String first = "";
                for (TLE tle : tles) {
                    // unordered times on both sides of the epoch, some on whole resonance steps
                    List<AbsoluteDate> dates = new ArrayList<>();
                    for (int i = 0; i < n; i++) dates.add(tle.getDate().shiftedBy(i % 5 == 0 ? 43200.0 * r.nextInt(-20, 21) : (r.nextDouble() * 2 - 1) * 86400 * (i % 2 == 0 ? 30 : 2)));
                    if (r.nextBoolean()) Collections.sort(dates);
                    TLEPropagator java = TLEPropagator.selectExtrapolator(tle, teme);
                    if (java instanceof DeepSDP4) deep++;
                    try (Arena arena = Arena.ofConfined(); RustTles rust = new RustTles(ctx, List.of(tle))) {
                        MemorySegment out = arena.allocate(JAVA_DOUBLE, 6L * n);
                        rust.propagate(RustTles.epochs(arena, dates), n, out, 1);
                        for (int i = 0; i < n; i++) {
                            points++;
                            double[] want = new double[6];
                            try {
                                PVCoordinates pv = java.getPVCoordinates(dates.get(i));
                                System.arraycopy(pv.getPosition().toArray(), 0, want, 0, 3);
                                System.arraycopy(pv.getVelocity().toArray(), 0, want, 3, 3);
                            } catch (OrekitException e) { Arrays.fill(want, Double.NaN); rejected++; }
                            for (int j = 0; j < 6; j++) {
                                double got = out.getAtIndex(JAVA_DOUBLE, 6L * i + j);
                                if (!MathParity.same(want[j], got)) {
                                    if (bad++ == 0) first = "\n first: " + tle + "\n t=" + dates.get(i).durationFrom(tle.getDate()) + " value " + j + " java=" + want[j] + " rust=" + got;
                                }
                            }
                        }
                    }
                }
                failures += bad;
                System.out.printf("%-4s %-15s %,d satellites (%,d deep space), %,d points, %,d rejected by both, %,d values differ%s%n",
                    bad == 0 ? "PASS" : "FAIL", Satellites.KINDS[kind], tles.size(), deep, points, rejected, bad, first);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
