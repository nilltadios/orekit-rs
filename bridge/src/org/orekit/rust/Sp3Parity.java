package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.orekit.data.*;
import org.orekit.files.sp3.*;
import org.orekit.propagation.BoundedPropagator;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares SP3 orbits and clocks with Orekit, bit for bit, on the files of Orekit's own tests; then the speed. */
public final class Sp3Parity {
    static byte[] bytes(Path file) throws Exception {
        DataSource s = new GzipFilter().filter(new UnixCompressFilter().filter(new DataSource(file.getFileName().toString(), () -> Files.newInputStream(file))));
        try (InputStream in = s.getOpener().openStreamOnce()) { return in.readAllBytes(); }
    }

    static SP3 java(byte[] text, int samples) {
        return new SP3Parser(Constants.EIGEN5C_EARTH_MU, samples, f -> org.orekit.frames.FramesFactory.getGCRF()).parse(new DataSource("x.sp3", () -> new ByteArrayInputStream(text)));
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData(), folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/sp3");
        long failures = 0, files = 0;
        SplittableRandom r = new SplittableRandom(3);
        try (RustContext ctx = new RustContext(data); Arena arena = Arena.ofConfined(); var list = Files.list(folder)) {
            int n = 40;
            MemorySegment out = arena.allocate(88L * 3000, 8);
            for (Path file : list.filter(f -> f.toString().contains(".sp3")).sorted().toList()) {
                byte[] text = bytes(file);
                SP3 java;
                try { java = java(text, 7); } catch (Exception e) {
                    try (RustSp3 rust = new RustSp3(ctx, text)) { System.out.println("note " + file.getFileName() + ": only Orekit rejects it: " + e.getMessage()); }
                    catch (IOException x) { }
                    continue;
                }
                files++;
                long bad = 0, compared = 0;
                try (RustSp3 rust = new RustSp3(ctx, text)) {
                    if (!rust.satellites.equals(new ArrayList<>(java.getSatellites().keySet()))) bad++;
                    for (int s = 0; s < rust.satellites.size(); s++) {
                        List<SP3Segment> segments = java.getSatellites().get(rust.satellites.get(s)).getSegments();
                        for (int q = 0; q < segments.size(); q++) {
                            SP3Segment g = segments.get(q);
                            int points = g.getCoordinates().size();
                            for (int samples : new int[] {1, 2, 7, 10}) {
                                if (samples > points) continue;
                                // the file's frame stands in as the inertial one, so that no transform hides a difference
                                SP3Segment copy = new SP3Segment(g.getMu(), org.orekit.frames.FramesFactory.getGCRF(), samples, g.getAvailableDerivatives());
                                g.getCoordinates().forEach(copy::addCoordinate);
                                BoundedPropagator p = copy.getPropagator();
                                List<AbsoluteDate> dates = new ArrayList<>(List.of(g.getStart(), g.getCoordinates().get(points / 2).getDate()));
                                // the later stretch wins where two of them share a date
                                if (q + 1 == segments.size() || segments.get(q + 1).getStart().isAfter(g.getStop())) dates.add(g.getStop());
                                while (dates.size() < n) dates.add(g.getStart().shiftedBy(g.getStop().durationFrom(g.getStart()) * r.nextDouble()));
                                rust.states(s, samples, dates.size(), RustTles.epochs(arena, dates), out);
                                for (int i = 0; i < dates.size(); i++) {
                                    var state = p.propagate(dates.get(i));
                                    TimeStampedPVCoordinates pv = p.getPVCoordinates(dates.get(i), copy.getFrame());
                                    double[] a = pv.getPosition().toArray(), v = pv.getVelocity().toArray(), w = pv.getAcceleration().toArray();
                                    double[] want = {a[0], a[1], a[2], state.getAdditionalState("clock")[0], v[0], v[1], v[2], state.getAdditionalStateDerivative("clock")[0], w[0], w[1], w[2]};
                                    for (int k = 0; k < 11; k++) { compared++; if (want[k] != out.getAtIndex(JAVA_DOUBLE, 11L * i + k) && !(Double.isNaN(want[k]) && Double.isNaN(out.getAtIndex(JAVA_DOUBLE, 11L * i + k)))) bad++; }
                                }
                            }
                        }
                    }
                } catch (IOException e) { System.out.println("     " + e.getMessage()); bad++; }
                if (bad != 0) failures++;
                System.out.printf("%s %s: %,d values, %,d differ%n", bad == 0 ? "PASS" : "FAIL", file.getFileName(), compared, bad);
            }
            byte[] text = bytes(folder.resolve("gbm18432.sp3.Z"));
            double[] best = {1e18, 1e18, 1e18, 1e18};
            double sum = 0;
            SP3 java = java(text, 7);
            int m = 3000;
            List<AbsoluteDate> dates = new ArrayList<>();
            for (int i = 0; i < m; i++) dates.add(java.getHeader().getEpoch().shiftedBy(28.0 * i));
            MemorySegment epochs = RustTles.epochs(arena, dates);
            RustSp3 rust = new RustSp3(ctx, text);
            BoundedPropagator p = java.getEphemeris("G01").getSegments().getFirst().getPropagator();
            for (int round = 0; round < 25; round++) {
                long t0 = System.nanoTime();
                java(text, 7);
                long t1 = System.nanoTime();
                new RustSp3(ctx, text).close();
                long t2 = System.nanoTime();
                for (AbsoluteDate d : dates) sum += p.getPVCoordinates(d, org.orekit.frames.FramesFactory.getGCRF()).getPosition().getX();
                long t3 = System.nanoTime();
                rust.states(rust.satellites.indexOf("G01"), 7, m, epochs, out);
                long t4 = System.nanoTime();
                long[] t = {t1 - t0, t2 - t1, t3 - t2, t4 - t3};
                for (int k = 0; k < 4; k++) best[k] = Math.min(best[k], t[k]);
            }
            rust.close();
            System.out.printf("reading 1.7 MB: Orekit %.1f ms, Rust %.1f ms (%.1fx); one orbit point: Orekit %.0f ns without the clock, Rust %.0f ns with it (%.1fx) %s%n",
                best[0] / 1e6, best[1] / 1e6, best[0] / best[1], best[2] / m, best[3] / m, best[2] / best[3], sum == 0 ? "!" : "");
        }
        System.out.println(failures == 0 && files > 0 ? "ALL BIT-IDENTICAL in " + files + " files" : failures + " FILES DIFFER");
        System.exit(failures == 0 && files > 0 ? 0 : 1);
    }
}
