package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import java.util.zip.*;
import org.orekit.data.*;
import org.orekit.files.sp3.*;
import org.orekit.propagation.BoundedPropagator;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares SP3 orbits and clocks with Orekit, bit for bit, on the files of Orekit's own tests, and files written again, also from copies with other
 * numbers, flags, accuracies and time systems; then the speed.
 */
public final class Sp3Parity {
    static final Pattern MINUTES = Pattern.compile("(\\*.{15})([ \\d]{3})  0\\.0+");

    static byte[] bytes(Path file) throws Exception {
        DataSource s = new GzipFilter().filter(new UnixCompressFilter().filter(new DataSource(file.getFileName().toString(), () -> Files.newInputStream(file))));
        try (InputStream in = s.getOpener().openStreamOnce()) { return in.readAllBytes(); }
    }

    static SP3 java(byte[] text, int samples) {
        return new SP3Parser(Constants.EIGEN5C_EARTH_MU, samples, f -> org.orekit.frames.FramesFactory.getGCRF()).parse(new DataSource("x.sp3", () -> new ByteArrayInputStream(text)));
    }

    /** A file written by Orekit, or why it cannot be. */
    static String written(SP3 file) {
        StringBuilder out = new StringBuilder();
        try { new SP3Writer(out, "x.sp3", DataContext.getDefault().getTimeScales()).write(file); } catch (Exception e) { return "refused"; }
        return out.toString();
    }

    static String written(RustSp3 file) { try { return new String(file.write(), StandardCharsets.UTF_8); } catch (IOException e) { return "refused"; } }

    /** A copy with other digits, flags, accuracies, bases and seconds, mostly one that can be read. */
    static String changed(SplittableRandom r, String text) {
        String[] systems = {"GPS", "GLO", "GAL", "TAI", "UTC", "QZS", "BDT", "IRN", "GMT", "LCL", "ccc", "CCC", "cCc"}, seconds = {" 0.00000000", "59.99999999", "59.999999996", " 7.123456785", "59.999999994999"};
        String system = systems[r.nextInt(systems.length)], second = seconds[r.nextInt(seconds.length)];
        String[] types = {"G ", "M ", "R ", "L ", "E ", "S ", "I ", "C ", "J ", " j", "m "}, used = {"ORBIT", "u+U", "dD+", "SLR", "d"};
        int rate = 1 << r.nextInt(2, 9);
        boolean bases = r.nextInt(8) == 0, all = r.nextInt(3) == 0;
        int odd = r.nextInt(2 * (int) text.lines().filter(l -> l.startsWith("*")).count() + 1);
        StringBuilder out = new StringBuilder();
        for (String line : text.lines().toList()) {
            char kind = line.isEmpty() ? ' ' : line.charAt(0);
            StringBuilder b = new StringBuilder(line);
            if (kind == 'P' || kind == 'V') {
                for (int i = 4; i < b.length(); i++) if (Character.isDigit(b.charAt(i)) && r.nextInt(rate) == 0) b.setCharAt(i, (char) ('0' + r.nextInt(10)));
                if (all) while (b.length() < 80) b.append(' ');
                if (all) for (int[] c : new int[][] {{61, 63}, {64, 66}, {67, 69}, {70, 73}}) b.replace(c[0], c[1], String.format("%" + (c[1] - c[0]) + "s", r.nextInt(20) == 0 ? "" : r.nextInt(-9, c[1] == 73 ? 300 : 40)));
                if (all && kind == 'P') for (int[] c : new int[][] {{74, 'E'}, {75, 'P'}, {78, 'M'}, {79, 'P'}}) b.setCharAt(c[0], r.nextInt(3) == 0 ? (char) c[1] : ' ');
                // clocks with more decimals than the format has
                if (r.nextInt(rate) == 0 && b.length() >= 60) b.replace(46, 60, String.format(Locale.US, "%14.9f", (r.nextInt(-3000, 3000) + (r.nextBoolean() ? 0.9999996 : r.nextDouble()))));
                if (r.nextInt(rate) == 0) b.setLength(r.nextInt(46, b.length() + 1));
            } else if (kind == '#' && line.charAt(1) != '#' || kind == '*') {
                b = new StringBuilder(line.replaceFirst(" 0\\.0+", second));
                if (kind == '#' && r.nextInt(4) == 0) b = new StringBuilder(b.toString().replaceFirst(" ORBIT ", " " + used[r.nextInt(used.length)] + " "));
                // one date with 60 seconds instead of a minute more, or too much, or a minute later than expected
                Matcher minutes = MINUTES.matcher(line);
                if (kind == '*' && odd-- == 0 && minutes.matches()) {
                    int minute = Integer.parseInt(minutes.group(2).trim()), how = r.nextInt(3);
                    if (how == 0 ? minute > 0 : minute < 59) b = new StringBuilder(minutes.group(1) + String.format("%3d", minute + how - 1) + (how == 2 ? "  0.00000000" : " 60.00000000"));
                }
            } else if (line.startsWith("%c") && line.charAt(3) != 'c') b.replace(9, 12, system).replace(3, 5, types[r.nextInt(types.length)]);
            else if (line.startsWith("%f") && bases) b.replace(3, 13, String.format(Locale.US, "%10.7f", 10 * r.nextDouble()));
            else if (line.startsWith("++")) for (int i = 9; i + 3 <= b.length(); i += 3) if (r.nextInt(rate) == 0) b.replace(i, i + 3, String.format("%3d", r.nextInt(-9, 200)));
            out.append(b).append('\n');
        }
        return r.nextInt(4) == 0 ? parted(r, new ArrayList<>(out.toString().lines().toList())) : out.toString();
    }

    /** The same file with one date in two parts, the second 0.2 s later. */
    static String parted(SplittableRandom r, List<String> lines) {
        int[] rows = java.util.stream.IntStream.range(0, lines.size()).filter(i -> lines.get(i).startsWith("P")).toArray(), dates = java.util.stream.IntStream.range(0, lines.size()).filter(i -> lines.get(i).startsWith("*")).toArray();
        int at = rows[r.nextInt(rows.length)];
        String date = lines.get(Arrays.stream(dates).filter(i -> i < at).max().orElseThrow());
        lines.add(at, date.substring(0, 20) + String.format(Locale.US, "%11.8f", Double.parseDouble(date.substring(20).trim()) + 0.2));
        lines.set(0, lines.get(0).replaceFirst("(?<=\\.\\d{1,14}) +\\d+", String.format(" %7d", dates.length + 1)));
        return String.join("\n", lines) + "\n";
    }

    /** Compares copies of a file after reading and writing; the number of those that differ. */
    static long rewritten(RustContext ctx, SplittableRandom r, String name, String text, int copies) throws IOException {
        long bad = 0, files = 0, lines = 0;
        for (int i = 0; i < copies; i++) {
            String copy = changed(r, text), java = null, rust = null, why = "";
            byte[] bytes = copy.getBytes(StandardCharsets.ISO_8859_1);
            SP3 exact = null;
            try { exact = java(bytes, 1); java = written(exact); } catch (Exception e) { why = e.getMessage(); }
            try (RustSp3 file = new RustSp3(ctx, bytes)) {
                rust = written(file);
                if (exact != null && !dates(exact, file, r)) rust = "other dates";
            } catch (IOException e) { }
            // Orekit checks more when it reads
            if (java == null) { if (rust != null && !rust.equals("refused") && bad++ < 3) System.out.println("     only Orekit refuses to read a copy of " + name + ": " + why); continue; }
            files++;
            lines += java.lines().count();
            if (!java.equals(rust) && bad++ < 3) System.out.println("     " + name + " " + i + ": " + difference(java, String.valueOf(rust)));
        }
        System.out.printf("%s %s: %,d changed copies written again, %,d lines, %,d differ%n", bad == 0 && files > 0 ? "PASS" : "FAIL", name, files, lines, bad);
        return files == 0 ? 1 : bad;
    }

    /** Whether both sides have the points of a satellite at the same dates. */
    static boolean dates(SP3 java, RustSp3 rust, SplittableRandom r) {
        if (java.getSatelliteCount() == 0) return true;
        int s = r.nextInt(java.getSatelliteCount());
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(88, 8);
            for (SP3Segment segment : java.getSatellites().get(rust.satellites.get(s)).getSegments()) for (SP3Coordinate c : segment.getCoordinates()) {
                rust.states(s, 1, 1, RustTles.epochs(arena, List.of(c.getDate())), out);
                double x = out.get(JAVA_DOUBLE, 0);
                if (x != c.getPosition().getX() && c.getDate().isBefore(segment.getStop())) return false;
            }
        }
        return true;
    }

    static String difference(String java, String rust) {
        String[] a = java.split("\n", -1), b = rust.split("\n", -1);
        int k = 0;
        while (k < Math.min(a.length, b.length) && a[k].equals(b[k])) k++;
        return "line " + (k + 1) + ": Orekit [" + (k < a.length ? a[k] : "") + "], Rust [" + (k < b.length ? b[k] : "") + "]";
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
                // one epoch more or less than there are
                for (int more : new int[] {1, -1}) {
                    byte[] wrong = new String(text, StandardCharsets.ISO_8859_1).replaceFirst("(?<=\\.\\d{1,14}) +\\d+(?= +\\S)", String.format(" %7d", java.getHeader().getNumberOfEpochs() + more)).getBytes(StandardCharsets.ISO_8859_1);
                    boolean read = false;
                    try { java(wrong, 7); read = true; } catch (Exception e) { }
                    try (RustSp3 rust = new RustSp3(ctx, wrong)) { if (!read) { bad++; System.out.println("     read with a wrong number of epochs"); } } catch (IOException e) { if (read) bad++; }
                    compared++;
                }
                String again = written(java);
                try (RustSp3 rust = new RustSp3(ctx, text)) { compared++; if (!again.equals(written(rust))) { bad++; System.out.println("     written: " + difference(again, written(rust))); } } catch (IOException e) { }
                if (text.length < 40_000 && !again.equals("refused") && rewritten(ctx, r, file.getFileName().toString(), new String(text, StandardCharsets.ISO_8859_1), 100) != 0) failures++;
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
