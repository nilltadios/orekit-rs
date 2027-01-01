package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Rotation;
import org.orekit.data.DataSource;
import org.orekit.files.sinex.orbex.*;
import org.orekit.frames.*;
import org.orekit.gnss.PredefinedTimeSystem;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares ORBEX files read by Rust with those of Orekit's OrbexParser, bit for bit: the files of Orekit's tests, and many with other digits, time systems and units, or damaged. */
public final class OrbexParity {
    /** Reasons why only Rust refuses a file: Orekit loses data there without a message. */
    static final List<String> STRICTER = List.of("not a date", "cannot read the record", "a value that is there twice", "a rate without its value", "has no %END_ORBEX", "there twice or after the data", "an ORBEX file");

    static String orekit(byte[] file) {
        String[] frame = {null};
        Orbex f = new OrbexParser(name -> { frame[0] = name; return FramesFactory.getGCRF(); }, PredefinedTimeSystem::parseTimeSystem, TimeScalesFactory.getTimeScales())
            .parse(new DataSource("file", () -> new ByteArrayInputStream(file)));
        CrdParity.Lines l = new CrdParity.Lines();
        Description d = f.getDescription();
        l.add("version", f.getVersion(), d.epochInterval());
        List<?> types = d.recordTypes();
        Map<String, String> texts = new TreeMap<>();
        texts.put("CONTACT", d.contact()); texts.put("COORD_SYSTEM", frame[0]); texts.put("CREATED_BY", d.createdBy()); texts.put("DESCRIPTION", d.description()); texts.put("FRAME_TYPE", d.frameType());
        texts.put("INPUT_DATA", d.inputData()); texts.put("LIST_OF_REC_TYPES", types == null ? null : types.stream().map(Object::toString).collect(Collectors.joining(" ")));
        texts.put("ORBIT_TYPE", d.orbitType()); texts.put("ORBIT_XYZ_REFERENCE", d.orbitReference()); texts.put("TIME_SYSTEM", d.timeSystem() == null ? null : d.timeSystem().getKey());
        texts.forEach((name, text) -> { if (text != null) l.add(name, String.join(" ", text.trim().split("\\s+"))); });
        if (f.getCreationDate() != null) l.add("created", f.getCreationDate());
        if (f.getFileEpochStartTime() != null) l.add("start", f.getFileEpochStartTime());
        if (f.getFileEpochEndTime() != null) l.add("end", f.getFileEpochEndTime());
        for (Data s : f.getData().values().stream().sorted(Comparator.comparing(s -> s.satId().toString())).toList()) {
            l.add("satellite", s.satId(), s.description());
            for (var p : s.orbit()) l.add("state", p.getDate(), p.getPosition().getX(), p.getPosition().getY(), p.getPosition().getZ(), p.getVelocity().getX(), p.getVelocity().getY(), p.getVelocity().getZ());
            for (var c : s.clock()) l.add("clock", c.getDate(), c.getBias(), c.getRate());
            for (var a : s.attitude()) { Rotation q = a.getRotation(); l.add("attitude", ((TimeStampedAngularCoordinates) a).getDate(), q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()); }
        }
        return l.all.toString();
    }

    /** Other digits in the records, another time system and other units. */
    static byte[] changed(SplittableRandom r, byte[] file) {
        String[] prefixes = {"", "KILO", "DECI", "CENTI", "MILLI", "MICRO", "NANO", "PICO", "MEGA", "Nano"}, systems = {"GPS", "GLO", "GAL", "TAI", "UTC", "QZS", "BDT", "IRN", "GMT", "LCL"};
        StringBuilder out = new StringBuilder();
        int rate = 1 << r.nextInt(1, 9);
        for (String line : new String(file, StandardCharsets.UTF_8).lines().toList()) {
            String unit = prefixes[r.nextInt(prefixes.length)];
            if (line.startsWith(" TIME_SYSTEM ")) line = line.substring(0, 21) + systems[r.nextInt(systems.length)];
            else if (line.contains("UNITS ") && line.startsWith(" ")) line = line.substring(0, 21) + unit + (line.contains("SVCLK") ? "SECOND" : "METERS") + (line.contains("RATE") || line.contains("VEL") ? "/SEC" : "");
            else if (line.matches("( [A-Z]{3} [A-Z]\\d\\d|##).*")) {
                char[] c = line.toCharArray();
                for (int i = line.startsWith("##") ? 22 : 23; i < c.length - (line.startsWith("##") ? 4 : 0); i++) if (Character.isDigit(c[i]) && r.nextInt(rate) == 0) c[i] = (char) ('0' + r.nextInt(10));
                line = new String(c);
            }
            out.append(line).append('\n');
        }
        return out.toString().getBytes(StandardCharsets.UTF_8);
    }

    /** The seconds of the last date with an exponent: Orekit skips such a line, and takes what follows for the date before. */
    static byte[] exponent(byte[] file) {
        return new String(file, StandardCharsets.UTF_8).replaceFirst("(?s)(.*\n## [^\n]*\\.\\d+)\\d{4}( +\\d+)", "$1e000$2").getBytes(StandardCharsets.UTF_8);
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        Path data = Setup.orekitData(), folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/sinex/orbex");
        SplittableRandom r = Seeds.random(1);
        long failures = 0;
        try (RustContext ctx = new RustContext(data); var files = Files.list(folder)) {
            for (Path path : files.sorted().toList()) {
                byte[] original = Files.readAllBytes(path);
                long values = 0, bad = 0;
                Map<String, Integer> outcomes = new TreeMap<>();
                for (int i = 0; i <= n; i++) {
                    byte[] file = i == 0 ? original : i == 1 ? exponent(original) : i == 3 ? new String(original, StandardCharsets.UTF_8).replaceFirst("(\n LIST_OF_REC_TYPES +)[A-Z][^\n]*", "$1").getBytes(StandardCharsets.UTF_8) : i % 2 == 0 ? changed(r, original) : EphemerisFileParity.damaged(original, r, 400);
                    String java = null, rust = null, why = "";
                    Exception thrown = null;
                    try { java = orekit(file); } catch (RuntimeException e) { thrown = e; }
                    try { rust = RustOrbex.text(ctx, file); } catch (IOException e) { why = e.getMessage(); }
                    String reason = why;
                    boolean stricter = STRICTER.stream().anyMatch(reason::contains);
                    // Orekit must skip the line that Rust cannot read; nothing else may be wrong in the files of the tests
                    if (java != null && (reason.contains("cannot read the record") || reason.contains("not a date: ##"))) try { stricter = java.equals(orekit(EphemerisFileParity.withoutLine(file, reason))); } catch (RuntimeException e) { stricter = false; }
                    // only for a file without a second line, which is empty for Orekit
                    else if (java != null && reason.contains("not the second line")) stricter = java.equals(orekit(Arrays.copyOf(file, new String(file, StandardCharsets.ISO_8859_1).indexOf('\n') + 1)));
                    // Orekit reads units with too large numbers wrongly
                    else if (java != null && reason.contains("unknown unit")) stricter = reason.matches("(?s).*\\d{10}.*");
                    else if (i == 0) stricter = false;
                    outcomes.merge(java == null ? rust == null ? "refused by both" : "refused by Orekit only" : rust == null ? "refused by Rust only" : "read by both", 1, Integer::sum);
                    if (java == null && rust == null) {
                        String difference = RustErrors.difference(thrown, ctx, "file", true);
                        if (difference != null && bad++ < 3) System.out.println("  " + path.getFileName() + " " + i + ": " + difference);
                        continue;
                    }
                    if (java != null && rust == null && stricter) continue;
                    String[] a = String.valueOf(java).split("[|\n]", -1), b = String.valueOf(rust).split("[|\n]", -1);
                    values += a.length;
                    if (java != null && java.equals(rust)) continue;
                    int k = 0;
                    while (k < Math.min(a.length, b.length) && a[k].equals(b[k])) k++;
                    if (bad++ < 3) System.out.printf("  %s %d, value %d after %s: Orekit %s, Rust %s %s%n", path.getFileName(), i, k, Arrays.toString(Arrays.copyOfRange(a, Math.max(0, k - 4), k)), k < a.length ? a[k] : "", k < b.length ? b[k] : "", why);
                }
                failures += bad;
                System.out.printf("%-4s %s: %s, %,d values, %d files differ%n", bad == 0 ? "PASS" : "FAIL", path.getFileName(), outcomes, values, bad);
            }
        }
        System.out.println(RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
