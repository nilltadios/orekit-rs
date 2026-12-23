package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.orekit.files.rinex.clock.*;
import org.orekit.files.rinex.observation.*;
import org.orekit.files.rinex.section.*;
import org.orekit.gnss.*;
import org.orekit.time.*;
import org.orekit.time.clocks.PolynomialClockModel;
import org.orekit.utils.formatting.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares written RINEX files with those of Orekit, byte for byte; then the speed. */
public final class RinexWriterParity {
    static SplittableRandom R = new SplittableRandom(41);
    static RustContext ctx;
    static long compared, differ, failures, bytes;
    static final Map<String, String> found = new LinkedHashMap<>();
    /** How many files both wrote, and both refused to write or to read. */
    static int written, refused, unread;
    static final Set<String> reasons = new TreeSet<>();

    static void fail(String where, String what) { differ++; if (found.size() < 12) found.putIfAbsent(where, what); }

    static void report(String what) {
        if (differ != 0 || compared == 0) failures++;
        System.out.printf("%s %s: %,d compared, %,d differ%n", differ == 0 && compared > 0 ? "PASS" : "FAIL", what, compared, differ);
        found.forEach((where, difference) -> System.out.println("     " + where + ": " + difference));
        found.clear();
        compared = differ = 0;
    }

    static void reportFiles(String what, int fewest) {
        if (written < fewest) { failures++; System.out.println("FAIL only " + written + " files were written"); }
        report(String.format("%s, %d written (%.1f MB), %d refused by both, %d not read", what, written, bytes / 1e6, refused, unread));
        written = refused = unread = 0;
        bytes = 0;
    }

    static boolean chance(int n) { return R.nextInt(n) == 0; }
    static <T> T pick(List<T> list) { return list.get(R.nextInt(list.size())); }

    interface Write { byte[] run() throws IOException; }

    /** Both sides write a file: the bytes must be the same, or both must refuse. */
    static void both(String name, Write java, Write rust) {
        byte[] want = null, got = null;
        String why = "", reason = "";
        try { want = java.run(); } catch (IOException | RuntimeException e) { why = e.toString(); }
        try { got = rust.run(); } catch (IOException e) { reason = e.getMessage(); }
        compared++;
        if (want == null && got == null) { refused++; reasons.add(reason.replaceAll("\"[^\"]*\"|\\d+", "*")); return; }
        if (want == null) { fail(name, "only Orekit refuses it: " + why); return; }
        if (got == null) { fail(name, "only Rust refuses it: " + reason); return; }
        written++;
        bytes += want.length;
        int at = Arrays.mismatch(want, got);
        if (at < 0) return;
        String[] a = new String(want, StandardCharsets.UTF_8).split("\n", -1), b = new String(got, StandardCharsets.UTF_8).split("\n", -1);
        int line = 0;
        while (line < a.length && line < b.length && a[line].equals(b[line])) line++;
        fail(name, "line " + (line + 1) + "\n       [" + (line < a.length ? a[line] : "") + "]\n       [" + (line < b.length ? b[line] : "") + "]");
    }

    /** Puts a map of a header, whose order depends on the memory addresses in Orekit, into the order that Rust uses. */
    @SuppressWarnings("unchecked")
    static <K, V> void order(Class<?> owner, String name, Object header, List<K> keys) {
        try {
            Field field = owner.getDeclaredField(name);
            field.setAccessible(true);
            Map<K, V> map = (Map<K, V>) field.get(header), ordered = new LinkedHashMap<>();
            for (K key : keys) if (map.containsKey(key)) ordered.put(key, map.get(key));
            if (ordered.size() != map.size()) throw new IllegalStateException(keys + " and " + map.keySet());
            field.set(header, ordered);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    static List<SatelliteSystem> systems(RustGnssFiles rust) {
        return rust.records().stream().filter(r -> r.getFirst().equals("types")).map(r -> SatelliteSystem.parseSatelliteSystem(r.get(1))).toList();
    }

    static void observations(String name, String text, List<Double> versions) {
        RinexObservation java;
        String why = "";
        try { java = GnssFilesParity.Observations.java(text); } catch (RuntimeException e) { java = null; why = e.toString(); }
        try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.OBSERVATIONS, text.getBytes(StandardCharsets.UTF_8))) {
            if (java == null) { fail(name, "only Orekit cannot read it: " + why); return; }
            order(RinexObservationHeader.class.getSuperclass(), "mapTypeObs", java.getHeader(), systems(rust));
            order(RinexObservationHeader.class, "nbObsPerSat", java.getHeader(), rust.records().stream().filter(r -> r.getFirst().equals("count"))
                .map(r -> GnssFilesParity.Stations.satellite(r.get(1))).distinct().toList());
            for (double version : versions) {
                AbsoluteDate reference = java.getHeader().getTFirstObs().shiftedBy(R.nextDouble(-1e4, 1e4));
                double[] clock = R.doubles(R.nextInt(4), -1, 1).toArray();
                for (int i = 0; i < clock.length; i++) clock[i] *= new double[] {1, 1e-5, 1e-10}[i];
                java.getHeader().setFormatVersion(version);
                rust.setVersion(version);
                RinexObservation file = java;
                both(name + " as version " + version, () -> {
                    StringBuilder out = new StringBuilder();
                    try (RinexObservationWriter w = new RinexObservationWriter(out, "x")) {
                        if (clock.length > 0) w.setReceiverClockModel(new PolynomialClockModel(reference, "", clock));
                        w.writeCompleteFile(file);
                    }
                    return out.toString().getBytes(StandardCharsets.UTF_8);
                }, () -> rust.write(ctx, reference, clock));
            }
        } catch (IOException e) { unread++; }
    }

    static void clocks(String name, String text, List<Double> versions) {
        RinexClock java;
        try { java = GnssFilesParity.Clocks.java(text); } catch (RuntimeException e) { java = null; }
        try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.CLOCKS, text.getBytes(StandardCharsets.UTF_8))) {
            if (java == null) { fail(name, "only Orekit cannot read it"); return; }
            order(RinexClockHeader.class, "systemObservationTypes", java.getHeader(), systems(rust));
            for (double version : versions) {
                java.getHeader().setFormatVersion(version);
                rust.setVersion(version);
                RinexClock file = java;
                both(name + " as version " + version, () -> {
                    StringBuilder out = new StringBuilder();
                    try (RinexClockWriter w = new RinexClockWriter(out, "x")) { w.writeCompleteFile(file); }
                    return out.toString().getBytes(StandardCharsets.UTF_8);
                }, () -> rust.write(ctx, null));
            }
        } catch (IOException e) { unread++; }
    }

    static final List<Double> OBSERVATION_VERSIONS = List.of(2.00, 2.10, 2.11, 2.12, 2.20, 3.00, 3.01, 3.02, 3.03, 3.04, 3.05, 4.00, 4.01, 4.02), CLOCK_VERSIONS = List.of(2.00, 3.00, 3.01, 3.02, 3.04);

    static String line(String contents, int end, String label) { return String.format("%-" + end + "s%s%n", contents, label); }
    static String line(String contents, String label) { return line(contents, 60, label); }
    static String word(int most) {
        StringBuilder s = new StringBuilder();
        for (int n = R.nextInt(most + 1); n > 0; n--) s.append("abcXYZ0123-_/. \u00e9".charAt(R.nextInt(16)));
        return s.toString();
    }
    static String day() {
        String zone = pick(List.of("UTC", "GPS", "LCL", "", "GMT"));
        int y = R.nextInt(1981, 2060), m = R.nextInt(1, 13), d = R.nextInt(1, 29), h = R.nextInt(24), min = R.nextInt(60), s = R.nextInt(60);
        return chance(12) ? word(20) : chance(2) ? String.format("%04d%02d%02d %02d%02d%02d %s", y, m, d, h, min, s, zone)
            : String.format("%02d-%s-%02d %02d:%02d %s", d, Month.getMonth(m).getCapitalizedAbbreviation(), y % 100, h, min, zone);
    }
    static String program() { return String.format("%-20s%-20s%-20.20s", word(19), word(19), day()); }
    static String date(AbsoluteDate date, TimeScale scale, String format) {
        DateTimeComponents c = date.getComponents(scale);
        return String.format(format, c.getDate().getYear(), c.getDate().getMonth(), c.getDate().getDay(), c.getTime().getHour(), c.getTime().getMinute(), Math.floor(c.getTime().getSecond() * 1e7) / 1e7);
    }

    static final Map<Character, List<String>> TYPES = Map.of('G', List.of("C1C", "L1C", "D1C", "S1C", "C2W", "L2W", "S2W", "C5Q", "L5Q", "C1P", "C2P", "L1P", "C2C", "C2L", "L2L", "S2L"), 'R', List.of("C1C", "L1C", "S1C", "C2P", "L2P", "S2P", "C1P", "C3Q"),
        'E', List.of("C1X", "L1X", "S1X", "C5X", "L5X", "C7X", "C8X"), 'C', List.of("C2I", "L2I", "S2I", "C7I", "L7I", "C6I"), 'J', List.of("C1C", "L1C", "C2L", "C5Q"), 'S', List.of("C1C", "L1C", "S1C", "C5I"), 'I', List.of("C5A", "L5A", "C9A"));
    static final List<String> OLD = List.of("C1", "L1", "L2", "P1", "P2", "D1", "D2", "S1", "S2", "C2", "C5", "L5", "S5", "D5");

    static String value(double x) { return String.format("%14.3f", chance(9) ? 0.0 : x); }

    static String xyz(double size) { return String.format("%14.4f%14.4f%14.4f", R.nextDouble(-size, size), chance(6) ? 0.0 : R.nextDouble(-size, size), R.nextDouble(-size, size)); }

    /** An observation file with most lines that a header can have. */
    static String randomObservations() {
        double version = pick(OBSERVATION_VERSIONS);
        boolean old = version < 3;
        List<Character> systems = new ArrayList<>(List.of('G', 'R', 'E', 'C', 'J', 'S', 'I'));
        Collections.shuffle(systems, new Random(R.nextLong()));
        char system = chance(2) ? 'M' : systems.getFirst();
        systems = systems.subList(0, system != 'M' ? 1 : R.nextInt(1, 8));
        TimeScales scales = TimeScalesFactory.getTimeScales();
        String scaleName = switch (system) { case 'M', 'S' -> pick(List.of("GPS", "GLO", "BDT", "GAL")); case 'R' -> "GLO"; case 'C' -> "BDT"; default -> "GPS"; };
        TimeScale scale = scaleName.equals("GLO") ? scales.getGLONASS() : scaleName.equals("BDT") ? scales.getBDT() : scales.getGPS();
        AbsoluteDate start = chance(4) ? new AbsoluteDate(2016, 12, 31, 23, 59, 30.0, scales.getUTC()).shiftedBy(chance(2) ? -10800 : 0) : new AbsoluteDate(R.nextInt(1995, 2030), R.nextInt(1, 13), R.nextInt(1, 29), 23, 59, R.nextInt(60), scales.getGPS());
        double interval = pick(List.of(1.0, 30.0, 0.1, 15.0));
        int epochs = R.nextInt(1, 6);
        StringBuilder s = new StringBuilder();
        List<String> h = new ArrayList<>();
        s.append(line(String.format(Locale.US, "%9.2f           OBSERVATION DATA    %c", version, system), "RINEX VERSION / TYPE"));
        h.add(line(program(), "PGM / RUN BY / DATE"));
        h.add(line(word(60), "MARKER NAME"));
        if (chance(2)) h.add(line(word(20), "MARKER NUMBER"));
        if (chance(2) || version >= 2.2) h.add(line(word(20), "MARKER TYPE"));
        h.add(line(String.format("%-20s%-40s", word(20), word(40)), "OBSERVER / AGENCY"));
        h.add(line(String.format("%-20s%-20s%-20s", word(20), word(20), word(20)), "REC # / TYPE / VERS"));
        h.add(line(String.format("%-20s%-20s", word(20), word(20)), "ANT # / TYPE"));
        h.add(line(xyz(1e7), "APPROX POSITION XYZ"));
        h.add(line(xyz(10), "ANTENNA: DELTA H/E/N"));
        if (chance(3)) h.add(line(xyz(10), "ANTENNA: DELTA X/Y/Z"));
        if (chance(3)) h.add(line(xyz(1), "ANTENNA: B.SIGHT XYZ"));
        if (chance(3)) h.add(line(xyz(1), "CENTER OF MASS: XYZ"));
        if (!old) {
            if (chance(3)) h.add(line(String.format("%c %3s%9.4f%14.4f%14.4f", systems.getFirst(), pick(TYPES.get(systems.getFirst())), R.nextDouble(-1, 1), R.nextDouble(-1, 1), R.nextDouble(-1, 1)), "ANTENNA: PHASECENTER"));
            if (chance(3)) h.add(line(String.format("%14.4f", R.nextDouble(-360, 360)), "ANTENNA: ZERODIR AZI"));
            if (chance(3)) h.add(line(xyz(1), "ANTENNA: ZERODIR XYZ"));
            if (chance(2)) h.add(line(pick(List.of("DBHZ", "")), "SIGNAL STRENGTH UNIT"));
            for (int n = R.nextInt(3); n > 0; n--) h.add(line(String.format("%c %-17s %-40s", pick(systems), word(17), word(40)), pick(List.of("SYS / DCBS APPLIED", "SYS / PCVS APPLIED"))));
            if (chance(2)) {
                StringBuilder b = new StringBuilder();
                for (String t : List.of("C1C", "C1P", "C2C", "C2P")) b.append(chance(4) ? "             " : String.format(" %s %8.3f", t, R.nextDouble(-999, 999)));
                h.add(line(b.toString(), "GLONASS COD/PHS/BIS"));
            }
            if (chance(2)) {
                int n = R.nextInt(25);
                StringBuilder b = new StringBuilder(String.format("%3d", n));
                for (int i = 0; i < n; i++) { if (i > 0 && i % 8 == 0) b.append('\n').append("   "); b.append(String.format(" R%02d %2d", i + 1, R.nextInt(-7, 7))); }
                h.add(Arrays.stream(b.toString().split("\n")).map(l -> line(l, "GLONASS SLOT / FRQ #")).collect(Collectors.joining()));
            }
        }
        if (version >= 4) for (String label : List.of("DOI", "LICENSE OF USE", "STATION INFORMATION")) if (chance(2)) h.add(line(word(60), label));
        if (chance(2)) h.add(line(String.format(Locale.US, "%10.3f", interval), "INTERVAL"));
        if (chance(2)) h.add(line(String.format("%6d", R.nextInt(2)), "RCV CLOCK OFFS APPL"));
        if (chance(2)) h.add(line(String.format("%6d%6d%6d%6d", R.nextInt(30), R.nextInt(30), R.nextInt(3000), R.nextInt(8)), "LEAP SECONDS"));
        if (chance(3)) h.add(line(String.format("%6d", R.nextInt(60, 90)), "# OF SATELLITES"));
        Collections.shuffle(h, new Random(R.nextLong()));
        // the first program line stays, since the format is that of the version
        Map<Character, List<String>> types = new LinkedHashMap<>();
        if (old) {
            List<String> own = new ArrayList<>(OLD);
            Collections.shuffle(own, new Random(R.nextLong()));
            own = own.subList(0, R.nextInt(1, own.size()));
            types.put(system, own);
            StringBuilder b = new StringBuilder(String.format("%6d", own.size()));
            for (int i = 0; i < own.size(); i++) { if (i > 0 && i % 9 == 0) b.append('\n').append("      "); b.append(String.format("%6s", own.get(i))); }
            for (String l : b.toString().split("\n")) h.add(line(l, "# / TYPES OF OBSERV"));
            if (chance(2)) h.add(line(String.format("%6d%6d%6s", pick(List.of(1, 10, 100, 1000)), 1, own.getFirst()), "OBS SCALE FACTOR"));
        } else for (char c : systems) {
            List<String> own = new ArrayList<>(TYPES.get(c));
            Collections.shuffle(own, new Random(R.nextLong()));
            own = own.subList(0, R.nextInt(1, own.size() + 1));
            types.put(c, own);
            StringBuilder b = new StringBuilder(String.format("%c  %3d", c, own.size()));
            for (int i = 0; i < own.size(); i++) { if (i > 0 && i % 13 == 0) b.append('\n').append("      "); b.append(" ").append(own.get(i)); }
            for (String l : b.toString().split("\n")) h.add(line(l, "SYS / # / OBS TYPES"));
        }
        if (!old) for (char c : systems) {
            List<String> own = types.get(c);
            for (int n = R.nextInt(3); n > 0; n--) {
                int k = R.nextInt(Math.min(own.size(), 12) + 1);
                h.add(line(String.format("%c %4d  %2s%s", c, pick(List.of(1, 10, 100, 1000)), k == 0 ? "" : k, k == 0 ? "" : " " + String.join(" ", own.subList(0, k))), "SYS / SCALE FACTOR"));
            }
            if (chance(3)) {
                int k = R.nextInt(23);
                StringBuilder b = new StringBuilder(String.format("%c %s %8.5f  %2s", c, chance(20) ? "   " : own.getFirst(), R.nextDouble(-1, 1), k == 0 ? "" : k));
                for (int i = 0; i < k; i++) { if (i > 0 && i % 10 == 0) b.append('\n').append(" ".repeat(18)); b.append(String.format(" %c%02d", c, i + 1)); }
                for (String l : b.toString().split("\n")) h.add(line(l, "SYS / PHASE SHIFT"));
            }
        }
        if (chance(2) && (!old || system != 'M')) for (int prn = 1; prn < 4; prn++) {
            char c = pick(new ArrayList<>(types.keySet()));
            StringBuilder b = new StringBuilder(String.format("   %c%02d", c, prn));
            for (int i = 0; i < types.get(c).size(); i++) { if (i > 0 && i % 9 == 0) b.append('\n').append("      "); b.append(chance(4) ? "      " : String.format("%6d", R.nextInt(100000))); }
            for (String l : b.toString().split("\n")) h.add(line(l, "PRN / # OF OBS"));
        }
        String place = "  %4d  %4d  %4d  %4d  %4d%13.7f     " + scaleName;
        h.add(line(date(start, scale, place), "TIME OF FIRST OBS"));
        AbsoluteDate end = start.shiftedBy(interval * epochs);
        if (chance(2)) h.add(line(date(end, scale, place), "TIME OF LAST OBS"));
        for (int n = R.nextInt(4); n > 0; n--) h.add(R.nextInt(h.size() + 1), "");
        for (String l : h) s.append(l.isEmpty() ? line(word(60), "COMMENT") : l);
        s.append(line("", "END OF HEADER"));
        for (int k = 0; k < epochs; k++) {
            // near the end of a second, a minute, or in the middle
            double inside = chance(3) ? 0 : pick(List.of(1e-7, 0.5, 0.999, 3e-7, 0.9999999));
            AbsoluteDate date = start.shiftedBy(interval * k + (inside < 0.01 * interval ? inside : 0));
            double offset = chance(2) ? 0 : R.nextDouble(-1e-3, 1e-3) * (chance(4) ? 1e-7 : 1);
            if (chance(6)) s.append(old ? "                            4  1\n" : ">                              4  1\n").append(line(old ? "event" : pick(systems) + "01", "COMMENT"));
            List<String> satellites = new ArrayList<>();
            for (int n = R.nextInt(1, 30); n > 0; n--) satellites.add(String.format("%c%02d", pick(systems), n));
            int flag = chance(8) ? 1 : 0;
            if (old) {
                s.append(date(date, scale, "%d").isEmpty() ? "" : oldDate(date, scale)).append(String.format("  %d%3d", flag, satellites.size()));
                for (int i = 0; i < satellites.size(); i++) {
                    if (i > 0 && i % 12 == 0) { if (i == 12 && offset != 0) s.append(String.format("%12.9f", offset)); s.append("\n").append(" ".repeat(32)); }
                    s.append(satellites.get(i));
                }
                if (satellites.size() <= 12 && offset != 0) s.append(" ".repeat(3 * (12 - satellites.size()))).append(String.format("%12.9f", offset));
                s.append('\n');
            } else s.append(date(date, scale, "> %04d %02d %02d %02d %02d%11.7f")).append(String.format("  %d%3d", flag, satellites.size())).append(offset == 0 ? "" : String.format("      %15.12f", offset)).append('\n');
            for (String satellite : satellites) {
                List<String> own = types.get(old ? system : satellite.charAt(0));
                StringBuilder b = new StringBuilder(old ? "" : satellite);
                for (int i = 0; i < own.size(); i++) {
                    if (old && i > 0 && i % 5 == 0) b.append('\n');
                    double size = pick(List.of(1.0, 60.0, 2.5e7, 1.4e8, 9e8));
                    b.append(chance(5) ? "              " : value(R.nextDouble(-size, size))).append(chance(2) ? " " : "" + R.nextInt(10)).append(chance(2) ? " " : "" + R.nextInt(10));
                }
                s.append(b).append('\n');
            }
        }
        return s.toString();
    }

    static String oldDate(AbsoluteDate date, TimeScale scale) {
        String full = date(date, scale, "%04d %2d %2d %2d %2d%11.7f");
        return " " + full.substring(2);
    }

    /** A clock file with most lines that a header can have. */
    static String randomClocks() {
        double version = pick(CLOCK_VERSIONS);
        boolean wide = version >= 3.04;
        int end = wide ? 65 : 60;
        String gap = wide ? "  " : " ";
        StringBuilder s = new StringBuilder();
        char system = pick(List.of('G', 'M', 'R', 'E', ' '));
        s.append(line(String.format(Locale.US, wide ? "%4.2f                 CLOCK DATA           %c" : "%9.2f           CLOCK DATA          %c", version, system), end, "RINEX VERSION / TYPE"));
        List<String> h = new ArrayList<>();
        if (!chance(6)) h.add(line(wide ? String.format("%-21s%-21s%-21.21s", word(19), word(19), day()) : program(), end, "PGM / RUN BY / DATE"));
        for (int n = R.nextInt(4); n > 0; n--) h.add(line(word(60), end, "COMMENT"));
        if (chance(2)) h.add(line(String.format("%6d", R.nextInt(40)), end, "LEAP SECONDS"));
        if (chance(2) && wide) h.add(line(String.format("%6d", R.nextInt(30)), end, "LEAP SECONDS GNSS"));
        for (int n = R.nextInt(3); n > 0; n--) h.add(line(String.format("%c%s%-17s%s%-40s", chance(8) ? ' ' : 'G', gap, word(wide ? 16 : 17), gap, word(40)), end, pick(List.of("SYS / DCBS APPLIED", "SYS / PCVS APPLIED"))));
        if (chance(2)) h.add(line("     2    AS    AR", end, "# / TYPES OF DATA"));
        if (chance(3)) h.add(line("USNO 40451S003", end, "STATION NAME / NUM"));
        if (chance(3)) h.add(line(word(end), end, "STATION CLK REF"));
        if (chance(2)) h.add(line(String.format("%-3s  %-55s", word(3), word(55)), end, "ANALYSIS CENTER"));
        AbsoluteDate start = new AbsoluteDate(R.nextInt(1995, 2030), R.nextInt(1, 13), R.nextInt(1, 29), 23, 59, R.nextInt(60), TimeScalesFactory.getGPS());
        String scaleName = pick(List.of("GPS", "UTC", "TAI", "GLO", "GAL", "BDT", "QZS", "IRN"));
        List<String> body = new ArrayList<>();
        if (version >= 3) h.add(line("   " + scaleName, end, "TIME SYSTEM ID"));
        for (char c : List.of('G', 'E', 'R')) if (chance(2)) {
            int n = R.nextInt(1, 30), most = wide ? 14 : 13;
            StringBuilder b = new StringBuilder(String.format("%c  %3d", c, n));
            for (int i = 0; i < n; i++) { if (i % most == 0) { if (i > 0) b.append("\n      "); if (wide) b.append("  "); } b.append(wide ? "" : " ").append(pick(TYPES.get(c))).append(wide ? " " : ""); }
            for (String l : b.toString().split("\n")) h.add(line(l, end, "SYS / # / OBS TYPES"));
        }
        String place = "%04d %02d %02d %02d %02d%10.6f";
        for (int n = R.nextInt(4); n > 0; n--) {
            AbsoluteDate a = start.shiftedBy(R.nextInt(5) * 1000.5), b = a.shiftedBy(R.nextInt(1, 5) * 1000.5);
            int k = R.nextInt(1, 4);
            h.add(line(String.format("%6d", k) + (chance(4) ? "" : " " + date(a, TimeScalesFactory.getGPS(), place) + gap + date(b, TimeScalesFactory.getGPS(), place)), end, "# OF CLK REF"));
            for (int i = 0; i < k; i++) h.add(line(String.format(wide ? "%-9s %-20s               %s" : "%-4s %-20s               %s", word(4), word(20), chance(3) ? "" : number()), end, "ANALYSIS CLK REF"));
        }
        List<String> names = new ArrayList<>();
        int n = R.nextInt(6);
        if (n > 0) {
            h.add(line(String.format("%6d    IGS%02d", n, pick(List.of(5, 8, 14))), end, "# OF SOLN STA / TRF"));
            for (int i = 0; i < n; i++) {
                String name = "ST" + (char) ('A' + i) + R.nextInt(10) + (wide && chance(2) ? "00XYZ" : "");
                names.add("AR " + name);
                h.add(line(String.format(wide ? "%-9s %-20s%11d %11d %11d" : "%-4s %-20s%11d %11d %11d", name, word(20), R.nextLong(-6400000000L, 6400000000L), R.nextLong(-6400000000L, 6400000000L), R.nextLong(-6400000000L, 6400000000L)), end, "SOLN STA NAME / NUM"));
            }
        }
        n = R.nextInt(1, 40);
        h.add(line(String.format("%6d", n), end, "# OF SOLN SATS"));
        StringBuilder list = new StringBuilder();
        for (int i = 0; i < n; i++) {
            if (i > 0 && i % (wide ? 16 : 15) == 0) list.append('\n');
            String name = String.format("%c%02d", version < 3 ? 'G' : pick(List.of('G', 'E', 'J', 'S')), i + 1);
            if (chance(3)) names.add("AS " + name);
            list.append(name).append(' ');
        }
        for (String l : list.toString().split("\n")) h.add(line(l, end, "PRN LIST"));
        for (String l : h) s.append(l);
        s.append(line("", end, "END OF HEADER"));
        if (names.isEmpty()) names.add("AS G01");
        for (int k = 0; k < 40; k++) {
            // out of order from time to time
            AbsoluteDate date = start.shiftedBy(30.0 * (chance(9) ? R.nextInt(8) : k / 5) + (chance(9) ? pick(List.of(29.9999999, 1e-9, 1e-6)) : 0));
            int values = R.nextInt(1, 7);
            String name = pick(names);
            s.append(String.format(wide ? "%-12s " : "%-7s ", name)).append(date(date, TimeScalesFactory.getGPS(), "%04d %02d %02d %02d %02d%10.6f")).append(wide ? " " : "").append(String.format("%3d   ", values), wide ? 1 : 0, 6);
            for (int i = 0; i < values; i++) {
                if (i == 2) { s.append('\n'); if (wide) s.append("   "); } else if (i > 0) s.append(gap);
                s.append(number());
            }
            s.append('\n');
        }
        return s.toString();
    }

    static String number() { return chance(20) ? " ".repeat(19) : String.format(Locale.US, "%19.12e", chance(20) ? 0.0 : (chance(2) ? 1 : -1) * R.nextDouble(1, 10) * Math.pow(10, R.nextInt(chance(8) ? -99 : -20, chance(8) ? 99 : 10))); }

    private static final MethodHandle FORMAT = Native.bind("orekit_rs_format", FunctionDescriptor.of(JAVA_LONG, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));

    /** Single numbers of all sizes, near powers of ten and at the limits of the format. */
    static void numbers(int count) {
        double[] values = new double[count];
        for (int i = 0; i < count; i++) {
            double x = switch (R.nextInt(8)) {
                case 0 -> Double.longBitsToDouble(R.nextLong());
                case 1 -> Math.pow(10, R.nextInt(-323, 309)) * (1 + R.nextInt(-3, 4) * 1.1e-16);
                case 2 -> R.nextInt(-1000, 1000) / pick(List.of(1.0, 2.0, 8.0, 1000.0));
                case 3 -> Math.scalb(1.0, R.nextInt(-1074, 1024));
                case 4 -> Math.rint(R.nextDouble(-1e6, 1e6)) + pick(List.of(0.9999, 0.99995, 0.9999999, 0.4999999, 0.5));
                case 5 -> pick(List.of(0.0, -0.0, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.MIN_VALUE, Double.MIN_NORMAL, Double.MAX_VALUE, 1e18, 9.3e18, 9.99999999999995, 1e-100, 1e100, 9.999999999e99));
                default -> R.nextDouble(-10, 10) * Math.pow(10, R.nextInt(-20, 20));
            };
            values[i] = chance(2) ? x : -x;
        }
        int[][] formats = {{4, 2}, {8, 3}, {8, 5}, {9, 2}, {9, 4}, {9, 6}, {10, 3}, {11, 7}, {12, 9}, {13, 7}, {14, 3}, {14, 4}, {15, 12}, {6, 0}, {19, -1}, {16, -1}};
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocateFrom(JAVA_DOUBLE, values), out = arena.allocate(60L * count);
            for (int[] f : formats) {
                FastDoubleFormatter java = f[1] < 0 ? new FastScientificFormatter(f[0]) : new FastDecimalFormatter(f[0], f[1]);
                long n;
                try { n = (long) FORMAT.invokeExact(f[0], f[1], (long) count, in, out, out.byteSize()); } catch (Throwable t) { throw new IllegalStateException(t); }
                String[] got = new String(out.asSlice(0, n).toArray(JAVA_BYTE), StandardCharsets.US_ASCII).split("\n");
                for (int i = 0; i < count; i++) {
                    String want;
                    try { want = java.toString(values[i]); } catch (ArrayIndexOutOfBoundsException e) { want = "-"; }
                    compared++;
                    if (!want.equals(got[i])) fail(values[i] + " in " + f[0] + "." + f[1], "[" + want + "] and [" + got[i] + "]");
                }
            }
        }
        report("numbers of all sizes");
    }

    static void speed(String what, int rounds, Write java, Write rust) throws IOException {
        double[] best = {1e99, 1e99};
        int size = 0;
        for (int round = 0; round < rounds; round++) {
            long t = System.nanoTime();
            size = java.run().length;
            best[0] = Math.min(best[0], System.nanoTime() - t);
            t = System.nanoTime();
            rust.run();
            best[1] = Math.min(best[1], System.nanoTime() - t);
        }
        System.out.printf("writing %s, %.1f MB: Orekit %.1f ms, Rust %.2f ms (%.1fx)%n", what, size / 1e6, best[0] / 1e6, best[1] / 1e6, best[0] / best[1]);
    }

    public static void main(String[] args) throws IOException {
        Locale.setDefault(Locale.US);
        ctx = new RustContext(Setup.orekitData());
        int rounds = args.length > 0 ? Integer.parseInt(args[0]) : 1500;
        if (args.length > 1) R = new SplittableRandom(Long.parseLong(args[1]));
        numbers(40 * rounds);
        for (Path file : GnssFilesParity.find("**{.[0-9][0-9]o,.[0-9][0-9]d,.[0-9][0-9]o.Z,.[0-9][0-9]d.Z,.crx,.crx.gz}")) {
            String text = GnssFilesParity.text(file), first = text.lines().skip(GnssFilesParity.compact(text) ? 2 : 0).findFirst().orElse("");
            List<Double> own = OBSERVATION_VERSIONS.stream().filter(v -> first.startsWith(String.format("%9.2f", v))).toList();
            observations(file.getFileName().toString(), text, text.length() < 300_000 && rounds > 200 ? OBSERVATION_VERSIONS : own);
        }
        reportFiles("observation files", 20);
        for (int i = 0; i < rounds; i++) observations("random observations " + i, randomObservations(), List.of(pick(OBSERVATION_VERSIONS), pick(OBSERVATION_VERSIONS)));
        reportFiles("random observation files", rounds / 2);
        for (Path file : GnssFilesParity.find("gnss/clock/*")) clocks(file.getFileName().toString(), GnssFilesParity.text(file), CLOCK_VERSIONS);
        reportFiles("clock files", 10);
        for (int i = 0; i < rounds; i++) clocks("random clocks " + i, randomClocks(), List.of(pick(CLOCK_VERSIONS), pick(CLOCK_VERSIONS)));
        reportFiles("random clock files", rounds / 2);
        System.out.println("     refused by both for " + reasons);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED, VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
