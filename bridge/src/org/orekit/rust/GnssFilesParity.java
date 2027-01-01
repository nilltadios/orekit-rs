package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.regex.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.data.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.files.rinex.*;
import org.orekit.files.rinex.observation.*;
import org.orekit.files.rinex.clock.*;
import org.orekit.files.sinex.*;
import org.orekit.frames.*;
import org.orekit.gnss.*;
import org.orekit.gnss.antenna.*;
import org.orekit.models.earth.displacement.PsdCorrection;
import org.orekit.time.*;
import org.orekit.time.clocks.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares GNSS observation files and what goes with them with Orekit, bit for bit; then the speed. */
public final class GnssFilesParity {
    static SplittableRandom R = Seeds.random(23);
    static RustContext ctx;
    static TimeScale GPS;
    static long compared, differ, failures;
    /** What is being compared, and the first few differences, one for each such thing. */
    static String context = "";
    static final Map<String, String> found = new LinkedHashMap<>();

    static void fail(String what) { differ++; if (found.size() < 15) found.putIfAbsent(context, what); }

    static void report(String what) {
        if (differ != 0 || compared == 0) failures++;
        System.out.printf("%s %s: %,d values, %,d differ%n", differ == 0 && compared > 0 ? "PASS" : "FAIL", what, compared, differ);
        found.forEach((where, difference) -> System.out.println("     " + where + ": " + difference));
        if (!alone.isEmpty()) System.out.println("     refused by Rust only: " + alone);
        found.clear();
        alone.clear();
        if (!RustErrors.COMPARED.isEmpty()) System.out.println("     " + RustErrors.compared());
        compared = differ = 0;
    }

    /** All NaN are alike. */
    static boolean same(double a, double b) { return Double.doubleToLongBits(a) == Double.doubleToLongBits(b); }

    /** What a file should have besides its tables, in the form of {@link RustGnssFiles#records}. */
    static final class Records {
        final List<List<Object>> all = new ArrayList<>();
        /** Absent if the first field is null. */
        void add(String name, Object... fields) {
            if (fields[0] == null) return;
            List<Object> r = new ArrayList<>(List.of(name));
            for (Object f : fields) {
                if (f instanceof AbsoluteDate d) { r.add(Long.toString(d.getSeconds())); r.add(Long.toString(d.getAttoSeconds())); }
                else if (f instanceof Vector3D v) { r.add(v.getX()); r.add(v.getY()); r.add(v.getZ()); }
                else if (f instanceof SatelliteSystem s) r.add("" + s.getKey());
                else if (f instanceof SatInSystem s) r.add(name(s));
                else if (f instanceof List<?> list) r.add(list.stream().map(x -> (x instanceof SatInSystem s ? name(s) : String.valueOf(x).replaceAll("[^\\t -~]", "?")) + ",").collect(Collectors.joining()));
                else r.add(f instanceof Double ? f : String.valueOf(f));
            }
            all.add(r);
        }
        void program(String name, String run, DateTimeComponents calendar, String zone, AbsoluteDate date) {
            if (name == null) return;
            if (date == null) add("program", name, run, zone);
            else add("program", name, run, zone, String.format("%sT%02d:%02d:%02d", calendar.getDate(), calendar.getTime().getHour(), calendar.getTime().getMinute(), (int) calendar.getTime().getSecond()), date);
        }
    }

    static String name(SatInSystem s) { return "" + s.getSystem().getKey() + s.getPRN(); }

    /** Records whose order means nothing in Orekit are sorted by this many fields. */
    static final Map<String, Integer> UNORDERED = Map.of("types", 2, "scale factor", 2, "count", 3, "clock", 2);

    static void compare(Records want, List<List<String>> got) {
        Function<List<?>, String> key = r -> r.stream().limit(UNORDERED.getOrDefault(r.getFirst(), 1)).map(String::valueOf).collect(Collectors.joining("\t"));
        List<List<Object>> a = new ArrayList<>(want.all);
        List<List<String>> b = new ArrayList<>(got);
        a.sort(Comparator.comparing(key)); b.sort(Comparator.comparing(key));
        compared++;
        if (a.size() != b.size()) fail(a.size() + " records and " + b.size() + ": " + a + " and " + b);
        for (int i = 0; i < Math.min(a.size(), b.size()); i++) {
            List<Object> x = a.get(i);
            List<String> y = b.get(i);
            compared += x.size();
            boolean ok = x.size() == y.size();
            for (int k = 0; ok && k < x.size(); k++) ok = x.get(k) instanceof Double d ? same(d, Double.parseDouble(y.get(k))) : x.get(k).equals(y.get(k));
            if (!ok) { fail(x + " and " + y); return; }
        }
    }

    static DataSource source(String name, String text) { return new DataSource(name, () -> new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8))); }

    /** The text of a file, after undoing general compression. */
    static String text(Path file) throws IOException {
        DataSource s = new UnixCompressFilter().filter(new GzipFilter().filter(new DataSource(file.toFile())));
        try (InputStream in = s.getOpener().openStreamOnce()) { return new String(in.readAllBytes(), StandardCharsets.UTF_8); }
    }

    static boolean compact(String text) { String first = text.lines().findFirst().orElse(""); return first.length() > 60 && first.substring(60, Math.min(80, first.length())).trim().equals("CRINEX VERS   / TYPE"); }

    /** A name by which Orekit's filter knows the format. */
    static String compactName(String text) { return text.startsWith(" ") && text.contains("3.0  ") && text.indexOf("3.0") < 9 || text.startsWith("3.0") ? "AAAA00AAA_R_20190320000_15M_30S_MO.crx" : "aaaa0010.01d"; }

    /** Types and scales of a program with which files are read; null for those of the format. */
    static Own own;

    static final class Observations {
        static RinexObservation java(String text) {
            DataSource s = compact(text) ? new HatanakaCompressFilter().filter(source(compactName(text), text)) : source("x", text);
            return (own == null ? new RinexObservationParser() : new RinexObservationParser(own.typeBuilder(), own.scaleBuilder(), Own.SCALES)).parse(s);
        }

        static Records records(RinexObservation file) {
            Records r = new Records();
            RinexObservationHeader h = file.getHeader();
            r.add("version", h.getFormatVersion(), h.getSatelliteSystem() == null ? " " : h.getSatelliteSystem());
            r.program(h.getProgramName(), h.getRunByName(), h.getCreationDateComponents(), h.getCreationTimeZone(), h.getCreationDate());
            r.add("marker name", h.getMarkerName());
            r.add("marker number", h.getMarkerNumber());
            r.add("marker type", h.getMarkerType());
            r.add("doi", h.getDoi());
            r.add("license", h.getLicense());
            r.add("station information", h.getStationInformation());
            r.add("strength unit", h.getSignalStrengthUnit());
            r.add("observer", h.getObserverName(), h.getAgencyName());
            r.add("receiver", h.getReceiverNumber(), h.getReceiverType(), h.getReceiverVersion());
            r.add("antenna", h.getAntennaNumber(), h.getAntennaType());
            r.add("position", h.getApproxPos());
            r.add("reference point", h.getAntennaReferencePoint());
            r.add("bore sight", h.getAntennaBSight());
            r.add("zero direction", h.getAntennaZeroDirection());
            r.add("center of mass", h.getCenterMass());
            r.add("antenna height", h.getAntennaHeight(), h.getEccentricities().getX(), h.getEccentricities().getY());
            r.add("phase center", h.getPhaseCenterSystem(), h.getObservationCode(), h.getAntennaPhaseCenter());
            r.add("zero azimuth", h.getAntennaAzimuth());
            r.add("interval", h.getInterval());
            r.add("first", h.getTFirstObs());
            r.add("last", h.getTLastObs() == AbsoluteDate.FUTURE_INFINITY ? null : h.getTLastObs());
            r.add("clock applied", h.getClockOffsetApplied() ? 1 : 0);
            h.getListAppliedDCBS().forEach(d -> r.add("code bias", d.getSatelliteSystem(), d.getProgDCBS(), d.getSourceDCBS()));
            h.getListAppliedPCVS().forEach(d -> r.add("phase variation", d.getSatelliteSystem(), d.getProgPCVS(), d.getSourcePCVS()));
            for (SatelliteSystem s : SatelliteSystem.values()) h.getScaleFactorCorrections(s).forEach(c -> r.add("scale factor", s, c.getCorrection(), c.getTypesObsScaled().stream().filter(Objects::nonNull).toList()));
            h.getPhaseShiftCorrections().forEach(c -> r.add("phase shift", c.getSatelliteSystem(), c.getTypeObs() == null ? "" : c.getTypeObs().getName(), c.getCorrection(), c.getSatsCorrected()));
            h.getGlonassChannels().forEach(c -> r.add("channel", c.getSatellite(), c.getK()));
            r.add("glonass biases", h.getC1cCodePhaseBias(), h.getC1pCodePhaseBias(), h.getC2cCodePhaseBias(), h.getC2pCodePhaseBias());
            r.add("leap seconds", h.getLeapSecondsGNSS(), h.getLeapSecondsFuture(), h.getLeapSecondsWeekNum(), h.getLeapSecondsDayNum());
            r.add("satellites", h.getNbSat() == -1 ? null : h.getNbSat());
            h.getNbObsPerSat().forEach((s, map) -> map.forEach((type, n) -> r.add("count", s, type, n)));
            h.getTypeObs().forEach((s, types) -> r.add("types", s, types));
            file.getComments().forEach(c -> r.add("comment", c.getLineNumber(), c.getText()));
            return r;
        }

        static void compare(RinexObservation java, RustGnssFiles rust) {
            List<List<String>> records = rust.records();
            // the names of types that the program defines are compared with each value
            GnssFilesParity.compare(records(java), records.stream().filter(r -> !r.getFirst().equals("own types")).toList());
            boolean old = java.getHeader().getFormatVersion() < 3;
            Map<String, String[]> types = new HashMap<>();
            for (List<String> r : records) if (r.getFirst().equals(own == null ? "types" : "own types")) types.put(r.get(1), r.get(2).split(","));
            MemorySegment epochs = rust.table(RustGnssFiles.Observations.EPOCHS), satellites = rust.table(RustGnssFiles.Observations.SATELLITES),
                starts = rust.table(RustGnssFiles.Observations.STARTS), values = rust.table(RustGnssFiles.Observations.VALUES), flags = rust.table(RustGnssFiles.Observations.FLAGS);
            List<ObservationDataSet> sets = java.getObservationDataSets();
            compared++;
            if (satellites.byteSize() != 4L * sets.size() || starts.byteSize() != 4L * sets.size() + 4) { fail(sets.size() + " rows and " + satellites.byteSize() / 4); return; }
            long epoch = -1, count = epochs.byteSize() / 32;
            for (int i = 0; i < sets.size(); i++) {
                ObservationDataSet set = sets.get(i);
                if (epoch + 1 < count && epochs.get(JAVA_INT, 32 * (epoch + 1) + 24) == i) epoch++;
                char system = (char) satellites.get(JAVA_BYTE, 4L * i);
                long at = starts.get(JAVA_INT, 4L * i), end = starts.get(JAVA_INT, 4L * i + 4);
                List<ObservationData> data = set.getObservationData();
                compared += 6;
                if (set.getDate().getSeconds() != epochs.get(JAVA_LONG, 32 * epoch) || set.getDate().getAttoSeconds() != epochs.get(JAVA_LONG, 32 * epoch + 8)
                    || !same(set.getRcvrClkOffset(), epochs.get(JAVA_DOUBLE, 32 * epoch + 16)) || set.getEventFlag() != epochs.get(JAVA_BYTE, 32 * epoch + 28)
                    || set.getSatellite().getSystem().getKey() != system || set.getSatellite().getPRN() != satellites.get(JAVA_SHORT, 4L * i + 2) || end - at != data.size()) {
                    fail("row " + i + ", " + set.getSatellite() + " " + set.getDate() + " and " + system + satellites.get(JAVA_SHORT, 4L * i + 2)); return;
                }
                String[] names = types.get(old ? "" + java.getHeader().getSatelliteSystem().getKey() : "" + system);
                for (int k = 0; k < data.size(); k++) {
                    ObservationData o = data.get(k);
                    compared += 4;
                    if (!same(o.getValue(), values.get(JAVA_DOUBLE, 8 * (at + k))) || o.getLossOfLockIndicator() << 4 != (flags.get(JAVA_BYTE, at + k) & 0xF0)
                        || o.getSignalStrength() != (flags.get(JAVA_BYTE, at + k) & 0xF) || !o.getObservationType().getName().equals(names[k]))
                        fail("row " + i + " value " + k + ", " + o.getValue() + " and " + values.get(JAVA_DOUBLE, 8 * (at + k)));
                }
            }
            compared++;
            if (epoch + 1 != count) fail("epochs " + (epoch + 1) + " and " + count);
            if (!sets.isEmpty()) receiver(java, rust);
        }

        /** The clock of the receiver between the epochs, and which satellites were observed together. */
        static void receiver(RinexObservation java, RustGnssFiles rust) {
            int points = 1 + R.nextInt(5);
            List<ObservationDataSet> sets = java.getObservationDataSets();
            List<AbsoluteDate> dates = new ArrayList<>();
            double span = sets.getLast().getDate().durationFrom(sets.getFirst().getDate());
            for (int i = 0; i < 12; i++) dates.add(i < 4 ? sets.get(R.nextInt(sets.size())).getDate() : sets.getFirst().getDate().shiftedBy(span * (1.1 * R.nextDouble() - 0.05)));
            double[] want = null;
            try {
                var model = java.extractClockModel(points);
                if (model != null) want = dates.stream().flatMapToDouble(d -> {
                    try { var o = model.getOffset(d); return DoubleStream.of(o.getBias(), o.getRate(), o.getAcceleration()); } catch (RuntimeException e) { return DoubleStream.of(Double.NaN, Double.NaN, Double.NaN); }
                }).toArray();
            } catch (RuntimeException e) { /* too few epochs */ }
            double[] got = rust.receiverClock(points, dates);
            compared += want == null ? 1 : want.length;
            if (!Arrays.equals(want, got)) fail("receiver clock " + Arrays.toString(want) + " and " + Arrays.toString(got));
            // without an interval, or with one below zero, Orekit never comes to an end
            if (!(java.getHeader().getInterval() >= 0)) return;
            List<Long> ends = new ArrayList<>();
            long end = 0;
            for (List<ObservationDataSet> bundle : java.bundleByDates()) ends.add(end += bundle.size());
            compared += ends.size();
            if (!ends.equals(Arrays.stream(rust.together()).boxed().toList())) fail("observed together " + ends + " and " + Arrays.toString(rust.together()));
        }

        /** All combinations of a file. */
        /** The differences of a number up to some order. */
        private static final class Differences {
            long[] last = new long[0];
            int order;

            /** The next number, or a new start, with the wanted order. */
            String next(long value, boolean start, int wanted) {
                if (start) { order = wanted; last = new long[] {value}; return order + "&" + value; }
                long[] now = new long[Math.min(last.length, order) + 1];
                now[0] = value;
                for (int i = 1; i < now.length; i++) now[i] = now[i - 1] - last[i - 1];
                last = now;
                return Long.toString(now[now.length - 1]);
            }
        }

        /** What turns one text into another: blanks where they agree, and & for characters that become blank. */
        private static String changes(String from, String to) {
            StringBuilder s = new StringBuilder();
            for (int i = 0; i < Math.max(from.length(), to.length()); i++) {
                char a = i < from.length() ? from.charAt(i) : ' ', b = i < to.length() ? to.charAt(i) : ' ';
                s.append(a == b ? ' ' : b == ' ' ? '&' : b);
            }
            return s.toString().stripTrailing();
        }

        private static long whole(String number) { return new java.math.BigDecimal(number.trim()).movePointRight(number.length() - 1 - number.indexOf('.')).longValueExact(); }

        /** Compresses a file, with differences of any order and with new starts in between. */
        static String compressed(String plain) {
            Iterator<String> lines = plain.lines().iterator();
            StringBuilder out = new StringBuilder();
            boolean old = false;
            Map<Character, Integer> types = new HashMap<>();
            for (String l = ""; !l.contains("END OF HEADER"); ) {
                l = lines.next();
                if (out.isEmpty()) {
                    old = l.charAt(5) < '3';
                    out.append(String.format("%-20s%-40s%s%n%-60s%s%n", old ? "1.0" : "3.0", "COMPACT RINEX FORMAT", "CRINEX VERS   / TYPE", "TEST", "CRINEX PROG / DATE"));
                }
                if (l.contains("SYS / # / OBS TYPES") && l.charAt(0) != ' ') types.put(l.charAt(0), Integer.parseInt(l.substring(1, 6).trim()));
                if (l.contains("# / TYPES OF OBSERV") && !l.startsWith("      ")) types.put(' ', Integer.parseInt(l.substring(0, 6).trim()));
                out.append(l).append('\n');
            }
            String epoch = "";
            Map<String, Differences[]> numbers = new HashMap<>();
            Map<String, String> flags = new HashMap<>();
            Differences clock = new Differences();
            int most = R.nextInt(1, 10);
            while (lines.hasNext()) {
                String l = lines.next();
                int at = old ? 28 : 31, n = Integer.parseInt(l.substring(at + 1, at + 4).trim());
                boolean start = epoch.isEmpty() || R.nextInt(8) == 0;
                String now = l.substring(0, at + 4);
                if (start) { numbers.clear(); flags.clear(); }
                if (l.charAt(at) > '1') {
                    out.append(old ? "&" : ">").append(now.substring(1)).append('\n');
                    for (int i = 0; i < n; i++) out.append(lines.next()).append('\n');
                    epoch = "";
                    numbers.clear(); flags.clear();
                    continue;
                }
                String offset = old ? l.length() > 68 ? l.substring(68) : "" : l.length() > 41 ? l.substring(41, 56).trim() : "";
                List<String> satellites = new ArrayList<>(), rows = new ArrayList<>();
                if (old) {
                    String list = l.substring(32, Math.min(l.length(), 68)).stripTrailing();
                    while (list.length() < 3 * n) list += lines.next().trim();
                    for (int i = 0; i < n; i++) satellites.add(list.substring(3 * i, 3 * i + 3));
                }
                for (int i = 0; i < n; i++) {
                    String row = old ? "" : lines.next();
                    if (old) for (int k = 0; k < types.get(' '); k += 5) row += String.format("%-80s", lines.next());
                    else { satellites.add(row.substring(0, 3)); row = row.substring(3); }
                    rows.add(row);
                }
                now = String.format("%-" + (old ? 32 : 41) + "s", now) + String.join("", satellites);
                out.append(start ? (old ? "&" : ">") + now.substring(1) : changes(epoch, now)).append('\n');
                epoch = now;
                // the Rust code refuses an epoch without an offset after others
                if (offset.isEmpty() && clock.last.length > 0) offset = old ? "0.000000000" : "0.000000000000";
                if (!offset.isEmpty()) out.append(clock.next(whole(offset), start || clock.last.length == 0 || R.nextInt(9) == 0, R.nextInt(10)));
                out.append('\n');
                for (int i = 0; i < n; i++) {
                    String name = satellites.get(i), row = rows.get(i);
                    int count = types.get(old ? ' ' : name.charAt(0));
                    Differences[] own = numbers.computeIfAbsent(name, key -> new Differences[count]);
                    StringBuilder marks = new StringBuilder();
                    for (int k = 0; k < count; k++) {
                        String field = String.format("%-16s", row.substring(Math.min(row.length(), 16 * k), Math.min(row.length(), 16 * k + 16))), number = field.substring(0, 14).trim();
                        if (k > 0) out.append(' ');
                        if (number.isEmpty()) own[k] = null;
                        else {
                            boolean first = own[k] == null || R.nextInt(12) == 0;
                            if (first) own[k] = new Differences();
                            out.append(own[k].next(whole(number), first, R.nextInt(most + 1)));
                        }
                        marks.append(number.isEmpty() ? "  " : field.substring(14));
                    }
                    out.append(' ').append(changes(flags.getOrDefault(name, ""), marks.toString())).append('\n');
                    flags.put(name, marks.toString());
                }
            }
            return out.toString();
        }

        /** Files with every type that has a signal in a system, with the others of the same band and code, and some more. */
        static void allTypes(Kind<RinexObservation> observations) throws IOException {
            for (char kind : "CLDSPXA".toCharArray()) for (char band : "0123456789ABCD".toCharArray()) for (char code : " ABCDEFGHIJKLMNOPQRSTUVWXYZ1".toCharArray())
                both(observations, "type " + kind + band + code, oneRow('G', List.of(("" + kind + band + code).trim())), true);
            for (char letter : "GRECJSI".toCharArray()) {
                SatelliteSystem system = SatelliteSystem.parseSatelliteSystem("" + letter);
                List<ObservationType> known = new ArrayList<>();
                for (ObservationType type : PredefinedObservationType.values()) if (type.getSignal(system) != null) known.add(type);
                for (String end : known.stream().map(type -> type.getName().substring(1)).distinct().toList()) {
                    List<String> types = new ArrayList<>(known.stream().map(ObservationType::getName).filter(name -> name.substring(1).equals(end)).toList());
                    for (int i = 0; i < 6; i++) types.add(known.get(R.nextInt(known.size())).getName());
                    types = types.stream().distinct().limit(13).toList();
                    int before = unknown;
                    combinations(letter + " " + end, oneRow(letter, types));
                    if (unknown != before) fail("a type without a signal");
                }
            }
            // types without a signal in the system, which count among the first and last ones; the letter B is not that of BeiDou, but of a program
            List<String> all = Arrays.stream(PredefinedObservationType.values()).map(PredefinedObservationType::getName).toList();
            for (char letter : "GRECJSIB".toCharArray()) for (int i = 0; i < 100; i++)
                combinations(letter + " any types " + i, oneRow(letter, IntStream.range(0, 24).mapToObj(k -> all.get(R.nextInt(all.size()))).filter(name -> "CLP".indexOf(name.charAt(0)) >= 0).distinct().limit(13).toList()));
        }

        /** A file with one satellite at one date. */
        static String oneRow(char letter, List<String> types) {
            StringBuilder s = new StringBuilder();
            s.append(String.format("     3.04           OBSERVATION DATA    %-20cRINEX VERSION / TYPE%n%-60sPGM / RUN BY / DATE%n%-60sMARKER NAME%n%-60sOBSERVER / AGENCY%n%-60sREC # / TYPE / VERS%n%-60sANT # / TYPE%n", letter, "", "x", "", "", ""));
            s.append(String.format("%-60sAPPROX POSITION XYZ%n%-60sANTENNA: DELTA H/E/N%n", "  4000000.0000  1000000.0000  4000000.0000", "        0.0000        0.0000        0.0000"));
            s.append(String.format("%-60sSYS / # / OBS TYPES%n", String.format("%c  %3d", letter, types.size()) + types.stream().map(name -> String.format(" %-3s", name)).collect(Collectors.joining())));
            s.append(String.format("%-60sTIME OF FIRST OBS%n%-60sEND OF HEADER%n> 2019 01 01 00 00  0.0000000  0  1%n%c02", "  2019     1     1     0     0    0.0000000     GPS", "", letter));
            for (int i = 0; i < types.size(); i++) s.append(String.format(Locale.US, "%14.3f  ", R.nextDouble(2e7, 1.2e8)));
            return s.append('\n').toString();
        }

        static int twice;

        /** Whether two different types of a file have the same name, which only a program can cause. */
        static boolean twins(RinexObservation java) {
            Map<String, ObservationType> types = new HashMap<>();
            return own != null && java.getHeader().getTypeObs().values().stream().flatMap(List::stream).map(own.types()::get)
                .anyMatch(t -> !t.equals(types.computeIfAbsent(t.getName(), k -> t)));
        }

        static void combinations(String name, String text) throws IOException {
            RinexObservation java;
            try { java = java(text); } catch (RuntimeException e) { return; }
            context = name;
            List<ObservationDataSet> sets = java.getObservationDataSets();
            if (sets.isEmpty()) return;
            if (twins(java)) {
                // the port finds a type by its name
                try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.OBSERVATIONS, text.getBytes(StandardCharsets.UTF_8), own.rust())) { fail("two types with the same name are read"); }
                catch (IOException e) { if (!e.getMessage().contains("two types with the same name")) throw e; twice++; }
                return;
            }
            try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.OBSERVATIONS, text.getBytes(StandardCharsets.UTF_8), own == null ? null : own.rust()); Arena arena = Arena.ofConfined()) {
                for (RustGnssFiles.Combination kind : RustGnssFiles.Combination.values()) {
                    MemorySegment all = rust.combine(kind, 0, sets.size(), arena);
                    long at = 0;
                    for (int row = 0; row < sets.size(); row++) {
                        ObservationDataSet set = sets.get(row);
                        SatelliteSystem system = set.getSatellite().getSystem();
                        MeasurementCombination combination = switch (kind) {
                            case GEOMETRY_FREE -> MeasurementCombinationFactory.getGeometryFreeCombination(system);
                            case IONOSPHERE_FREE -> MeasurementCombinationFactory.getIonosphereFreeCombination(system);
                            case NARROW_LANE -> MeasurementCombinationFactory.getNarrowLaneCombination(system);
                            case WIDE_LANE -> MeasurementCombinationFactory.getWideLaneCombination(system);
                            case MELBOURNE_WUBBENA -> MeasurementCombinationFactory.getMelbourneWubbenaCombination(system);
                            case PHASE_MINUS_CODE -> MeasurementCombinationFactory.getPhaseMinusCodeCombination(system);
                            case GRAPHIC -> MeasurementCombinationFactory.getGRAPHICCombination(system);
                        };
                        List<CombinedObservationData> want = null;
                        try { want = combination.combine(set).getObservationData(); } catch (NullPointerException e) {
                            unknown++;
                            // where one signal is combined with itself, the port gives what Orekit gives without the types that have none
                            if (kind == RustGnssFiles.Combination.PHASE_MINUS_CODE || kind == RustGnssFiles.Combination.GRAPHIC)
                                want = combination.combine(new ObservationDataSet(set.getSatellite(), set.getDate(), set.getEventFlag(), set.getRcvrClkOffset(),
                                    set.getObservationData().stream().filter(o -> o.getObservationType().getSignal(system) != null).toList())).getObservationData();
                        }
                        long end = at;
                        while (end < all.byteSize() && all.get(JAVA_INT, end + 16) == row) end += 24;
                        if (want != null) {
                            compared++;
                            if (want.size() != (end - at) / 24) { fail(kind + " row " + row + ", " + want.size() + " and " + (end - at) / 24 + " of " + set.getObservationData().stream().map(o -> o.getObservationType().getName()).toList()); return; }
                            for (int i = 0; i < want.size(); i++) {
                                CombinedObservationData c = want.get(i);
                                long r = at + 24L * i;
                                compared += 2 + c.getUsedObservationData().size();
                                boolean ok = same(c.getValue(), all.get(JAVA_DOUBLE, r)) && same(c.getCombinedFrequency(), all.get(JAVA_DOUBLE, r + 8));
                                for (int k = 0; k < c.getUsedObservationData().size(); k++) ok &= set.getObservationData().get(all.get(JAVA_BYTE, r + 20 + k)) == c.getUsedObservationData().get(k);
                                if (!ok) fail(kind + " row " + row + " number " + i + ", " + c.getValue() + " and " + all.get(JAVA_DOUBLE, r));
                            }
                        }
                        at = end;
                    }
                }
            }
        }

        /** Rows where Orekit fails because a type has no signal in the system. */
        static int unknown;

        /** The text after undoing Hatanaka compression, as Orekit's filter gives it. */
        static String plain(String text) throws IOException {
            try (Reader reader = new HatanakaCompressFilter().filter(source(compactName(text), text)).getOpener().openReaderOnce()) {
                StringWriter out = new StringWriter();
                reader.transferTo(out);
                return out.toString();
            }
        }
    }

    static final class Clocks {
        static RinexClock java(String text) {
            return (own == null ? new RinexClockParser() : new RinexClockParser(IGSUtils::guessFrame, own.typeBuilder(), own.systemBuilder(), Own.SCALES)).parse(source("x", text));
        }

        static Records records(RinexClock file) {
            Records r = new Records();
            RinexClockHeader h = file.getHeader();
            r.add("version", h.getFormatVersion(), h.getSatelliteSystem() == null ? "" : h.getSatelliteSystem());
            r.program(h.getProgramName(), h.getRunByName(), h.getCreationDateComponents(), h.getCreationTimeZone(), h.getCreationDate());
            h.getSystemObservationTypes().forEach((s, types) -> r.add("types", s, types));
            r.add("time system", h.getTimeSystem() == null || h.getTimeSystem().getKey() == null ? "" : h.getTimeSystem().getKey());
            r.add("leap seconds", h.getLeapSecondsTAI(), h.getLeapSecondsGNSS());
            h.getListAppliedDCBS().forEach(d -> r.add("code bias", d.getSatelliteSystem() == null ? " " : d.getSatelliteSystem(), d.getProgDCBS(), d.getSourceDCBS()));
            h.getListAppliedPCVS().forEach(d -> r.add("phase variation", d.getSatelliteSystem() == null ? " " : d.getSatelliteSystem(), d.getProgPCVS(), d.getSourcePCVS()));
            r.add("kinds", h.getClockDataTypes().stream().map(Enum::name).collect(Collectors.joining(",")));
            r.add("station", h.getStationName(), h.getStationIdentifier());
            r.add("external reference", h.getExternalClockReference());
            r.add("center", h.getAnalysisCenterID(), h.getAnalysisCenterName());
            if (h.getReferenceClocks().getSpansNumber() > 1 || h.getReferenceClocks().getFirstSpan().getData() != null) {
                for (TimeSpanMap.Span<List<ReferenceClock>> s = h.getReferenceClocks().getFirstSpan(); s != null; s = s.next()) {
                    r.add("references", s.getStart(), s.getData() == null ? 0 : s.getData().size());
                    if (s.getData() != null) for (ReferenceClock c : s.getData()) r.add("reference", c.getReferenceName(), c.getClockID(), c.getClockConstraint());
                }
            }
            r.add("frame", h.getFrameName());
            h.getReceivers().forEach(s -> r.add("position", s.getDesignator(), s.getReceiverIdentifier(), s.getX(), s.getY(), s.getZ()));
            r.add("satellites", h.getSatellites());
            file.getComments().forEach(c -> r.add("comment", c.getLineNumber(), c.getText()));
            file.getClockData().forEach((name, lines) -> r.add("clock", name, lines.size()));
            return r;
        }

        static void compare(RinexClock java, RustGnssFiles rust) {
            List<List<String>> records = rust.records();
            GnssFilesParity.compare(records(java), records);
            List<String> names = records.stream().filter(r -> r.getFirst().equals("clock")).map(r -> r.get(1)).toList();
            if (!new TreeSet<>(names).equals(new TreeSet<>(java.getClockData().keySet()))) { fail("clocks " + names); return; }
            MemorySegment lines = rust.table(RustGnssFiles.Clocks.LINES), values = rust.table(RustGnssFiles.Clocks.VALUES);
            int[] next = new int[names.size()];
            compared++;
            if (lines.byteSize() / 32 != java.getTotalNumberOfDataLines()) { fail("lines " + java.getTotalNumberOfDataLines() + " and " + lines.byteSize() / 32); return; }
            for (long at = 0; at < lines.byteSize(); at += 32) {
                int clock = lines.get(JAVA_INT, at + 20), n = lines.get(JAVA_BYTE, at + 25);
                ClockDataLine c = java.getClockData().get(names.get(clock)).get(next[clock]++);
                long v = lines.get(JAVA_INT, at + 16);
                double[] want = {c.getClockBias(), c.getClockBiasSigma(), c.getClockRate(), c.getClockRateSigma(), c.getClockAcceleration(), c.getClockAccelerationSigma()};
                compared += 4 + n;
                boolean ok = c.getDate().getSeconds() == lines.get(JAVA_LONG, at) && c.getDate().getAttoSeconds() == lines.get(JAVA_LONG, at + 8)
                    && c.getDataType().ordinal() == lines.get(JAVA_BYTE, at + 24) && c.getNumberOfValues() == n;
                for (int k = 0; ok && k < n; k++) ok = same(want[k], values.getAtIndex(JAVA_DOUBLE, v + k));
                if (!ok) { fail("line " + at / 32 + ", " + names.get(clock) + " " + c.getDate()); return; }
            }
            // at the dates of lines, between them, and outside
            for (int clock = 0; clock < Math.min(names.size(), 60); clock++) {
                List<ClockDataLine> all = java.getClockData().get(names.get(clock));
                List<AbsoluteDate> dates = new ArrayList<>();
                for (int k = 0; k < 6; k++) {
                    AbsoluteDate d = all.get(R.nextInt(all.size())).getDate();
                    dates.add(d);
                    dates.add(d.shiftedBy(R.nextDouble(-400, 400)));
                }
                for (int samples : new int[] {1, 2, 3, 6, 11}) {
                    double[] got = rust.clockOffsets(clock, samples, dates);
                    SampledClockModel model = null;
                    try { model = java.extractClockModel(names.get(clock), samples); } catch (RuntimeException e) { }
                    for (int i = 0; i < dates.size(); i++) {
                        double[] want = {Double.NaN, Double.NaN, Double.NaN};
                        try { if (model != null) { ClockOffset o = model.getOffset(dates.get(i)); want = new double[] {o.getBias(), o.getRate(), o.getAcceleration()}; } } catch (RuntimeException e) { }
                        for (int k = 0; k < 3; k++) {
                            compared++;
                            if (!same(want[k], got[3 * i + k])) fail(names.get(clock) + " at " + dates.get(i) + " with " + samples + " samples, " + want[k] + " and " + got[3 * i + k]);
                        }
                    }
                }
            }
        }
    }

    /** Clock files cut at some lines and joined again: with an epoch in both parts, a gap, or without some clock; also parts that overlap or start at the same date. */
    static void spliced(List<Path> files, int rounds) throws IOException {
        List<String> texts = new ArrayList<>();
        for (Path file : files) {
            String text = text(file);
            try { if (text.length() < 3_000_000 && Clocks.java(text).getTotalNumberOfDataLines() > 20) texts.add(text); } catch (RuntimeException e) { }
        }
        Map<String, Integer> outcomes = new TreeMap<>();
        for (int round = 0; round < rounds; round++) {
            String text = texts.get(round % texts.size());
            int body = text.indexOf('\n', text.indexOf("END OF HEADER")) + 1;
            String[] lines = text.substring(body).split("(?<=\n)(?=(AR|AS|CR|DR) )");
            // enough epochs of a part of the file
            int from = R.nextInt(lines.length), most = Math.min(lines.length, from + 4000);
            List<String> parts = new ArrayList<>();
            for (int n = R.nextInt(2, 4); n > 0; n--) {
                int end = n == 1 ? most : R.nextInt(from, most + 1), back = 0;
                String without = R.nextInt(3) == 0 && from < most ? lines[R.nextInt(from, most)].substring(0, 8) : "-";
                String header = text.substring(0, body);
                // reference clocks for some time only, which may overlap with that of other parts, or be empty
                if (R.nextInt(3) == 0) header = header.replaceAll("(?m)^( {5}\\d ).{53}(# OF CLK REF)", "$1" + String.format("%-53s", String.format("%4d %02d %02d %2d %2d  0.000000 %4d %02d %02d %2d %2d  0.000000", 2003, R.nextInt(1, 7), 1, 0, 0, 2003, R.nextInt(7, 13), 1, 0, 0)) + "$2");
                // a part that starts where another does, but not with the same lines or header
                if (R.nextInt(6) == 0) parts.add(header.replaceFirst("(?m)^.{20}(.*PGM)", "OTHER PROGRAM       $1") + String.join("", Arrays.copyOfRange(lines, from, R.nextInt(from, most + 1))));
                StringBuilder part = new StringBuilder(header);
                for (int i = from; i < end; i++) if (!lines[i].startsWith(without)) part.append(lines[i]);
                // a line that is not in the order of time
                if (R.nextInt(8) == 0 && from < most) part.append(lines[R.nextInt(from, most)]);
                // the clocks of the next epoch, or of the last one of this part again
                while (back < 300 && end - back > from + 1 && epoch(lines[end - back - 1]).equals(epoch(lines[end - 1]))) back++;
                from = Math.min(most, Math.max(0, end + (R.nextInt(6) == 0 ? R.nextInt(200) : R.nextInt(4) == 0 ? -R.nextInt(400) : -back)));
                parts.add(part.toString());
            }
            // the first epoch of a part a bit after the last one of the part before
            if (R.nextInt(3) == 0) parts.replaceAll(part -> { int data = part.indexOf("END OF HEADER"); String when = data + 60 < part.length() ? epoch(part.substring(data).lines().skip(1).findFirst().orElse("")) : "";
                return when.endsWith("  0.000000") ? part.substring(0, data) + part.substring(data).replace(when, when.replace("  0.000000", R.nextBoolean() ? "  0.000001" : "  0.000100")) : part; });
            // a station with the name of a satellite
            Matcher satellite = Pattern.compile("(?m)^AS ([A-Z]\\d\\d ) *\\d{4} ").matcher(text), station = Pattern.compile("(?m)^AR (\\S{4}) ").matcher(text);
            if (R.nextInt(6) == 0 && satellite.find() && station.find()) parts.replaceAll(part -> part.replaceAll("(?m)^(AR |)" + Pattern.quote(station.group(1)), "$1" + satellite.group(1)));
            Collections.shuffle(parts, Seeds.order(round));
            // dates that are not numbers, which only a file read like Orekit has
            boolean unknown = R.nextInt(5) == 0;
            if (unknown) parts.replaceAll(part -> R.nextInt(3) == 0 ? part : withUnknownDates(part));
            double gap = new double[] {1, 30, 301, 901, 1e9}[R.nextInt(5)];
            context = "joined clocks " + round;
            outcomes.merge(spliced(parts, gap) + (unknown ? ", with unknown dates" : ""), 1, Integer::sum);
        }
        report("joined clock files, " + outcomes);
        if (!outcomes.keySet().containsAll(List.of("joined", "joined, without a file", "joined, not in the order of time", "joined, with unknown dates"))) failures++;
    }

    static final Pattern UNKNOWN = Pattern.compile("(?m)^(?:AR|AS|CR|DR) +\\S+ +\\d{4}(?: +\\d+){4} {11}");

    /** The same file without seconds in some of its lines, or in all of them. */
    static String withUnknownDates(String part) {
        int every = new int[] {1, 2, 5, 50}[R.nextInt(4)];
        return Pattern.compile("(?m)^((?:AR|AS|CR|DR) +\\S+ +\\d{4}(?: +\\d+){4})( +\\d+\\.\\d{6})(?=  )").matcher(part).replaceAll(m -> m.group(1) + (R.nextInt(every) == 0 ? "          " : m.group(2)));
    }

    static String epoch(String line) { return line.length() < 40 ? line : line.substring(8, 34); }

    static String spliced(List<String> parts, double gap) {
        RinexClock want = null;
        String why = "";
        List<RustGnssFiles> read = new ArrayList<>();
        compared++;
        try {
            for (String part : parts) try (RustReading how = UNKNOWN.matcher(part).find() ? RustReading.likeOrekit() : null) { read.add(new RustGnssFiles(ctx, RustGnssFiles.Kind.CLOCKS, part.getBytes(StandardCharsets.UTF_8), null, how)); }
            try { want = RinexClock.splice(parts.stream().map(Clocks::java).toList(), gap); } catch (RuntimeException e) { why = String.valueOf(e.getMessage()); }
            try (RustGnssFiles got = RustGnssFiles.splice(read, gap)) {
                if (want == null) { fail("only Orekit does not join them: " + why); return "different"; }
                Clocks.compare(want, got);
                List<AbsoluteDate> starts = parts.stream().map(part -> Clocks.java(part).getEarliestEpoch()).toList();
                boolean early = want.getClockData().values().stream().anyMatch(l -> IntStream.range(1, l.size()).anyMatch(i -> l.get(i).getDate().isBefore(l.get(i - 1).getDate())));
                return want.getClockData().isEmpty() ? "joined, without any clock" : "joined" + (Set.copyOf(starts).size() < starts.size() ? ", without a file" : "") + (early ? ", not in the order of time" : "");
            }
        } catch (IOException e) {
            if (want == null) return why.isEmpty() ? "not read" : "too long a gap";
            fail("only Rust does not join them: " + e.getMessage());
            return "different";
        } finally { read.forEach(RustGnssFiles::close); }
    }

    static final class Antennas {
        /** Antennas that Orekit gives for a date when they are not valid, and dates looked at. */
        static int invalid, looked;

        static AntexLoader java(String text) { return new AntexLoader(source("x", text), GPS); }

        static void add(Records r, List<FrequencyPattern> patterns, Antenna a) {
            Collection<RadioWave> waves;
            // an antenna without a line with their number has none in Orekit, not even an empty list
            try { waves = a.getRadioWaves(); } catch (NullPointerException e) { return; }
            for (RadioWave w : waves.stream().sorted(Comparator.comparing(Object::toString)).toList()) {
                r.add("pattern", w.toString(), a.getEccentricities(w));
                patterns.add(a.getPattern(w));
            }
        }

        private static final String[] SIGNALS = "G01 G02 G05 R01 R02 R03 R04 R06 E01 E05 E07 E08 E06 C01 C02 C05 C06 C07 C08 B01 B02 B03 B1C B1A B2A B2B B08 B3A J01 J02 J05 J06 I01 I05 I09 S01 S05".split(" "),
            SATELLITES = {"BLOCK IIA", "BLOCK IIR-M", "GLONASS-K2", "BEIDOU-2G", "BEIDOU-3M-SECM", "GALILEO-0B", "QZSS-2G", "QZSS", "IRNSS-1IGSO", "BLOCK IIIA"};

        private static String line(String contents, String label) { return String.format("%-60s%s%n", contents, label); }

        /** A file with settings that the others do not have. */
        static String random() {
            StringBuilder s = new StringBuilder(line(String.format("%8s            %c", R.nextInt(12) == 0 ? pick(new String[] {"1.3", "1.401", "1.402", "1.399", "1.0"}) : "1.4", pick(new Character[] {'G', 'M', 'R'})), "ANTEX VERSION / SYST") + line("A", "PCV TYPE / REFANT") + line("", "END OF HEADER"));
            for (int n = R.nextInt(1, 5); n > 0; n--) {
                boolean satellite = R.nextInt(3) > 0;
                double[] steps = pick(new double[][] {{0, 0, 90, 5}, {5, 0, 80, 5}, {0, 0, 17, 1}, {30, 0, 90, 10}, {7.5, 5, 45, 2.5}, {0, 0, 30, 5}});
                s.append(line("", "START OF ANTENNA"));
                String code = "" + pick(new Character[] {'G', 'R', 'E', 'C', 'J', 'I', 'S', R.nextInt(6) == 0 ? 'M' : 'G'});
                s.append(line(satellite ? String.format("%-20s%s%02d                 %c%03d      2000-001A ", pick(SATELLITES), code, R.nextInt(1, 4), code.charAt(0), R.nextInt(1, 999)) : String.format("%-20s%-20s", "RECEIVER " + n, R.nextInt(3)), "TYPE / SERIAL NO"));
                s.append(line("", "METH / BY / # / DATE")).append(line(String.format("  %6.1f", steps[0]), "DAZI")).append(line(String.format("  %6.1f%6.1f%6.1f", steps[1], steps[2], steps[3]), "ZEN1 / ZEN2 / DZEN"));
                int most = R.nextInt(1, 4);
                s.append(line(String.format("%6d", most), "# OF FREQUENCIES"));
                int year = R.nextInt(1990, 2025);
                if (R.nextInt(5) > 0) s.append(line(String.format("%6d%6d%6d%6d%6d%13.7f", year, R.nextInt(1, 13), R.nextInt(1, 29), 0, 0, 0.0), "VALID FROM"));
                if (R.nextInt(2) > 0) s.append(line(String.format("%6d%6d%6d%6d%6d%13.7f", year + R.nextInt(1, 5), R.nextInt(1, 13), R.nextInt(1, 29), 23, 59, 59.9999999), "VALID UNTIL"));
                if (R.nextInt(2) > 0) s.append(line("IGS14_1935", "SINEX CODE"));
                double size = R.nextInt(6) == 0 ? 0 : 20;
                List<String> signals = new ArrayList<>(List.of(SIGNALS));
                Collections.shuffle(signals, new Random(R.nextLong()));
                for (String signal : signals.subList(0, most)) {
                    s.append(line("   " + signal, "START OF FREQUENCY")).append(line(String.format("%10.2f%10.2f%10.2f", R.nextDouble(-200, 200), R.nextDouble(-200, 200), R.nextDouble(0, 2000)), "NORTH / EAST / UP"));
                    int columns = 1 + (int) Math.round((steps[2] - steps[1]) / steps[3]);
                    for (double azimuth = -1; azimuth <= (steps[0] == 0 ? -1 : 360); azimuth = azimuth < 0 ? 0 : azimuth + steps[0]) {
                        s.append(azimuth < 0 ? "   NOAZI" : String.format("%8.1f", azimuth));
                        for (int i = 0; i < columns; i++) s.append(chance(azimuth < 0 ? 400 : 20_000) ? "     x.y" : String.format("%8.2f", R.nextDouble(-1, 1) * size));
                        s.append('\n');
                    }
                    s.append(line("   " + signal, "END OF FREQUENCY"));
                }
                s.append(line("", "END OF ANTENNA"));
            }
            return s.toString();
        }

        /** Both sides are brought into the same order: satellites, then receivers, with the frequencies of each by name. */
        static void compare(AntexLoader java, RustGnssFiles rust) {
            Records want = new Records();
            List<FrequencyPattern> patterns = new ArrayList<>();
            List<List<String>> got = rust.records(), owners = got.stream().filter(r -> !r.getFirst().equals("pattern")).toList();
            List<SatelliteAntenna> satellites = new ArrayList<>();
            for (TimeSpanMap<SatelliteAntenna> map : java.getSatellitesAntennas()) map.forEach(satellites::add);
            Function<SatelliteAntenna, String> key = a -> a.getSatInSystem().getSystem().getKey() + "" + a.getSatInSystem().getPRN() + "\t" + a.getValidFrom().getSeconds() + "\t" + a.getValidFrom().getAttoSeconds();
            // two of a satellite from the same date are in the order of the file
            Map<String, Deque<SatelliteAntenna>> byKey = new HashMap<>();
            for (SatelliteAntenna a : satellites) byKey.computeIfAbsent(key.apply(a), k -> new ArrayDeque<>()).add(a);
            Iterator<ReceiverAntenna> receivers = java.getReceiversAntennas().iterator();
            // follow the order of the file, which Orekit does not keep for satellites
            for (List<String> o : owners) {
                if (o.getFirst().equals("receiver") && receivers.hasNext()) {
                    ReceiverAntenna a = receivers.next();
                    want.add("receiver", a.getType() == null ? "" : a.getType(), a.getSinexCode() == null ? "" : a.getSinexCode(), a.getSerialNumber() == null ? "" : a.getSerialNumber());
                    add(want, patterns, a);
                } else if (o.getFirst().equals("satellite")) {
                    Deque<SatelliteAntenna> same = byKey.get(o.get(3) + "\t" + o.get(6) + "\t" + o.get(7));
                    if (same == null || same.isEmpty()) { fail("Orekit does not have " + o); return; }
                    SatelliteAntenna a = same.remove();
                    want.add("satellite", a.getType() == null ? "" : a.getType(), a.getSinexCode() == null ? "" : a.getSinexCode(), a.getSatInSystem(), a.getSatelliteCode(), a.getCosparID(), a.getValidFrom(), a.getValidUntil());
                    add(want, patterns, a);
                }
            }
            compared++;
            if (byKey.values().stream().anyMatch(q -> !q.isEmpty()) || receivers.hasNext()) { fail("Rust does not have " + byKey.keySet()); return; }
            // frequencies by name within each antenna
            List<List<String>> sorted = new ArrayList<>();
            List<Integer> index = new ArrayList<>();
            int n = 0;
            for (int i = 0; i < got.size(); ) {
                sorted.add(got.get(i++));
                int first = n, from = i;
                while (i < got.size() && got.get(i).getFirst().equals("pattern")) { i++; n++; }
                List<List<String>> own = got.subList(from, i);
                IntStream.range(0, own.size()).boxed().sorted(Comparator.comparing(k -> own.get(k).get(1))).forEach(k -> { sorted.add(own.get(k)); index.add(first + k); });
            }
            GnssFilesParity.compare(want, sorted);
            if (index.size() != patterns.size()) { fail("patterns"); return; }
            for (int p = 0; p < index.size(); p++) {
                List<Vector3D> directions = new ArrayList<>(List.of(Vector3D.ZERO, Vector3D.PLUS_K, Vector3D.MINUS_K, Vector3D.PLUS_I, Vector3D.MINUS_I, Vector3D.MINUS_J));
                for (int i = 0; i < 40; i++) {
                    double azimuth = i % 2 == 0 ? Math.toRadians(5 * R.nextInt(-72, 72)) : R.nextDouble(-7, 7), polar = i % 3 == 0 ? Math.toRadians(R.nextInt(0, 91)) : R.nextDouble(0, 1.7);
                    directions.add(new Vector3D(R.nextDouble(0.1, 1e7), new Vector3D(azimuth, Math.PI / 2 - polar)));
                }
                double[] v = rust.variations(index.get(p), directions);
                for (int i = 0; i < v.length; i++) {
                    double w = Double.NaN;
                    try { w = patterns.get(p).getPhaseCenterVariation(directions.get(i)); } catch (RuntimeException e) { }
                    compared++;
                    if (!same(w, v[i])) fail("pattern " + p + " towards " + directions.get(i) + ", " + w + " and " + v[i]);
                }
            }
            // signals and satellites that the file does not have
            Iterator<ReceiverAntenna> again = java.getReceiversAntennas().iterator();
            for (int i = 0; i < owners.size(); i++) if (owners.get(i).getFirst().equals("receiver") && again.hasNext()) {
                ReceiverAntenna a = again.next();
                for (int k = 0; k < 3; k++) {
                    PredefinedGnssSignal signal = pick(PredefinedGnssSignal.values());
                    int found = rust.findPattern(i, signal.toString());
                    if (a.getType() != null) missing("signal " + signal, found, () -> a.getPattern(signal));
                }
            }
            for (int i = 0; i < 5; i++) {
                SatInSystem satellite = new SatInSystem(pick(SatelliteSystem.values()), R.nextInt(1, 60));
                int found = rust.findAntenna(satellite, AbsoluteDate.J2000_EPOCH);
                boolean there = java.getSatellitesAntennas().stream().anyMatch(m -> m.getFirstSpan().getData().getSatInSystem().equals(satellite));
                if (!there) missing("antenna of " + satellite, found, () -> java.findSatelliteAntenna(satellite));
            }
            // wherever Orekit gives an antenna that is valid at the date, Rust must give the same
            for (TimeSpanMap<SatelliteAntenna> map : java.getSatellitesAntennas()) {
                SatInSystem satellite = map.getFirstSpan().getData().getSatInSystem();
                for (int i = 0; i < 20; i++) {
                    AbsoluteDate date = new AbsoluteDate(1990, 1, 1, GPS).shiftedBy(R.nextDouble(0, 1.2e9));
                    // the ends of the time of an antenna, and just before and after them
                    if (i % 2 == 0) { SatelliteAntenna b = map.get(date); date = (R.nextBoolean() ? b.getValidFrom() : b.getValidUntil()).shiftedBy(pick(new Double[] {0.0, 1e-18, -1e-18})); }
                    int found = rust.findAntenna(satellite, date);
                    // from a file whose seconds are no number; Orekit has an error then
                    if (date.isNaN()) { if (found >= 0) fail("antenna of " + satellite + " at no date"); continue; }
                    SatelliteAntenna a = map.get(date);
                    compared++;
                    looked++;
                    boolean valid = !date.isBefore(a.getValidFrom()) && !date.isAfter(a.getValidUntil());
                    if (!valid) { invalid++; if (found >= 0 && Long.parseLong(owners.get(found).get(6)) == 0 && Long.parseLong(owners.get(found).get(7)) < 0) fail("antenna of " + satellite + " from no date"); }
                    // where several are valid, Rust gives the one that starts last
                    else if (found < 0 || Long.parseLong(owners.get(found).get(6)) < a.getValidFrom().getSeconds()) fail("antenna of " + satellite + " at " + date);
                }
            }
        }
    }

    /** Records that belong together: one with this name, and those after it. */
    static List<List<List<String>>> groups(List<List<String>> records, String name) {
        List<List<List<String>>> all = new ArrayList<>();
        for (List<String> r : records) {
            if (r.getFirst().equals(name)) all.add(new ArrayList<>());
            if (!all.isEmpty()) all.getLast().add(r);
        }
        return all;
    }

    static List<List<String>> named(List<List<String>> records, String name) { return records.stream().filter(r -> r.getFirst().equals(name)).toList(); }
    static AbsoluteDate date(List<String> r, int at) {
        if (r.get(at).equals("" + Long.MAX_VALUE)) return AbsoluteDate.FUTURE_INFINITY;
        if (r.get(at).equals("" + Long.MIN_VALUE)) return AbsoluteDate.PAST_INFINITY;
        return new AbsoluteDate(new TimeOffset(Long.parseLong(r.get(at)), Long.parseLong(r.get(at + 1))));
    }

    static void check(String what, Object want, Object got) {
        compared++;
        boolean ok = want instanceof Double a && got instanceof Double b ? same(a, b) : want instanceof AbsoluteDate a && got instanceof AbsoluteDate b
            ? a.getSeconds() == b.getSeconds() && a.getAttoSeconds() == b.getAttoSeconds() : Objects.equals(want, got);
        if (!ok) fail(what + ", " + want + " and " + got);
    }

    static void check(String what, Vector3D want, List<String> got, int at) {
        for (int k = 0; k < 3; k++) check(what, want.toArray()[k], got == null ? 0.0 : (Object) Double.parseDouble(got.get(at + k)));
    }

    static void header(AbstractSinex java, List<List<String>> records) {
        check("version", java.getVersion(), Double.parseDouble(records.getFirst().get(1)));
        if (java.getCreationDate() == null) check("creation", "0 -255", String.join(" ", records.getFirst().subList(2, 4))); else check("creation", java.getCreationDate(), date(records.getFirst(), 2));
        List<List<String>> start = named(records, "start"), end = named(records, "end");
        check("start", java.getFileEpochStartTime(), start.isEmpty() ? null : date(start.getFirst(), 1));
        check("end", java.getFileEpochEndTime(), end.isEmpty() ? null : date(end.getFirst(), 1));
    }

    static final class Stations {
        /** Dates looked at, those for which Orekit gives something that is not valid then, and those for which it does not give what is valid. */
        static int looked, invalid, missing;

        static Sinex java(String text) { return new SinexParser(DataContext.getDefault().getTimeScales()).parse(sources(text)); }

        /** Whether the entries follow each other, which Orekit needs to keep them apart. */
        static boolean ordered(List<List<String>> entries, int from) {
            if (entries.stream().anyMatch(e -> date(e, from + 2).isBefore(date(e, from)))) return false;
            for (int i = 1; i < entries.size(); i++) if (date(entries.get(i), from).isBefore(date(entries.get(i - 1), from + 2))) return false;
            return true;
        }

        static <T> void overTime(String what, List<List<String>> entries, int from, TimeSpanMap<T> java, Function<AbsoluteDate, T> get, ToIntFunction<AbsoluteDate> find, BiConsumer<T, List<String>> compare) {
            boolean ordered = ordered(entries, from);
            for (int i = 0; i < 12; i++) {
                AbsoluteDate d = i < 2 || entries.isEmpty() ? new AbsoluteDate(1975, 1, 1, GPS).shiftedBy(R.nextDouble(0, 1.6e9)) : date(entries.get(R.nextInt(entries.size())), from + (i & 2)).shiftedBy(i % 3 > 0 ? pick(new Double[] {0.0, 1.0, 0.5, -1.0, 1 - 1e-9, -1e-9}) : R.nextDouble(-1e6, 1e6));
                if (d.isInfinite()) continue;
                int found = find.applyAsInt(d);
                T value = java.get(d);
                if (value == null && found < 0) missing(what + " at " + d, found, () -> get.apply(d));
                looked++;
                // the last entry whose time, up to the end of its last second, has the date
                int valid = entries.size() - 1;
                while (valid >= 0 && (date(entries.get(valid), from).isAfter(d) || !date(entries.get(valid), from + 2).shiftedBy(1.0).isAfter(d))) valid--;
                check(what + " at " + d, valid, found);
                boolean last = found >= 0 && !date(entries.get(found), from + 2).isAfter(d);
                if (last) continue; // Orekit ends at the start of this second
                if (found >= 0 && ordered) {
                    if (value == null) fail(what + " at " + d + " is missing in Orekit"); else compare.accept(value, entries.get(found));
                } else if (found < 0 && value != null) invalid++; else if (found >= 0 && value == null) missing++;
                if (found >= 0 && !date(entries.get(found), from).isBeforeOrEqualTo(d)) fail(what + " at " + d + " is not valid");
            }
        }

        /** The record of a station whose number another one gives, among those that follow a solution. */
        static List<String> last(List<List<String>> station, String what) {
            List<List<String>> number = named(station, "last " + what);
            if (number.isEmpty()) return null;
            List<List<String>> solution = groups(station, "solution").get(Integer.parseInt(number.getFirst().get(1)));
            return named(solution, what).getFirst();
        }

        /** What Orekit gives from which date on, also when it is not valid. */
        static <T> void likeOrekit(String what, TimeSpanMap<T> java, List<RustGnssFiles.Change> rust, ObjIntConsumer<T> compare) {
            check(what + ", changes in Orekit", java.getSpansNumber(), rust.size());
            TimeSpanMap.Span<T> span = java.getFirstSpan();
            for (RustGnssFiles.Change change : rust) {
                if (span == null) return;
                check(what + ", date of a change in Orekit", span.getStart(), change.date());
                check(what + " from " + span.getStart() + " in Orekit", span.getData() == null, change.entry() < 0);
                if (span.getData() != null && change.entry() >= 0) compare.accept(span.getData(), change.entry());
                span = span.next();
            }
        }

        static void compare(Sinex java, RustGnssFiles rust) {
            List<List<String>> records = rust.records();
            header(java, records);
            Map<SatInSystem, Map<GnssSignal, Vector3D>> centers = java.getSatellitesPhaseCenters();
            List<List<String>> satellites = named(records, "satellite center");
            check("satellites", centers.values().stream().mapToInt(Map::size).sum(), satellites.size());
            for (List<String> r : satellites)
                check(r.toString(), centers.get(satellite(r.get(1))).get(PredefinedGnssSignal.valueOf(r.get(2))), r, 3);
            List<List<List<String>>> stations = groups(records.stream().filter(r -> !r.getFirst().equals("satellite center") && !r.getFirst().equals("orientation")).toList(), "station");
            check("stations", java.getStations().size(), stations.size());
            for (int i = 0; i < stations.size(); i++) {
                int index = i;
                List<List<String>> r = stations.get(i);
                String code = r.getFirst().get(1);
                Station s = java.getStations().get(code);
                if (s == null) { fail("Orekit does not have " + code); return; }
                check(code + " domes", s.getDomes(), named(r, "point").getFirst().get(2));
                List<List<String>> epochs = named(r, "epochs"), eccentricities = named(r, "eccentricity");
                check(code + " position", s.getPosition(), last(r, "position"), 1);
                check(code + " velocity", s.getVelocity(), last(r, "velocity"), 1);
                check(code + " epoch", s.getEpoch(), last(r, "position") == null ? null : date(groups(r, "solution").get(Integer.parseInt(named(r, "last position").getFirst().get(1))).getFirst(), 3));
                // an unknown start is null in Orekit
                AbsoluteDate first = s.getValidFrom() == null && !epochs.isEmpty() ? AbsoluteDate.PAST_INFINITY : s.getValidFrom();
                check(code + " start", first, epochs.isEmpty() ? null : date(epochs.getLast(), 3));
                check(code + " end", s.getValidUntil(), epochs.isEmpty() ? null : date(epochs.getLast(), 5));
                check(code + " axes", s.getEccRefSystem() == null ? eccentricities.isEmpty() ? null : "" : s.getEccRefSystem().getName(), eccentricities.isEmpty() ? null : eccentricities.getLast().get(1));
                overTime(code + " eccentricity", eccentricities, 5, s.getEccentricitiesTimeSpanMap(), s::getEccentricities, d -> rust.findEccentricity(index, d), (v, e) -> check(code + " eccentricity", v, e, 2));
                List<List<List<String>>> antennas = groups(r.stream().filter(x -> x.getFirst().equals("antenna") || x.getFirst().equals("center")).toList(), "antenna");
                List<List<String>> keys = antennas.stream().map(List::getFirst).toList();
                overTime(code + " antenna", keys, 4, s.getAntennaKeyTimeSpanMap(), s::getAntennaKey, d -> rust.findStationAntenna(index, d), (v, e) -> check(code + " antenna", List.of(v.getName(), v.getRadomeCode(), v.getSerialNumber()), e.subList(1, 4)));
                overTime(code + " phase centers", keys, 4, s.getPhaseCentersMap(), s::getPhaseCenters, d -> rust.findStationAntenna(index, d), (v, e) -> {
                    List<List<String>> own = antennas.get(keys.indexOf(e));
                    check(code + " signals", v.size(), own.size() - 1);
                    for (List<String> c : own.subList(1, own.size())) check(code + " phase center", v.get(PredefinedGnssSignal.valueOf(c.get(1))), c, 2);
                });
                likeOrekit(code + " eccentricity", s.getEccentricitiesTimeSpanMap(), rust.orekitEccentricities(index), (v, k) -> check(code + " eccentricity", v, eccentricities.get(k), 2));
                likeOrekit(code + " antenna", s.getAntennaKeyTimeSpanMap(), rust.orekitStationAntennas(index), (v, k) -> check(code + " antenna", List.of(v.getName(), v.getRadomeCode(), v.getSerialNumber()), keys.get(k).subList(1, 4)));
                // Orekit has a list of phase centers for each time with an antenna, and looks for it in the middle of that time
                int k0 = 0;
                List<RustGnssFiles.Change> changes = rust.orekitStationAntennas(index);
                for (var span = s.getAntennaKeyTimeSpanMap().getFirstSpan(); span != null && k0 < changes.size(); span = span.next()) {
                    int k = changes.get(k0++).entry();
                    if (span.getData() == null || k < 0) continue;
                    for (AbsoluteDate d : new AbsoluteDate[] {AbsoluteDate.createMedian(span.getStart(), span.getEnd()), span.getStart()}) {
                        Map<GnssSignal, Vector3D> v = s.getPhaseCentersMap().get(d);
                        check(code + " signals", v == null ? -1 : v.size(), antennas.get(k).size() - 1);
                        if (v != null) for (List<String> c : antennas.get(k).subList(1, antennas.get(k).size())) check(code + " phase center", v.get(PredefinedGnssSignal.valueOf(c.get(1))), c, 2);
                    }
                }
                List<PsdCorrection> corrections = new ArrayList<>();
                s.getPsdTimeSpanMap().forEach(corrections::addAll);
                List<List<String>> motions = named(r, "post seismic").stream().sorted(Comparator.comparing(m -> date(m, 3))).toList();
                check(code + " corrections", corrections.size(), motions.size());
                for (int k = 0; k < Math.min(motions.size(), corrections.size()); k++) {
                    PsdCorrection c = corrections.get(k);
                    List<String> m = motions.get(k);
                    check(code + " axis", c.getAxis().ordinal() + " " + c.getEvolution().ordinal(), m.get(1) + " " + m.get(2));
                    check(code + " earthquake", c.getEarthquakeDate(), date(m, 3));
                    check(code + " amplitude", c.getAmplitude(), Double.parseDouble(m.get(5)));
                    check(code + " relaxation", c.getRelaxationTime(), Double.parseDouble(m.get(6)));
                }
            }
            orientation(java, named(records, "orientation"));
            history(java, rust);
        }

        /** Histories of Earth orientation that both sides made from a file. */
        static int histories;

        /** Every value of every day, also of those that Orekit puts at the start and the end. */
        static void history(Sinex java, RustGnssFiles rust) {
            TimeScales scales = DataContext.getDefault().getTimeScales();
            IERSConventions c = IERSConventions.values()[R.nextInt(3)];
            ITRFVersion itrf = R.nextBoolean() ? ITRFVersion.ITRF_2014 : ITRFVersion.ITRF_2020;
            List<EOPEntry> days = new ArrayList<>();
            long[] want = null;
            try { java.getEopLoader(itrf).fillHistory(c.getNutationCorrectionConverter(scales), days); want = EopFilesParity.flat(new EOPHistory(c, 3, days, true, scales).getEntries()); } catch (RuntimeException e) { }
            boolean strict = false;
            if (likeOrekit) try (RustContext made = rust.earthOrientation(ctx, c, false, itrf)) { strict = true; } catch (IOException e) { }
            try (RustReading how = likeOrekit ? RustReading.likeOrekit() : null; RustContext made = rust.earthOrientation(ctx, c, false, itrf, how)) {
                histories++;
                check("history", want == null ? null : Arrays.toString(want), Arrays.toString(RustEarthFrames.entries(made)));
                if (likeOrekit) problems(how, strict, 0);
            } catch (IOException e) {
                if (likeOrekit) { if (want != null && REFUSED.stream().noneMatch(e.getMessage()::contains)) fail("history: " + e.getMessage()); return; }
                if (want != null && !e.getMessage().contains("is missing") && !e.getMessage().contains("what time it covers")) fail("history: " + e.getMessage());
            }
        }

        static SatInSystem satellite(String name) { return new SatInSystem(SatelliteSystem.parseSatelliteSystem(name.substring(0, 1)), Integer.parseInt(name.substring(1))); }

        /** Orekit gives zero for what is missing. */
        static void orientation(Sinex java, List<List<String>> records) {
            if (records.isEmpty() || java.getFileEpochStartTime() == null || java.getFileEpochEndTime() == null) return;
            TreeSet<EOPEntry> history = new TreeSet<>(new ChronologicalComparator());
            java.getEopLoader(ITRFVersion.ITRF_2020).fillHistory(IERSConventions.IERS_2010.getNutationCorrectionConverter(DataContext.getDefault().getTimeScales()), history);
            Map<AbsoluteDate, EOPEntry> byDate = new HashMap<>();
            history.forEach(e -> byDate.put(e.getDate(), e));
            for (List<String> r : records) {
                EOPEntry e = byDate.get(date(r, 1));
                double[] v = r.subList(3, 11).stream().mapToDouble(Double::parseDouble).map(x -> Double.isNaN(x) ? 0.0 : x).toArray();
                if (e == null) { fail("orientation " + r); return; }
                double[] want = {e.getX(), e.getY(), e.getLOD(), e.getUT1MinusUTC()};
                for (int k = 0; k < 4; k++) check("orientation " + k, want[k], v[k]);
                if (v[4] != 0 && v[5] != 0) { check("nutation", e.getDdPsi(), v[4]); check("nutation", e.getDdEps(), v[5]); }
                if (v[6] != 0 && v[7] != 0) { check("nutation", e.getDx(), v[6]); check("nutation", e.getDy(), v[7]); }
            }
        }
    }

    static boolean chance(int n) { return R.nextInt(n) == 0; }

    /** A date as SINEX files give it, with a year of two or four digits. */
    static String sinexDate(int year, int day, int second, boolean full) { return String.format("%0" + (full ? 4 : 2) + "d:%03d:%05d", full ? year : year % 100, day, second); }

    /** Times that follow each other, of which the first and the last may be open. */
    static List<String[]> spans(int n, boolean full) {
        List<String[]> all = new ArrayList<>();
        // years of two digits are from 1951 to 2050
        int year = pick(new Integer[] {1951, 1952, 1972, 1980, 1999, 2000, 2005, 2015, 2016, 2045, R.nextInt(1960, 2040)});
        String open = sinexDate(0, 0, 0, full), from = chance(3) ? open : sinexDate(year, R.nextInt(1, 366), 0, full);
        // the files start in 2001 at the latest
        if (from.equals(open)) year = Math.max(year, 2001);
        for (int i = 0; i < n && year < 2049; i++) {
            year++;
            int day = R.nextInt(1, 367);
            // the next time starts a second after the end of this one, later, or at its very end
            boolean touch = chance(3);
            String until = i == n - 1 && chance(2) ? open : sinexDate(year, day, touch ? 43200 : 86399, full);
            all.add(new String[] {from, until});
            from = touch ? until : sinexDate(year, day + (chance(3) ? 5 : 1), 0, full);
            if (day > 360) { year++; from = sinexDate(year, 3, 0, full); }
        }
        return all;
    }

    static String randomStations() {
        StringBuilder s = new StringBuilder(String.format("%%=SNX 2.0%d IGN %s IGN %s %s P 00012 1 S%n", R.nextInt(3), sinexDate(2020, 3, 57600, false), sinexDate(pick(new Integer[] {1951, 1980, 2001}), 1, 0, false), sinexDate(2049, 5, 0, false)));
        List<String> codes = List.of("AAAA", "BBBB", "CC01");
        Function<String[], String> places = v -> String.join(" ", v);
        IntFunction<String> vector = width -> IntStream.range(0, 3).mapToObj(i -> String.format("%" + width + "." + (width == 6 ? 4 : 4) + "f", R.nextDouble(-0.5, 0.9)).replace("-0.", "-.").replaceFirst("^0\\.", " .")).map(x -> String.format("%" + width + "s", x)).collect(Collectors.joining(" "));
        s.append("+SITE/ID\n");
        for (String code : codes) for (int i = 0; i < (chance(4) ? 2 : 1); i++) s.append(String.format(" %4s  %s 1000%dM00%d P somewhere%n", code, "AB".charAt(i), codes.indexOf(code), i + 1));
        s.append("-SITE/ID\n+SITE/ANTENNA\n");
        // the same antenna with and without radome and serial number, in the order in which Orekit looks for its phase centers
        String[] radomes = {"NONE", "SCIS"}, serials = {"-----", "12345"};
        for (String code : codes) for (String[] span : spans(R.nextInt(4), false)) s.append(String.format(" %4s  A    1 P %s %s %-15s %4s %s%n", code, span[0], span[1], "ANT" + R.nextInt(3), pick(radomes), pick(serials)));
        s.append("-SITE/ANTENNA\n+SITE/GPS_PHASE_CENTER\n");
        for (int i = 0; i < 3; i++) for (String radome : radomes) for (String serial : serials) if (radome.equals("NONE") && serial.equals("-----") || chance(2))
            s.append(String.format(" %-15s %4s %s %s %s IGS14_1935%n", "ANT" + i, radome, serial, vector.apply(6), vector.apply(6)));
        s.append("-SITE/GPS_PHASE_CENTER\n");
        if (chance(2)) {
            s.append("+SITE/GAL_PHASE_CENTER\n");
            for (int i = 0; i < 3; i++) if (chance(2)) for (int k = 0; k < 3; k++) s.append(String.format(" %-15s NONE ----- %s %s IGS14_1935%n", "ANT" + i, vector.apply(6), k < 2 ? vector.apply(6) : " ".repeat(20)));
            s.append("-SITE/GAL_PHASE_CENTER\n");
        }
        s.append("+SITE/ECCENTRICITY\n");
        for (String code : codes) { String axes = pick(new String[] {"UNE", "XYZ"}); for (String[] span : spans(R.nextInt(4), false)) s.append(String.format(" %4s  A    1 P %s %s %s %s%n", code, span[0], span[1], axes, vector.apply(8))); }
        s.append("-SITE/ECCENTRICITY\n");
        if (chance(2)) {
            s.append("+SATELLITE/PHASE_CENTER\n");
            for (int i = 0; i < 6; i++) {
                String system = pick(new String[] {"G", "E", "R", "J"});
                String[] signals = switch (system) { case "E" -> new String[] {"1", "5", "6", "7", "8"}; default -> new String[] {"1", "2", "5"}; };
                int a = R.nextInt(signals.length), b = (a + 1) % signals.length;
                boolean two = !chance(3);
                s.append(String.format(" %s%03d %s %s %s %20s IGS14_1935 A E%n", system, 10 + i, signals[a], vector.apply(6), two ? signals[b] : " ", two ? vector.apply(6) : ""));
            }
            s.append("-SATELLITE/PHASE_CENTER\n");
        }
        s.append("+SOLUTION/EPOCHS\n");
        for (String code : codes) for (String[] span : spans(R.nextInt(1, 3), false)) s.append(String.format(" %4s  A    1 P %s %s %s%n", code, span[0], span[1], span[0]));
        s.append("-SOLUTION/EPOCHS\n+SOLUTION/ESTIMATE\n");
        int[] index = {1};
        // type, station, date, unit and value
        interface Estimate { void add(String type, String code, String date, String unit, double value); }
        Estimate estimate = (type, code, date, unit, value) -> s.append(String.format(Locale.US, " %5d %-6s %4s  A    1 %s %-4s 2 %21.14E %11.5E%n", index[0]++, type, code, date, unit, value, 0.001));
        for (String code : codes) for (int i = 0; i < (chance(4) ? 2 : 1); i++) {
            String date = sinexDate(chance(6) ? pick(new Integer[] {1951, 2049, 2050}) : R.nextInt(1951, 2051), R.nextInt(1, 366), 43200, false), unit = pick(new String[] {"m/y", "m/yr"});
            for (String axis : List.of("X", "Y", "Z")) estimate.add("STA" + axis, code, date, "m", R.nextDouble(-6.4e6, 6.4e6));
            if (chance(2)) for (String axis : List.of("X", "Y", "Z")) estimate.add("VEL" + axis, code, date, unit, R.nextDouble(-0.1, 0.1));
        }
        for (String code : codes) for (String axis : List.of("E", "N", "U")) if (chance(3)) {
            String kind = pick(new String[] {"LOG_", "EXP_"}), date = sinexDate(R.nextInt(1980, 2030), R.nextInt(1, 366), 100, false);
            boolean first = R.nextBoolean();
            for (int k = 0; k < 2; k++) if (k == 0 == first) estimate.add("A" + kind + axis, code, date, "m", R.nextDouble(-0.1, 0.1)); else estimate.add("T" + kind + axis, code, date, "y", R.nextDouble(0.1, 10));
        }
        if (chance(2)) {
            int year = R.nextInt(1981, 2028), day = R.nextInt(1, 360);
            boolean angles = R.nextBoolean();
            for (String type : List.of("XPO", "YPO", "LOD", "UT", angles ? "NUT_X" : "NUT_LN", angles ? "NUT_Y" : "NUT_OB")) {
                boolean time = type.equals("LOD") || type.equals("UT");
                String unit = time ? pick(new String[] {"ms", "s", "ns", "ps"}) : pick(new String[] {"mas", "as", "nas", "pas", "mrad"});
                double size = unit.startsWith("m") ? 1e3 : unit.startsWith("n") ? 1e9 : unit.startsWith("p") ? 1e12 : 1;
                for (int i = 0; i < 4; i++) estimate.add(type, "----", sinexDate(year, day + i, 43200, false), unit, R.nextDouble(-0.4, 0.4) * size * (unit.endsWith("rad") ? 1e-6 : 1));
            }
        }
        return s.append("-SOLUTION/ESTIMATE\n%ENDSNX\n").toString();
    }

    static String randomBiases() {
        StringBuilder s = new StringBuilder(String.format("%%=BIA 1.00 IGN %s IGN %s %s R 00000012%n", sinexDate(2022, 3, 57600, true), sinexDate(pick(new Integer[] {1951, 1980, 2001}), 1, 0, true), sinexDate(2049, 5, 0, true)));
        s.append("+BIAS/DESCRIPTION\n");
        BiConsumer<String, Object> put = (name, value) -> s.append(String.format(" %-39s %s%n", name, value));
        if (chance(2)) put.accept("OBSERVATION_SAMPLING", String.format("%12d", chance(4) ? -1 : 30));
        if (chance(2)) put.accept("PARAMETER_SPACING", String.format("%12d", chance(4) ? -1 : 86400));
        put.accept("DETERMINATION_METHOD", "COMBINED_ANALYSIS");
        if (chance(2)) put.accept("BIAS_MODE", pick(new String[] {"ABSOLUTE", "RELATIVE"}));
        if (!chance(4)) put.accept("TIME_SYSTEM", pick(new String[] {"G", "R", "E", "C", "J", "I", "S", "UTC", "TAI"}));
        s.append("-BIAS/DESCRIPTION\n+BIAS/SOLUTION\n");
        for (int n = R.nextInt(1, 12); n > 0; n--) {
            String system = pick(new String[] {"G", "R", "E", "C", "J", "I", "S"}), station = chance(3) ? "STA" + n + "00XYZ" : "";
            boolean differential = R.nextBoolean(), phase = R.nextBoolean();
            String signal = pick(phase ? new String[] {"L1C", "L2W", "L5Q"} : new String[] {"C1C", "C1W", "C5Q"}), other = differential ? pick(phase ? new String[] {"L2C", "L7X"} : new String[] {"C2W", "C7X", "L2L"}) : "";
            String unit = pick(phase ? new String[] {"cyc", "mcyc"} : new String[] {"ns", "ps", "s", "ms"});
            for (String[] span : spans(R.nextInt(1, 5), true))
                s.append(String.format(Locale.US, " %s  %4s %-3s %-9s %-4s %-4s %s %s %-4s %21.15f %11.4f%n", differential ? "DSB" : "OSB", station.isEmpty() ? system + "0" + (10 + n) : "", station.isEmpty() ? system + String.format("%02d", n) : system, station, signal, other, span[0], span[1], unit, R.nextDouble(-99, 99), 0.01));
        }
        return s.append("-BIAS/SOLUTION\n%=ENDBIA\n").toString();
    }

    static final class Biases {
        static SinexBias java(String text) { return new SinexBiasParser(DataContext.getDefault().getTimeScales()).parse(sources(text)); }

        static void compare(SinexBias java, RustGnssFiles rust) {
            List<List<String>> records = rust.records();
            header(java, records);
            BiasDescription d = java.getDescription();
            Function<String, String> only = name -> named(records, name).stream().map(r -> r.get(1)).findFirst().orElse(null);
            check("sampling", d.getObservationSampling() == -1 ? null : "" + d.getObservationSampling(), only.apply("sampling"));
            check("spacing", d.getParameterSpacing() == -1 ? null : "" + d.getParameterSpacing(), only.apply("spacing"));
            check("method", d.getDeterminationMethod(), only.apply("method"));
            check("mode", d.getBiasMode(), only.apply("mode"));
            check("time system", d.getTimeSystem() == null ? null : d.getTimeSystem().getOneLetterCode() == null ? d.getTimeSystem().getKey() : d.getTimeSystem().getOneLetterCode(), only.apply("time system"));
            List<List<List<String>>> series = groups(records, "series");
            int all = 0;
            for (SatelliteDifferentialSignalBias b : java.getSatellitesDsb().values()) all += b.getDsb().getAvailableObservationPairs().size();
            for (SatelliteObservableSpecificSignalBias b : java.getSatellitesOsb().values()) all += b.getOsb().getAvailableObservations().size();
            for (StationDifferentialSignalBias b : java.getStationsDsb().values()) for (SatelliteSystem s : b.getAvailableSatelliteSystems()) all += b.getDsb(s).getAvailableObservationPairs().size();
            for (StationObservableSpecificSignalBias b : java.getStationsOsb().values()) for (SatelliteSystem s : b.getAvailableSatelliteSystems()) all += b.getOsb(s).getAvailableObservations().size();
            check("series", all, series.size());
            for (int i = 0; i < series.size(); i++) {
                List<String> r = series.get(i).getFirst();
                SatInSystem satellite = Stations.satellite(r.get(2));
                TimeSpanMap<Double> map;
                if (r.get(1).equals("DSB")) map = (r.get(3).isEmpty() ? java.getSatellitesDsb().get(satellite).getDsb() : java.getStationsDsb().get(r.get(3)).getDsb(satellite.getSystem())).getTimeSpanMap(r.get(4), r.get(5));
                else map = (r.get(3).isEmpty() ? java.getSatellitesOsb().get(satellite).getOsb() : java.getStationsOsb().get(r.get(3)).getOsb(satellite.getSystem())).getTimeSpanMap(r.get(4));
                if (map == null) { fail("Orekit does not have " + r); return; }
                List<List<String>> biases = series.get(i).subList(1, series.get(i).size());
                Stations.likeOrekit(r.toString(), map, rust.orekitBiases(i), (v, k) -> check(r + " of Orekit", v, Double.parseDouble(biases.get(k).get(1))));
                for (int k = 0; k < 10 && !likeOrekit; k++) {
                    AbsoluteDate at = date(biases.get(R.nextInt(biases.size())), 2 + (k & 2)).shiftedBy(k < 4 ? 0 : R.nextDouble(-1e5, 1e5));
                    if (at.isInfinite()) continue;
                    int found = rust.findBias(i, at);
                    check(r + " at " + at, map.get(at), found < 0 ? null : Double.parseDouble(biases.get(found).get(1)));
                }
            }
        }
    }

    /** Whether a file that only Rust refuses is one where Orekit loses or makes up data. */
    static boolean deliberate(String reason, String text) {
        for (String s : new String[] {"a clock without values", "ends before it starts", "an unfinished", "outside a", "two types", "lost frequencies", "without a list", "given twice",
            "missing directions", "without phase center", "without type", "without frequencies",
            // SINEX
            "ends within a block", "special characters", "unfinished block", "not complete", "not supported", "that does not give it", "calendar date", "unknown axes", "more phase centers",
            "no phase center for", "after dates", "both a satellite", "more than six values", "minus sign", "from the same date", "without a name", "no antenna of", "no satellite", "too many directions", "ignores because"}) if (reason.contains(s)) return true;
        return reason.contains("ends within") || reason.contains("a negative count") || reason.contains("without lines") || reason.contains("does not apply")
            || reason.contains("an unfinished list") || reason.contains("without seconds") || reason.contains("beyond the last type") || reason.contains("after numbers of")
            || reason.contains("no observation types") || reason.contains("listed twice") || reason.contains("missing clock offset") || reason.contains("after an event record");
    }

    /** Files with a zero between them. */
    static DataSource[] sources(String text) { return Arrays.stream(text.split("\0")).map(t -> source("x", t)).toArray(DataSource[]::new); }

    /** Several files read as one: different ones, and the same with other digits. */
    static final Pattern LAST = Pattern.compile("(?m)^ +\\d+ XPO +\\S+ +\\S+ +(?:\\S+ +)?(\\d\\d:\\d{3}:\\d{5})");
    static final Pattern POLE = Pattern.compile("\\bXPO +\\S+ +\\S+ +\\S+ +(\\d\\d:\\d{3}):\\d{5}");

    /** The same file if it has no Earth orientation, else one that ends up to six seconds after midnight of the day of the last estimate. */
    static String endingSoon(String text) {
        String last = POLE.matcher(text).results().map(m -> m.group(1)).max(Comparator.naturalOrder()).orElse(null);
        return last == null ? text : text.replaceFirst("^(%=SNX(?: +\\S+){5} )\\S{12}", "$1" + last + ":0000" + R.nextInt(7));
    }

    /** Files that end 0 to 6 s after their last estimate of Earth orientation, so that it is one of the seconds where Orekit repeats the first one. */
    static void ends(Kind<Sinex> kind, List<Path> files) throws IOException {
        int read = 0;
        for (Path file : files) {
            String text = text(file), last = LAST.matcher(text).results().map(m -> m.group(1)).max(Comparator.naturalOrder()).orElse(null);
            if (last == null) continue;
            for (int k = 0; k < 7; k++) {
                String end = last.substring(0, 7) + String.format("%05d", Integer.parseInt(last.substring(7)) + k);
                read += both(kind, file.getFileName() + " ends at " + end, text.replaceFirst("^(%=SNX(?: +\\S+){5} )\\S{12}", "$1" + end), false);
            }
        }
        // the length of day and offsets of the nutation, both or only one of them, for a file with the pole and UT1-UTC on four days
        String days = text(find("sinex/cod20842-small.snx").getFirst());
        for (List<String> names : List.of(List.of("LOD"), List.of("LOD", "NUT_LN"), List.of("LOD", "NUT_OB"), List.of("LOD", "NUT_LN", "NUT_OB"), List.of("LOD", "NUT_X"), List.of("LOD", "NUT_X", "NUT_Y"))) {
            java.util.regex.Matcher ut = Pattern.compile("(?m)^( +\\d+) UT    (.{12}(\\d) \\S{12}).*$").matcher(days);
            String text = ut.replaceAll(m -> m.group() + names.stream().map(n -> String.format("%n%s %-6s%s %-4s 2 %21.14E .100000E-02", m.group(1), n, m.group(2), n.equals("LOD") ? "ms" : "mas", R.nextDouble(-2, 2))).collect(Collectors.joining()));
            for (int k = 0; k < 7; k++) {
                int before = Stations.histories;
                both(kind, names + " that ends at " + k, text.replaceFirst("^(%=SNX(?: +\\S+){5} )\\S{12}", "$1" + "19:353:0000" + k), false);
                if (Stations.histories == before) fail("no history");
            }
        }
        report("station files that end soon after an estimate, " + read + " read");
        if (read == 0) failures++;
    }

    static <T> void joined(Kind<T> kind, String what, List<Path> files, int rounds) throws IOException {
        List<String> texts = new ArrayList<>();
        for (Path file : files) if (text(file).length() < 400_000) texts.add(text(file));
        int[] outcome = new int[3];
        for (int round = 0; round < rounds; round++) {
            List<String> some = new ArrayList<>();
            for (int k = R.nextInt(2, 5); k > 0; k--) {
                char[] one = (some.isEmpty() || R.nextInt(3) > 0 ? texts.get(R.nextInt(texts.size())) : some.getFirst()).toCharArray();
                // values only, not names
                if (R.nextBoolean()) for (int i = R.nextInt(2, 2000); i < one.length - 1; i += R.nextInt(1, 2000)) if (one[i] == '.' && " -".indexOf(one[one[i - 1] == '0' ? i - 2 : i - 1]) >= 0 && Character.isDigit(one[i + 1])) one[i + 1] = (char) ('0' + R.nextInt(10));
                String text = R.nextInt(3) == 0 ? endingSoon(new String(one)) : new String(one);
                some.add(R.nextInt(3) == 0 ? text.replaceAll("(?m)^ +\\d+ " + List.of("NUT_LN", "NUT_OB", "NUT_X", "NUT_Y").get(R.nextInt(4)) + " .*\\n", "") : text);
            }
            outcome[both(kind, what + " " + round, String.join("\0", some), false)]++;
        }
        report(what + ", " + outcome[1] + " read, " + outcome[0] + " refused by both, " + outcome[2] + " by Rust only");
        if (outcome[1] == 0) failures++;
    }

    /** Whether Rust reads like Orekit, and why it may refuse files then: patterns with a number of cases for each. */
    static boolean likeOrekit;
    static final Map<String, Integer> kept = new TreeMap<>();
    /** What was wrong with files read like Orekit. */
    static final Map<String, Integer> problems = new TreeMap<>();
    /** The last errors of both. */
    static String refusal;
    static final List<String> REFUSED = List.of("two types with the same name", "a block name with special characters", "more directions than such a file can have", "an orientation of the Earth that is not a number", "fewer than four days");

    /** There are problems in those files that are not read strictly, and only there. */
    static final Set<String> REMARKS = Set.of("a line that is not one of a day, and does not count", "a number that is not finite", "a second line for a date, which cannot be read", "the file ends within a message");

    static void problems(RustReading how, boolean strict, long lines) {
        List<RustReading.Problem> found = how.problems();
        // the strict way reads these, which Orekit cannot
        if (found.stream().noneMatch(p -> p.what().endsWith("a gzip file in a .Z file"))) check("problems of a file that is " + (strict ? "" : "not ") + "read strictly, " + found, !strict,
            // the strict way passes over some as well, without a word
            strict ? !REMARKS.containsAll(found.stream().map(RustReading.Problem::what).toList()) : !found.isEmpty());
        found.stream().map(RustReading.Problem::what).distinct().map(p -> p.replaceFirst("(?s)^(/.*?|\\S+\\.\\S+): ", "").replaceFirst("(?s)(cannot read|are not separated).*", "$1 ...")).forEach(p -> problems.merge(p, 1, Integer::sum));
        if (found.stream().anyMatch(p -> p.line() > lines)) fail("a problem beyond the last line: " + found);
    }

    /** Compares a file read like Orekit, which must have the same data without exception. */
    static <T> int lenient(Kind<T> kind, String name, String text) {
        T java = null;
        String why = "";
        context = name;
        RuntimeException thrown = null;
        try { java = kind.java.apply(text); } catch (RuntimeException e) { why = String.valueOf(e.getMessage()); thrown = e; }
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        boolean strict = true;
        try (RustGnssFiles rust = new RustGnssFiles(ctx, kind.kind, bytes)) { rust.records(); } catch (IOException e) { strict = false; }
        try (RustReading how = RustReading.likeOrekit(); RustGnssFiles rust = new RustGnssFiles(ctx, kind.kind, bytes, null, how)) {
            compared++;
            if (java == null) { fail("only Orekit refuses it: " + why); return 0; }
            problems(how, strict, text.split("\0").length == 1 ? (kind.kind == RustGnssFiles.Kind.OBSERVATIONS && compact(text) ? Long.MAX_VALUE : text.lines().count()) : Long.MAX_VALUE);
            kind.compare.accept(java, rust);
            return 1;
        } catch (IOException e) {
            compared++;
            if (java == null) {
                refusal = why + "; " + e.getMessage();
                // what the port refuses alone may come before what Orekit refuses
                boolean own = false;
                for (String s : REFUSED) own |= e.getMessage().contains(s);
                errors(thrown, name(thrown, kind.kind, text), own);
                return 0;
            }
            for (String s : REFUSED) if (e.getMessage().contains(s)) { kept.merge(s, 1, Integer::sum); return 2; }
            fail("only Rust refuses it: " + e.getMessage());
            return 2;
        }
    }

    /** Compares the errors of a file that both refuse, which has this name in those of Orekit. */
    static void errors(Throwable java, String file, boolean strict) {
        String difference = RustErrors.difference(java, ctx, file, strict);
        if (difference != null) fail(difference);
    }

    /** Compares what is not there, which Rust gives as -1 and Orekit as an exception. */
    static void missing(String what, int found, Runnable orekit) {
        try { orekit.run(); } catch (RuntimeException e) {
            if (found >= 0) fail("only Orekit does not have the " + what); else errors(e, "x", false);
            return;
        }
        if (found < 0) fail("only Rust does not have the " + what);
    }

    /** The name of a file in an error: one that is compressed has another name where it is uncompressed than where it is read. */
    static String name(Throwable java, RustGnssFiles.Kind kind, String text) {
        if (kind != RustGnssFiles.Kind.OBSERVATIONS || !compact(text)) return "x";
        String name = compactName(text);
        return Arrays.stream(java.getStackTrace()).anyMatch(s -> s.getClassName().contains("Hatanaka")) ? name : name.replaceFirst("d$", "o").replaceFirst("crx$", "rnx");
    }

    record Kind<T>(RustGnssFiles.Kind kind, Function<String, T> java, BiConsumer<T, RustGnssFiles> compare) { }

    static final Pattern TIME_SYSTEM = Pattern.compile("(?m)^ TIME_SYSTEM +(\\S+)");
    /** Reasons why only Rust refused files, since the last report. */
    static final Map<String, Integer> alone = new TreeMap<>();

    /** Reads a text on both sides; returns 1 if both read it, 0 if both refuse it, 2 if Rust refuses it on purpose. */
    static <T> int both(Kind<T> kind, String name, String text, boolean damaged) {
        if (likeOrekit) return lenient(kind, name, text);
        T java = null;
        String why = "";
        context = name;
        RuntimeException thrown = null;
        try { java = kind.java.apply(text); } catch (RuntimeException e) { why = String.valueOf(e.getMessage()); thrown = e; }
        try (RustGnssFiles rust = new RustGnssFiles(ctx, kind.kind, text.getBytes(StandardCharsets.UTF_8), own == null ? null : own.rust())) {
            compared++;
            if (java == null) { fail("only Orekit refuses it: " + why); return 0; }
            kind.compare.accept(java, rust);
            return 1;
        } catch (IOException e) {
            compared++;
            boolean known = damaged ? deliberate(e.getMessage(), text)
                : e.getMessage().contains("ends within its header") || e.getMessage().contains("a time system after dates") && TIME_SYSTEM.matcher(text).results().map(m -> m.group(1)).distinct().count() > 1;
            if (java != null && known) { alone.merge(e.getMessage().replaceAll(".*\\((.*?)\\):(?s:.*)|line \\d+.*|\\d+", "$1"), 1, Integer::sum); return 2; }
            if (java != null) fail("only Rust refuses it: " + e.getMessage());
            else errors(thrown, name(thrown, kind.kind, text), true);
            if (java == null && !damaged) System.out.println("     both refuse " + name + ": " + why.lines().findFirst().orElse(""));
            return 0;
        }
    }

    static <T> void files(Kind<T> kind, String what, List<Path> files) throws IOException {
        int[] outcome = new int[3];
        for (Path file : files) outcome[both(kind, file.getFileName().toString(), text(file), false)]++;
        report(what + ", " + outcome[1] + " files read, " + outcome[0] + " refused by both, " + outcome[2] + " by Rust only");
        if (outcome[1] == 0) failures++;
    }

    static <T> T pick(T[] all) { return all[R.nextInt(all.length)]; }

    static <T> void random(Kind<T> kind, String what, Supplier<String> text, int count) {
        int[] outcome = new int[3];
        for (int i = 0; i < count; i++) outcome[both(kind, what + " " + i, text.get(), true)]++;
        // these have nothing that is not supported, and no list of scaled types that Orekit does not apply
        if (alone.keySet().stream().anyMatch(r -> r.contains("scale factor")) || outcome[2] > 0 && (what.contains("station") || what.contains("bias"))) fail(what + ", refused by Rust only: " + alone);
        report(what + ", " + outcome[1] + " read, " + outcome[0] + " refused by both, " + outcome[2] + " by Rust only");
        if (outcome[1] == 0) failures++;
    }

    static final String[] SYMBOLS = {" ", " ", "0", "9", "1", "-", ".", "D", "E", "x", "\t", "\u00e9", "G", "R", "+", "N", "d", ">", "&", "M", "L", "/"};

    /** The start of a file, as long as allowed, that both sides read; null if there is none. */
    static <T> List<String> start(Kind<T> kind, Path file, int most) throws IOException {
        List<String> lines = text(file).lines().toList();
        for (int n = Math.min(lines.size(), most); n > 0; n--) {
            try (RustGnssFiles rust = new RustGnssFiles(ctx, kind.kind, (String.join("\n", lines.subList(0, n)) + "\n").getBytes(StandardCharsets.UTF_8))) { return lines.subList(0, n); }
            catch (IOException e) { if (n < most / 3) return null; }
        }
        return null;
    }

    /** Damages files at random places: both sides must refuse the same ones, and read the same from the others. */
    static <T> void damaged(Kind<T> kind, String what, List<Path> files, int rounds, int most) throws IOException {
        int[] outcome = new int[3];
        for (Path file : files) {
            List<String> original = start(kind, file, most);
            if (original == null) continue;
            for (int round = 0; round < rounds; round++) {
                List<String> lines = new ArrayList<>(original);
                int at = R.nextInt(lines.size()), other = R.nextInt(lines.size());
                String line = lines.get(at);
                int column = line.isEmpty() ? 0 : R.nextInt(line.length());
                switch (R.nextInt(12)) {
                    case 0 -> lines.remove(at);
                    case 1 -> lines.add(at, line);
                    case 2 -> lines.set(at, line.substring(0, column));
                    case 3 -> lines.set(at, line.substring(0, column) + " " + line.substring(column));
                    case 4 -> lines.set(at, line.isEmpty() ? " " : line.substring(0, column) + line.substring(column + 1));
                    case 5 -> lines.add(at, lines.get(other));
                    case 6 -> lines.set(at, "");
                    default -> { if (!line.isEmpty()) lines.set(at, line.substring(0, column) + SYMBOLS[R.nextInt(SYMBOLS.length)] + line.substring(column + 1)); }
                }
                // Orekit never returns from a compressed file with a blank third line (finding F64)
                if (compact(lines.getFirst()) && lines.size() > 2 && lines.get(2).isBlank()) continue;
                String text = String.join(R.nextInt(3) == 0 ? "\r\n" : "\n", lines) + "\n";
                String now = at < lines.size() ? lines.get(at) : "";
                outcome[both(kind, file.getFileName() + ", line " + (at + 1) + " [" + line + "] -> [" + now + "]", text, true)]++;
            }
        }
        report(what + ", damaged, " + outcome[1] + " read, " + outcome[0] + " refused by both, " + outcome[2] + " by Rust only");
        if (outcome[0] == 0 || outcome[1] == 0) failures++;
    }

    static List<Path> find(String pattern) throws IOException {
        PathMatcher m = FileSystems.getDefault().getPathMatcher("glob:" + pattern);
        Path root = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        try (Stream<Path> all = Files.walk(root)) { return all.filter(p -> m.matches(root.relativize(p)) && Files.isRegularFile(p)).sorted().toList(); }
    }

    static long heap() {
        for (int i = 0; i < 4; i++) System.gc();
        return Runtime.getRuntime().totalMemory() - Runtime.getRuntime().freeMemory();
    }

    /** Best time of some rounds (ms), and what the results take in memory (MB): Java objects after a collection, or the tables in Rust. */
    static void speed(String what, String text, int rounds, Function<String, ?> java, RustGnssFiles.Kind kind, Enum<?>[] tables) throws IOException {
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        double[] best = {1e99, 1e99};
        double size = 0, own = 0;
        for (int round = 0; round < rounds; round++) {
            long before = round == 0 ? heap() : 0, t = System.nanoTime();
            Object file = java.apply(text);
            best[0] = Math.min(best[0], System.nanoTime() - t);
            if (round == 0) size = (heap() - before) / 1e6;
            Objects.requireNonNull(file);
            t = System.nanoTime();
            try (RustGnssFiles rust = new RustGnssFiles(ctx, kind, bytes)) {
                best[1] = Math.min(best[1], System.nanoTime() - t);
                own = 0;
                for (Enum<?> table : tables) own += rust.table(table).byteSize() / 1e6;
            }
        }
        System.out.printf("%s, %.1f MB: Orekit %.1f ms, Rust %.2f ms (%.1fx)%s%n", what, bytes.length / 1e6, best[0] / 1e6, best[1] / 1e6, best[0] / best[1],
            own == 0 ? "" : String.format("; in memory Orekit %.1f MB, Rust %.1f MB (%.1fx)", size, own, size / own));
    }

    static void speed() throws IOException {
        Path day = find("rinex/DJIG*").getFirst();
        String text = text(day);
        speed("one day of observations, Hatanaka compressed", text, 4, Observations::java, RustGnssFiles.Kind.OBSERVATIONS, RustGnssFiles.Observations.values());
        speed("the same uncompressed", Observations.plain(text), 4, Observations::java, RustGnssFiles.Kind.OBSERVATIONS, RustGnssFiles.Observations.values());

        // a day of clocks, 30 s apart, with the header of a real file
        String part = text(find("gnss/clock/part-1.clk").getFirst()), header = part.substring(0, part.indexOf("END OF HEADER") + 13);
        StringBuilder clocks = new StringBuilder(header).append('\n');
        for (int i = 0; i < 2880; i++) for (int k = 1; k <= 60; k++)
            clocks.append(String.format("AS G%02d  2020 09 01 %02d %02d %9.6f  2   %19.12e %19.12e%n", k, i / 120, i / 2 % 60, 30.0 * (i % 2), R.nextDouble(-1e-3, 1e-3), 1e-10));
        speed("one day of clocks", clocks.toString(), 4, Clocks::java, RustGnssFiles.Kind.CLOCKS, RustGnssFiles.Clocks.values());
        RinexClock java = Clocks.java(clocks.toString());
        SampledClockModel model = java.extractClockModel("G07", 4);
        AbsoluteDate start = java.getEarliestEpoch();
        List<AbsoluteDate> dates = IntStream.range(0, 100_000).mapToObj(i -> start.shiftedBy(R.nextDouble(0, 86000))).toList();
        AntexLoader antennas = Antennas.java(text(find("antex/igs20-small.atx").getFirst()));
        FrequencyPattern pattern = antennas.getSatellitesAntennas().stream().flatMap(m -> IntStream.range(0, m.getSpansNumber()).mapToObj(m::get)).filter(a -> a.getType().equals("QZSS-2A")).findFirst().orElseThrow().getPattern(PredefinedGnssSignal.J01);
        List<Vector3D> directions = dates.stream().map(d -> new Vector3D(R.nextDouble(-7, 7), R.nextDouble(1.3, 1.57))).toList();
        double[] best = {1e99, 1e99, 1e99, 1e99};
        double sum = 0;
        try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.CLOCKS, clocks.toString().getBytes(StandardCharsets.UTF_8));
             RustGnssFiles atx = new RustGnssFiles(ctx, RustGnssFiles.Kind.ANTENNAS, text(find("antex/igs20-small.atx").getFirst()).getBytes(StandardCharsets.UTF_8))) {
            List<List<String>> records = atx.records();
            int number = -1;
            boolean found = false;
            for (List<String> r : records) {
                if (r.getFirst().equals("satellite")) found = r.get(1).equals("QZSS-2A");
                if (r.getFirst().equals("pattern")) { number++; if (found && r.get(1).equals("J01")) break; }
            }
            for (int round = 0; round < 8; round++) {
                long t = System.nanoTime();
                for (AbsoluteDate d : dates) sum += model.getOffset(d).getBias();
                best[0] = Math.min(best[0], System.nanoTime() - t);
                t = System.nanoTime();
                sum += rust.clockOffsets(6, 4, dates)[0];
                best[1] = Math.min(best[1], System.nanoTime() - t);
                t = System.nanoTime();
                for (Vector3D d : directions) sum += pattern.getPhaseCenterVariation(d);
                best[2] = Math.min(best[2], System.nanoTime() - t);
                t = System.nanoTime();
                sum += atx.variations(number, directions)[0];
                best[3] = Math.min(best[3], System.nanoTime() - t);
            }
        }
        for (int i = 0; i < 4; i++) best[i] /= dates.size();
        System.out.printf("ns per value, 1 thread: clock interpolated through 4 lines Orekit %.0f, Rust %.0f (%.1fx); phase center variation by azimuth Orekit %.0f, Rust %.0f (%.1fx)%s%n",
            best[0], best[1], best[0] / best[1], best[2], best[3], best[2] / best[3], sum == 0 ? "!" : "");
        speed("antennas", text(find("antex/igs20-small.atx").getFirst()), 60, Antennas::java, RustGnssFiles.Kind.ANTENNAS, new Enum<?>[0]);
        speed("stations", text(find("sinex/ESA0OPS*").getFirst()), 60, Stations::java, RustGnssFiles.Kind.STATIONS, new Enum<?>[0]);
        speed("biases", text(find("sinex/code.bia").getFirst()), 60, Biases::java, RustGnssFiles.Kind.BIASES, new Enum<?>[0]);
    }

    public static void main(String[] args) throws IOException {
        ctx = new RustContext(Setup.orekitData());
        GPS = DataContext.getDefault().getTimeScales().getGPS();
        int rounds = args.length > 0 ? Integer.parseInt(args[0]) : 60;
        // after the number of rounds either a seed, or the names of the kinds of files, for those alone
        if (args.length > 1 && Character.isDigit(args[1].charAt(0))) R = new SplittableRandom(Long.parseLong(args[1]));
        Predicate<String> wanted = kind -> args.length < 2 || Character.isDigit(args[1].charAt(0)) || List.of(args[1].split(",")).contains(kind);
        Kind<RinexObservation> observations = new Kind<>(RustGnssFiles.Kind.OBSERVATIONS, Observations::java, Observations::compare);
        List<Path> observed = find("**{.[0-9][0-9]o,.[0-9][0-9]d,.[0-9][0-9]o.Z,.[0-9][0-9]d.Z,.crx,.crx.gz}");
        if (wanted.test("observations")) {
            files(observations, "observation files", observed);
            List<String> texts = new ArrayList<>(), names = new ArrayList<>();
            int uncompressed = 0;
            for (Path file : observed) { texts.add(text(file)); names.add(file.getFileName().toString()); }
            for (int i = 0; i < 10 * rounds; i++) { texts.add(Observations.compressed(RinexWriterParity.randomObservations())); names.add("random compressed file " + i); }
            for (int i = 0; i < texts.size(); i++) {
                String text = texts.get(i);
                if (!compact(text)) continue;
                byte[] want = null, got = null;
                RuntimeException thrown = null;
                context = names.get(i);
                try { want = Observations.plain(text).getBytes(StandardCharsets.UTF_8); } catch (RuntimeException e) { thrown = e; }
                try { got = RustGnssFiles.uncompress(text.getBytes(StandardCharsets.UTF_8)); } catch (IOException e) {
                    if (thrown != null) errors(thrown, compactName(text), true);
                    // where Orekit writes the epoch at a wrong place
                    if (i >= observed.size() && e.getMessage().contains("a clock offset after an event record")) continue;
                }
                compared += want == null ? 1 : want.length;
                if (!Arrays.equals(want, got)) { context = names.get(i); fail("uncompressed text"); }
                if (i >= observed.size() && want != null) uncompressed++;
            }
            report("Hatanaka compressed files as text, " + uncompressed + " of " + 10 * rounds + " random ones read");
        }
        if (wanted.test("combinations")) {
            for (Path file : observed) if (Files.size(file) < 2_000_000) Observations.combinations(file.getFileName().toString(), text(file));
            Observations.allTypes(observations);
            report("combinations of observations");
            if (Observations.unknown > 0) System.out.println("     rows that Orekit cannot combine: " + Observations.unknown);
        }
        if (wanted.test("observations")) {
            damaged(observations, "observation files", observed, rounds, 120);
            random(observations, "random observation files", RinexWriterParity::randomObservations, 10 * rounds);
        }
        if (wanted.test("clocks")) {
            Kind<RinexClock> clocks = new Kind<>(RustGnssFiles.Kind.CLOCKS, Clocks::java, Clocks::compare);
            files(clocks, "clock files", find("gnss/clock/*"));
            damaged(clocks, "clock files", find("gnss/clock/*"), 4 * rounds, 90);
            spliced(find("gnss/clock/*"), 4 * rounds);
            random(clocks, "random clock files", RinexWriterParity::randomClocks, 40 * rounds);
        }
        if (wanted.test("own")) {
            Kind<RinexClock> clocks = new Kind<>(RustGnssFiles.Kind.CLOCKS, Clocks::java, Clocks::compare);
            // what another program defines, so that names are missing, too
            random(observations, "random observation files with types and scales of a program", () -> { own = Own.random(R); String text = RinexWriterParity.randomObservations(); if (R.nextInt(5) == 0) own = Own.random(R); return text; }, 20 * rounds);
            random(clocks, "random clock files with types and scales of a program", () -> { own = Own.random(R); String text = RinexWriterParity.randomClocks(); if (R.nextInt(5) == 0) own = Own.random(R); return text; }, 20 * rounds);
            int before = Observations.unknown;
            for (int i = 0; i < 10 * rounds; i++) {
                own = Own.random(R);
                Observations.combinations("own types " + i, RinexWriterParity.randomObservations());
                for (char letter : List.of('K', 'B', 'G')) Observations.combinations("own types " + i + " " + letter, Observations.oneRow(letter, own.names(R.nextBoolean())));
            }
            own = null;
            report("combinations of types of a program, " + (Observations.unknown - before) + " that Orekit cannot combine, " + Observations.twice + " files that the port refuses for two types with the same name");
        }
        if (wanted.test("antennas")) {
            Kind<AntexLoader> antennas = new Kind<>(RustGnssFiles.Kind.ANTENNAS, Antennas::java, Antennas::compare);
            files(antennas, "antenna files", find("antex/*"));
            System.out.printf("     Orekit gave an antenna that is not valid at %d of %d dates%n", Antennas.invalid, Antennas.looked);
            damaged(antennas, "antenna files", find("antex/*"), 4 * rounds, 900);
            random(antennas, "random antenna files", Antennas::random, 20 * rounds);
        }
        if (wanted.test("stations")) {
            Kind<Sinex> stations = new Kind<>(RustGnssFiles.Kind.STATIONS, Stations::java, Stations::compare);
            List<Path> sinex = Stream.of("sinex/*.{snx,SNX}", "orbit-determination/**.snx").flatMap(p -> { try { return find(p).stream(); } catch (IOException e) { throw new UncheckedIOException(e); } }).toList();
            files(stations, "station files", sinex);
            System.out.println("     " + Stations.histories + " of them with Earth orientation");
            System.out.printf("     at %,d dates, Orekit gave an eccentricity or antenna that is not valid at %d, and none though there is one at %d%n", Stations.looked, Stations.invalid, Stations.missing);
            damaged(stations, "station files", sinex, 2 * rounds, 400);
            joined(stations, "joined station files", sinex, 4 * rounds);
            ends(stations, sinex);
            random(stations, "random station files", GnssFilesParity::randomStations, 20 * rounds);
        }
        if (wanted.test("biases")) {
            Kind<SinexBias> biases = new Kind<>(RustGnssFiles.Kind.BIASES, Biases::java, Biases::compare);
            List<Path> biased = find("sinex/*.{bia,BSX}");
            files(biases, "bias files", biased);
            damaged(biases, "bias files", biased, 4 * rounds, 400);
            joined(biases, "joined bias files", biased, 4 * rounds);
            random(biases, "random bias files", GnssFilesParity::randomBiases, 20 * rounds);
        }
        if (args.length < 2) speed();
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED");
        System.exit(failures == 0 ? 0 : 1);
    }
}
