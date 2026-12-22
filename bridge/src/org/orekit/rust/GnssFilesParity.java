package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.data.*;
import org.orekit.files.rinex.*;
import org.orekit.files.rinex.observation.*;
import org.orekit.files.rinex.clock.*;
import org.orekit.gnss.*;
import org.orekit.gnss.antenna.*;
import org.orekit.time.*;
import org.orekit.time.clocks.*;
import org.orekit.utils.TimeSpanMap;

import static java.lang.foreign.ValueLayout.*;

/** Compares GNSS observation files and what goes with them with Orekit, bit for bit; then the speed. */
public final class GnssFilesParity {
    static SplittableRandom R = new SplittableRandom(23);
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
        found.clear();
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
                else if (f instanceof List<?> list) r.add(list.stream().map(x -> (x instanceof SatInSystem s ? name(s) : String.valueOf(x).replaceAll("[^ -~]", "?")) + ",").collect(Collectors.joining()));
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

    static boolean compact(String text) { return text.lines().findFirst().orElse("").contains("CRINEX VERS"); }

    /** A name by which Orekit's filter knows the format. */
    static String compactName(String text) { return text.startsWith(" ") && text.contains("3.0  ") && text.indexOf("3.0") < 9 || text.startsWith("3.0") ? "AAAA00AAA_R_20190320000_15M_30S_MO.crx" : "aaaa0010.01d"; }

    static final class Observations {
        static RinexObservation java(String text) {
            DataSource s = compact(text) ? new HatanakaCompressFilter().filter(source(compactName(text), text)) : source("x", text);
            return new RinexObservationParser().parse(s);
        }

        static Records records(RinexObservation file) {
            Records r = new Records();
            RinexObservationHeader h = file.getHeader();
            r.add("version", h.getFormatVersion(), h.getSatelliteSystem());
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
            for (SatelliteSystem s : SatelliteSystem.values()) h.getScaleFactorCorrections(s).forEach(c -> r.add("scale factor", s, c.getCorrection(), c.getTypesObsScaled()));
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
            GnssFilesParity.compare(records(java), records);
            boolean old = java.getHeader().getFormatVersion() < 3;
            Map<String, String[]> types = new HashMap<>();
            for (List<String> r : records) if (r.getFirst().equals("types")) types.put(r.get(1), r.get(2).split(","));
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
        }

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
            return new RinexClockParser().parse(source("x", text));
        }

        static Records records(RinexClock file) {
            Records r = new Records();
            RinexClockHeader h = file.getHeader();
            r.add("version", h.getFormatVersion(), h.getSatelliteSystem() == null ? "" : h.getSatelliteSystem());
            r.program(h.getProgramName(), h.getRunByName(), h.getCreationDateComponents(), h.getCreationTimeZone(), h.getCreationDate());
            h.getSystemObservationTypes().forEach((s, types) -> r.add("types", s, types));
            r.add("time system", h.getTimeSystem().getKey() == null ? "" : h.getTimeSystem().getKey());
            r.add("leap seconds", h.getLeapSecondsTAI(), h.getLeapSecondsGNSS());
            h.getListAppliedDCBS().forEach(d -> r.add("code bias", d.getSatelliteSystem(), d.getProgDCBS(), d.getSourceDCBS()));
            h.getListAppliedPCVS().forEach(d -> r.add("phase variation", d.getSatelliteSystem(), d.getProgPCVS(), d.getSourcePCVS()));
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

    static final class Antennas {
        /** Antennas that Orekit gives for a date when they are not valid, and dates looked at. */
        static int invalid, looked;

        static AntexLoader java(String text) { return new AntexLoader(source("x", text), GPS); }

        static void add(Records r, List<FrequencyPattern> patterns, Antenna a) {
            for (RadioWave w : a.getRadioWaves().stream().sorted(Comparator.comparing(Object::toString)).toList()) {
                r.add("pattern", w.toString(), a.getEccentricities(w));
                patterns.add(a.getPattern(w));
            }
        }

        /** Both sides are brought into the same order: satellites, then receivers, with the frequencies of each by name. */
        static void compare(AntexLoader java, RustGnssFiles rust) {
            Records want = new Records();
            List<FrequencyPattern> patterns = new ArrayList<>();
            List<List<String>> got = rust.records(), owners = got.stream().filter(r -> !r.getFirst().equals("pattern")).toList();
            List<SatelliteAntenna> satellites = new ArrayList<>();
            for (TimeSpanMap<SatelliteAntenna> map : java.getSatellitesAntennas()) map.forEach(satellites::add);
            Function<SatelliteAntenna, String> key = a -> a.getSatInSystem().getSystem().getKey() + "" + a.getSatInSystem().getPRN() + "\t" + a.getValidFrom().getSeconds() + "\t" + a.getValidFrom().getAttoSeconds();
            Map<String, SatelliteAntenna> byKey = new HashMap<>();
            for (SatelliteAntenna a : satellites) byKey.put(key.apply(a), a);
            Iterator<ReceiverAntenna> receivers = java.getReceiversAntennas().iterator();
            // follow the order of the file, which Orekit does not keep for satellites
            for (List<String> o : owners) {
                if (o.getFirst().equals("receiver") && receivers.hasNext()) {
                    ReceiverAntenna a = receivers.next();
                    want.add("receiver", a.getType(), a.getSinexCode() == null ? "" : a.getSinexCode(), a.getSerialNumber());
                    add(want, patterns, a);
                } else if (o.getFirst().equals("satellite")) {
                    SatelliteAntenna a = byKey.remove(o.get(3) + "\t" + o.get(6) + "\t" + o.get(7));
                    if (a == null) { fail("Orekit does not have " + o); return; }
                    want.add("satellite", a.getType(), a.getSinexCode() == null ? "" : a.getSinexCode(), a.getSatInSystem(), a.getSatelliteCode(), a.getCosparID(), a.getValidFrom(), a.getValidUntil());
                    add(want, patterns, a);
                }
            }
            compared++;
            if (!byKey.isEmpty() || receivers.hasNext()) { fail("Rust does not have " + byKey.keySet()); return; }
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
                List<Vector3D> directions = new ArrayList<>(List.of(Vector3D.PLUS_K, Vector3D.MINUS_K, Vector3D.PLUS_I, Vector3D.MINUS_I, Vector3D.MINUS_J));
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
            // wherever Orekit gives an antenna that is valid at the date, Rust must give the same
            for (TimeSpanMap<SatelliteAntenna> map : java.getSatellitesAntennas()) {
                SatInSystem satellite = map.getFirstSpan().getData().getSatInSystem();
                for (int i = 0; i < 20; i++) {
                    AbsoluteDate date = new AbsoluteDate(1990, 1, 1, GPS).shiftedBy(R.nextDouble(0, 1.2e9));
                    SatelliteAntenna a = map.get(date);
                    int found = rust.findAntenna(satellite, date);
                    compared++;
                    looked++;
                    boolean valid = !date.isBefore(a.getValidFrom()) && !date.isAfter(a.getValidUntil());
                    if (!valid) invalid++;
                    // where several are valid, Rust gives the one that starts last
                    else if (found < 0 || Long.parseLong(owners.get(found).get(6)) < a.getValidFrom().getSeconds()) fail("antenna of " + satellite + " at " + date);
                }
            }
        }
    }

    /** Whether a file that only Rust refuses is one where Orekit loses or makes up data. */
    static boolean deliberate(String reason, String text) {
        for (String s : new String[] {"a clock without values", "ends before it starts", "an unfinished", "outside a", "two types", "lost frequencies", "without a list", "given twice",
            "missing directions", "without phase center", "without type", "without frequencies"}) if (reason.contains(s)) return true;
        return reason.contains("ends within") || reason.contains("a negative count") || reason.contains("without lines") || reason.contains("does not apply")
            || reason.contains("an unfinished list") || reason.contains("without seconds") || reason.contains("beyond the last type") || reason.contains("after numbers of")
            || reason.contains("no observation types") || reason.contains("listed twice") || reason.contains("missing clock offset") || reason.contains("after an event record");
    }

    record Kind<T>(RustGnssFiles.Kind kind, Function<String, T> java, BiConsumer<T, RustGnssFiles> compare) { }

    /** Reads a text on both sides; returns 1 if both read it, 0 if both refuse it, 2 if Rust refuses it on purpose. */
    static <T> int both(Kind<T> kind, String name, String text, boolean show) {
        T java = null;
        String why = "";
        context = name;
        try { java = kind.java.apply(text); } catch (RuntimeException e) { why = String.valueOf(e.getMessage()); }
        try (RustGnssFiles rust = new RustGnssFiles(ctx, kind.kind, text.getBytes(StandardCharsets.UTF_8))) {
            compared++;
            if (java == null) { fail("only Orekit refuses it: " + why); return 0; }
            kind.compare.accept(java, rust);
            return 1;
        } catch (IOException e) {
            compared++;
            if (java != null && deliberate(e.getMessage(), text)) { if (show) System.out.println("     only Rust refuses " + name + ": " + e.getMessage()); return 2; }
            if (java != null) fail("only Rust refuses it: " + e.getMessage());
            else if (show) System.out.println("     both refuse " + name + ": " + why.lines().findFirst().orElse(""));
            return 0;
        }
    }

    static <T> void files(Kind<T> kind, String what, List<Path> files) throws IOException {
        int[] outcome = new int[3];
        for (Path file : files) outcome[both(kind, file.getFileName().toString(), text(file), true)]++;
        report(what + ", " + outcome[1] + " files read, " + outcome[0] + " refused by both, " + outcome[2] + " by Rust only");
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
                // Orekit never returns from a compressed file with a blank third line (finding Q7)
                if (compact(lines.getFirst()) && lines.size() > 2 && lines.get(2).isBlank()) continue;
                String text = String.join(R.nextInt(3) == 0 ? "\r\n" : "\n", lines) + "\n";
                String now = at < lines.size() ? lines.get(at) : "";
                outcome[both(kind, file.getFileName() + ", line " + (at + 1) + " [" + line + "] -> [" + now + "]", text, false)]++;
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

    public static void main(String[] args) throws IOException {
        ctx = new RustContext(Setup.orekitData());
        GPS = DataContext.getDefault().getTimeScales().getGPS();
        int rounds = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        if (args.length > 1) R = new SplittableRandom(Long.parseLong(args[1]));
        Kind<RinexObservation> observations = new Kind<>(RustGnssFiles.Kind.OBSERVATIONS, Observations::java, Observations::compare);
        List<Path> observed = find("**{.[0-9][0-9]o,.[0-9][0-9]d,.[0-9][0-9]o.Z,.[0-9][0-9]d.Z,.crx,.crx.gz}");
        files(observations, "observation files", observed);
        for (Path file : observed) {
            String text = text(file);
            if (!compact(text)) continue;
            byte[] want = null, got = null;
            try { want = Observations.plain(text).getBytes(StandardCharsets.UTF_8); } catch (RuntimeException e) { }
            try { got = RustGnssFiles.uncompress(text.getBytes(StandardCharsets.UTF_8)); } catch (IOException e) { }
            compared += want == null ? 1 : want.length;
            if (!Arrays.equals(want, got)) { context = file.getFileName().toString(); fail("uncompressed text"); };
        }
        report("Hatanaka compressed files as text");
        damaged(observations, "observation files", observed, rounds, 120);
        Kind<RinexClock> clocks = new Kind<>(RustGnssFiles.Kind.CLOCKS, Clocks::java, Clocks::compare);
        files(clocks, "clock files", find("gnss/clock/*"));
        damaged(clocks, "clock files", find("gnss/clock/*"), 4 * rounds, 90);
        Kind<AntexLoader> antennas = new Kind<>(RustGnssFiles.Kind.ANTENNAS, Antennas::java, Antennas::compare);
        files(antennas, "antenna files", find("antex/*"));
        System.out.printf("     Orekit gave an antenna that is not valid at %d of %d dates%n", Antennas.invalid, Antennas.looked);
        damaged(antennas, "antenna files", find("antex/*"), 4 * rounds, 900);
        System.exit(failures == 0 ? 0 : 1);
    }
}
