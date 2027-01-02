package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.*;
import org.orekit.files.rinex.clock.*;
import org.orekit.files.rinex.navigation.*;
import org.orekit.files.rinex.observation.*;
import org.orekit.files.rinex.section.*;
import org.orekit.frames.FramesFactory;
import org.orekit.gnss.*;
import org.orekit.time.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.time.clocks.PolynomialClockModel;
import org.orekit.utils.IERSConventions;
import org.orekit.utils.formatting.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares written RINEX files with those of Orekit, byte for byte; then the speed. */
public final class RinexWriterParity {
    static SplittableRandom R = Seeds.random(41);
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
        // the scales of the writer can be others than those of the reader
        Own own = GnssFilesParity.own, other = own == null ? null : Own.random(R);
        RinexObservation java;
        String why = "";
        try { java = GnssFilesParity.Observations.java(text); } catch (RuntimeException e) { java = null; why = e.toString(); }
        try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.OBSERVATIONS, text.getBytes(StandardCharsets.UTF_8), own == null ? null : own.rust())) {
            if (java == null) { fail(name, "only Orekit cannot read it: " + why); return; }
            order(RinexObservationHeader.class.getSuperclass(), "mapTypeObs", java.getHeader(), systems(rust));
            order(RinexObservationHeader.class, "nbObsPerSat", java.getHeader(), rust.records().stream().filter(r -> r.getFirst().equals("count"))
                .map(r -> GnssFilesParity.Stations.satellite(r.get(1))).distinct().toList());
            for (double version : versions) {
                AbsoluteDate reference = java.getHeader().getTFirstObs().shiftedBy(R.nextDouble(-1e4, 1e4));
                double[] clock = R.doubles(R.nextInt(4), -1, 1).toArray();
                for (int i = 0; i < clock.length; i++) clock[i] *= new double[] {1, 1e-5, 1e-10}[i];
                // brings the last tenth of a microsecond of a minute to where it is rounded
                if (clock.length == 1 && chance(2)) clock[0] = pick(List.of(5.5e-8, -5.5e-8, 4.5e-8, -4.5e-8));
                java.getHeader().setFormatVersion(version);
                rust.setVersion(version);
                RinexObservation file = java;
                both(name + " as version " + version, () -> {
                    StringBuilder out = new StringBuilder();
                    try (RinexObservationWriter w = other == null ? new RinexObservationWriter(out, "x") : new RinexObservationWriter(out, "x", other.scaleBuilder(), Own.SCALES)) {
                        if (clock.length > 0) w.setReceiverClockModel(new PolynomialClockModel(reference, "", clock));
                        w.writeCompleteFile(file);
                    }
                    return out.toString().getBytes(StandardCharsets.UTF_8);
                }, () -> rust.write(ctx, other == null ? null : other.rust(), reference, clock));
            }
        } catch (IOException e) { unread++; }
    }

    static void clocks(String name, String text, List<Double> versions) {
        RinexClock java;
        try { java = GnssFilesParity.Clocks.java(text); } catch (RuntimeException e) { java = null; }
        try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.CLOCKS, text.getBytes(StandardCharsets.UTF_8), GnssFilesParity.own == null ? null : GnssFilesParity.own.rust())) {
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

    /** The contents of a navigation file besides its orbits. */
    static GnssFilesParity.Records records(RinexNavigation file) {
        GnssFilesParity.Records r = new GnssFilesParity.Records();
        RinexNavigationHeader h = file.getHeader();
        r.add("version", h.getFormatVersion(), h.getSatelliteSystem());
        r.program(h.getProgramName(), h.getRunByName(), h.getCreationDateComponents(), h.getCreationTimeZone(), h.getCreationDate());
        for (IonosphericCorrection c : h.getIonosphericCorrections()) {
            r.add("ionospheric correction", c.getType(), (int) c.getTimeMark());
            double[] a = c instanceof KlobucharIonosphericCorrection k ? k.getKlobucharAlpha() : Arrays.copyOf(((NeQuickGIonosphericCorrection) c).getNeQuickAlpha(), 4);
            double[] b = c instanceof KlobucharIonosphericCorrection k ? k.getKlobucharBeta() : new double[4];
            r.add("coefficients", a[0], a[1], a[2], a[3], b[0], b[1], b[2], b[3]);
        }
        for (TimeSystemCorrection c : h.getTimeSystemCorrections()) {
            r.add("time correction", c.getTimeSystemCorrectionType(), c.getTimeSystemCorrectionA0(), c.getTimeSystemCorrectionA1(), c.getSatId(), c.getUtcId());
            r.add("time correction date", c.getReferenceDate());
        }
        r.add("leap seconds", h.getLeapSecondsGNSS(), h.getLeapSecondsFuture(), h.getLeapSecondsWeekNum(), h.getLeapSecondsDayNum());
        r.add("doi", h.getDoi());
        r.add("license", h.getLicense());
        r.add("station", h.getStationInformation());
        r.add("merged files", h.getMergedFiles());
        file.getComments().forEach(c -> r.add("comment", c.getLineNumber(), c.getText()));
        for (SystemTimeOffsetMessage m : file.getSystemTimeOffsets()) {
            notice(r, "time offset", m, m.getReferenceEpoch(), m.getTransmissionTime(), m.getA0(), m.getA1(), m.getA2());
            // none in a file that ends after the first line of the message
            r.add("time systems", m.getDefinedTimeSystem() == null ? "" : m.getDefinedTimeSystem().getTwoLettersCode(), m.getReferenceTimeSystem() == null ? "" : m.getReferenceTimeSystem().getTwoLettersCode(), m.getSbasId() == null ? "" : m.getSbasId(), m.getUtcId() == null ? "" : m.getUtcId().getId());
        }
        for (EarthOrientationParameterMessage m : file.getEarthOrientationParameters())
            notice(r, "earth orientation", m, m.getReferenceEpoch(), m.getXp(), m.getXpDot(), m.getXpDotDot(), m.getYp(), m.getYpDot(), m.getYpDotDot(), m.getTransmissionTime(), m.getDut1(), m.getDut1Dot(), m.getDut1DotDot());
        for (IonosphereKlobucharMessage m : file.getKlobucharMessages()) {
            notice(r, "ionosphere klobuchar", m, m.getTransmitTime(), DoubleStream.concat(Arrays.stream(m.getAlpha()), Arrays.stream(m.getBeta())).toArray());
            r.add("area", m.getRegionCode() == null ? "" : m.getRegionCode().getStringId());
        }
        for (IonosphereNequickGMessage m : file.getNequickGMessages()) notice(r, "ionosphere nequick", m, m.getTransmitTime(), m.getAij().getAi0(), m.getAij().getAi1(), m.getAij().getAi2(), m.getFlags());
        for (IonosphereBDGIMMessage m : file.getBDGIMMessages()) notice(r, "ionosphere bdgim", m, m.getTransmitTime(), m.getAlpha());
        for (IonosphereNavICKlobucharMessage m : file.getNavICKlobucharMessages())
            notice(r, "ionosphere navic klobuchar", m, m.getTransmitTime(), DoubleStream.of(m.getIOD(), m.getAlpha()[0], m.getAlpha()[1], m.getAlpha()[2], m.getAlpha()[3], m.getBeta()[0], m.getBeta()[1], m.getBeta()[2], m.getBeta()[3],
                m.getLonMin(), m.getLonMax(), m.getModipMin(), m.getModipMax()).toArray());
        for (IonosphereNavICNeQuickNMessage m : file.getNavICNeQuickNMessages())
            notice(r, "ionosphere navic nequick n", m, m.getTransmitTime(), DoubleStream.concat(DoubleStream.of(m.getIOD()), Stream.of(m.getRegion1(), m.getRegion2(), m.getRegion3())
                .flatMapToDouble(a -> DoubleStream.of(a.getAi0(), a.getAi1(), a.getAi2(), a.getIDF(), a.getLonMin(), a.getLonMax(), a.getModipMin(), a.getModipMax()))).toArray());
        for (IonosphereGlonassCdmsMessage m : file.getGlonassCDMSMessages()) notice(r, "ionosphere glonass cdms", m, m.getTransmitTime(), m.getCA(), m.getCF107(), m.getCAP());
        return r;
    }

    static void notice(GnssFilesParity.Records r, String name, TypeSvMessage m, AbsoluteDate date, double... values) {
        List<Object> all = new ArrayList<>(Arrays.asList(m.getSystem(), m.getPrn(), Objects.requireNonNullElse(m.getNavigationMessageType(), ""), Objects.requireNonNullElse(m.getNavigationMessageSubType(), "")));
        if (date == null) all.addAll(List.of("0", "-255")); else all.add(date);
        for (double v : values) all.add(v);
        r.add(name, all.toArray());
    }

    /** Two words that tell the list of a message in Orekit, and then the details as Rust gives them. */
    static long[] details(GNSSOrbitalElements<?> m) {
        int[] i = new int[11];
        double[] c = new double[6];
        switch (m) {
            case LegacyNavigationMessage<?> l -> { i[0] = l.getIODC(); i[1] = l.getL2Codes(); i[2] = l.getL2PFlags(); i[3] = l.getFitInterval(); }
            case GalileoNavigationMessage g -> i[8] = g.getDataSource();
            case BeidouLegacyNavigationMessage b -> i[0] = b.getAODC();
            case CivilianNavigationMessage<?> v -> {
                i[4] = v.getUraiEd(); i[5] = v.getUraiNed0(); i[6] = v.getUraiNed1(); i[7] = v.getUraiNed2(); i[8] = v.getFlags();
                c = new double[] {v.getIscL1CA(), v.getIscL2C(), v.getIscL5I5(), v.getIscL5Q5(), v.getIscL1CD(), v.getIscL1CP()};
            }
            case NavICL1NvNavigationMessage n -> { i[4] = n.getUrai(); i[8] = n.getReferenceSignalFlag(); c = new double[] {n.getIscSL1P(), n.getIscL1DL1P(), n.getIscL1PS(), n.getIscL1DS(), n.getTGDSL5(), 0}; }
            case BeidouCivilianNavigationMessage b -> {
                i[0] = b.getIODC(); i[4] = b.getSisaiOe(); i[5] = b.getSisaiOcb(); i[6] = b.getSisaiOc1(); i[7] = b.getSisaiOc2(); i[8] = b.getIntegrityFlags();
                i[9] = b.getSatelliteType() == null ? -1 : b.getSatelliteType().getIntegerId();
                i[10] = b.getSismai();
                c[0] = b.getIscB1CD() + b.getIscB2AD();
            }
            default -> throw new IllegalArgumentException();
        }
        long[] key = RustGnss.fields(m), w = new long[14];
        w[0] = key[0]; w[1] = key[1];
        for (int k = 0; k < 11; k++) w[2 + k / 2] |= (i[k] & 0xFFFFFFFFL) << (k % 2 * 32);
        for (int k = 0; k < 6; k++) w[8 + k] = Double.doubleToLongBits(c[k]);
        return w;
    }

    static List<long[]> table(RustGnssFiles rust, RustGnssFiles.Navigation table, int words) {
        MemorySegment all = rust.table(table);
        return IntStream.range(0, (int) (all.byteSize() / (8 * words))).mapToObj(i -> all.asSlice(8L * words * i, 8L * words).toArray(JAVA_LONG)).toList();
    }

    /** Puts the first words of some rows before others, whose upper half of word {@code last} has no meaning. */
    static List<long[]> keyed(List<long[]> keys, int n, List<long[]> rows, int last) {
        return IntStream.range(0, keys.size()).mapToObj(i -> { long[] r = rows.get(i).clone(); if (last >= 0) r[last] &= 0xFFFFFFFFL; return LongStream.concat(Arrays.stream(keys.get(i), 0, n), Arrays.stream(r)).toArray(); }).toList();
    }

    static void contents(RinexNavigation java, RustGnssFiles rust) {
        GnssFilesParity.compare(records(java), rust.records());
        GnssParity.Messages messages = GnssParity.messages(java);
        List<long[]> broadcasts = table(rust, RustGnssFiles.Navigation.BROADCASTS, 39), glonass = table(rust, RustGnssFiles.Navigation.GLONASS, 16), sbas = table(rust, RustGnssFiles.Navigation.SBAS, 16);
        GnssParity.compare(messages.broadcasts().stream().map(RustGnss::fields).toList(), broadcasts, 14);
        GnssParity.compare(messages.broadcasts().stream().map(RinexWriterParity::details).toList(), keyed(broadcasts, 2, table(rust, RustGnssFiles.Navigation.DETAILS, 12), 5), 8);
        GnssParity.compare(messages.glonass().stream().map(m -> new long[] {m.getPRN() & 0xFFFFFFFFL | (long) m.getFrequencyNumber() << 32, m.getStatusFlags() & 0xFFFFFFFFL | (long) m.getHealthFlags() << 32,
            Double.doubleToLongBits(m.getGroupDelayDifference()), Double.doubleToLongBits(m.getURA())}).toList(), keyed(glonass, 1, table(rust, RustGnssFiles.Navigation.GLONASS_DETAILS, 3), -1), 1);
        GnssParity.compare(messages.sbas().stream().map(m -> new long[] {m.getPRN() & 0xFFFFFFFFL, Double.doubleToLongBits(m.getURA()), m.getIODN() & 0xFFFFFFFFL}).toList(),
            keyed(sbas, 1, table(rust, RustGnssFiles.Navigation.SBAS_DETAILS, 2), 1), 1);
    }

    static boolean absurd(String text) {
        try { return GnssParity.absurd(GnssParity.messages(GnssParity.file(text))); } catch (IOException | RuntimeException e) { return false; }
    }

    static final Pattern LINE = Pattern.compile("navigation line (\\d+):");

    /**
     * The file with another week in the line that Rust refuses, if the week there is beyond a million. Orekit moves such a week by whole cycles if it is negative,
     * so that the message does not show it any more. Null if the line has no such week; if something else is wrong with the line, the new file is refused, too.
     */
    static String withUsualWeek(String text, String why) {
        Matcher m = LINE.matcher(why);
        if (!m.find()) return null;
        String[] lines = text.split("\n", -1);
        int n = Integer.parseInt(m.group(1)) - 1, start = (text.startsWith("     2") ? 3 : 4) + 2 * 19;
        if (n >= lines.length || lines[n].length() < start + 19) return null;
        try {
            if (Math.abs(Double.parseDouble(lines[n].substring(start, start + 19).replace('D', 'E').trim())) <= 1_000_000) return null;
        } catch (NumberFormatException e) { return null; }
        lines[n] = lines[n].substring(0, start) + " 1.631000000000e+03" + lines[n].substring(start + 19);
        return String.join("\n", lines);
    }

    static void navigation(String name, String text, List<Double> versions) {
        RinexNavigation java;
        String why = "";
        GnssFilesParity.context = name;
        try { java = GnssParity.file(text); } catch (IOException | RuntimeException e) { java = null; why = e.toString(); }
        try (RustGnssFiles rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.NAVIGATION, text.getBytes(StandardCharsets.UTF_8))) {
            if (java == null) { fail(name, "only Orekit cannot read it: " + why); return; }
            long before = GnssParity.differ;
            contents(java, rust);
            if (GnssParity.differ != before) fail(name, "the messages differ");
            if (chance(2)) {
                // one that is too long now and then
                String[] words = IntStream.range(0, 3).mapToObj(i -> word(chance(40) ? 22 : 20)).toArray(String[]::new);
                java.getHeader().setReceiverNumber(words[0]);
                java.getHeader().setReceiverType(words[1]);
                java.getHeader().setReceiverVersion(words[2]);
                rust.setReceiver(words[0], words[1], words[2]);
            }
            for (double version : versions) {
                java.getHeader().setFormatVersion(version);
                rust.setVersion(version);
                RinexNavigation file = java;
                both(name + " as version " + version, () -> {
                    StringBuilder out = new StringBuilder();
                    try (RinexNavigationWriter w = new RinexNavigationWriter(out, "x")) { w.writeCompleteFile(file); }
                    return out.toString().getBytes(StandardCharsets.UTF_8);
                }, () -> rust.write(ctx, null));
            }
        } catch (IOException e) {
            unread++;
            // Orekit loses a last message without its last line, which may hold a week beyond all reason, too
            if (java != null && !GnssParity.absurd(GnssParity.messages(java)) && !absurd(text + " \n")) {
                String other = withUsualWeek(text, e.getMessage());
                if (other == null) fail(name, "only Rust cannot read it: " + e.getMessage()); else navigation(name + " with a usual week", other, versions);
            }
        }
    }

    static final List<Double> NAVIGATION_VERSIONS = List.of(2.00, 2.01, 2.10, 2.11, 3.01, 3.02, 3.03, 3.04, 3.05, 4.00, 4.01, 4.02);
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
        if (chance(6)) {
            // other forms of dates, and years and seconds at limits
            y = pick(List.of(1979, 1980, 1981, 1999, 2000, 2079, 2080, y));
            if (chance(3)) s = R.nextInt(58, 64);
            zone = pick(List.of("UTC", "GPS", "GLO", "GAL", "BDT", "QZS", "IRN", "TAI", "XYZ", ""));
            String month = Month.getMonth(m).getCapitalizedAbbreviation();
            return pick(List.of("%1$04d-%2$02d-%3$02d", "%1$04d%2$02d-%3$02d", "%1$04d-%2$02d%3$02d", "%1$04d%2$02d%3$02d", "%4$02d/%2$02d/%3$02d", "%3$02d-%5$s-%1$04d", "%3$d-%5$s-%4$02d", "%3$02d-%5$s-%6$03d", "%1$04d %5$s %3$d", "%1$04d-%5$s-%3$02d", "%1$04d%2$01d-%3$02d"))
                .formatted(y, m, d, y % 100, month, R.nextInt(98, 103)) + String.format(pick(List.of(" %02d%02d%02d %s", " %02d:%02d:%02d %s")), h, min, s, zone);
        }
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

    /** An event record. Orekit looks at none of its lines, so that new types or scale factors in it, which the format allows there, must not change how the epochs after it are read. */
    static String event(boolean old, List<Character> systems) {
        int n = R.nextInt(1, 5);
        StringBuilder s = new StringBuilder((old ? " ".repeat(28) : ">" + " ".repeat(30)) + pick(List.of(2, 3, 4, 4, 5)) + String.format("%3d", n) + "\n");
        for (int i = 0; i < n; i++) {
            char c = pick(systems);
            s.append(switch (R.nextInt(old ? 4 : 5)) {
                case 0 -> line(old ? "event" : c + "01", "COMMENT");
                case 1 -> old ? line("     2    L2    C1", "# / TYPES OF OBSERV") : line(c + "    2 S1C C1C", "SYS / # / OBS TYPES");
                case 2 -> old ? line("   100     0", "OBS SCALE FACTOR") : line(c + "  100", "SYS / SCALE FACTOR");
                case 3 -> old ? line("     1", "RCV CLOCK OFFS APPL") : line(c + " C1C  0.25000", "SYS / PHASE SHIFT");
                // in version 3 a line that does not start like that of a satellite is an error in Orekit
                default -> chance(20) ? line("     1", "RCV CLOCK OFFS APPL") : line(c + "", "END OF HEADER");
            });
        }
        return s.toString();
    }

    /** Whether random headers may scale more than twelve types at once, which Orekit does not apply when it reads them (F61) and for which the port refuses a file unless it is asked to go on. */
    static boolean longScales;

    /** An observation file with most lines that a header can have. */
    static String randomObservations() {
        double version = pick(OBSERVATION_VERSIONS);
        boolean old = version < 3;
        Own own = GnssFilesParity.own;
        List<Character> systems = new ArrayList<>(own != null ? Own.LETTERS : List.of('G', 'R', 'E', 'C', 'J', 'S', 'I'));
        Collections.shuffle(systems, new Random(R.nextLong()));
        char system = chance(2) ? 'M' : systems.getFirst();
        systems = systems.subList(0, system != 'M' ? 1 : R.nextInt(1, 8));
        TimeScales scales = TimeScalesFactory.getTimeScales();
        String scaleName = switch (system) { case 'M', 'S' -> pick(List.of("GPS", "GLO", "BDT", "GAL", "QZS", "IRN")); case 'R' -> "GLO"; case 'C' -> "BDT"; case 'E' -> pick(List.of("GPS", "GAL")); case 'J' -> pick(List.of("GPS", "QZS")); case 'I' -> pick(List.of("GPS", "IRN")); default -> "GPS"; };
        if (own != null) scaleName = pick(List.of("GPS", "GLO", "XYZ", "   ", "GPS", "XYZ").subList(0, system == 'M' ? 5 : 6));
        TimeScale scale = scaleName.equals("GLO") ? scales.getGLONASS() : scaleName.equals("BDT") ? scales.getBDT() : scales.getGPS();
        AbsoluteDate start = chance(4) ? new AbsoluteDate(2016, 12, 31, 23, 59, 30.0, scales.getUTC()).shiftedBy(chance(2) ? -10800 : 0) : new AbsoluteDate(chance(old ? 3 : 8) ? pick(List.of(1980, 1980, 1981, 1999, 2000, 2079)) : R.nextInt(1995, 2030), R.nextInt(1, 13), R.nextInt(1, 29), 23, 59, chance(4) ? 59 : R.nextInt(60), scales.getGPS());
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
            if (chance(3)) h.add(line(String.format("%c %3s%9.4f%14.4f%14.4f", systems.getFirst(), pick(types(systems.getFirst())), R.nextDouble(-1, 1), R.nextDouble(-1, 1), R.nextDouble(-1, 1)), "ANTENNA: PHASECENTER"));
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
        if (chance(3)) h.add(line(String.format("%6d", chance(4) ? -1 : R.nextInt(60, 90)), "# OF SATELLITES"));
        Collections.shuffle(h, new Random(R.nextLong()));
        // the first program line stays, since the format is that of the version
        Map<Character, List<String>> types = new LinkedHashMap<>();
        if (old) {
            List<String> listed = new ArrayList<>(own != null ? own.names(true) : OLD);
            Collections.shuffle(listed, new Random(R.nextLong()));
            listed = listed.subList(0, R.nextInt(1, listed.size()));
            types.put(system, listed);
            StringBuilder b = new StringBuilder(String.format("%6d", listed.size()));
            for (int i = 0; i < listed.size(); i++) { if (i > 0 && i % 9 == 0) b.append('\n').append("      "); b.append(String.format("%6s", listed.get(i))); }
            for (String l : b.toString().split("\n")) h.add(line(l, "# / TYPES OF OBSERV"));
            if (chance(2)) h.add(line(String.format("%6d%6d%6s", pick(List.of(1, 10, 100, 1000, 0, -1)), 1, listed.getFirst()), "OBS SCALE FACTOR"));
        } else for (char c : systems) {
            List<String> listed = new ArrayList<>(types(c));
            Collections.shuffle(listed, new Random(R.nextLong()));
            listed = listed.subList(0, R.nextInt(1, listed.size() + 1));
            types.put(c, listed);
            StringBuilder b = new StringBuilder(String.format("%c  %3d", c, listed.size()));
            for (int i = 0; i < listed.size(); i++) { if (i > 0 && i % 13 == 0) b.append('\n').append("      "); b.append(" ").append(listed.get(i)); }
            for (String l : b.toString().split("\n")) h.add(line(l, "SYS / # / OBS TYPES"));
        }
        if (!old) for (char c : systems) {
            List<String> listed = types.get(c);
            for (int n = R.nextInt(3); n > 0; n--) {
                int k = chance(4) ? Math.min(listed.size(), 12) : longScales && chance(4) ? listed.size() : longScales && listed.size() > 13 && chance(2) ? R.nextInt(13, listed.size()) : R.nextInt(Math.min(listed.size(), 12) + 1);
                StringBuilder b = new StringBuilder(String.format("%c %4d  %2s", c, pick(List.of(1, 10, 100, 1000)), k == 0 ? "" : k));
                // twelve in a line
                for (int i = 0; i < k; i++) b.append(i > 0 && i % 12 == 0 ? "\n          " : "").append(' ').append(listed.get(i));
                h.add(Arrays.stream(b.toString().split("\n")).map(l -> line(l, "SYS / SCALE FACTOR")).collect(Collectors.joining()));
            }
            if (chance(3)) {
                int k = R.nextInt(23);
                StringBuilder b = new StringBuilder(String.format("%c %s %8.5f  %2s", c, chance(20) ? "   " : own != null && chance(4) ? pick(own.names(true)) + " " : listed.getFirst(), R.nextDouble(-1, 1), k == 0 ? "" : k));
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
        // now and then the last date is the first one
        AbsoluteDate end = start.shiftedBy(interval * epochs);
        boolean turned = chance(30);
        h.add(line(date(turned ? end : start, scale, place), "TIME OF FIRST OBS"));
        if (turned) h.add(line(date(start, scale, place), "TIME OF LAST OBS"));
        else if (chance(2)) h.add(line(date(end, scale, place), "TIME OF LAST OBS"));
        for (int n = R.nextInt(4); n > 0; n--) h.add(R.nextInt(h.size() + 1), "");
        for (String l : h) s.append(l.isEmpty() ? line(word(60), "COMMENT") : l);
        s.append(line("", "END OF HEADER"));
        AbsoluteDate previous = null;
        double drift = 0;
        for (int k = 0; k < epochs; k++) {
            // near the end of a second, a minute, or in the middle
            double inside = chance(3) ? 0 : pick(List.of(1e-7, 0.5, 0.999, 3e-7, 0.9999999, 2e-6, 1e-4));
            // one interval back from time to time
            AbsoluteDate date = start.shiftedBy(interval * (k > 1 && chance(9) ? k - 2 : k) + (inside < 0.01 * interval ? inside : 0));
            double offset = chance(2) ? 0 : R.nextDouble(-1e-3, 1e-3) * (chance(4) ? 1e-7 : 1);
            // the same date again, with almost the same offset of the clock
            if (previous != null && chance(5)) { date = previous; offset = drift + pick(List.of(0.0, 2e-9, -7e-9, 2e-8)); }
            previous = date;
            drift = offset;
            if (chance(6)) s.append(event(old, systems));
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
            } else s.append(date(date, scale, "> %04d %02d %02d %02d %02d%11.7f")).append(String.format("  %d%3d", flag, satellites.size())).append(offset == 0 ? "" : String.format("      %15.12f", offset))
                // picoseconds of the date
                .append(chance(4) ? (offset == 0 ? " ".repeat(21) : "") + String.format(" %5d", R.nextInt(100000)) : "").append('\n');
            for (String satellite : satellites) {
                List<String> listed = types.get(old ? system : satellite.charAt(0));
                StringBuilder b = new StringBuilder(old ? "" : satellite);
                for (int i = 0; i < listed.size(); i++) {
                    if (old && i > 0 && i % 5 == 0) b.append('\n');
                    double size = pick(List.of(1.0, 60.0, 2.5e7, 1.4e8, 9e8));
                    b.append(chance(5) ? "              " : value(R.nextDouble(-size, size))).append(chance(2) ? " " : "" + R.nextInt(10)).append(chance(2) ? " " : "" + R.nextInt(10));
                }
                s.append(b).append('\n');
            }
        }
        return s.toString();
    }

    /** The types of a system, or those that a program defines. */
    static List<String> types(char system) { return GnssFilesParity.own != null ? GnssFilesParity.own.names(false) : TYPES.get(system); }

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
        String scaleName = GnssFilesParity.own != null ? pick(List.of("GPS", "PYR", "X", "")) : pick(List.of("GPS", "UTC", "TAI", "GLO", "GAL", "BDT", "QZS", "IRN"));
        List<String> body = new ArrayList<>();
        // without it, the system of the satellites says it
        char only = pick(List.of('G', 'E', 'J', 'S'));
        boolean one = version >= 3 && chance(8);
        if (version >= 3 && !one) h.add(line("   " + scaleName, end, "TIME SYSTEM ID"));
        for (char c : List.of('G', 'E', 'R')) if (chance(2)) {
            int n = R.nextInt(1, 30), most = wide ? 14 : 13;
            StringBuilder b = new StringBuilder(String.format("%c  %3d", c, n));
            for (int i = 0; i < n; i++) { if (i % most == 0) { if (i > 0) b.append("\n      "); if (wide) b.append("  "); } b.append(wide ? "" : " ").append(pick(types(c))).append(wide ? " " : ""); }
            for (String l : b.toString().split("\n")) h.add(line(l, end, "SYS / # / OBS TYPES"));
        }
        String place = "%04d %02d %02d %02d %02d%10.6f";
        for (int n = R.nextInt(4); n > 0; n--) {
            AbsoluteDate a = start.shiftedBy(R.nextInt(5) * 1000.5), b = a.shiftedBy((chance(20) ? 0 : R.nextInt(1, 5)) * 1000.5);
            int k = R.nextInt(1, 4);
            h.add(line(String.format("%6d", k) + (chance(4) ? "" : " " + date(a, TimeScalesFactory.getGPS(), place) + gap + date(b, TimeScalesFactory.getGPS(), place)), end, "# OF CLK REF"));
            for (int i = 0; i < k; i++) h.add(line(String.format(wide ? "%-9s %-20s               %s" : "%-4s %-20s               %s", word(4), word(20), chance(3) ? "" : number()), end, "ANALYSIS CLK REF"));
        }
        List<String> names = new ArrayList<>();
        int n = R.nextInt(6);
        if (n > 0) {
            h.add(line(String.format("%6d    %s%02d", n, chance(3) ? pick(List.of("IER", "ITR", "ITRF", "IGS", "IGB", "IGC", "SLR", "XYZ")) : "IGS", chance(3) ? pick(List.of(87, 88, 89, 90, 91, 95, 97, 0, 20)) : pick(List.of(5, 8, 14))), end, "# OF SOLN STA / TRF"));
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
            String name = String.format("%c%02d", version < 3 ? 'G' : one ? only : pick(List.of('G', 'E', 'J', 'S')), i + 1);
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

    /** Lines after the fourth of messages with Keplerian elements: d number, i integer, u index of accuracy, o kind of orbit, w week, t time in the week, _ nothing. */
    static final Map<String, List<String>> LATER = Map.ofEntries(Map.entry("LNAV", List.of("diwi", "didi", "ti")), Map.entry("I LNAV", List.of("diwi", "uidi", "t")), Map.entry("CNAV", List.of("ddii", "iidi", "dddd", "t_i")),
        Map.entry("CNV2", List.of("ddii", "iidi", "dddd", "dd", "t_i")), Map.entry("INAV", List.of("diw", "dddd", "t")), Map.entry("D1", List.of("d_w_", "didd", "ti")), Map.entry("C CNV1", List.of("ddot", "iiii", "d_dd", "iiii", "t__i")),
        Map.entry("C CNV2", List.of("ddot", "iiii", "_ddd", "iiii", "t__i")), Map.entry("C CNV3", List.of("ddot", "iiii", "iiii", "t")), Map.entry("L1NV", List.of("dd_i", "iidd", "dddd", "t")));
    static final Map<Character, List<String>> MESSAGES = Map.of('G', List.of("LNAV", "CNAV", "CNV2"), 'J', List.of("LNAV", "CNAV", "CNV2"), 'I', List.of("LNAV", "L1NV"), 'E', List.of("INAV", "FNAV"), 'C', List.of("D1", "D2", "CNV1", "CNV2", "CNV3"),
        'R', List.of("FDMA", "L1OC", "L3OC"), 'S', List.of("SBAS"));
    /** Messages about the whole system from version 4 on: record, type, variant, and their lines, the first after the date. */
    static final List<List<String>> NOTICES = List.of(List.of("STO", "LNAV", "", "x", "tddd"), List.of("STO", "D1D2", "", "x", "tddd"), List.of("EOP", "CNVX", "", "ddd", "_ddd", "tddd"), List.of("ION", "LNAV", "", "ddd", "dddd", "da"),
        List.of("ION", "CNVX", "", "ddd", "dddd", "dd"), List.of("ION", "D1D2", "WIDE", "ddd", "dddd", "da"), List.of("ION", "CNVX", "JAPN", "ddd", "dddd", "da"), List.of("ION", "IFNV", "", "ddd", "i"), List.of("ION", "L1NV", "KLOB", "f", "dddd", "dddd", "dddd"),
        List.of("ION", "L1NV", "NEQN", "f", "ddd1", "dddd", "ddd1", "dddd", "ddd1", "dddd"), List.of("ION", "L1OC", "", "ddd"));

    static String field(char kind, int week, double seconds) {
        return switch (kind) {
            case 'd' -> number();
            case '_' -> " ".repeat(19);
            default -> chance(30) ? " ".repeat(19) : String.format("%19.12e", switch (kind) { case 'u' -> R.nextInt(17); case 'o' -> chance(9) ? pick(List.of(4, 5)) : R.nextInt(4); case 'a', '1' -> R.nextInt(chance(9) ? 3 : 2); case 'w' -> week; case 't' -> seconds; case 'f' -> R.nextInt(300) + R.nextInt(10) / 10.0; default -> R.nextInt(300) + (chance(20) ? R.nextInt(10) / 10.0 : 0); } * 1.0);
        };
    }

    static String fields(String kinds, int week, double seconds) { return kinds.chars().mapToObj(c -> field((char) c, week, seconds)).collect(Collectors.joining()); }

    /** A navigation file with most lines that a header can have, and all kinds of messages. */
    static String randomNavigation() {
        double version = pick(NAVIGATION_VERSIONS);
        boolean old = version < 3;
        StringBuilder s = new StringBuilder();
        char system = old ? pick(List.of('G', 'G', 'R', 'R', 'E', 'C', 'J', 'I', 'S')) : pick(List.of('G', 'R', 'E', 'C', 'J', 'I', 'S', 'M', 'M', 'M', 'M'));
        String kind = old && system == 'R' ? "GLONASS NAV DATA" : "N: GNSS NAV DATA";
        s.append(line(String.format(Locale.US, "%9.2f           %-20s%s", version, kind, old ? SatelliteSystem.parseSatelliteSystem("" + system) : system), "RINEX VERSION / TYPE"));
        List<String> h = new ArrayList<>(List.of(line(program(), "PGM / RUN BY / DATE")));
        if (chance(2)) h.add(line(String.format("%6d%6d%6d%6d", R.nextInt(30), R.nextInt(30), R.nextInt(3000), R.nextInt(8)), "LEAP SECONDS"));
        for (int n = R.nextInt(4); n > 0; n--) h.add(line(word(60), "COMMENT"));
        String small = "%12.4e%12.4e%12.4e%12.4e";
        Supplier<Object[]> four = () -> R.doubles(4, -1, 1).map(x -> x * Math.pow(10, R.nextInt(-8, 7))).boxed().toArray();
        int year = R.nextInt(2007, 2035);
        AbsoluteDate base = chance(9) ? new AbsoluteDate(2016, 12, 31, 23, 0, 0.0, TimeScalesFactory.getUTC()) : new AbsoluteDate(year, R.nextInt(1, 13), R.nextInt(1, 29), R.nextInt(24), 0, 0.0, TimeScalesFactory.getGPS());
        GNSSDate now = new GNSSDate(base, system == 'C' ? SatelliteSystem.BEIDOU : SatelliteSystem.GPS);
        for (int n = R.nextInt(3); n > 0; n--) {
            if (old) {
                h.add(line("  " + String.format(small, four.get()), "ION ALPHA") + line("  " + String.format(small, four.get()), "ION BETA"));
                if (system != 'R' && chance(2)) h.add(line(String.format("   %19.12e%19.12e%9d%9d", R.nextDouble(-1e-8, 1e-8), R.nextDouble(-1e-14, 1e-14), R.nextInt(604800), now.getWeekNumber()), "DELTA-UTC: A0,A1,T,W"));
                else h.add(line(String.format("%6d%6d%6d   %19.12e", year, R.nextInt(1, 13), R.nextInt(1, 29), R.nextDouble(-1e-8, 1e-8)), "CORR TO SYSTEM TIME"));
            } else if (version < 4) {
                String type = pick(List.of("GAL", "GPS", "QZS", "BDS", "IRN")), mark = pick(List.of(" ", "A", "X"));
                Object[] a = four.get(), b = four.get();
                if (type.equals("GAL")) h.add(line(String.format("GAL  %12.4e%12.4e%12.4e            %s", a[0], a[1], a[2], mark), "IONOSPHERIC CORR"));
                else h.add(line(type + "A " + String.format(small, a) + mark, "IONOSPHERIC CORR") + line(type + "B " + String.format(small, b) + mark, "IONOSPHERIC CORR"));
                if (chance(20)) h.add(line("  " + String.format(small, a), "ION ALPHA"));
                h.add(line(String.format("%-4s %17.10e%16.9e%7d %4d %5s%c%2d", pick(List.of("GAUT", "GPUT", "GLUT", "BDGP", "XX")), R.nextDouble(-1e-8, 1e-8), R.nextDouble(-1e-14, 1e-14), R.nextInt(604800), now.getWeekNumber(), pick(List.of("", "G12", "EGNOS")), chance(9) ? '1' : ' ', R.nextInt(10)), "TIME SYSTEM CORR"));
            } else h.add(line(chance(3) ? String.format("%9d", R.nextInt(100)) : word(60), pick(List.of("MERGED FILE", "DOI", "LICENSE OF USE", "STATION INFORMATION"))));
        }
        // lines that hold an integer must have one
        h.replaceAll(l -> l.contains("MERGED FILE") && !l.substring(0, 60).trim().matches("\\d*") ? line("        2", "MERGED FILE") : l);
        Collections.shuffle(h, new Random(R.nextLong()));
        h.forEach(s::append);
        s.append(line("", "END OF HEADER"));
        String indent = old ? "   " : "    ";
        for (int k = R.nextInt(1, 25); k > 0; k--) {
            char c = system == 'M' ? pick(List.of('G', 'R', 'E', 'C', 'J', 'I', 'S')) : system;
            AbsoluteDate date = base.shiftedBy(900 * R.nextInt(8) + (chance(9) ? R.nextInt(60) : 0));
            // seconds are whole in the scale of the message, and those of old files have a digit after the point
            TimeScale scale = switch (c) { case 'R' -> TimeScalesFactory.getUTC(); case 'C' -> TimeScalesFactory.getBDT(); default -> TimeScalesFactory.getGPS(); };
            boolean notice = version >= 4 && chance(3);
            if (notice && c == 'S') c = 'G';
            if (notice && c == 'R') scale = TimeScalesFactory.getGLONASS();
            DateTimeComponents t = date.getComponents(scale);
            int second = (int) t.getTime().getSecond();
            String at = String.format("%04d %02d %02d %02d %02d ", t.getDate().getYear(), t.getDate().getMonth(), t.getDate().getDay(), t.getTime().getHour(), t.getTime().getMinute()) + String.format(old ? "%-2d" : "%02d", old ? second % 10 : second);
            GNSSDate toe = new GNSSDate(date, c == 'C' ? SatelliteSystem.BEIDOU : SatelliteSystem.GPS);
            int week = toe.getWeekNumber(), prn = R.nextInt(1, c == 'I' ? 3 : 40);
            double seconds = toe.getSecondsInWeek() + (chance(9) ? R.nextDouble(-100, 100) : 0);
            if (notice) {
                List<String> n = pick(NOTICES);
                String type = n.get(1), variant = n.get(2);
                if (type.equals("L1NV") && n.get(0).equals("ION")) c = 'I';
                if (type.equals("L1OC")) c = 'R'; else if (type.equals("IFNV")) c = 'E'; else if (n.get(0).equals("ION") && (c == 'R' || c == 'E')) c = 'G';
                if (type.equals("CNVX") && n.get(0).equals("ION")) c = n.getLast().equals("dd") ? 'C' : 'J';
                s.append(String.format("> %s %c%02d %-4s %s", n.get(0), c, prn, type, variant).stripTrailing()).append('\n');
                for (int i = 3; i < n.size(); i++) {
                    String start = i > 3 ? "    " : "    " + at;
                    if (n.get(i).equals("x")) s.append(start).append(String.format(" %s%s               %-18s %s", pick(List.of("GP", "GL", "GA", "UT", "QZ", "BD", "IR", "SB")), pick(List.of("UT", "GP")), chance(2) ? "" : pick(List.of("WAAS", "EGNOS", "MSAS", "GAGAN", "SDCM", "BDSBAS", "SACCSA", "KASS", "A_SBAS", "SPAN", "ASBAS")),
                        chance(3) ? "" : pick(List.of("UTC(USNO)", "UTC(SU)", "UTCGAL", "UTC(NTSC)", "UTC(NICT)", "UTC(CRL)", "UTC(NIST)", "UTC(NPLI)", "UTCIRN", "UTC(OP)"))).stripTrailing()).append('\n');
                    else s.append(start).append(fields(n.get(i), week, seconds)).append('\n');
                }
                continue;
            }
            String type = version >= 4 ? pick(MESSAGES.get(c)) : MESSAGES.get(c).getFirst();
            // a message without a name is the same as in version 3
            if (version >= 4) s.append(String.format("> EPH %c%02d", c, prn)).append(type.equals(MESSAGES.get(c).getFirst()) && chance(5) ? " ".repeat(R.nextInt(5)) : " " + type).append('\n');
            if (old && (c == 'G' || c == 'R')) {
                s.append(String.format("%2d %02d %2d %2d %2d %2d%5.1f", prn, t.getDate().getYear() % 100, t.getDate().getMonth(), t.getDate().getDay(), t.getTime().getHour(), t.getTime().getMinute(), chance(3) ? R.nextInt(chance(3) ? 594 : 0, 600) / 10.0 : second)).append(fields("ddd", 0, 0)).append('\n');
            } else s.append(old ? String.format("%2d  ", prn) : String.format("%c%02d ", c, prn)).append(at).append(old ? fields("ddd", 0, 0).substring(1) : fields(c == 'S' ? "ddt" : "ddd", week, seconds)).append('\n');
            if (c == 'R' && !type.equals("FDMA")) {
                // read by nobody
                for (int i = 0; i < 8; i++) s.append(indent).append(fields("dddd", 0, 0)).append('\n');
                continue;
            }
            if (c == 'R' || c == 'S') {
                for (int i = 0; i < 3; i++) s.append(indent).append(String.format("%19.12e%19.12e%19.12e", R.nextDouble(-3e4, 3e4), R.nextDouble(-4, 4), R.nextInt(-3, 4) * 9.31322574615e-10)).append(field(c == 'R' && i == 2 || chance(2) ? 'i' : 'd', 0, 0)).append('\n');
                if (c == 'R' && version > 3.045 && !chance(5)) s.append(indent).append(fields("iddi", 0, 0)).append('\n');
                continue;
            }
            Function<Double, String> f = x -> String.format("%19.12e", x);
            List<String> later = LATER.getOrDefault(c + " " + type, LATER.get(type.equals("FNAV") ? "INAV" : type.equals("D2") ? "D1" : type));
            s.append(indent).append(field(later.getFirst().startsWith("dd") ? 'd' : 'i', 0, 0)).append(fields("dd", 0, 0)).append(f.apply(R.nextDouble(-3, 3))).append('\n');
            // now and then an orbit outside of the limits of Orekit, which moves it to them after the fourth line, or where the file ends
            s.append(indent).append(field('d', 0, 0)).append(f.apply(chance(50) ? -0.01 : R.nextDouble(0, 0.1))).append(field('d', 0, 0)).append(f.apply(chance(50) ? 2000 : R.nextDouble(5000, 6500))).append('\n');
            s.append(indent).append(f.apply(seconds)).append(field('d', 0, 0)).append(f.apply(R.nextDouble(-3, 3))).append(field('d', 0, 0)).append('\n');
            s.append(indent).append(f.apply(R.nextDouble(0, 3))).append(field('d', 0, 0)).append(f.apply(R.nextDouble(-3, 3))).append(field('d', 0, 0)).append('\n');
            for (String kinds : later) s.append(indent).append(fields(kinds, week, seconds)).append('\n');
        }
        return s.toString();
    }

    /** A file that ends early, mostly after a line. */
    static String cut(String text) {
        int start = text.indexOf("END OF HEADER"), at = R.nextInt(start, text.length() + 1);
        return text.substring(0, chance(4) ? at : text.indexOf('\n', Math.min(at, text.length() - 1)) + 1);
    }

    /** A file with one character, or one line, changed. */
    static String damage(String text) {
        List<String> lines = new ArrayList<>(text.lines().toList());
        int at = R.nextInt(1, lines.size());
        String line = lines.get(at);
        if (chance(20)) lines.remove(at);
        else if (!line.isEmpty()) { int column = R.nextInt(line.length()); lines.set(at, line.substring(0, column) + pick(List.of(" ", "0", "9", "-", ".", "x", "D", "E", "G", "R", "A", "\u00e9")) + line.substring(column + 1)); }
        return String.join("\n", lines) + "\n";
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

    static void speeds() throws IOException {
        for (String pattern : List.of("**.[0-9][0-9]o", "gnss/clock/*", "gnss/navigation/*n")) {
            Path file = GnssFilesParity.find(pattern).stream().max(Comparator.comparingLong(p -> p.toFile().length())).orElseThrow();
            byte[] bytes = Files.readAllBytes(file);
            String text = GnssFilesParity.text(file);
            RustGnssFiles.Kind kind = pattern.startsWith("**") ? RustGnssFiles.Kind.OBSERVATIONS : pattern.contains("clock") ? RustGnssFiles.Kind.CLOCKS : RustGnssFiles.Kind.NAVIGATION;
            Object java = switch (kind) { case OBSERVATIONS -> GnssFilesParity.Observations.java(text); case CLOCKS -> GnssFilesParity.Clocks.java(text); default -> GnssParity.file(text); };
            try (RustGnssFiles rust = new RustGnssFiles(ctx, kind, bytes)) {
                speed(file.getFileName().toString(), 15, () -> {
                    StringBuilder out = new StringBuilder();
                    switch (java) {
                        case RinexObservation o -> { try (RinexObservationWriter w = new RinexObservationWriter(out, "x")) { w.writeCompleteFile(o); } }
                        case RinexClock c -> { try (RinexClockWriter w = new RinexClockWriter(out, "x")) { w.writeCompleteFile(c); } }
                        default -> { try (RinexNavigationWriter w = new RinexNavigationWriter(out, "x")) { w.writeCompleteFile((RinexNavigation) java); } }
                    }
                    return out.toString().getBytes(StandardCharsets.UTF_8);
                }, () -> rust.write(ctx, null));
            }
        }
    }

    public static void main(String[] args) throws IOException {
        longScales = true;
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
        for (int i = 0; i < rounds; i++) { GnssFilesParity.own = Own.random(R); observations("observations with own types " + i, randomObservations(), List.of(pick(OBSERVATION_VERSIONS), pick(OBSERVATION_VERSIONS))); }
        reportFiles("random observation files with types and scales of a program", rounds / 4);
        for (int i = 0; i < rounds; i++) { GnssFilesParity.own = Own.random(R); clocks("clocks with own types " + i, randomClocks(), List.of(pick(CLOCK_VERSIONS), pick(CLOCK_VERSIONS))); }
        GnssFilesParity.own = null;
        reportFiles("random clock files with types and scales of a program", rounds / 4);
        for (Path file : GnssFilesParity.find("gnss/clock/*")) clocks(file.getFileName().toString(), GnssFilesParity.text(file), CLOCK_VERSIONS);
        reportFiles("clock files", 10);
        for (int i = 0; i < rounds; i++) clocks("random clocks " + i, randomClocks(), List.of(pick(CLOCK_VERSIONS), pick(CLOCK_VERSIONS)));
        reportFiles("random clock files", rounds / 2);
        GnssParity.itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        for (Path file : GnssFilesParity.find("gnss/navigation/*.{n,[0-9][0-9]n,[0-9][0-9]g,rnx}")) {
            String text = GnssFilesParity.text(file), first = text.lines().findFirst().orElse("");
            navigation(file.getFileName().toString(), text, text.length() < 300_000 && rounds > 200 ? NAVIGATION_VERSIONS : NAVIGATION_VERSIONS.stream().filter(v -> first.startsWith(String.format("%9.2f", v))).toList());
            if (text.length() < 300_000) for (int i = 0; i < rounds / 50; i++) navigation(file.getFileName() + " damaged", damage(text), List.of(pick(NAVIGATION_VERSIONS)));
        }
        reportFiles("navigation files", 20);
        for (int i = 0; i < rounds; i++) {
            String text = randomNavigation();
            navigation("random navigation " + i, text, List.of(pick(NAVIGATION_VERSIONS), pick(NAVIGATION_VERSIONS)));
            navigation("random navigation " + i + " damaged", damage(text), List.of(pick(NAVIGATION_VERSIONS)));
        }
        reportFiles("random navigation files", rounds / 2);
        // short ones, so that many end within the message that is of interest
        for (int i = 0; i < 4 * rounds; i++) navigation("random navigation " + i + " cut", cut(randomNavigation()), List.of(pick(NAVIGATION_VERSIONS)));
        reportFiles("random navigation files that end early", rounds / 2);
        GnssFilesParity.report("contents of navigation files without orbits");
        GnssParity.report("messages of navigation files");
        failures += GnssFilesParity.failures + GnssParity.failures;
        System.out.println("     refused by both for " + reasons);
        if (rounds > 200) speeds();
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED, VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
