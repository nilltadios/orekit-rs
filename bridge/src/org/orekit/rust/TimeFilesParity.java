package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import java.util.stream.*;
import org.orekit.data.*;
import org.orekit.rust.RustDates.LeapFormat;
import org.orekit.time.*;
import org.orekit.utils.IERSConventions;

/**
 * Compares leap seconds from {@code UTC-TAI.history}, AGI files and Bulletins A, dates from binary time codes, and the content of {@code .Z} files with Orekit: files of
 * Orekit's tests, random ones, and copies of both with damage.
 */
public final class TimeFilesParity {
    static final String[] MONTHS = {"Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    /** Reasons why only Rust refuses files: Orekit loses or invents data there without a message. */
    static final List<String> STRICTER = List.of("cannot read", "there is no bulletin", "between two tables", "are not separated", "unexpected end", "is missing", "are not in order", "after a reset", "damaged", "is not supported", "are not supported");
    static final TimeScales SCALES = DataContext.getDefault().getTimeScales();

    @FunctionalInterface interface Reader<T> { T read() throws Exception; }

    /** What came of one input: the values that both have, whether one side refused it, and a difference. */
    record Outcome(String kind, long values, String difference) { }

    /** Compares two texts or arrays of bytes. */
    static Outcome compare(String name, Reader<byte[]> orekit, Reader<byte[]> rust) { return compare(name, STRICTER, orekit, rust); }

    static Outcome compare(String name, List<String> stricter, Reader<byte[]> orekit, Reader<byte[]> rust) {
        byte[] want = null, got = null;
        String wrong = "";
        try { want = orekit.read(); } catch (Exception | OutOfMemoryError e) { wrong = e.toString(); }
        String message = "";
        try { got = rust.read(); } catch (IOException e) { message = e.getMessage(); } catch (Exception e) { return new Outcome("failed", 0, name + ": " + e); }
        String why = message;
        if (want == null && got == null) return new Outcome("refused by both", 0, null);
        if (want != null && got != null) return Arrays.equals(want, got) ? new Outcome("same", want.length, null) : new Outcome("different", 0, name + "\n  Orekit " + excerpt(want, got) + "\n  Rust   " + excerpt(got, want));
        Optional<String> reason = stricter.stream().filter(why::contains).findFirst();
        if (want != null && reason.isPresent()) return new Outcome("refused by Rust only (" + reason.get() + ")", 0, null);
        return new Outcome("different", 0, name + (want == null ? ": only Rust reads it, Orekit: " + wrong : ": only Orekit reads it, Rust: " + why));
    }

    /** What {@code UTCTAIHistoryFilesLoader} takes for a line: it uses the start, the year of the end and the offset, but not the month and day of the end. */
    static final Pattern HISTORY = Pattern.compile("([ \\t]*(?:\\d{4}|    )[ \\t]+(?:MONTH)\\.?[ \\t]+)([ 0-9]+)(\\.?[ \\t]*-[ \\t]+[ \\t]*(?:\\d{4}|    )[ \\t]+(?:MONTH)\\.?[ \\t]+)([ 0-9]+)(\\.?[ \\t]+\\d+s[ \\t]*)".replace("MONTH", String.join("|", MONTHS)));
    /** What {@code AGILeapSecondFilesLoader} takes for a line: there may be nothing between two numbers. */
    static final Pattern AGI = Pattern.compile("INT(MONTH)INTREALREALREALREAL\\s*".replace("MONTH", String.join("|", MONTHS).toUpperCase()).replace("INT", "\\s*([-+]?\\d+)\\s*").replace("REAL", "\\s*([-+]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][-+]?\\d+)?)"));

    /** A day without the blanks that Orekit allows between it and its point. */
    static String day(String day, String after) { return after.startsWith(".") ? day.stripTrailing() : day; }

    /** The line in a good form that says what Orekit reads from it; the line itself if it is good, or if Orekit skips it. */
    static String asRead(LeapFormat format, String line) {
        Matcher m = (format == LeapFormat.AGI ? AGI : HISTORY).matcher(line);
        if (!m.matches()) return line;
        if (format == LeapFormat.AGI) {
            // a drift that is too large for a number is none for Orekit
            String drift = m.group(7).matches(".*[1-9].*[eE][+]?0*(19|[2-9]\\d|[1-9]\\d\\d+)") ? "0.0" : m.group(7);
            return line.trim().split("\\s+").length == 7 && drift.equals(m.group(7)) ? line : IntStream.rangeClosed(1, 7).mapToObj(i -> i == 7 ? drift : m.group(i)).collect(Collectors.joining(" "));
        }
        // some months have more days, but a line for those that Rust refuses counts as a difference only up to the 28th
        String last = m.group(4).trim().matches("0*([1-9]|1\\d|2[0-8])") ? m.group(4) : "1";
        return m.group(1) + day(m.group(2), m.group(3)) + m.group(3) + day(last, m.group(5)) + m.group(5);
    }

    /** Whether the leap seconds that Orekit made are at increasing dates. */
    static boolean inOrder(byte[] text) {
        long[] dates = new String(text, StandardCharsets.UTF_8).lines().filter(l -> l.startsWith("leap|")).mapToLong(l -> Long.parseLong(l.split("[|]")[2])).toArray();
        return IntStream.range(1, dates.length).allMatch(i -> dates[i - 1] < dates[i]);
    }

    /** For a file with lines that only Rust refuses: Orekit must skip these lines, or read them as if they were others in a good form. Without them, or with the others, Rust must read what Orekit reads from the file. */
    static Outcome explained(LeapFormat format, String name, byte[] file, Reader<byte[]> orekit, java.util.function.Function<byte[], Reader<byte[]>> rust) throws Exception {
        byte[] want = orekit.read();
        boolean madeUp = false;
        while (true) {
            String why;
            try {
                if (!Arrays.equals(want, rust.apply(file).read())) return new Outcome("different", 0, name + ": Orekit does not skip a line, or read it as expected");
                return new Outcome("refused by Rust only (" + (madeUp ? "Orekit makes up values in a line" : "Orekit skips a line") + ")", 0, null);
            } catch (IOException e) { why = e.getMessage(); }
            if (why.equals("the leap seconds are not in order") && !inOrder(want)) return new Outcome("refused by Rust only (Orekit makes up values in a line)", 0, null);
            if (!why.matches("(?s)line \\d+: cannot read .*")) return new Outcome("different", 0, name + ": only Orekit reads it, Rust: " + why);
            String line = why.replaceFirst("line \\d+: cannot read ", ""), other = asRead(format, line);
            madeUp |= !other.equals(line);
            file = EphemerisFileParity.withLine(file, why, other.equals(line) ? "" : other + "\n");
        }
    }

    static String excerpt(byte[] a, byte[] b) {
        int at = Math.max(0, Arrays.mismatch(a, b)), from = Math.max(0, at - 60);
        return a.length + " bytes, at " + at + ": ..." + new String(a, from, Math.min(a.length - from, 160), StandardCharsets.UTF_8).replace("\n", " // ");
    }

    static long failures;

    static void report(String what, Stream<Outcome> all) {
        List<Outcome> outcomes = all.toList();
        long bad = outcomes.stream().filter(o -> o.difference != null).count(), same = outcomes.stream().filter(o -> o.kind.equals("same")).count();
        System.out.printf("%s %s: %s, %,d bytes%n", bad == 0 && same > 0 ? "PASS" : "FAIL", what, outcomes.stream().collect(Collectors.groupingBy(Outcome::kind, TreeMap::new, Collectors.counting())), outcomes.stream().mapToLong(Outcome::values).sum());
        outcomes.stream().filter(o -> o.difference != null).limit(4).forEach(o -> System.out.println("  " + o.difference));
        if (bad > 0 || same == 0) failures++;
    }

    /** Characters changed here and there. */
    static byte[] damaged(SplittableRandom r, byte[] file, String characters) {
        byte[] copy = file.clone();
        for (int k = r.nextInt(1, 4); k > 0; k--) copy[r.nextInt(copy.length)] = (byte) characters.charAt(r.nextInt(characters.length()));
        return r.nextInt(12) == 0 ? Arrays.copyOf(copy, r.nextInt(copy.length)) : copy;
    }

    // leap seconds

    static DataProvidersManager manager(List<byte[]> files, String name) {
        DataProvidersManager manager = new DataProvidersManager();
        manager.addProvider((supported, visitor, m) -> {
            for (byte[] file : files) if (visitor.stillAcceptsData()) try { visitor.loadData(new ByteArrayInputStream(file), name); } catch (IOException | java.text.ParseException e) { throw new IllegalStateException(e); }
            return true;
        });
        return manager;
    }

    static byte[] orekitLeaps(LeapFormat format, List<byte[]> files, List<AbsoluteDate> dates) {
        UTCTAIOffsetsLoader loader = switch (format) {
            case HISTORY -> new UTCTAIHistoryFilesLoader(manager(files, "UTC-TAI.history"));
            case AGI -> new AGILeapSecondFilesLoader("^LeapSecond\\.dat$", manager(files, "LeapSecond.dat"));
            case BULLETIN_A -> new UTCTAIBulletinAFilesLoader("^bulletina.*$", manager(files, "bulletina.txt"));
            case TAI_UTC -> new TAIUTCDatFilesLoader("^tai-utc\\.dat$", manager(files, "tai-utc.dat"));
        };
        UTCScale utc = TimeScales.of(loader.loadOffsets(), (c, s) -> List.of()).getUTC();
        CrdParity.Lines l = new CrdParity.Lines();
        for (UTCTAIOffset o : utc.getUTCTAIOffsets()) l.add("leap", o.getMJD(), o.getDate(), o.getValidityStart(), o.getLeap().getSeconds(), o.getLeap().getAttoSeconds());
        for (AbsoluteDate d : dates) { TimeOffset o = utc.offsetFromTAI(d); l.add("offset", o.getSeconds(), o.getAttoSeconds()); }
        return l.all.toString().getBytes(StandardCharsets.UTF_8);
    }

    static Outcome leaps(LeapFormat format, List<byte[]> files, SplittableRandom r, String name) { return leaps(format, files, r, name, STRICTER); }

    static Outcome leaps(LeapFormat format, List<byte[]> files, SplittableRandom r, String name, List<String> stricter) {
        List<AbsoluteDate> dates = IntStream.range(0, 20).mapToObj(i -> new AbsoluteDate(new TimeOffset(r.nextLong(-1_300_000_000L, 1_000_000_000L), r.nextLong(1_000_000_000_000_000_000L)))).toList();
        ByteArrayOutputStream all = new ByteArrayOutputStream();
        for (byte[] file : files) { if (file != files.getFirst()) all.write(0); all.writeBytes(file); }
        Reader<byte[]> orekit = () -> orekitLeaps(format, files, dates), rust = () -> RustDates.leaps(format, all.toByteArray(), dates).getBytes(StandardCharsets.UTF_8);
        Outcome o = compare(name, stricter, orekit, rust);
        try { if (o.kind().contains("only (are not in order") && inOrder(orekit.read())) return new Outcome("different", 0, name + ": Orekit has the leap seconds in order");  } catch (Exception e) { }
        if (!o.kind().contains("only (cannot read") || format != LeapFormat.HISTORY && format != LeapFormat.AGI) return o;
        try { return explained(format, name, files.getFirst(), orekit, file -> () -> RustDates.leaps(format, file, dates).getBytes(StandardCharsets.UTF_8)); } catch (Exception e) { return new Outcome("failed", 0, name + ": " + e); }
    }


    /** Some days, now and then many in a few years. */
    static List<DateComponents> days(SplittableRandom r, int from, int to) {
        int first = r.nextInt(3) > 0 ? from : r.nextInt(from, to - 1000), last = first == from ? to : first + 1000;
        return r.ints(r.nextInt(1, 30), first, last).distinct().sorted().mapToObj(mjd -> new DateComponents(DateComponents.MODIFIED_JULIAN_EPOCH, mjd)).toList();
    }

    static byte[] history(SplittableRandom r) {
        List<DateComponents> days = days(r, 41317, 62000);
        StringBuilder text = new StringBuilder(" UTC-TAI.history\n Limits of validity(at 0h UTC)       TAI - UTC  \n 1968  Feb.  1 - 1972  Jan.  1     4.213 170 0s +        \"\"\n");
        boolean blank = false;
        for (int i = 0, offset = r.nextInt(5, 20); i < days.size(); i++, offset += r.nextInt(3)) {
            DateComponents d = days.get(i), next = i + 1 < days.size() ? days.get(i + 1) : null;
            String point = r.nextInt(4) == 0 ? " " : ".";
            text.append(blank ? "      " : " " + d.getYear() + " ").append(r.nextInt(5) == 0 ? "\t" : " ").append(MONTHS[d.getMonth() - 1]).append(point).append(String.format(" %2d", d.getDay())).append(r.nextInt(6) == 0 ? ".-" : " -");
            if (next != null) text.append((blank = next.getYear() == d.getYear() && r.nextInt(4) > 0) ? "      " : " " + next.getYear() + " ").append(" " + MONTHS[next.getMonth() - 1] + point).append(String.format(" %2d", next.getDay()));
            text.append("    ").append(offset).append("s").append("\t ".repeat(r.nextInt(2))).append('\n');
        }
        return text.append(" -------\n").toString().getBytes(StandardCharsets.UTF_8);
    }

    static byte[] agi(SplittableRandom r) {
        List<DateComponents> days = days(r, r.nextInt(3) == 0 ? 37300 : 41317, 62000);
        StringBuilder text = new StringBuilder(days.size() + "\n");
        for (DateComponents d : days) {
            boolean drift = d.getMJD() < 41317 || r.nextInt(9) == 0;
            text.append(String.format(" %4d %s %2d   %.1f   %11s     %5d.%s  %s\n", d.getYear(), MONTHS[d.getMonth() - 1].toUpperCase(), d.getDay(), d.getMJD() + 2400000.5, drift ? String.format("%.7f", r.nextDouble() * 10) : r.nextInt(5, 60) + ".0", r.nextInt(37000, 60000), r.nextInt(3), drift ? List.of("0.001296", "0.0011232", "0.002592", "2.592e-3").get(r.nextInt(4)) : "0.0"));
        }
        return text.toString().getBytes(StandardCharsets.UTF_8);
    }

    /** Dates in UTC with one to three leap seconds, half of them before 1968, many dates before the first. A history of one entry holds for all dates in Orekit, also for those before it. */
    static Outcome few(int i, Path root) {
        SplittableRandom r = Seeds.random(i);
        int n = r.nextInt(1, 4), first = r.nextBoolean() ? r.nextInt(37300, 39800) : r.nextInt(41317, 58000);
        StringBuilder text = new StringBuilder(n + "\n");
        for (int k = 0, mjd = first; k < n; k++, mjd += r.nextInt(1, 900)) {
            DateComponents d = new DateComponents(DateComponents.MODIFIED_JULIAN_EPOCH, mjd);
            boolean drift = r.nextBoolean();
            text.append(String.format(" %4d %s %2d   %.1f   %11s     %5d.0  %s\n", d.getYear(), MONTHS[d.getMonth() - 1].toUpperCase(), d.getDay(), mjd + 2400000.5, drift ? String.format("%.7f", r.nextDouble() * 10) : r.nextInt(5, 60) + ".0", r.nextInt(37000, 60000), drift ? List.of("0.001296", "0.0011232", "0.002592").get(r.nextInt(3)) : "0.0"));
        }
        List<String> dates = IntStream.range(0, 40).mapToObj(k -> {
            DateComponents d = new DateComponents(DateComponents.MODIFIED_JULIAN_EPOCH, first + (k % 4 == 0 ? r.nextInt(-2, 3) : r.nextInt(-6000, 6000)));
            return k % 3 == 0 ? d.toString() : d + String.format("T%02d:%02d:%02d.%03dZ", k % 4 == 0 ? r.nextInt(2) * 23 : r.nextInt(24), r.nextInt(60), r.nextInt(60), r.nextInt(1000));
        }).toList();
        byte[] file = text.toString().getBytes(StandardCharsets.UTF_8);
        Path folder = root.resolve("few" + i);
        try {
            Files.createDirectories(folder);
            Files.write(folder.resolve("LeapSecond.dat"), file);
            for (String name : List.of("regular-data/itrf-versions.conf", "rapid-data-columns/finals2000A.daily")) { Path from = Path.of(System.getProperty("orekit.repo"), "src/test/resources", name); Files.copy(from, folder.resolve(from.getFileName()), StandardCopyOption.REPLACE_EXISTING); }
            TimeScale utc = TimeScales.of(new AGILeapSecondFilesLoader("^LeapSecond\\.dat$", manager(List.of(file), "LeapSecond.dat")).loadOffsets(), (c, s) -> List.of()).getUTC();
            try (RustContext c = RustEarthFrames.data(List.of(folder), IERSConventions.IERS_2010, false, RustReading.likeOrekit())) {
                return compare("few " + i + "\n" + text, List.of(), () -> dates.stream().map(d -> new String(line(new AbsoluteDate(d, utc)))).collect(Collectors.joining("\n")).getBytes(StandardCharsets.UTF_8), () -> {
                    List<String> l = new ArrayList<>();
                    for (String d : dates) l.add(new String(line(RustDates.iso8601(c, d))));
                    return String.join("\n", l).getBytes(StandardCharsets.UTF_8);
                });
            }
        } catch (Exception e) { return new Outcome("failed", 0, "few " + i + ": " + e); } finally { DataParity.clear(folder); }
    }

    /** Several bulletins of one history, each with final values, rapid values and predictions; now and then one is missing. */
    static List<byte[]> bulletins(SplittableRandom r) {
        int mjd = r.nextInt(48000, 62000), offset = r.nextInt(20, 40);
        double ut1 = r.nextDouble() - 0.5;
        // a leap second may come on the day of the first value of TAI-UTC, the eighth
        if (r.nextInt(4) == 0) mjd = new DateComponents(r.nextInt(1991, 2027), 3 * r.nextInt(4) + 1, 1).getMJD() - 7;
        List<byte[]> files = new ArrayList<>();
        for (int k = r.nextInt(1, 9); k > 0; k--) {
            StringBuilder text = new StringBuilder("  COMBINED EARTH ORIENTATION PARAMETERS:\n\n  MJD      x    error     y    error   UT1-UTC   error\n");
            for (int i = 0; i < 21; i++, mjd++) {
                DateComponents d = new DateComponents(DateComponents.MODIFIED_JULIAN_EPOCH, mjd);
                if (d.getDay() == 1 && d.getMonth() % 3 == 1 && r.nextBoolean()) { ut1 += r.nextInt(8) == 0 ? -1 : 1; offset++; }
                ut1 -= r.nextDouble() * 0.002;
                String date = String.format("%s %2d %2d  %d ", r.nextInt(3) == 0 && i > 7 ? "" + d.getYear() : String.format("%02d", d.getYear() % 100), d.getMonth(), d.getDay(), mjd);
                if (i < 7) text.append(String.format("  %s 0.1 .00009 0.2 .00009 %.6f 0.000009\n", date, ut1));
                if (i == 7) text.append(String.format("\n\n  IERS Final Values\n MJD x y UT1-UTC\n  %s 0.1 0.2 %.5f\n\n  PREDICTIONS:\n  TAI-UTC(MJD  %d) = %d.0\n   MJD      x(arcsec)   y(arcsec)   UT1-UTC(sec)\n", date, ut1, mjd, offset + (r.nextInt(30) == 0 ? 1 : 0)));
                if (i > 7) text.append(String.format("     %s 0.1 0.2 %.5f\n", date, ut1));
            }
            files.add(text.append("\n").toString().getBytes(StandardCharsets.UTF_8));
            if (r.nextInt(5) == 0) mjd += 90; else mjd -= r.nextInt(12);
        }
        return files;
    }

    // time codes

    static byte[] line(AbsoluteDate d) { return (d.getSeconds() + "|" + d.getAttoSeconds()).getBytes(StandardCharsets.UTF_8); }

    static byte[] bytes(SplittableRandom r, int n) {
        byte[] all = new byte[Math.max(0, n)];
        r.nextBytes(all);
        for (int i = 0; i < all.length; i++) if (r.nextInt(8) == 0) all[i] = (byte) (r.nextInt(3) - 1);
        return all;
    }

    static Outcome code(RustContext c, SplittableRandom r) {
        TimeScale utc = SCALES.getUTC();
        int wrong = r.nextInt(20) == 0 ? r.nextInt(-1, 2) : 0;
        byte noise = r.nextInt(30) == 0 ? (byte) r.nextInt(256) : 0;
        switch (r.nextInt(3)) {
            case 0 -> {
                byte one = (byte) (noise ^ (r.nextInt(16) | (r.nextBoolean() ? 0x10 : 0x20) | (r.nextInt(3) == 0 ? 0x80 : 0))), two = (byte) r.nextInt(128);
                int coarse = 1 + (one >> 2 & 3), fine = one & 3;
                if (one < 0) { coarse += two >> 5 & 3; fine += two >> 2 & 7; }
                byte[] time = bytes(r, coarse + fine + wrong);
                AbsoluteDate epoch = r.nextInt(9) == 0 ? null : new AbsoluteDate(new TimeOffset(r.nextLong(-3_000_000_000L, 3_000_000_000L), r.nextLong(1_000_000_000_000_000_000L)));
                return compare("CUC " + one + " " + two + " " + Arrays.toString(time), List.of(), () -> line(AbsoluteDate.parseCCSDSUnsegmentedTimeCode(one, two, time, epoch)), () -> line(RustDates.unsegmented(c, one, two, time, epoch)));
            }
            case 1 -> {
                byte one = (byte) (noise ^ (0x40 | r.nextInt(16)));
                byte[] time = bytes(r, 2 + (one >> 2 & 1) + 4 + 2 * (one & 3) + wrong);
                int days = 2 + (one >> 2 & 1);
                // within a day, often at its end, and near leap seconds
                if (time.length > days + 3 && r.nextInt(8) > 0) for (int i = 0, ms = r.nextInt(3) == 0 ? r.nextInt(86_399_000, 86_401_100) : r.nextInt(86_400_000); i < 4; i++) time[days + i] = (byte) (ms >> 24 - 8 * i);
                if (r.nextInt(4) == 0 && days == 2 && time.length > 1) { int day = List.of(41498, 41682, 57753, 41316, 37300).get(r.nextInt(5)) - 36204; time[0] = (byte) (day >> 8); time[1] = (byte) day; }
                DateComponents epoch = r.nextInt(9) == 0 ? null : new DateComponents(DateComponents.MODIFIED_JULIAN_EPOCH, r.nextInt(-10_000, 80_000));
                return compare("CDS " + one + " " + Arrays.toString(time) + " " + epoch, List.of(), () -> line(AbsoluteDate.parseCCSDSDaySegmentedTimeCode(one, time, epoch, utc)), () -> line(RustDates.daySegmented(c, one, time, epoch)));
            }
            default -> {
                byte one = (byte) (noise ^ (0x50 | r.nextInt(16)));
                byte[] time = bytes(r, 7 + (one & 7) + wrong);
                int year = r.nextInt(5) == 0 ? r.nextInt(0, 65536) : r.nextInt(1960, 2030), day = r.nextInt(-1, 368);
                int[] parts = (one & 8) != 0 ? new int[] {year >> 8, year, day >> 8, day, r.nextInt(25), r.nextInt(61), r.nextInt(62)} : new int[] {year >> 8, year, r.nextInt(14), r.nextInt(33), r.nextInt(25), r.nextInt(61), r.nextInt(62)};
                for (int i = 0; i < Math.min(7, time.length); i++) time[i] = (byte) parts[i];
                for (int i = 7; i < time.length; i++) if (r.nextInt(4) > 0) time[i] = (byte) r.nextInt(100);
                return compare("CCS " + one + " " + Arrays.toString(time), List.of(), () -> line(AbsoluteDate.parseCCSDSCalendarSegmentedTimeCode(one, time, utc)), () -> line(RustDates.calendarSegmented(c, one, time)));
            }
        }
    }

    /** Dates in all forms of ISO 8601, often at the ends of years, months, weeks and days, and some with damage. */
    static String iso(SplittableRandom r) {
        if (r.nextInt(20) == 0) {
            // around a leap second, given in the time of somewhere else
            int away = r.nextInt(-840, 841), day = List.of(1972, 1981, 1999, 2006, 2015, 2017).get(r.nextInt(6));
            var t = java.time.LocalDateTime.of(day, List.of(1981, 2015).contains(day) || day == 1972 && r.nextBoolean() ? 7 : 1, 1, 0, 0).plusMinutes(away + r.nextInt(-1, 2));
            return t.format(java.time.format.DateTimeFormatter.ISO_LOCAL_DATE) + String.format("T%02d:%02d:%02d%s%02d:%02d", t.getHour(), t.getMinute(), r.nextInt(3) * 29, away < 0 ? "-" : "+", Math.abs(away) / 60, Math.abs(away) % 60);
        }
        int year = switch (r.nextInt(8)) { case 0 -> r.nextInt(-3000, 9999); case 1 -> r.nextInt(1580, 1585); case 2 -> r.nextInt(-2, 3); case 3 -> r.nextInt(9998, 12000); default -> r.nextInt(1955, 2040); };
        boolean dash = Math.abs(year) > 9999 || r.nextBoolean();
        String y = year < 0 ? String.format("-%04d", -year) : String.format("%04d", year), separator = dash ? "-" : "";
        int day = r.nextInt(3) == 0 ? r.nextInt(367) : r.nextBoolean() ? r.nextInt(1, 6) : r.nextInt(360, 368);
        String date = switch (r.nextInt(3)) {
            case 0 -> String.format("%s%02d%s%02d", separator, r.nextInt(40) == 0 ? 13 * r.nextInt(2) : r.nextInt(1, 13), separator, r.nextInt(3) == 0 ? r.nextInt(27, 33) : r.nextInt(30));
            case 1 -> String.format("%s%03d", separator, day);
            default -> String.format("%sW%02d%s%d", separator, r.nextInt(3) == 0 ? r.nextInt(55) : r.nextBoolean() ? r.nextInt(1, 3) : r.nextInt(51, 54), separator, r.nextInt(9));
        };
        StringBuilder text = new StringBuilder(y).append(date);
        if (r.nextInt(6) > 0) {
            String colon = r.nextBoolean() ? ":" : "";
            boolean late = r.nextInt(4) == 0;
            text.append(String.format("T%02d%s%02d", late ? 23 : r.nextInt(25), colon, late ? 59 : r.nextInt(61))).append(r.nextInt(20) == 0 ? "" : colon);
            if (r.nextInt(6) > 0) text.append(String.format("%02d", late ? r.nextInt(58, 63) : r.nextInt(61)));
            if (r.nextInt(3) > 0) { text.append(r.nextInt(5) == 0 ? ',' : '.'); for (int k = r.nextInt(6) == 0 ? r.nextInt(16, 22) : r.nextInt(10); k > 0; k--) text.append(r.nextInt(10)); }
            switch (r.nextInt(4)) {
                case 0 -> text.append('Z');
                case 1 -> { text.append(String.format("%s%02d", r.nextBoolean() ? "-" : "+", r.nextInt(24))); if (r.nextInt(3) > 0) text.append(String.format("%s%02d", r.nextBoolean() ? ":" : "", r.nextInt(60))); }
                default -> { }
            }
        }
        if (r.nextInt(10) == 0) text.setCharAt(r.nextInt(text.length()), "0123456789-+:.,TWZw ".charAt(r.nextInt(20)));
        if (r.nextInt(60) == 0) text.append("0Z- ".charAt(r.nextInt(4)));
        return text.toString();
    }

    // .Z files

    static byte[] orekitContent(byte[] file) throws IOException {
        try (InputStream in = new UnixCompressFilter().filter(new DataSource("file.Z", () -> new ByteArrayInputStream(file))).getOpener().openStreamOnce()) { return in.readAllBytes(); }
    }

    /** A file as made by {@code compress}, with codes of up to {@code longest} bits. It begins anew with some chance, soon after its table is full; never for a {@code chance} of 0. */
    static byte[] compressed(byte[] content, int longest, SplittableRandom r, int chance) { return compressed(content, longest, r, chance, 257); }

    /** The first code of a string is 257, or 256 without block mode ({@code compress -C}), which never begins anew. */
    static byte[] compressed(byte[] content, int longest, SplittableRandom r, int chance, int first) {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        out.writeBytes(new byte[] {0x1F, (byte) 0x9D, (byte) ((first == 257 ? 0x80 : 0) | longest)});
        Map<List<Integer>, Integer> table = new HashMap<>();
        BitSet bits = new BitSet();
        int width = 9, bit = 0, start = 0, made = 0, next = first, code = -1;
        for (int i = 0; i <= content.length; i++) {
            int b = i < content.length ? content[i] & 0xFF : -1;
            Integer longer = code < 0 ? Integer.valueOf(b) : table.get(List.of(code, b));
            if (longer != null) { code = longer; if (b < 0) break; continue; }
            for (int k = 0; k < width; k++) bits.set(bit + k, (code >> k & 1) != 0);
            bit += width;
            if (b < 0) break;
            // the reader knows a string only one code later
            if (next < 1 << longest) table.put(List.of(code, b), next++);
            boolean full = next == 1 << longest;
            if (++made > 1 && next - 1 > (1 << width) - 1 && width < longest) { bit = start + Math.ceilDiv(bit - start, 8 * width) * 8 * width; width++; start = bit; }
            if (first == 257 && chance > 0 && r.nextInt(full ? 40 : chance) == 0) {
                for (int k = 0; k < width; k++) bits.set(bit + k, (256 >> k & 1) != 0);
                bit += width;
                bit = start + Math.ceilDiv(bit - start, 8 * width) * 8 * width;
                table.clear();
                width = 9; start = bit; made = 0; next = first;
            }
            code = b;
        }
        out.writeBytes(Arrays.copyOf(bits.toByteArray(), Math.ceilDiv(bit, 8)));
        return out.toByteArray();
    }

    static byte[] content(SplittableRandom r) {
        byte[] all = new byte[r.nextInt(8) == 0 ? r.nextInt(1, 400_000) : r.nextInt(1, 6000)];
        int letters = r.nextInt(1, 257);
        for (int i = 0; i < all.length; i++) all[i] = i > 20 && r.nextInt(3) > 0 ? all[i - r.nextInt(1, 20)] : (byte) r.nextInt(letters);
        return all;
    }

    static List<Path> files(String pattern) throws IOException {
        try (var tree = Files.walk(Path.of(System.getProperty("orekit.repo"), "src/test/resources"))) { return tree.filter(f -> f.getFileName().toString().matches(pattern)).sorted().toList(); }
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 40_000;
        SplittableRandom r = Seeds.random(3);
        String letters = "0123456789 .-+s\tJanul:=()XyM\n";
        for (var set : Map.of(LeapFormat.HISTORY, "UTC-TAI.history(.gz)?", LeapFormat.AGI, "LeapSecond.*[.]dat", LeapFormat.BULLETIN_A, "bulletina.*[.]txt").entrySet()) {
            List<byte[]> all = new ArrayList<>();
            for (Path f : files(set.getValue())) all.add(EopFilesParity.bytes(f));
            LeapFormat format = set.getKey();
            report(format + " of the tests", IntStream.range(0, all.size()).boxed().flatMap(i -> IntStream.range(i, format == LeapFormat.BULLETIN_A ? all.size() : i + 1).mapToObj(k -> leaps(format, all.subList(i, k + 1), Seeds.random(i), format + " " + i + " to " + k, List.of()))));
            report(format + ", random", IntStream.range(0, n / 10).parallel().mapToObj(i -> {
                SplittableRandom q = Seeds.random(i);
                return leaps(format, switch (format) { case HISTORY -> List.of(history(q)); case AGI -> List.of(agi(q)); default -> bulletins(q); }, q, format + " " + i, List.of());
            }));
            report(format + ", damaged", IntStream.range(0, n / 10).parallel().mapToObj(i -> {
                SplittableRandom q = Seeds.random(i);
                List<byte[]> one = switch (format) { case HISTORY -> List.of(i % 2 == 0 ? all.get(0) : history(q)); case AGI -> List.of(agi(q)); default -> bulletins(q); };
                return leaps(format, one.stream().map(f -> damaged(q, f, letters)).toList(), q, format + " " + i);
            }));
        }
        Path data = Setup.orekitData();
        SCALES.getUTC();
        try (RustContext c = new RustContext(data)) {
            report("time codes", IntStream.range(0, 25 * n).parallel().mapToObj(i -> code(c, Seeds.random(i))));
            report("dates of ISO 8601", IntStream.range(0, 10 * n).parallel().mapToObj(i -> iso(Seeds.random(i)))
                .map(d -> compare(d, List.of(), () -> line(new AbsoluteDate(d, SCALES.getUTC())), () -> line(RustDates.iso8601(c, d)))));
        }
        Path root = Files.createDirectories(Path.of("target/time-files").toAbsolutePath());
        report("dates with few leap seconds", IntStream.range(0, n / 50).parallel().mapToObj(i -> few(i, root)));
        List<byte[]> compressed = new ArrayList<>();
        for (Path f : files(".*[.]Z")) compressed.add(Files.readAllBytes(f));
        report(".Z files of the tests", compressed.parallelStream().map(f -> compare("file", List.of(), () -> orekitContent(f), () -> RustDates.uncompress(f))));
        report(".Z files, random", IntStream.range(0, n / 10).parallel().mapToObj(i -> {
            SplittableRandom q = Seeds.random(i);
            byte[] content = content(q), file = compressed(content, q.nextInt(9, 17), q, List.of(200, 5000, 0).get(i % 3));
            // what is not supported must be something that Orekit reads wrongly
            boolean misread = false;
            try { misread = !Arrays.equals(orekitContent(file), content); } catch (Exception e) { }
            Outcome o = compare(".Z " + i, misread ? List.of("is not supported") : List.of(), () -> orekitContent(file), () -> RustDates.uncompress(file));
            try { return Arrays.equals(RustDates.uncompress(file), content) ? o : new Outcome("different", 0, ".Z " + i + " is not the content that was compressed"); } catch (IOException e) { return o; }
        }));
        report(".Z files, damaged", IntStream.range(0, n / 10).parallel().mapToObj(i -> {
            SplittableRandom q = Seeds.random(i);
            byte[] file = compressed(content(q), q.nextInt(9, 13), q, 300);
            for (int k = q.nextInt(3); k >= 0; k--) file[q.nextInt(i % 50 == 0 ? 0 : 3, file.length)] ^= (byte) (1 << q.nextInt(8));
            byte[] cut = q.nextInt(4) == 0 ? Arrays.copyOf(file, q.nextInt(file.length)) : file;
            return compare(".Z " + i, () -> orekitContent(cut), () -> RustDates.uncompress(cut));
        }));
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " PARTS DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
