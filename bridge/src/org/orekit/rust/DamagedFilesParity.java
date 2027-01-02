package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.orekit.data.DataContext;
import org.orekit.files.rinex.clock.RinexClock;
import org.orekit.files.rinex.observation.RinexObservation;
import org.orekit.files.sinex.*;
import org.orekit.gnss.antenna.AntexLoader;
import org.orekit.propagation.analytical.gnss.data.GPSAlmanac;

/**
 * Damaged and unfinished files, read by Orekit and like Orekit in Rust: both must give the same data, or refuse the file. Arguments: how many files of each kind, a seed or -, and
 * names of kinds.
 */
public final class DamagedFilesParity {
    static SplittableRandom R = Seeds.random(41);
    static int failures;

    static <T> T pick(List<T> all) { return all.get(R.nextInt(all.size())); }

    /** Something in place of a number. */
    static String number(String old) {
        return switch (R.nextInt(12)) {
            case 0 -> " ".repeat(old.length());
            case 1 -> "";
            case 2 -> "x" + old.substring(1);
            case 3 -> "9".repeat(old.length());
            case 4 -> "99999999999999999999";
            case 5 -> "0".repeat(old.length());
            case 6 -> old.length() > 1 ? "-" + old.substring(1) : "-";
            case 7 -> "-1";
            case 8 -> "NaN";
            case 9 -> "1e999";
            // a bit more or less, as in a count that does not fit
            default -> { try { yield String.format("%" + old.length() + "d", Long.parseLong(old) + R.nextInt(-3, 4)); } catch (NumberFormatException e) { yield old + old; } }
        };
    }

    static final java.util.regex.Pattern NUMBER = java.util.regex.Pattern.compile("\\d+");

    /** A text with one damage. */
    static String damage(String text) {
        List<String> lines = new ArrayList<>(Arrays.asList(text.split("(?<=\n)")));
        int n = lines.size(), at = R.nextInt(n), other = R.nextInt(n);
        // the start of a file, with its header, as often as the rest
        if (R.nextBoolean()) at = R.nextInt(Math.min(n, 40));
        if (R.nextBoolean()) other = Math.min(n - 1, at + R.nextInt(6));
        int from = Math.min(at, other), to = Math.max(at, other) + 1;
        String line = lines.get(at);
        switch (R.nextInt(14)) {
            // cut off at any byte
            case 0 -> { return text.substring(0, R.nextInt(text.length() + 1)); }
            case 1 -> { return String.join("", lines.subList(0, at)) + line.substring(0, R.nextInt(line.length() + 1)); }
            case 2 -> lines.remove(at);
            case 3 -> lines.add(at, line);
            case 4 -> Collections.swap(lines, at, other);
            case 5 -> lines.add(Math.min(other, n - 1), lines.remove(at));
            // blocks that are missing, there twice, or somewhere else
            case 6 -> lines.subList(from, to).clear();
            case 7 -> lines.addAll(to, List.copyOf(lines.subList(from, to)));
            case 8 -> { List<String> block = List.copyOf(lines.subList(from, to)); lines.subList(from, to).clear(); lines.addAll(R.nextInt(lines.size() + 1), block); }
            case 9 -> { int c = R.nextInt(line.length()); lines.set(at, line.substring(0, c) + pick(List.of(" ", "", "x", "\u00e9", "\t", "-", "+", "*", ".", "0", "\n", "  ")) + line.substring(Math.min(line.length(), c + 1))); }
            case 10 -> lines.set(at, line.substring(0, R.nextInt(line.length())) + "\n");
            default -> {
                List<java.util.regex.MatchResult> numbers = NUMBER.matcher(line).results().toList();
                if (numbers.isEmpty()) lines.set(at, "\n");
                else { var m = pick(numbers); lines.set(at, line.substring(0, m.start()) + number(m.group()) + line.substring(m.end())); }
            }
        }
        return String.join("", lines);
    }

    /** Whether only numbers are damaged, with `-Ddamaged.numbers=true`: signs, points, exponents and digits where few readers expect them. */
    static final boolean NUMBERS = Boolean.getBoolean("damaged.numbers");
    static final java.util.regex.Pattern ANY_NUMBER = java.util.regex.Pattern.compile("(?<=(^| )) *[-+]?[\\d.]*\\d[\\d.]*([eEdD][-+]?\\d+)?");

    /** A text with another number in place of one, in the same columns if there is room. */
    static String oddNumber(String text) {
        List<String> lines = new ArrayList<>(Arrays.asList(text.split("(?<=\n)")));
        for (int tries = 0; tries < 20; tries++) {
            int at = R.nextBoolean() ? R.nextInt(lines.size()) : R.nextInt(Math.min(lines.size(), 40));
            String line = lines.get(at);
            var numbers = ANY_NUMBER.matcher(line).results().toList();
            if (numbers.isEmpty()) continue;
            var m = pick(numbers);
            String old = m.group().trim(), digits = old.replaceFirst("^[-+]", "");
            String odd = switch (R.nextInt(10)) {
                case 0, 1 -> "+" + digits;
                case 2 -> "-" + digits;
                // the sign in place of the first digit, as where columns are full
                case 3 -> pick(List.of("+", "-")) + digits.substring(1);
                case 4 -> pick(List.of(".", "-.", "+.", "-", "+", "-0", "00", "0.", ".0"));
                case 5 -> digits + pick(List.of(".", "f", "d", "D", "L", "e", "e0", "E+00", "D+00", "d-1", "e999", "e-999"));
                case 6 -> pick(List.of("NaN", "nan", "Infinity", "-Infinity", "inf", "1e999", "-1e999", "1_0", "1,5"));
                // Java also takes digits of other scripts and hexadecimal numbers, which Rust refuses (docs/PORTING.md)
                case 7 -> digits.replaceFirst("\\d", "\u00b2");
                case 8 -> pick(List.of("0", "00", "000")) + digits;
                default -> pick(List.of("2147483648", "-2147483649", "9223372036854775808", "99999999999999999999", "4294967296"));
            };
            lines.set(at, line.substring(0, m.start()) + " ".repeat(Math.max(0, m.group().length() - odd.length())) + odd + line.substring(m.end()));
            return String.join("", lines);
        }
        return text;
    }

    /** One to three damages, and sometimes other line ends. */
    static String damaged(String text) {
        if (NUMBERS) return text.isEmpty() ? text : oddNumber(text);
        for (int k = pick(List.of(1, 1, 1, 2, 3)); k > 0 && !text.isEmpty(); k--) text = damage(text);
        return switch (R.nextInt(12)) { case 0 -> text.replace("\n", "\r\n"); case 1 -> text.replace('\n', '\r'); default -> text; };
    }

    /** Reads a text on both sides, given a name for messages: 1 if both read it, 0 if both refuse it, 2 if only Rust does for a reason that is listed. */
    interface Reader { int read(String name, String text); }

    static void run(String what, int rounds, Supplier<String> good, Reader reader) { run(what, rounds, () -> damaged(good.get()), DamagedFilesParity::keep, reader); }

    static void run(String what, int rounds, Supplier<String> damaged, BiConsumer<String, String> keep, Reader reader) {
        GnssFilesParity.R = R;
        int[] outcome = new int[3];
        long lines = 0;
        for (int i = 0; i < rounds; i++) {
            String text = damaged.get();
            lines += text.lines().count();
            long before = GnssFilesParity.differ;
            try { outcome[reader.read(what + " " + i, text)]++; }
            catch (RuntimeException e) { GnssFilesParity.fail(e + " at " + Arrays.stream(e.getStackTrace()).filter(s -> s.getClassName().contains("Parity")).findFirst().orElse(null)); }
            if (GnssFilesParity.differ > before && KEEP != null) keep.accept(what + " " + i, text);
        }
        report(what, outcome);
    }

    /** Where to put files that differ, for looking at them. */
    static final String KEEP = System.getProperty("damaged.keep");

    static void report(String what, int[] outcome) {
        GnssFilesParity.report("damaged " + what + ", " + outcome[1] + " read by both, " + outcome[0] + " refused by both, " + outcome[2] + " refused by Rust only " + GnssFilesParity.kept);
        System.out.println("     problems: " + GnssFilesParity.problems);
        // a comparison in which nearly all are refused proves little
        if (!NUMBERS && (outcome[1] < outcome[0] / 12 || outcome[0] == 0)) { System.out.println("FAIL too few read or refused"); failures++; }
        GnssFilesParity.kept.clear();
        GnssFilesParity.problems.clear();
    }

    /** Texts of files, cut to so many lines after which both sides still read them if there are more. */
    static List<String> texts(String pattern, int most) throws IOException {
        List<String> all = new ArrayList<>();
        for (Path p : GnssFilesParity.find(pattern)) {
            String text = GnssFilesParity.text(p);
            all.add(text.lines().count() <= most ? text : text.lines().limit(most).collect(Collectors.joining("\n", "", "\n")));
        }
        return all;
    }

    /** One of some files or something made up. */
    static Supplier<String> either(List<String> files, Supplier<String> random) { return () -> R.nextInt(3) == 0 ? pick(files) : random.get(); }

    /** Several files read as one. */
    static Supplier<String> several(Supplier<String> one) { return () -> R.nextInt(3) > 0 ? one.get() : one.get() + "\0" + one.get(); }

    static UnaryOperator<String> first(String regex, String to) { return text -> text.replaceFirst("(?m)" + regex, to); }
    static UnaryOperator<String> before(String regex, String line) { return first("^(.*" + regex + ")", java.util.regex.Matcher.quoteReplacement(line) + "\n$1"); }
    static String header(String content, String label) { return String.format("%-60s%s", content, label); }

    /** Changes good files until some of them have shown the problem, which has to happen. */
    static void purposely(String what, Supplier<String> good, UnaryOperator<String> change, Reader reader) {
        int shown = 0, tries = 0;
        GnssFilesParity.refusal = null;
        for (; shown < 5 && tries < 2000; tries++) {
            String text = change.apply(good.get());
            long before = GnssFilesParity.differ;
            reader.read("purposely " + what, text);
            if (GnssFilesParity.differ > before && KEEP != null) keep("purposely " + what, text);
            if (GnssFilesParity.problems.containsKey(what) || GnssFilesParity.kept.containsKey(what)) shown++;
            GnssFilesParity.problems.clear();
            GnssFilesParity.kept.clear();
        }
        if (shown == 0) GnssFilesParity.fail("no file with " + what + ", at last: " + GnssFilesParity.refusal);
        purposes.add(what + " " + shown + " of " + tries);
    }

    static void refused(String what, Supplier<String> good, UnaryOperator<String> change, Reader reader) { expect(0, what, good, change, reader); }
    static void read(String what, Supplier<String> good, UnaryOperator<String> change, Reader reader) { expect(1, what, good, change, reader); }

    /** Files that Orekit refuses for this change, or reads as if it were none, and so must Rust. */
    static void expect(int outcome, String what, Supplier<String> good, UnaryOperator<String> change, Reader reader) {
        int expected = 0;
        for (int i = 0; i < 20; i++) if (reader.read("purposely " + what, change.apply(good.get())) == outcome) expected++;
        if (expected == 0) GnssFilesParity.fail("no file is " + (outcome == 0 ? "refused" : "read") + " with " + what);
        purposes.add(what + " " + expected + " of 20");
        GnssFilesParity.problems.clear();
        GnssFilesParity.kept.clear();
    }

    static final List<String> purposes = new ArrayList<>();

    static void keep(String name, String text) { keep(name, text, StandardCharsets.UTF_8); }

    static void keep(String name, String text, java.nio.charset.Charset code) {
        try { Files.createDirectories(Path.of(KEEP)); Files.writeString(Path.of(KEEP, name.replace(' ', '-')), text, code); } catch (IOException e) { throw new IllegalStateException(e); }
    }

    static void reportPurposes() {
        GnssFilesParity.report("files with a problem made on purpose");
        System.out.println("     " + purposes);
        purposes.clear();
    }

    /** Problems that random damage seldom causes. */
    static void gnssOnPurpose() {
        GnssFilesParity.likeOrekit = true;
        GnssFilesParity.R = R;
        var antennas = new GnssFilesParity.Kind<AntexLoader>(RustGnssFiles.Kind.ANTENNAS, GnssFilesParity.Antennas::java, GnssFilesParity.Antennas::compare);
        Reader read = (name, text) -> GnssFilesParity.both(antennas, name, text, true);
        Supplier<String> good = GnssFilesParity.Antennas::random;
        purposely("no satellite", good, first("^((?!RECEIVER).{20})([A-Z]\\d\\d)(.*TYPE / SERIAL NO)", "$1$2$3\n$1   $3"), read);
        purposely("unfinished errors of a frequency", good, before("START OF FREQUENCY", header("", "START OF FREQ RMS")), read);
        purposely("a frequency without a list of angles", good, text -> text.replaceFirst("(?s)END OF ANTENNA.*", "END OF ANTENNA\n").replaceAll("(?m)^.*ZEN1 / ZEN2 / DZEN\n", "").replaceAll("(?m)^(   NOAZI|[ \\d]{6}\\.\\d)( +\\S+) [- .\\d]*$", "$1$2" + " ".repeat(60)), read);
        refused("a word instead of the azimuth 0", good, first("^ {5}0\\.0(?!.*(DAZI|DZEN))", "    word"), read);
        refused("an exponent after a D", good, first("^( {3}NOAZI +)\\S+", "$10.15D+01"), read);
        purposely("a frequency with too many directions", good, first("^.*DAZI$", header("    0.1", "DAZI")), read);
        purposely("a date without seconds", good, text -> text.replaceAll("(?m)^(.{30}).{13}(.{17}VALID (?:FROM|UNTIL))", "$1          NaN$2"), read);
        purposely("two antennas of a satellite from the same date", good, text -> text.replaceFirst("(?s)([^\n]*START OF ANTENNA.*?END OF ANTENNA *\n).*", "$1$1"), read);
        purposely("more directions than such a file can have", good, first("^.*DAZI$", header("     5.0", "DAZI")).andThen(first("^.*ZEN1 / ZEN2 / DZEN$", header("     0.0  90.00.0005", "ZEN1 / ZEN2 / DZEN"))).andThen(first("(?s)(START OF FREQUENCY *\n).*", "$1"))::apply, read);

        var observations = new GnssFilesParity.Kind<RinexObservation>(RustGnssFiles.Kind.OBSERVATIONS, GnssFilesParity.Observations::java, GnssFilesParity.Observations::compare);
        read = (name, text) -> GnssFilesParity.both(observations, name, text, true);
        good = RinexWriterParity::randomObservations;
        purposely("no observation types", good, first("^.*# / TYPES OF OBSERV", header("     0", "# / TYPES OF OBSERV")), read);
        String empty = "after a record without lines, where Orekit skips one", negative = "a negative count";
        purposely(empty, good, first("^(>.{30}[01])[ \\d]{3}", "$1  0"), read);
        purposely(empty, good, first("(END OF HEADER *\n)( )", "$1" + " ".repeat(28) + "4  0\n$2"), read);
        for (int types : new int[] {5, 6}) {
            String file = header("     2.11           OBSERVATION DATA    G (GPS)", "RINEX VERSION / TYPE") + "\n" + header("x                   y                   20200101 000000 UTC", "PGM / RUN BY / DATE") + "\n"
                + Stream.of("MARKER NAME", "MARKER NUMBER", "OBSERVER / AGENCY", "REC # / TYPE / VERS", "ANT # / TYPE").map(l -> header("1", l) + "\n").collect(Collectors.joining())
                + header(" 4000000.0000  1000000.0000  4000000.0000", "APPROX POSITION XYZ") + "\n" + header("        1.0000        0.0000        0.0000", "ANTENNA: DELTA H/E/N") + "\n" + header("     1     1", "WAVELENGTH FACT L1/2") + "\n"
                + header("     " + types + "    C1    L1    P1    P2    L2    S1".substring(0, 6 * types), "# / TYPES OF OBSERV") + "\n"
                + header("  2005     3    24    13    10   36.0000000     GPS", "TIME OF FIRST OBS") + "\n" + header("", "END OF HEADER") + "\n 05  3 24 13 10 36.0000000  0  0\n  23629347.915\n";
            if (types == 5) refused("a line after a record without lines", () -> file, text -> text, read); else purposely(empty, () -> file, text -> text, read);
        }
        purposely(negative, good, first("^(>.{30}[01])[ \\d]{3}", "$1 -1"), read);
        purposely(negative, good, first("(END OF HEADER *\n)( )", "$1" + " ".repeat(28) + "4 -1\n$2"), read);
        purposely(negative, good, before("END OF HEADER", header("G   -1", "SYS / # / OBS TYPES")), read);
        purposely(negative, good, before("END OF HEADER", header("    -1", "# / TYPES OF OBSERV")), read);
        purposely(negative, good, before("END OF HEADER", header("G  100  -1", "SYS / SCALE FACTOR")), read);
        purposely(negative, good, before("END OF HEADER", header("G L1C  0.25000  -1", "SYS / PHASE SHIFT")), read);
        purposely("a scale factor that Orekit does not apply", good, before("END OF HEADER", header("    10     9" + "    L1".repeat(8), "OBS SCALE FACTOR")), read);
        for (String system : List.of("G", "R")) purposely("a scale factor that Orekit does not apply", good, before("END OF HEADER", header(system + "  100  14" + " C1C".repeat(12), "SYS / SCALE FACTOR") + "\n" + header("           S1C", "SYS / SCALE FACTOR")), read);
        purposely("an unfinished list in the header", good, before("END OF HEADER", header("G  100  14" + " C1C".repeat(12), "SYS / SCALE FACTOR")), read);
        purposely("an unfinished list in the header", good, before("END OF HEADER", header("G   20" + " C1C".repeat(13), "SYS / # / OBS TYPES") + "\n" + header("x", "COMMENT")), read);
        for (String shift : List.of(header("R L1C  0.25000   0", "SYS / PHASE SHIFT"), header("R  100   1 C1C", "SYS / SCALE FACTOR")))
            purposely("a list with lines of others between", good, before("SYS / # / OBS TYPES", header("G   14" + " C1C".repeat(13), "SYS / # / OBS TYPES") + "\n" + header("x", "COMMENT") + "\n" + shift + "\n" + header("       L1C", "SYS / # / OBS TYPES")), read);
        purposely("a date without seconds", good, before("END OF HEADER", header("  2100     1     1     0     0                  GPS", "TIME OF LAST OBS")), read);
        purposely("values beyond the last type", good, first("^([A-Z]\\d\\d .*)$", "$1" + "   20000000.000".repeat(30)), read);

        good = () -> GnssFilesParity.Observations.compressed(RinexWriterParity.randomObservations());
        purposely("a negative number of event lines in the compressed file", good, first("(?s)(END OF HEADER *\n)&.*", "$1&" + " ".repeat(27) + "4 -1\n&98  5 19 23 59  2.0000000  0  0\n\n"), read);
        purposely("a missing clock offset in the compressed file", good, first("(?s)(\n\\d&-?\\d+\n.*?\n)-?\\d+\n", "$1\n"), read);
        purposely("a satellite listed twice in the compressed file", good, first("(END OF HEADER *\n[&>][^\n]*?)([A-Z]\\d\\d)[A-Z]\\d\\d", "$1$2$2"), read);

        var clocks = new GnssFilesParity.Kind<RinexClock>(RustGnssFiles.Kind.CLOCKS, GnssFilesParity.Clocks::java, GnssFilesParity.Clocks::compare);
        read = (name, text) -> GnssFilesParity.both(clocks, name, text, true);
        good = RinexWriterParity::randomClocks;
        purposely(negative, good, before("# OF CLK REF", header("G   -1", "SYS / # / OBS TYPES")), read);
        purposely(negative, good, before("# OF CLK REF", String.format("%-65s%s", "G   -1", "SYS / # / OBS TYPES")), read);
        purposely("a clock with more than six values", good, text -> text.replaceFirst("(?s)\n(A[RS] .{31,36}) \\d(   [^\n]*)\n.*$", "\n$1 7$2\n"), read);
        read("a date that is not a number in an older file", good, first("^(A[RS] +\\S+ +\\d{4}(?: +\\d+){4}) {2,3}\\d+\\.\\d{6} ", "$1       NaN "), read);
        // the label stays in its column, otherwise the line is refused for that
        refused("nan in small letters", good, text -> java.util.regex.Pattern.compile("(?m)^(.{20,30})( +\\d+\\.\\d{3,9})(?=.*# OF CLK REF)").matcher(text)
            .replaceFirst(m -> java.util.regex.Matcher.quoteReplacement(m.group(1) + String.format("%" + m.group(2).length() + "s", "nan"))), read);
        read("a date that is not a number", good, first("^(A[RS] +\\S+ +\\d{4}(?: +\\d+){4}) {2,3}\\d+\\.\\d{4}", "$1    NaN "), read);
        purposely("a clock without values", good, first("^(A[RS] .{31,36}) \\d(   .*)\n", "$1 0$2\n"), read);

        var stations = new GnssFilesParity.Kind<Sinex>(RustGnssFiles.Kind.STATIONS, GnssFilesParity.Stations::java, GnssFilesParity.Stations::compare);
        read = (name, text) -> GnssFilesParity.both(stations, name, text, true);
        good = GnssFilesParity::randomStations;
        purposely("a unit that is not supported", good, first("^(.{7}STAX.{29})m ", "$1km"), read);
        purposely("an orientation of the Earth that is not a number", good, first("^(?=.{7}(?:XPO|YPO|LOD|UT |NUT))(.{47}).{21}", "$1                  NaN"), read);
        purposely("a calendar date", good, first("^( [\\w]{4}  A    1 P )\\d\\d:\\d{3}:\\d{5}", "$103 3 4 5 6 7"), read);
        purposely("a line of data that starts with a minus sign", good, first("^ (.{6}STAX)", "-$1"), read);
        purposely("the start of a file that does not give it", good, first("^(%=SNX .{4} \\w{3} .{12} \\w{3} ).{12}", "$100:000:00000").andThen(first("^( (\\w{4})  A    1 P .*\n \\2  A    1 P )\\d\\d:\\d{3}:\\d{5}", "$100:000:00000"))::apply, read);
        refused("another name in a line that starts with a minus sign", good, first("^(\\+SITE/ID *\n(?:\\*.*\n)*) ", "$1-"), read);
        // a point in the name stands for any character at the end of the block, also for a blank
        for (int blanks : new int[] {30, 29}) purposely("a block name with special characters", good, before("\\+SITE/ID", "+INPUT/NOTES" + " ".repeat(30) + ".\n x\n-INPUT/NOTES" + " ".repeat(blanks + 1)), read);
        read("text after the end", good, first("^%ENDSNX.*$", "%ENDSNX and more"), read);
        purposely("eccentricities along unknown axes", good, first("^(.{42})(UNE|XYZ) ", "$1ABC "), read);
        purposely("a time that ends before it starts", good, first("^( [\\w]{4}  A    1 P .{13})\\d\\d:", "$151:"), read);

        var biases = new GnssFilesParity.Kind<SinexBias>(RustGnssFiles.Kind.BIASES, GnssFilesParity.Biases::java, GnssFilesParity.Biases::compare);
        read = (name, text) -> GnssFilesParity.both(biases, name, text, true);
        good = GnssFilesParity::randomBiases;
        purposely("a bias of both a satellite and a station", good, first("^( [DO]SB  .{4} )(...) .{9}", "$1G01 ABMF     "), read);
        purposely("a bias of both a satellite and a station", good, first("^( [DO]SB  .{4} )(...) .{9}(.*)$", "$1G01 ABMF     $3\n$1G02 ABMF     $3"), read);
        purposely("a time system after dates", () -> GnssFilesParity.randomBiases() + "\0" + GnssFilesParity.randomBiases(), text -> text, read);
        good = DamagedFilesParity::randomOrbex;
        purposely("a date by the day of the year", good, first("^( CREATION_DATE +).*$", "$12020:366:86399"), DamagedFilesParity::orbex);
        purposely("a date by the day of the year", good, first("^( CREATION_DATE +).*$", "$151:001:00000"), DamagedFilesParity::orbex);
        purposely("a date that is not a number", good, first("^( CREATION_DATE +.*) \\S+$", "$1 NaN"), DamagedFilesParity::orbex);
        purposely("a name that is there twice or after the data", good, before("END_TIME", " START_TIME          2019 01 01 00 00 00.000000000000 000"), DamagedFilesParity::orbex);
        purposely("a name that is there twice or after the data", good, before("END_TIME", " START_TIME          2021 01 01 00 00 00.000000000000 000"), DamagedFilesParity::orbex);
        purposely("a name that is there twice or after the data", good, before("END_TIME", " END_TIME            2021 01 01 00 00 00.000000000000 000"), DamagedFilesParity::orbex);
        purposely("a name that is there twice or after the data", good, first("^( START_TIME +.*) (\\S+) \\S+$", "$1             NaN 000\n START_TIME          2019 01 01 00 00 00.000000000000 000"), DamagedFilesParity::orbex);
        purposely("a name that is there twice or after the data", good, first("^( END_TIME +.*) (\\S+) \\S+$", "$1 $2 000\n$1             NaN 000"), DamagedFilesParity::orbex);
        purposely("a name that is there twice or after the data", good, first("^( DESCRIPTION +)(.*)$", "$1$2\n$1other words"), DamagedFilesParity::orbex);
        purposely("not the first lines of an ORBEX file", good, first("^%=.*$", ""), DamagedFilesParity::orbex);
        purposely("not the first lines of an ORBEX file", () -> "%=ORBEX 1.0\n*\n", text -> text, DamagedFilesParity::orbex);
        reportPurposes();
        GnssFilesParity.likeOrekit = false;
    }

    static void gnss(Predicate<String> wanted, int rounds) throws Exception {
        GnssFilesParity.likeOrekit = true;
        if (wanted.test("observations")) {
            var kind = new GnssFilesParity.Kind<RinexObservation>(RustGnssFiles.Kind.OBSERVATIONS, GnssFilesParity.Observations::java, GnssFilesParity.Observations::compare);
            List<String> plain = new ArrayList<>(), compact = new ArrayList<>();
            for (String t : texts("**{.[0-9][0-9]o,.[0-9][0-9]d,.[0-9][0-9]o.Z,.[0-9][0-9]d.Z,.crx,.crx.gz}", 120)) (GnssFilesParity.compact(t) ? compact : plain).add(t);
            Reader reader = (name, text) -> GnssFilesParity.both(kind, name, text, true);
            run("observation files", rounds, either(plain, RinexWriterParity::randomObservations), reader);
            // Orekit never returns from a compressed file with a blank third line (finding F64)
            run("compressed observation files", rounds, either(compact, () -> GnssFilesParity.Observations.compressed(RinexWriterParity.randomObservations())),
                (name, text) -> GnssFilesParity.compact(text) && endless(text) ? 0 : reader.read(name, text));
        }
        if (wanted.test("clocks")) {
            var kind = new GnssFilesParity.Kind<RinexClock>(RustGnssFiles.Kind.CLOCKS, GnssFilesParity.Clocks::java, GnssFilesParity.Clocks::compare);
            run("clock files", rounds, either(texts("gnss/clock/*", 100), RinexWriterParity::randomClocks), (name, text) -> GnssFilesParity.both(kind, name, text, true));
        }
        if (wanted.test("antennas")) {
            var kind = new GnssFilesParity.Kind<AntexLoader>(RustGnssFiles.Kind.ANTENNAS, GnssFilesParity.Antennas::java, GnssFilesParity.Antennas::compare);
            run("antenna files", rounds, either(texts("antex/*", 300), GnssFilesParity.Antennas::random), (name, text) -> GnssFilesParity.both(kind, name, text, true));
        }
        if (wanted.test("stations")) {
            var kind = new GnssFilesParity.Kind<Sinex>(RustGnssFiles.Kind.STATIONS, GnssFilesParity.Stations::java, GnssFilesParity.Stations::compare);
            run("station files", rounds, several(either(texts("sinex/*.{snx,SNX}", 400), GnssFilesParity::randomStations)), (name, text) -> GnssFilesParity.both(kind, name, text, true));
        }
        if (wanted.test("biases")) {
            var kind = new GnssFilesParity.Kind<SinexBias>(RustGnssFiles.Kind.BIASES, GnssFilesParity.Biases::java, GnssFilesParity.Biases::compare);
            run("bias files", rounds, several(either(texts("sinex/*.{bia,BSX}", 200), GnssFilesParity::randomBiases)), (name, text) -> GnssFilesParity.both(kind, name, text, true));
        }
        GnssFilesParity.likeOrekit = false;
        if (wanted.test("purposely")) gnssOnPurpose();
        if (wanted.test("orbex")) run("ORBEX files", rounds, either(texts("sinex/orbex/*", 90), DamagedFilesParity::randomOrbex), DamagedFilesParity::orbex);
        for (var format : RustEarthFrames.EopFormat.values()) if (wanted.test(format.name())) DamagedEarth.orientation(format, rounds);
        for (var format : RustDates.LeapFormat.values()) if (wanted.test("LEAPS_" + format.name())) DamagedEarth.leaps(format, rounds);
        if (wanted.test("purposely")) DamagedEarth.onPurpose();
        for (var format : RustGravity.Format.values()) if (wanted.test("GRAVITY_" + format.name())) DamagedModels.gravity(format, rounds);
        if (wanted.test("purposely")) DamagedModels.onPurpose();
        DamagedEnvironment.all(wanted, rounds);
        if (wanted.test("places")) places(rounds / 8);
        if (wanted.test("earth")) DamagedEarth.places(rounds / 4);
        if (wanted.test("arrays")) { run("array files", rounds, () -> damagedArrays(randomArrays()), DamagedFilesParity::keepBytes, DamagedFilesParity::arrays); arraysOnPurpose(); }
        if (wanted.test("compressed")) compressedOnPurpose();
        if (wanted.test("navigation")) {
            List<String> files = new ArrayList<>();
            try (var list = java.nio.file.Files.list(Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss/navigation"))) { for (Path p : list.sorted().filter(GnssParity::good).toList()) files.add(Files.readString(p).lines().limit(120).collect(Collectors.joining("\n", "", "\n"))); }
            run("navigation files", rounds, () -> {
                String text = pick(files);
                // clock dates of version 2 without seconds
                return R.nextInt(5) > 0 ? text : text.replaceFirst("(?m)^([ \\d]\\d [ \\d]\\d [ \\d]\\d [ \\d]\\d [ \\d]\\d [ \\d]\\d) [ \\d]\\d\\.\\d", "$1     ");
            }, DamagedFilesParity::navigation);
        }
        if (wanted.test("almanacs")) for (var format : List.of(RustGnss.Format.YUMA, RustGnss.Format.SEM)) {
            boolean sem = format == RustGnss.Format.SEM;
            List<String> files = new ArrayList<>();
            for (String name : sem ? List.of("current.al3") : List.of("yuma.txt", "q2019034.alm", "20160331.alm")) {
                String text = Files.readString(Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss").resolve(name));
                // some satellites of many
                for (int n : new int[] {1, 2, 3}) files.add(sem ? n + " X\n" + text.lines().skip(1).limit(9L * n + 2).collect(Collectors.joining("\n", "", "\n")) : text.lines().limit(15L * n).collect(Collectors.joining("\n", "", "\n")));
            }
            run(format + " almanacs", rounds, () -> pick(files), (name, text) -> almanac(format, name, text));
        }
    }

    /** The unit, now and then with a number that does not fit in 32 bits. */
    static String large(String unit) { return R.nextInt(20) > 0 ? unit : pick(List.of("4294967298", "4294967297*", "99999999999")) + unit + (R.nextBoolean() ? "" : "**4294967297"); }

    /** A small file with few satellites, which has all kinds of records. */
    static String randomOrbex() {
        int satellites = R.nextInt(1, 4);
        StringBuilder out = new StringBuilder("%=ORBEX  0.09\n%%\n+FILE/DESCRIPTION\n DESCRIPTION         made up\n CREATED_BY          nobody\n CREATION_DATE       2020 01 02 03 04 05.5\n");
        out.append(" TIME_SYSTEM         ").append(pick(List.of("GPS", "UTC", "GLO", "TAI", "BDT"))).append("\n START_TIME          2020 01 01 00 00 00.000000012300 000\n END_TIME            2020 01 01 00 10 00.000000000000 000\n");
        out.append(" EPOCH_INTERVAL      300\n COORD_SYSTEM        IGS14\n FRAME_TYPE          ECEF\n LIST_OF_REC_TYPES   PCS VCS ATT\n ORBIT_XYZ_UNITS     ").append(large("KILOMETERS")).append("\n ORBIT_VEL_UNITS     ").append(large("METERS/SEC")).append("\n SVCLK_UNITS         ").append(large("MICROSECONDS")).append("\n SVCLK_RATE_UNITS    PICOSEC/SEC\n");
        out.append("-FILE/DESCRIPTION\n+SATELLITE/ID_AND_DESCRIPTION\n");
        for (int s = 1; s <= satellites; s++) out.append(" G0").append(s).append(s == 2 ? "" : "    one of them").append("\n");
        out.append("-SATELLITE/ID_AND_DESCRIPTION\n");
        if (R.nextInt(3) == 0) out.append("+OTHER/BLOCK\n any text\n-OTHER/BLOCK\n");
        out.append("+EPHEMERIS/DATA\n");
        String kinds = pick(List.of("PV", "pvcr", "PVA", "pA", "PcA", "A"));
        for (int d = 0; d < 3; d++) {
            out.append(String.format("## 2020 01 01 00 %02d 00.000000000000 %3d%n", 5 * d, satellites));
            for (int s = 1; s <= satellites; s++) for (char kind : kinds.toCharArray()) switch (kind) {
                case 'P' -> out.append(String.format(" PCS G0%d    E  M     4 %s %s%n", s, numbers(3), numbers(1)));
                case 'V' -> out.append(String.format(" VCS G0%d 4 %s %s%n", s, numbers(3), numbers(1)));
                case 'p' -> out.append(String.format(" POS G0%d              3 %s%n", s, numbers(3)));
                case 'v' -> out.append(String.format(" VEL G0%d 3 %s%n", s, numbers(3)));
                case 'c' -> out.append(String.format(" CLK G0%d 1 %s%n", s, numbers(1)));
                case 'r' -> out.append(String.format(" CRT G0%d 1 %s%n", s, numbers(1)));
                default -> out.append(String.format(" ATT G0%d 4 %s %s%n", s, numbers(3), numbers(1)));
            }
        }
        return out.append("-EPHEMERIS/DATA\n%END_ORBEX\n").toString();
    }

    static String numbers(int n) { return IntStream.range(0, n).mapToObj(i -> String.format("%.6f", R.nextDouble(-20000, 20000))).collect(Collectors.joining(" ")); }

    interface Text { String read(byte[] file, RustReading how) throws IOException; }

    /** The bytes of a file as text, a character for each. */
    static final java.nio.charset.Charset BYTES = StandardCharsets.ISO_8859_1;

    static String randomArrays() { return new String(DafParity.random(R), BYTES); }

    static final java.nio.ByteOrder[] ORDERS = {java.nio.ByteOrder.BIG_ENDIAN, java.nio.ByteOrder.LITTLE_ENDIAN};

    static java.nio.ByteBuffer numbers(byte[] file) { return java.nio.ByteBuffer.wrap(file).order(ORDERS[file[88] == 'L' ? 1 : 0]); }

    /** An array file with other numbers in its first record or its summaries, other bytes, or cut off. */
    static String damagedArrays(String text) {
        byte[] file = text.getBytes(BYTES);
        var numbers = numbers(file);
        int first = 1024 * (numbers.getInt(76) - 1), size = numbers.getInt(8) + (numbers.getInt(12) + 1) / 2, count = (int) numbers.getDouble(first + 16);
        for (int k = pick(List.of(1, 1, 1, 2, 3)); k > 0; k--) switch (R.nextInt(8)) {
            case 0 -> file = Arrays.copyOf(file, R.nextInt(1024, file.length + 1));
            case 1 -> { int at = pick(List.of(8, 12, 76, 80, 84)); numbers.putInt(at, whole(numbers.getInt(at))); }
            case 2 -> { int at = first + 8 * R.nextInt(3); numbers.putDouble(at, whole((int) numbers.getDouble(at))); }
            // the addresses of an array
            case 3, 4 -> { int at = first + 24 + 8 * size * R.nextInt(count) + 8 * numbers.getInt(8) + 4 * (numbers.getInt(12) - 1 - R.nextInt(2)); if (at > 0 && at < first + 1020) numbers.putInt(at, whole(numbers.getInt(at))); }
            case 5 -> file[R.nextInt(file.length)] = (byte) R.nextInt(256);
            // comments, which can end too early, and the names of arrays
            case 6 -> { int at = R.nextInt(Math.min(file.length, first + 2048)); if (at >= 1024) file[at] = (byte) R.nextInt(6); }
            default -> { int at = R.nextInt(file.length), to = R.nextInt(file.length); System.arraycopy(file.clone(), at, file, to, R.nextInt(Math.min(2000, file.length - Math.max(at, to)))); }
        }
        return new String(file, BYTES);
    }

    static int whole(int old) { return switch (R.nextInt(8)) { case 0 -> 0; case 1 -> 1; case 2 -> -old; case 3 -> old + (1 << 22); case 4 -> old + (1 << 29) * R.nextInt(-4, 4); case 5 -> R.nextInt(); default -> old + R.nextInt(-2, 3); }; }

    static int arrays(String name, String text) {
        // Orekit would not end, or take up to 2 GB
        try (RustReading how = RustReading.likeOrekit()) { RustDaf.text(text.getBytes(BYTES), how); } catch (IOException e) {
            if (e.getMessage().endsWith("in a circle") || e.getMessage().matches(".*wrong number of summaries, -?\\d{4,}") || e.getMessage().matches(".*wrong (size of the|number of) summaries.*") && IntStream.of(8, 12).anyMatch(at -> numbers(text.getBytes(BYTES)).getInt(at) / (1 << 14) != 0)) { GnssFilesParity.kept.merge("not given to Orekit: " + e.getMessage().replaceFirst(",.*", ""), 1, Integer::sum); return 2; }
        }
        return text(name, text, BYTES, file -> new String(DafParity.text(DafParity.read(file)), StandardCharsets.UTF_8), RustDaf::text);
    }

    static void keepBytes(String name, String text) { keep(name, text, BYTES); }

    /** Changes a whole number of an array file. */
    static UnaryOperator<String> whole(int at, IntUnaryOperator change) { return text -> { byte[] file = text.getBytes(BYTES); var numbers = numbers(file); numbers.putInt(at, change.applyAsInt(numbers.getInt(at))); return new String(file, BYTES); }; }

    static void arraysOnPurpose() {
        GnssFilesParity.likeOrekit = true;
        GnssFilesParity.R = R;
        Supplier<String> good = DamagedFilesParity::randomArrays;
        purposely("wrong place of the first summary", good, whole(76, n -> 0), DamagedFilesParity::arrays);
        purposely("unknown order of bytes", good, whole(76, n -> 0).andThen(text -> text.substring(0, 88) + "MIDDLE  " + text.substring(96))::apply, DamagedFilesParity::arrays);
        purposely("wrong place of a summary", good, whole(76, n -> n - (1 << 22)), DamagedFilesParity::arrays);
        UnaryOperator<String> empty = text -> { byte[] file = text.getBytes(BYTES); var numbers = numbers(file); numbers.putDouble(1024 * (numbers.getInt(76) - 1) + 16, pick(List.of(0.0, 0.9, -1.0, -536870912.0))); return new String(file, BYTES); };
        purposely("wrong size of the summaries", good, empty.andThen(whole(8, n -> pick(List.of(-9, 1000, 1 << 30))))::apply, DamagedFilesParity::arrays);
        purposely("wrong number of summaries, less than none", good, text -> new String(negative(text.getBytes(BYTES)), BYTES), DamagedFilesParity::arrays);
        purposely("addresses that are too large", good, text -> {
            byte[] file = text.getBytes(BYTES);
            var numbers = numbers(file);
            int ends = 1024 * (numbers.getInt(76) - 1) + 24 + 8 * numbers.getInt(8) + 4 * (numbers.getInt(12) - 2), more = R.nextInt(4) << 29;
            numbers.putInt(ends, numbers.getInt(ends) + (1 << 29)).putInt(ends + 4, numbers.getInt(ends + 4) + more);
            return new String(file, BYTES);
        }, DamagedFilesParity::arrays);
        reportPurposes();
        GnssFilesParity.likeOrekit = false;
    }

    /** So many summaries less than none that their bytes, counted with 32 bits, are none again. */
    static byte[] negative(byte[] file) {
        var numbers = numbers(file);
        numbers.putDouble(1024 * (numbers.getInt(76) - 1) + 16, -536870912.0);
        return file;
    }

    // a Hatanaka file in a damaged archive or .Z file cannot be compared: Java leaves out one of two errors there and goes on after the damage

    /** Folders and archives with files of which many are damaged: which ones are used, their contents, and whether there is an error at last. */
    static void places(int rounds) throws IOException {
        // folders with compressed files of observations, damaged once: uncompressing them has errors that leave out one file, all files of a place, or end the search
        run("places with Hatanaka files", 4 * rounds, () -> "", DamagedFilesParity::keep, DamagedFilesParity::hatanaka);
        GnssFilesParity.R = R;
        GnssFilesParity.likeOrekit = true;
        DataParity.damage = 15;
        int[] outcome = new int[3];
        for (int i = 0; i < rounds; i++) {
            Path root = Path.of("target/damaged-places/" + ProcessHandle.current().pid()).toAbsolutePath();
            DataParity.fill(R, root.resolve("one"), 0);
            DataParity.fill(R, root.resolve("two"), 1);
            Files.write(root.resolve("three.zip"), DataParity.damaged(R, DataParity.archive(R, 2)));
            List<Path> all = new ArrayList<>(List.of(root.resolve("one"), root.resolve("two"), root.resolve("three.zip")));
            Collections.shuffle(all, Seeds.order(i));
            for (String ending : List.of("", ".all", "x")) for (boolean every : new boolean[] {true, false}) {
                outcome[found("places " + i, all, ending, every)]++;
            }
            if (GnssFilesParity.differ > 0 && KEEP != null) { Files.move(root, Path.of(KEEP, "places-" + i)); break; }
            DataParity.clear(root);
        }
        report("places", outcome);
        GnssFilesParity.likeOrekit = false;
    }

    /** Whether a compressed file has a blank third line, for which Orekit never ends (finding F64). */
    static boolean endless(String text) { return text.lines().skip(2).findFirst().map(l -> l.replace(" ", "").isEmpty()).orElse(false); }

    static int hatanaka(String name, String none) {
        Path root = Path.of("target/damaged-places/" + ProcessHandle.current().pid()).toAbsolutePath();
        try {
            for (int i = R.nextInt(2, 6); i > 0; i--) {
                Path at = root.resolve(pick(List.of("a", "b"))).resolve(pick(List.of("x", "y")));
                Files.createDirectories(at);
                byte[] text = DataParity.HATANAKA, packed;
                if (R.nextInt(3) > 0) { String damaged; do damaged = damaged(new String(DataParity.HATANAKA, BYTES).repeat(R.nextInt(1, 3))); while (endless(damaged)); text = damaged.getBytes(BYTES); }
                String file = "zimm03" + i + "0.19d";
                switch (R.nextInt(4)) {
                    case 0 -> packed = text;
                    case 1 -> { file += ".gz"; ByteArrayOutputStream out = new ByteArrayOutputStream(); try (OutputStream zip = new java.util.zip.GZIPOutputStream(out)) { zip.write(text); } packed = out.toByteArray(); }
                    case 2 -> { file += ".Z"; packed = text.length == 0 ? text : TimeFilesParity.compressed(text, R.nextInt(9, 17), R, 0); }
                    default -> {
                        ByteArrayOutputStream out = new ByteArrayOutputStream();
                        try (var zip = new java.util.zip.ZipOutputStream(out)) { zip.putNextEntry(new java.util.zip.ZipEntry("in/" + file)); zip.write(text); zip.closeEntry(); }
                        file = i + ".zip";
                        packed = out.toByteArray();
                    }
                }
                Files.write(at.resolve(file), R.nextInt(3) == 0 && file.endsWith(".gz") ? DataParity.damaged(R, packed) : packed);
            }
            List<Path> all = Stream.of("a", "b").map(root::resolve).filter(Files::exists).toList();
            boolean every = R.nextInt(3) > 0;
            long before = GnssFilesParity.differ;
            int outcome = found(name, all, ".19o", every);
            if (GnssFilesParity.differ > before && KEEP != null) Files.move(root, Path.of(KEEP, name.replace(' ', '-') + ".files")); else DataParity.clear(root);
            return outcome;
        } catch (IOException e) { throw new UncheckedIOException(e); }
    }

    /** Files of {@code compress} with codes of more bits than it makes, and without block mode although they use it. */
    static void compressedOnPurpose() throws IOException {
        GnssFilesParity.likeOrekit = true;
        GnssFilesParity.R = R;
        Path root = Path.of("target/damaged-places/compressed" + ProcessHandle.current().pid()).toAbsolutePath();
        Files.createDirectories(root);
        int read = 0;
        for (int i = 0; i < 30 || read < 4 && i < 300; i++) {
            byte[] content = new byte[i < 2 ? 500_000 : R.nextInt(3000, 30_000)];
            R.nextBytes(content);
            byte[] packed = TimeFilesParity.compressed(content, i < 2 ? 17 + i : R.nextInt(9, 14), R, i < 2 ? 0 : 500);
            if (i >= 2) packed[2] &= 0x7F;
            Files.write(root.resolve("file.all.Z"), packed);
            // without block mode many are damaged from the first reset on
            if (found("compressed file " + i, List.of(root), ".all", true) == 1) read++; else if (i < 2) GnssFilesParity.fail("not read");
        }
        if (read < 4) GnssFilesParity.fail("only " + read + " are read");
        purposes.add(GnssFilesParity.problems.toString());
        GnssFilesParity.problems.clear();
        DataParity.clear(root);
        changesOnPurpose();
        reportPurposes();
        GnssFilesParity.likeOrekit = false;
    }

    /** Characters that are not ASCII among the changes of compressed observations, which Orekit keeps in the text. */
    static void changesOnPurpose() throws IOException {
        Path root = Path.of("target/damaged-places/changes" + ProcessHandle.current().pid()).toAbsolutePath();
        Files.createDirectories(root);
        int read = 0;
        for (int i = 0; i < 400; i++) {
            StringBuilder text = new StringBuilder(GnssFilesParity.Observations.compressed(RinexWriterParity.randomObservations()));
            int start = text.indexOf("\n", text.indexOf("END OF HEADER")) + 1;
            for (int k = start < text.length() ? R.nextInt(1, 4) : 0; k > 0; k--) {
                int at = R.nextInt(start, text.length()), length = 0;
                // most often at the end of a line, where the flags are
                if (R.nextInt(8) > 0) at = Math.max(at, text.indexOf("\n", at)); else length = text.charAt(at) == '\n' ? 0 : 1;
                if (!Character.isSurrogate(text.charAt(at))) text.replace(at, at + length, pick(List.of("\u00e9", "\u00e9\u4e2d", "\ud83d\ude80", "\ufffd")));
            }
            Files.writeString(root.resolve("zimm0320.19d"), text);
            if (found("changes " + i, List.of(root), ".19o", true) == 1) read++;
        }
        if (read < 100) GnssFilesParity.fail("only " + read + " are read");
        purposes.add("changes with characters that are not ASCII " + read + " of 400");
        GnssFilesParity.problems.clear();
        GnssFilesParity.kept.clear();
        DataParity.clear(root);
    }

    static int found(String name, List<Path> places, String ending, boolean every) {
        return text(name + " " + ending + " " + every, "", BYTES, none -> new String(DataParity.orekitSoFar(places, ending, every), StandardCharsets.UTF_8),
            (none, how) -> RustData.find(places, ending, every, how).replaceAll("(?ms)^error.*", "error"));
    }

    static int orbex(String name, String text) { return text(name, text, StandardCharsets.UTF_8, "file", OrbexParity::orekit, (file, how) -> RustOrbex.text(GnssFilesParity.ctx, file, how)); }

    /** Compares a reader whose whole result is given as text on both sides. */
    static int text(String name, String text, java.nio.charset.Charset code, Function<byte[], String> orekit, Text rust) { return text(name, text, code, "x", orekit, rust); }

    /** The same for a file that has a name in the errors of Orekit. */
    static int text(String name, String text, java.nio.charset.Charset code, String file, Function<byte[], String> orekit, Text rust) {
        byte[] bytes = text.getBytes(code);
        GnssFilesParity.context = name;
        String java = null, why = "";
        RuntimeException thrown = null;
        try { java = orekit.apply(bytes); } catch (RuntimeException e) { why = String.valueOf(e.getMessage()); thrown = e; } catch (OutOfMemoryError e) {
            // up to 8 GB for the codes of a .Z file, and 2 GB for summaries of arrays
            try (RustReading how = RustReading.likeOrekit()) {
                try { rust.read(bytes, how); } catch (IOException refused) { GnssFilesParity.kept.merge("too much memory for Orekit", 1, Integer::sum); return 2; }
                if (how.problems().stream().noneMatch(p -> p.what().matches("(?s).*codes of (2[6-9]|3[01]) bits are not supported"))) throw e;
            }
            GnssFilesParity.kept.merge("too much memory for Orekit", 1, Integer::sum);
            return 2;
        }
        boolean strict = true;
        try { rust.read(bytes, null); } catch (IOException e) { strict = false; }
        RustErrors.last(GnssFilesParity.ctx, file);
        try (RustReading how = RustReading.likeOrekit()) {
            String read = rust.read(bytes, how);
            if (java == null) { GnssFilesParity.fail("only Orekit refuses it: " + why); return 0; }
            // what is read from folders has no text here
            GnssFilesParity.problems(how, strict, text.isEmpty() ? Long.MAX_VALUE : text.lines().count());
            String[] a = java.split("[|\n]", -1), b = read.split("[|\n]", -1);
            GnssFilesParity.compared += a.length;
            int k = 0;
            while (k < Math.min(a.length, b.length) && a[k].equals(b[k])) k++;
            if (!java.equals(read)) GnssFilesParity.fail("value " + k + " after " + Arrays.toString(Arrays.copyOfRange(a, Math.max(0, k - 4), k)) + ", " + (k < a.length ? a[k] : "none") + " and " + (k < b.length ? b[k] : "none"));
            return 1;
        } catch (IOException e) {
            GnssFilesParity.compared++;
            if (java == null) { GnssFilesParity.refusal = why + "; " + e.getMessage(); GnssFilesParity.errors(thrown, file, false); return 0; }
            for (String s : GnssFilesParity.REFUSED) if (e.getMessage().contains(s)) { GnssFilesParity.kept.merge(s, 1, Integer::sum); return 2; }
            GnssFilesParity.fail("only Rust refuses it: " + e.getMessage());
            return 2;
        }
    }

    static int navigation(String name, String text) {
        GnssParity.Messages java = null;
        String why = "";
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        GnssFilesParity.context = name;
        Exception thrown = null;
        try { java = GnssParity.java(text); } catch (RuntimeException | IOException e) { why = e.toString(); thrown = e; }
        boolean strict = true;
        try (RustGnss rust = new RustGnss(GnssFilesParity.ctx, bytes)) { } catch (IOException e) { strict = false; }
        try (RustReading how = RustReading.likeOrekit(); RustGnss rust = new RustGnss(GnssFilesParity.ctx, RustGnss.Format.RINEX, bytes, null, how)) {
            if (java == null) { GnssFilesParity.fail("only Orekit refuses it: " + why); return 0; }
            GnssFilesParity.problems(how, strict, text.lines().count());
            long compared = GnssParity.compared, differ = GnssParity.differ;
            GnssParity.compare(java, rust);
            GnssFilesParity.compared += GnssParity.compared - compared;
            if (GnssParity.differ > differ) GnssFilesParity.fail("other values");
            return 1;
        } catch (IOException e) {
            GnssFilesParity.compared++;
            if (java == null) { GnssFilesParity.errors(thrown, "x", false); return 0; }
            if (GnssParity.absurd(java)) { GnssFilesParity.kept.merge("a week or a time beyond all reason, or an orbit that is not closed", 1, Integer::sum); return 2; }
            GnssFilesParity.fail("only Rust refuses it: " + e.getMessage());
            return 2;
        }
    }

    static int almanac(RustGnss.Format format, String name, String text) {
        List<GPSAlmanac> java = null;
        String why = "";
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        GnssFilesParity.context = name;
        Exception thrown = null;
        try { java = GnssParity.almanacs(format == RustGnss.Format.SEM, bytes); } catch (RuntimeException | IOException | java.text.ParseException e) { why = e.toString(); thrown = e; }
        boolean strict = true;
        try (RustGnss rust = new RustGnss(GnssFilesParity.ctx, format, bytes, null)) { } catch (IOException e) { strict = false; }
        try (RustReading how = RustReading.likeOrekit(); RustGnss rust = new RustGnss(GnssFilesParity.ctx, format, bytes, null, how)) {
            if (java == null) { GnssFilesParity.fail("only Orekit refuses it: " + why); return 0; }
            GnssFilesParity.problems(how, strict, text.lines().count());
            long compared = GnssParity.compared, differ = GnssParity.differ;
            GnssParity.compare(new GnssParity.Messages(new ArrayList<>(java), List.of(), List.of()), rust);
            GnssFilesParity.compared += GnssParity.compared - compared;
            if (GnssParity.differ > differ) GnssFilesParity.fail("other values");
            return 1;
        } catch (IOException e) {
            GnssFilesParity.compared++;
            if (java == null) { GnssFilesParity.errors(thrown, "x", false); return 0; }
            boolean far = text.contains("Infinity") || Arrays.stream(text.split("[^0-9eE.]+")).anyMatch(w -> { try { return Double.parseDouble(w) > 1e12; } catch (NumberFormatException f) { return false; } });
            if (far || GnssParity.absurd(new GnssParity.Messages(new ArrayList<>(java), List.of(), List.of()))) { GnssFilesParity.kept.merge("a week or a time beyond all reason", 1, Integer::sum); return 2; }
            GnssFilesParity.fail("only Rust refuses it: " + e.getMessage());
            return 2;
        }
    }

    public static void main(String[] args) throws Exception {
        GnssFilesParity.ctx = new RustContext(Setup.orekitData());
        GnssParity.ctx = GnssFilesParity.ctx;
        GnssParity.itrf = new org.orekit.frames.Frame(GnssParity.GCRF, new ExactEarth(false), "exact ITRF");
        GnssFilesParity.GPS = DataContext.getDefault().getTimeScales().getGPS();
        int rounds = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        if (args.length > 1 && !args[1].equals("-")) R = new SplittableRandom(Long.parseLong(args[1]));
        Set<String> names = new HashSet<>(Arrays.asList(args));
        Predicate<String> wanted = kind -> args.length < 3 || names.contains(kind);
        gnss(wanted, rounds);
        failures += GnssFilesParity.failures;
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED");
        System.exit(failures == 0 ? 0 : 1);
    }
}
