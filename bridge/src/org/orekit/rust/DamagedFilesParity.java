package org.orekit.rust;

import java.io.IOException;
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
    static SplittableRandom R = new SplittableRandom(41);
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

    /** One to three damages, and sometimes other line ends. */
    static String damaged(String text) {
        for (int k = pick(List.of(1, 1, 1, 2, 3)); k > 0 && !text.isEmpty(); k--) text = damage(text);
        return switch (R.nextInt(12)) { case 0 -> text.replace("\n", "\r\n"); case 1 -> text.replace('\n', '\r'); default -> text; };
    }

    /** Reads a text on both sides, given a name for messages: 1 if both read it, 0 if both refuse it, 2 if only Rust does for a reason that is listed. */
    interface Reader { int read(String name, String text); }

    static void run(String what, int rounds, Supplier<String> good, Reader reader) {
        GnssFilesParity.R = R;
        int[] outcome = new int[3];
        long lines = 0;
        for (int i = 0; i < rounds; i++) {
            String text = damaged(good.get());
            lines += text.lines().count();
            long before = GnssFilesParity.differ;
            try { outcome[reader.read(what + " " + i, text)]++; }
            catch (RuntimeException e) { GnssFilesParity.fail(e + " at " + Arrays.stream(e.getStackTrace()).filter(s -> s.getClassName().contains("Parity")).findFirst().orElse(null)); }
            if (GnssFilesParity.differ > before && KEEP != null) keep(what + " " + i, text);
        }
        report(what, outcome);
    }

    /** Where to put files that differ, for looking at them. */
    static final String KEEP = System.getProperty("damaged.keep");

    static void report(String what, int[] outcome) {
        GnssFilesParity.report("damaged " + what + ", " + outcome[1] + " read by both, " + outcome[0] + " refused by both, " + outcome[2] + " refused by Rust only " + GnssFilesParity.kept);
        System.out.println("     problems: " + GnssFilesParity.problems);
        // a comparison in which nearly all are refused proves little
        if (outcome[1] < outcome[0] / 9 || outcome[0] == 0) { System.out.println("FAIL too few read or refused"); failures++; }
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

    static final List<String> purposes = new ArrayList<>();

    static void keep(String name, String text) {
        try { Files.createDirectories(Path.of(KEEP)); Files.writeString(Path.of(KEEP, name.replace(' ', '-')), text); } catch (IOException e) { throw new IllegalStateException(e); }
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
        purposely("a frequency with too many directions", good, first("^.*DAZI$", header("    0.1", "DAZI")), read);
        purposely("more directions than such a file can have", good, first("^.*DAZI$", header("     5.0", "DAZI")).andThen(first("^.*ZEN1 / ZEN2 / DZEN$", header("     0.0  90.00.0005", "ZEN1 / ZEN2 / DZEN"))).andThen(first("(?s)(START OF FREQUENCY *\n).*", "$1"))::apply, read);

        var observations = new GnssFilesParity.Kind<RinexObservation>(RustGnssFiles.Kind.OBSERVATIONS, GnssFilesParity.Observations::java, GnssFilesParity.Observations::compare);
        read = (name, text) -> GnssFilesParity.both(observations, name, text, true);
        good = RinexWriterParity::randomObservations;
        purposely("no observation types", good, first("^.*# / TYPES OF OBSERV", header("     0", "# / TYPES OF OBSERV")), read);
        String empty = "after a record without lines, where Orekit skips one", negative = "a negative count";
        purposely(empty, good, first("^(>.{30}[01])[ \\d]{3}", "$1  0"), read);
        purposely(empty, good, first("(END OF HEADER *\n)( )", "$1" + " ".repeat(28) + "4  0\n$2"), read);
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
        purposely("a clock without values", good, first("^(A[RS] .{31,36}) \\d(   .*)\n", "$1 0$2\n"), read);

        var stations = new GnssFilesParity.Kind<Sinex>(RustGnssFiles.Kind.STATIONS, GnssFilesParity.Stations::java, GnssFilesParity.Stations::compare);
        read = (name, text) -> GnssFilesParity.both(stations, name, text, true);
        good = GnssFilesParity::randomStations;
        purposely("a unit that is not supported", good, first("^(.{7}STAX.{29})m ", "$1km"), read);
        purposely("a calendar date", good, first("^( [\\w]{4}  A    1 P )\\d\\d:\\d{3}:\\d{5}", "$103 3 4 5 6 7"), read);
        purposely("a line of data that starts with a minus sign", good, first("^ (.{6}STAX)", "-$1"), read);
        purposely("the start of a file that does not give it", good, first("^(%=SNX .{4} \\w{3} .{12} \\w{3} ).{12}", "$100:000:00000").andThen(first("^( (\\w{4})  A    1 P .*\n \\2  A    1 P )\\d\\d:\\d{3}:\\d{5}", "$100:000:00000"))::apply, read);
        purposely("eccentricities along unknown axes", good, first("^(.{42})(UNE|XYZ) ", "$1ABC "), read);
        purposely("a time that ends before it starts", good, first("^( [\\w]{4}  A    1 P .{13})\\d\\d:", "$151:"), read);

        var biases = new GnssFilesParity.Kind<SinexBias>(RustGnssFiles.Kind.BIASES, GnssFilesParity.Biases::java, GnssFilesParity.Biases::compare);
        read = (name, text) -> GnssFilesParity.both(biases, name, text, true);
        good = GnssFilesParity::randomBiases;
        purposely("a bias of both a satellite and a station", good, first("^( [DO]SB  .{4} )(...) .{9}", "$1G01 ABMF     "), read);
        purposely("a time system after dates", () -> GnssFilesParity.randomBiases() + "\0" + GnssFilesParity.randomBiases(), text -> text, read);
        reportPurposes();
        GnssFilesParity.likeOrekit = false;
    }

    static void gnss(Predicate<String> wanted, int rounds) throws IOException {
        GnssFilesParity.likeOrekit = true;
        if (wanted.test("observations")) {
            var kind = new GnssFilesParity.Kind<RinexObservation>(RustGnssFiles.Kind.OBSERVATIONS, GnssFilesParity.Observations::java, GnssFilesParity.Observations::compare);
            List<String> plain = new ArrayList<>(), compact = new ArrayList<>();
            for (String t : texts("**{.[0-9][0-9]o,.[0-9][0-9]d,.[0-9][0-9]o.Z,.[0-9][0-9]d.Z,.crx,.crx.gz}", 120)) (GnssFilesParity.compact(t) ? compact : plain).add(t);
            Reader reader = (name, text) -> GnssFilesParity.both(kind, name, text, true);
            run("observation files", rounds, either(plain, RinexWriterParity::randomObservations), reader);
            // Orekit never returns from a compressed file with a blank third line (finding F64)
            run("compressed observation files", rounds, either(compact, () -> GnssFilesParity.Observations.compressed(RinexWriterParity.randomObservations())),
                (name, text) -> GnssFilesParity.compact(text) && text.lines().skip(2).findFirst().map(l -> l.replace(" ", "").isEmpty()).orElse(false) ? 0 : reader.read(name, text));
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

    static int almanac(RustGnss.Format format, String name, String text) {
        List<GPSAlmanac> java = null;
        String why = "";
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        GnssFilesParity.context = name;
        try { java = GnssParity.almanacs(format == RustGnss.Format.SEM, bytes); } catch (RuntimeException | IOException | java.text.ParseException e) { why = e.toString(); }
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
            if (java == null) return 0;
            boolean far = Arrays.stream(text.split("[^0-9eE.]+")).anyMatch(w -> { try { return Double.parseDouble(w) > 1e12; } catch (NumberFormatException f) { return false; } });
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
