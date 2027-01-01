package org.orekit.rust;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.regex.*;
import java.util.stream.*;
import org.orekit.frames.*;
import org.orekit.rust.RustDates.LeapFormat;
import org.orekit.rust.RustEarthFrames.EopFormat;
import org.orekit.time.*;
import org.orekit.utils.IERSConventions;

import static org.orekit.rust.DamagedFilesParity.*;

/** The part of {@link DamagedFilesParity} for files with Earth orientation and leap seconds. */
final class DamagedEarth {
    private DamagedEarth() { }

    static final Path DATA = Setup.orekitData();

    static byte[] versions() { try { return Files.readAllBytes(DATA.resolve("itrf-versions.conf")); } catch (IOException e) { throw new java.io.UncheckedIOException(e); } }

    /** Names of files, for which the version of the ITRF depends on the date. */
    static final Map<EopFormat, String> NAMES = Map.of(EopFormat.BULLETIN_A, "bulletina-xx-00%d.txt", EopFormat.BULLETIN_B, "bulletinb-00%d.txt", EopFormat.XML, "finals.%d.xml", EopFormat.CSV, "bulletinb-%d.csv",
        EopFormat.FINALS, "finals2000A.%d", EopFormat.C04, "eopc04.0%d");

    /** Reads files of one format, with a zero character between them, as one history. */
    static Reader orientation(EopFormat format) {
        byte[] versions = versions();
        return (name, text) -> {
            IERSConventions c = pick(List.of(IERSConventions.values()));
            Map<String, byte[]> files = new LinkedHashMap<>();
            for (String file : text.split("\0", -1)) files.put(String.format(NAMES.get(format), files.size() + 1), file.getBytes(StandardCharsets.UTF_8));
            return text(name + " " + c, text, StandardCharsets.UTF_8, all -> new String(DataParity.bytes(EopFilesParity.flat(EopFilesParity.read(versions, c, format, files).stream().map(DamagedEarth::withVersion).toList())), StandardCharsets.UTF_8), (all, how) -> {
                try (RustContext made = RustEarthFrames.files(DATA, c, false, format, files, how)) { return new String(DataParity.bytes(RustEarthFrames.entries(made)), StandardCharsets.UTF_8); }
            });
        };
    }

    /** Orekit has no version of the ITRF for the days of an EOP C04 file that does not name one; Rust says so and takes ITRF 2014. */
    static EOPEntry withVersion(EOPEntry e) {
        return e.getITRFType() != null ? e : new EOPEntry(e.getMjd(), e.getUT1MinusUTC(), e.getLOD(), e.getX(), e.getY(), e.getXRate(), e.getYRate(), e.getDdPsi(), e.getDdEps(), e.getDx(), e.getDy(), ITRFVersion.ITRF_2014, e.getDate(), e.getEopDataType(), e.getDtOrigin(), e.getNutOrigin(), e.getCipOrigin());
    }

    static List<String> texts(String pattern) throws IOException {
        List<String> all = new ArrayList<>();
        for (Path f : TimeFilesParity.files(pattern)) if (Files.size(f) > 0) all.add(new String(EopFilesParity.bytes(f), StandardCharsets.UTF_8).replace("\r\n", "\n"));
        return all;
    }

    /** A few of the parts of a text that fit a pattern, which follow each other. */
    static String window(String text, Pattern part) {
        List<MatchResult> all = part.matcher(text).results().toList();
        if (all.size() < 5) return text;
        int n = Math.min(all.size(), R.nextInt(4, 14)), first = R.nextInt(all.size() - n + 1);
        return text.substring(0, all.getFirst().start()) + text.substring(all.get(first).start(), all.get(first + n - 1).end()) + text.substring(all.getLast().end());
    }

    static final Pattern LINE = Pattern.compile("(?m)^.+\n"), DAY = Pattern.compile("(?m)^\\d.*\\d.*\n"), ELEMENT = Pattern.compile("(?s)<(timeSeries|EOPSet)>.*?</\\1>\\s*");

    /** Tables of a Bulletin A with no more than six lines each. */
    static String shorter(String text) {
        StringBuilder out = new StringBuilder();
        int rows = 0;
        for (String line : text.split("(?<=\n)")) { rows = line.matches("(?s) +\\d+ +\\d+ +\\d+ +\\d{5} .*") ? rows + 1 : 0; if (rows <= 6) out.append(line); }
        return out.toString();
    }

    static Supplier<String> good(EopFormat format) throws IOException {
        List<String> all = switch (format) {
            case BULLETIN_A -> texts("bulletina-x.*[.]txt").stream().map(DamagedEarth::shorter).toList();
            case BULLETIN_B -> texts("bulletinb.*[.](txt|\\d+)(.gz)?");
            case XML -> texts("(finals|bulletin|eopc04).*[.]xml(.gz)?").stream().filter(t -> t.contains("<")).toList();
            case CSV -> texts(".*[.]csv").stream().filter(t -> t.startsWith("MJD")).toList();
            case FINALS -> Stream.concat(texts("finals.*[.](daily|all)").stream(), Stream.of("IAU-1980/finals.all", "IAU-2000/finals2000A.all").map(f -> {
                try { return Files.readString(DATA.resolve("Earth-Orientation-Parameters").resolve(f)); } catch (IOException e) { throw new java.io.UncheckedIOException(e); } })).toList();
            case C04 -> texts("eopc04.*([.]\\d\\d|txt)(.gz)?");
        };
        return switch (format) {
            case BULLETIN_A, BULLETIN_B -> () -> pick(all);
            case XML -> () -> window(pick(all), ELEMENT);
            case CSV -> () -> { String t = pick(all); int end = t.indexOf('\n') + 1; return t.substring(0, end) + window(t.substring(end), LINE); };
            case FINALS -> () -> window(pick(all), LINE);
            // titles of the columns that end after the ones that matter, where Orekit wants a blank
            case C04 -> () -> window(R.nextInt(10) > 0 ? pick(all) : pick(all).replaceFirst("(?m)^( *Date .*? LOD +\\S+ +\\S+).*$", "$1" + pick(List.of("", " "))), DAY);
        };
    }

    static final Pattern SMALL = Pattern.compile("<(\\w+)(?: [^<>]*)?>([^<>]*)</\\1>\\s*"), ATTRIBUTE = Pattern.compile("(product|source)=\"[^\"]*\"");

    /** An XML file that is still one, with elements missing, twice, elsewhere or with another text. */
    static String elements(String text) {
        for (int k = R.nextInt(1, 4); k > 0; k--) {
            List<MatchResult> all = SMALL.matcher(text).results().toList(), attributes = ATTRIBUTE.matcher(text).results().toList();
            if (all.isEmpty()) return text;
            MatchResult m = pick(all), other = R.nextInt(3) == 0 ? pick(all) : all.get(Math.min(all.size() - 1, all.indexOf(m) + 1));
            int a = m.start(), b = m.end(), to = other.start();
            text = switch (R.nextInt(9)) {
                case 0 -> text.substring(0, a) + text.substring(b);
                case 1 -> text.substring(0, b) + m.group() + text.substring(b);
                case 2 -> to >= b ? text.substring(0, a) + text.substring(b, to) + m.group() + text.substring(to) : text;
                case 3 -> { if (attributes.isEmpty()) yield text; var at = pick(attributes); yield text.substring(0, at.start()) + at.group(1) + "=\"" + pick(List.of("BulletinA", "BulletinB", "EOP14C04", "x")) + "\"" + text.substring(at.end()); }
                case 4 -> text.replaceAll(pick(List.of("timeSeries", "EOPSet", "dataEOP", "bulletinA", "bulletinB", "nutation", "pole", "UT")) + "(?=[> ])", pick(List.of("other", "pole", "UT", "timeSeries")));
                case 5 -> text.substring(0, m.start(2)) + pick(all).group(2) + text.substring(m.end(2));
                default -> text.substring(0, m.start(2)) + m.group(2).replaceFirst("\\d+", Matcher.quoteReplacement(number("12"))) + text.substring(m.end(2));
            };
        }
        return text;
    }

    static void orientation(EopFormat format, int rounds) throws IOException {
        Supplier<String> good = several(good(format));
        run("Earth orientation, " + format, rounds, good, orientation(format));
        if (format == EopFormat.XML) run("elements of Earth orientation", rounds, () -> elements(good.get()), DamagedFilesParity::keep, orientation(format));
    }

    static Reader leaps(LeapFormat format) {
        return (name, text) -> {
            List<AbsoluteDate> dates = IntStream.range(0, 20).mapToObj(i -> new AbsoluteDate(new TimeOffset(R.nextLong(-1_300_000_000L, 1_000_000_000L), R.nextLong(1_000_000_000_000_000_000L)))).toList();
            List<byte[]> files = format == LeapFormat.BULLETIN_A ? Arrays.stream(text.split("\0", -1)).map(t -> t.getBytes(StandardCharsets.UTF_8)).toList() : List.of(text.getBytes(StandardCharsets.UTF_8));
            return text(name, text, StandardCharsets.UTF_8, TimeFilesParity.nameOf(format), all -> new String(TimeFilesParity.orekitLeaps(format, files, dates), StandardCharsets.UTF_8), (all, how) -> RustDates.leaps(format, all, dates, how));
        };
    }

    static Supplier<String> good(LeapFormat format) throws IOException {
        List<String> all = switch (format) {
            case HISTORY -> texts("UTC-TAI.history(.gz)?");
            case AGI -> texts("LeapSecond.*[.]dat");
            case BULLETIN_A -> texts("bulletina-x.*[.]txt").stream().map(DamagedEarth::shorter).toList();
            case TAI_UTC -> List.of(Files.readString(DATA.resolve("tai-utc.dat")));
        };
        return () -> switch (format) {
            case HISTORY -> R.nextInt(3) == 0 ? pick(all) : new String(TimeFilesParity.history(R), StandardCharsets.UTF_8);
            case AGI -> R.nextInt(3) == 0 ? pick(all) : new String(TimeFilesParity.agi(R), StandardCharsets.UTF_8);
            case BULLETIN_A -> R.nextInt(3) == 0 ? pick(all) : TimeFilesParity.bulletins(R).stream().map(b -> new String(b, StandardCharsets.UTF_8)).collect(Collectors.joining("\0"));
            case TAI_UTC -> window(pick(all), LINE);
        };
    }

    static void leaps(LeapFormat format, int rounds) throws IOException { run("leap seconds, " + format, rounds, good(format), leaps(format)); }

    /** Folders with files for leap seconds, versions of the ITRF and Earth orientation, of which some are damaged. */
    static void places(int rounds) throws IOException {
        List<Path> tests = TimeFilesParity.files("(tai-utc|UTC-TAI|LeapSecond|finals|eopc04|bulletin|itrf-versions).*").stream().filter(f -> f.toFile().isFile() && f.toFile().length() < 100_000).toList();
        run("places with Earth orientation", rounds, () -> "", DamagedFilesParity::keep, (name, none) -> {
            Path root = Path.of("target/damaged-places/earth" + ProcessHandle.current().pid()).toAbsolutePath();
            IERSConventions c = pick(List.of(IERSConventions.values()));
            try {
                List<Path> places = DataParity.orientation(R, root, c, DATA, tests, R.nextInt(1, 4));
                long before = GnssFilesParity.differ;
                int outcome = days(name + " " + c, places, c);
                if (GnssFilesParity.differ > before && KEEP != null) Files.move(root, Path.of(KEEP, name.replace(' ', '-') + ".files")); else DataParity.clear(root);
                return outcome;
            } catch (IOException e) { throw new java.io.UncheckedIOException(e); }
        });
    }

    /** The days of Earth orientation from folders and archives. */
    static int days(String name, List<Path> places, IERSConventions c) {
        return text(name, "", BYTES, all -> new String(DataParity.bytes(EopFilesParity.flat(DataParity.days(places, c).stream().map(DamagedEarth::withVersion).toList())), StandardCharsets.UTF_8), (all, how) -> {
            try (RustContext made = RustEarthFrames.data(places, c, false, how)) { return new String(DataParity.bytes(RustEarthFrames.entries(made)), StandardCharsets.UTF_8); }
        });
    }

    /** A good file and one that is cut off in an archive: the days of the good one are lost too, but not those of files in another format. */
    static void lostWithOthers() throws IOException {
        Path root = Path.of("target/damaged-places/lost" + ProcessHandle.current().pid()).toAbsolutePath(), tests = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        Files.createDirectories(root.resolve("a"));
        Files.createDirectories(root.resolve("b"));
        byte[] finals = Files.readAllBytes(tests.resolve("rapid-data-columns/finals2000A.daily"));
        var gz = new java.io.ByteArrayOutputStream();
        try (var out = new java.util.zip.GZIPOutputStream(gz)) { out.write(finals); }
        try (var zip = new java.util.zip.ZipOutputStream(Files.newOutputStream(root.resolve("a/some.zip")))) {
            for (var e : Map.of("a/finals2000A.daily", finals).entrySet()) { zip.putNextEntry(new java.util.zip.ZipEntry(e.getKey())); zip.write(e.getValue()); }
            zip.putNextEntry(new java.util.zip.ZipEntry("b/finals2000A.daily.gz"));
            zip.write(gz.toByteArray(), 0, gz.size() / 2);
        }
        Files.copy(TimeFilesParity.files("eopc04.*").stream().filter(f -> f.toFile().isFile()).findFirst().orElseThrow(), root.resolve("b/eopc04_08_IAU2000.03"), StandardCopyOption.REPLACE_EXISTING);
        Files.copy(DATA.resolve("tai-utc.dat"), root.resolve("b/tai-utc.dat"), StandardCopyOption.REPLACE_EXISTING);
        int read = days("days lost with others", List.of(root), IERSConventions.IERS_2010);
        if (read != 1) GnssFilesParity.fail("no days are left");
        purposes.add("days lost with others " + GnssFilesParity.problems);
        GnssFilesParity.problems.clear();
        DataParity.clear(root);
    }

    /** A compressed Bulletin B that is cut off after its final values: nothing is lost. */
    static void damagedAfterwards() throws IOException {
        Path root = Path.of("target/damaged-places/after" + ProcessHandle.current().pid()).toAbsolutePath();
        Files.createDirectories(root);
        Path file = TimeFilesParity.files("bulletinb_IAU2000-217\\.txt").stream().filter(f -> f.toFile().isFile()).findFirst().orElseThrow();
        var gz = new java.io.ByteArrayOutputStream();
        try (var out = new java.util.zip.GZIPOutputStream(gz)) { out.write(Files.readAllBytes(file)); }
        Files.write(root.resolve("bulletinb_IAU2000-217.txt.gz"), Arrays.copyOf(gz.toByteArray(), gz.size() - 20));
        Files.copy(DATA.resolve("tai-utc.dat"), root.resolve("tai-utc.dat"), StandardCopyOption.REPLACE_EXISTING);
        Files.copy(DATA.resolve("itrf-versions.conf"), root.resolve("itrf-versions.conf"), StandardCopyOption.REPLACE_EXISTING);
        int read = days("a file damaged after what is read", List.of(root), IERSConventions.IERS_2010);
        if (read != 1 || GnssFilesParity.problems.keySet().stream().noneMatch(p -> p.endsWith(", after what is read"))) GnssFilesParity.fail("not read with a remark: " + read + ", " + GnssFilesParity.problems);
        purposes.add("a file damaged after what is read " + GnssFilesParity.problems);
        GnssFilesParity.problems.clear();
        DataParity.clear(root);
    }

    static void onPurpose() throws IOException {
        GnssFilesParity.likeOrekit = true;
        GnssFilesParity.R = R;
        lostWithOthers();
        damagedAfterwards();
        for (var way : List.<Map.Entry<String, UnaryOperator<String>>>of(
            Map.entry("a table comes before the date of publication", first("I E R S   B U L", "I E R S   X U L")),
            Map.entry("there is no line between two tables", first("(\\d{5}(?: +[-\\d.]+)+ *\\n)(?: *\\n)+(?= +IERS Final Values)", "$1")),
            Map.entry("the parts of a date are not separated ...", first("^( +\\d+ +1\\d) +(\\d +\\d{5} )", "$1$2"))))
            purposely(way.getKey(), good(EopFormat.BULLETIN_A), way.getValue(), orientation(EopFormat.BULLETIN_A));
        Reader read = orientation(EopFormat.BULLETIN_B);
        Supplier<String> good = good(EopFormat.BULLETIN_B);
        purposely("there are no final values", good, text -> text.replaceFirst("(?s)( Final (Bulletin B )?values.*?\\n).*?\\n( +Preliminary extension)", "$1$3"), read);
        purposely("final values are missing", good, text -> text.substring(0, text.lastIndexOf('\n', R.nextInt(text.length() / 4, text.length()))) + "\n", read);
        purposely("the parts of a date are not separated ...", good, first("^(\\d{4}) +(1\\d) +(\\d +\\d{5} )", "$1 $2$3"), read);
        read = orientation(EopFormat.XML);
        good = () -> { try { return good(EopFormat.XML).get(); } catch (IOException e) { throw new java.io.UncheckedIOException(e); } };
        purposely("a date that is not one", good, first("(?s)<date>([^<]*)</date>", "<date>$1</date><date>" + pick(List.of("2010-01", "2010", "x", "2010-01-01-01")) + "</date>"), read);
        purposely("a day outside of a time series", good, text -> text.replaceFirst("<EOP[^<>]*>|<data [^<>]*>|<data>", "<data product=\"" + pick(List.of("BulletinA", "BulletinB", "EOP14 C04")) + "\">").replaceAll("</EOP>", "</data>").replace("timeSeries>", "other>"), read);
        purposely("the number of the day comes before its date", good, text -> {
            Matcher m = Pattern.compile("(?s)(<date>[^<]*</date>\\s*)(<MJD>[^<]*</MJD>\\s*)").matcher(text);
            List<MatchResult> all = m.results().toList();
            // the date of the day before is known for the second one
            return all.size() < 2 ? text.replaceFirst("(?s)(<dateDay>[^<]*</dateDay>\\s*)(<MJD>[^<]*</MJD>\\s*)", "$2$1") : text.substring(0, all.get(1).start()) + all.get(1).group(2) + all.get(1).group(1) + text.substring(all.get(1).end());
        }, read);
        purposely("the number of the day comes before its date", good, text -> text.replaceFirst("(?s)(<dateDay>[^<]*</dateDay>\\s*)(<MJD>[^<]*</MJD>\\s*)", "$2$1"), read);
        read = orientation(EopFormat.CSV);
        purposely("there is no column dY", good(EopFormat.CSV), first("^(MJD.*;dX;.*);dY;(.*)$", "$1;no;$2"), read);
        purposely("values in thousandths of a second", good(EopFormat.CSV), text -> text, read);
        // of two columns with a name, the last one counts
        purposely("values in thousandths of a second", good(EopFormat.CSV), first(";sigma_x_pole;", ";x_pole;"), read);
        purposely("characters that are not ASCII", good(EopFormat.FINALS), first("^(.{40}.*?) ", "$1\u00e9"), orientation(EopFormat.FINALS));
        purposely("characters that are not ASCII", good(EopFormat.FINALS), first("^(.{15})..", "$1\ud83d\ude80"), orientation(EopFormat.FINALS));
        purposely("characters that are not ASCII", good(EopFormat.FINALS), first("^(.{185,})$", "$1\ud83d\ude80"), orientation(EopFormat.FINALS));
        refused("a day with a sign", good(EopFormat.FINALS), first("^(.{4}) (\\d)", "$1+$2"), orientation(EopFormat.FINALS));
        // Orekit looks at the form of uncertainties only
        read("a length of day whose uncertainty is a point alone", good(EopFormat.FINALS), first("^(.{79}(?=.{6}\\d).{7})(?=.{6}\\d).{7}", "$1      ."), orientation(EopFormat.FINALS));
        read("a pole whose uncertainty is a point alone", good(EopFormat.FINALS), first("^(.{16}[IP].{10})(?=.{8}\\d).{9}", "$1        ."), orientation(EopFormat.FINALS));
        refused("a character that is not ASCII in a column that is empty but for it", good(EopFormat.FINALS), first("^(.{134}).{20}", "$1" + " ".repeat(10) + "\u00e9" + " ".repeat(9)), orientation(EopFormat.FINALS));
        purposely("values before the version of the ITRF", good(EopFormat.C04), first("^.*EOP.*C04.*$", ""), orientation(EopFormat.C04));
        for (var format : List.of(LeapFormat.AGI, LeapFormat.TAI_UTC)) {
            purposely("the leap seconds are not in order", good(format), first("(\\d{7}\\.5 +(?:TAI-UTC= +)?)(\\d+\\.)", "$110000000$2"), leaps(format));
            purposely("cannot read ...", good(format), first("[A-Z]{3}( +\\d+ +)", "JAX$1"), leaps(format));
            read("an offset with more digits than those of attoseconds", good(format), first("(\\d{7}\\.5 +(?:TAI-UTC= +)?\\d+\\.)\\d+", "$1123456789012345678901"), leaps(format));
        }
        purposely("a line after the last one", good(LeapFormat.HISTORY), text -> text + " 2050  Jan.  1 -            40s\n 2051  Jan.  1 -            41s\n", leaps(LeapFormat.HISTORY));
        reportPurposes();
        GnssFilesParity.likeOrekit = false;
    }
}
