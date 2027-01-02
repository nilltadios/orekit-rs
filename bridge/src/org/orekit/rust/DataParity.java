package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.stream.*;
import java.util.zip.*;
import org.orekit.frames.EOPEntry;
import org.orekit.data.*;
import org.orekit.utils.IERSConventions;

/** Compares the files with data that Rust finds with those of Orekit, by place and content: in the folders of Orekit's tests, in random trees of folders, archives and compressed files, and in damaged ones. */
public final class DataParity {
    /** Orekit skips the rest of a damaged archive, and a file that it cannot uncompress, if there are others. */
    static final List<String> DAMAGED = List.of(".zip: ", ".zip!/", "not a supported Hatanaka");

    static byte[] orekit(List<Path> places, String ending, boolean all) { return orekit(places, ending, all, new CrdParity.Lines()); }

    static byte[] orekit(List<Path> places, String ending, boolean all, CrdParity.Lines l) {
        DataProvidersManager manager = new DataProvidersManager();
        for (Path p : places) manager.addProvider(Files.isDirectory(p) ? new DirectoryCrawler(p.toFile()) : p.toString().endsWith(".zip") ? new ZipJarCrawler(p.toFile()) : new FilesListCrawler(p.toFile()));
        manager.feed("(?s).*" + Pattern.quote(ending), new DataLoader() {
            @Override public boolean stillAcceptsData() { return all || l.all.isEmpty(); }
            @Override public void loadData(InputStream input, String path) throws IOException {
                byte[] content = input.readAllBytes();
                long hash = 0xCBF29CE484222325L;
                for (byte b : content) hash = (hash ^ b & 0xFF) * 0x100000001B3L;
                String name = manager.getFiltersManager().applyRelevantFilters(new DataSource(path.substring(path.lastIndexOf('/') + 1), () -> input)).getName();
                l.add("file", name, path, content.length, hash);
            }
        });
        return l.all.toString().getBytes(StandardCharsets.UTF_8);
    }

    static TimeFilesParity.Outcome compare(String name, List<Path> places, String ending, boolean all, List<String> stricter) {
        return TimeFilesParity.compare(name + " " + ending, stricter, () -> orekit(places, ending, all), () -> RustData.find(places, ending, all).getBytes(StandardCharsets.UTF_8));
    }

    static <T> T pick(SplittableRandom r, List<T> all) { return all.get(r.nextInt(all.size())); }

    static final List<String> NAMES = List.of("tai-utc.dat", "finals2000A.all", "Finals.all", "finals.ALL", "\u00e9op", "\uff5e.all", "\ud83d\udef0.all", "a b", "x", "X", "eopc04.05", "zimm0320.19d", ".all", "all");

    static final byte[] HATANAKA;
    static { try { HATANAKA = Files.readAllBytes(Path.of(System.getProperty("orekit.repo"), "src/test/resources/rinex/clckReset_U_20190320000_10M_10M_MO.crx")); } catch (IOException e) { throw new UncheckedIOException(e); } }

    static byte[] content(SplittableRandom r) {
        byte[] out = new byte[r.nextInt(4) == 0 ? r.nextInt(200_000) : r.nextInt(300)];
        int kinds = r.nextInt(1, r.nextBoolean() ? 256 : 6), run = r.nextInt(1, 40);
        for (int i = 0; i < out.length; i++) out[i] = i > run && r.nextInt(run) > 0 ? out[i - r.nextInt(1, run + 1)] : (byte) r.nextInt(kinds);
        return out;
    }

    /** Now and then twice; not a {@code .Z} file, which would be damaged then. */
    static byte[] zipped(SplittableRandom r, byte[] content) throws IOException {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        for (int n = r.nextInt(6) == 0 && !(content.length > 1 && content[0] == 0x1F && content[1] == (byte) 0x9D) ? 2 : 1; n > 0; n--) try (OutputStream one = new GZIPOutputStream(out) {{ def.setLevel(r.nextInt(10)); def.setStrategy(r.nextInt(3)); }}) { one.write(content); }
        if (r.nextInt(8) == 0) out.write(content(r));
        return out.toByteArray();
    }

    static byte[] archive(SplittableRandom r, int depth) throws IOException {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        Set<String> names = new HashSet<>();
        try (ZipOutputStream zip = new ZipOutputStream(out)) {
            zip.setLevel(r.nextInt(10));
            for (int n = r.nextInt(5); n >= 0; n--) {
                Map.Entry<String, byte[]> file = file(r, depth + 1);
                ZipEntry entry = new ZipEntry((r.nextBoolean() ? pick(r, List.of("data/", "finals.all/", "a/b/")) : "") + file.getKey());
                if (!names.add(entry.getName())) continue;
                if (r.nextInt(3) == 0) {
                    CRC32 sum = new CRC32();
                    sum.update(file.getValue());
                    entry.setMethod(ZipEntry.STORED);
                    entry.setSize(file.getValue().length);
                    entry.setCrc(sum.getValue());
                }
                if (r.nextInt(4) == 0) entry.setExtra(new byte[] {1, 2, 3, 0, 7, 7, 7});
                zip.putNextEntry(entry);
                zip.write(file.getValue());
                zip.closeEntry();
            }
            if (r.nextInt(3) == 0) { zip.putNextEntry(new ZipEntry("empty/")); zip.closeEntry(); }
        }
        return out.toByteArray();
    }

    /** A file with its name: plain, compressed, or an archive. */
    static Map.Entry<String, byte[]> file(SplittableRandom r, int depth) throws IOException {
        if (depth < 3 && r.nextInt(4) == 0) return Map.entry(pick(r, List.of("a.zip", "B.zip", "c.jar", ".zip")), depth == 0 && damage > 0 && r.nextInt(100) < 2 * damage ? harmed(r, archive(r, 2)) : archive(r, depth));
        String name = pick(r, NAMES);
        // how much of a damaged file Java hands on depends on its buffers if one is in another, and files of observations are read here: see DamagedFilesParity.observations
        if (damage > 0 && name.endsWith("d")) name = "zimm0320.19o";
        byte[] content = name.endsWith("d") ? HATANAKA : content(r);
        for (int k = r.nextInt(3); k > 0; k--) {
            // Orekit cannot read the gzip file in a .gz.Z
            boolean unix = r.nextInt(3) == 0 && content.length > 0 && (damage > 0 || !name.endsWith(".gz"));
            name += unix ? ".Z" : ".gz";
            content = unix ? TimeFilesParity.compressed(content, r.nextInt(9, 17), r, 0) : zipped(r, content);
        }
        return Map.entry(name, damage > 0 && r.nextInt(100) < damage ? depth == 0 && name.matches("[^.]*([.][^.]*)?|.*all[.](gz|Z)") ? damaged(r, content) : Arrays.copyOf(content, r.nextInt(content.length + 1)) : content);
    }

    /** How many of 100 files get damaged: by other bytes only where one layer has to be uncompressed, as it depends on the sizes of Java's buffers what it hands on from inner ones. */
    static int damage;
    /** Whether also archives are damaged by other bytes only if nothing in them has to be uncompressed once more. */
    static boolean oneLayer;

    /** Whether an archive has compressed files or archives in it. If it is damaged, what Java hands on from them depends on the sizes of its buffers, see {@link #damage}. */
    static boolean layers(byte[] archive) throws IOException {
        try (var zip = new java.util.zip.ZipInputStream(new ByteArrayInputStream(archive))) {
            for (var e = zip.getNextEntry(); e != null; e = zip.getNextEntry()) if (e.getName().matches("(?s).*[.](zip|jar|gz|Z|crx|\\d\\d[dD])")) return true;
        }
        return false;
    }

    static byte[] harmed(SplittableRandom r, byte[] archive) throws IOException {
        for (int m = 0; oneLayer && layers(archive); m++) archive = m < 50 ? archive(r, 3) : new byte[0];
        return damaged(r, archive);
    }

    /** Other bytes, or fewer. Archives get no line ends, which no pattern for names fits. */
    static byte[] damaged(SplittableRandom r, byte[] content) {
        if (content.length == 0 || r.nextInt(6) == 0) return Arrays.copyOf(content, r.nextInt(content.length + 1));
        byte[] copy = content.clone();
        for (int k = r.nextInt(1, 4); k > 0; k--) copy[r.nextBoolean() ? r.nextInt(Math.min(copy.length, 60)) : r.nextInt(copy.length)] = (byte) r.nextInt(14, 256);
        return copy;
    }

    /** Like {@link #orekit(List, String, boolean)}, with a last line if there is an exception after files. */
    static byte[] orekitSoFar(List<Path> places, String ending, boolean all) {
        CrdParity.Lines found = new CrdParity.Lines();
        try { return orekit(places, ending, all, found); } catch (RuntimeException e) {
            if (found.all.isEmpty()) throw e;
            found.add("error");
            return found.all.toString().getBytes(StandardCharsets.UTF_8);
        }
    }

    /** Archives with sizes of 8 bytes by the program {@code zip}, and with sizes of 4 and 8 bytes after each file by Python. */
    static final List<String> OTHERS = List.of(
        "UEsDBC0AAAAIABd+l11N09t9//////////8BABQALQEAEAAQAAAAAAAAAAgAAAAAAAAAS0xKTkRCXABQSwECHgMtAAAACAAXfpddTdPbfQgAAAAQAAAAAQAAAAAAAAABAAAAgBEAAAAALVBLBgYsAAAAAAAAAB4DLQAAAAAAAAAAAAEAAAAAAAAAAQAAAAAAAAAvAAAAAAAAADsAAAAAAAAAUEsGBwAAAABqAAAAAAAAAAEAAABQSwUGAAAAAAEAAQAvAAAAOwAAAAAA",
        "UEsDBBQACAAIAAAAIQAAAAAAAAAAAAAAAAAFAAAAYS50eHRLTEpOREJcAFBLBwhN09t9CAAAABAAAABQSwMEFAAIAAgAAAAhAAAAAAAAAAAAAAAAAAUAAABiLnR4dEtMSk5EQlwAUEsHCE3T230IAAAAEAAAAFBLAQIUAxQACAAIAAAAIQBN09t9CAAAABAAAAAFAAAAAAAAAAAAAACAAQAAAABhLnR4dFBLAQIUAxQACAAIAAAAIQBN09t9CAAAABAAAAAFAAAAAAAAAAAAAACAATsAAABiLnR4dFBLBQYAAAAAAgACAGYAAAB2AAAAAAA=",
        "UEsDBC0ACAAIAAAAIQAAAAAA//////////8FABQAYS50eHQBABAAAAAAAAAAAAAAAAAAAAAAAEtMSk5EQlwAUEsHCE3T230IAAAAAAAAABAAAAAAAAAAUEsDBC0ACAAIAAAAIQAAAAAA//////////8FABQAYi50eHQBABAAAAAAAAAAAAAAAAAAAAAAAEtMSk5EQlwAUEsHCE3T230IAAAAAAAAABAAAAAAAAAAUEsBAi0DLQAIAAgAAAAhAE3T230IAAAAEAAAAAUAAAAAAAAAAAAAAIABAAAAAGEudHh0UEsBAi0DLQAIAAgAAAAhAE3T230IAAAAEAAAAAUAAAAAAAAAAAAAAIABVwAAAGIudHh0UEsFBgAAAAACAAIAZgAAAK4AAAAAAA==");

    static TimeFilesParity.Outcome other(int i) {
        Path file = TREES.resolve("other" + i + ".zip");
        try { Files.write(file, Base64.getDecoder().decode(OTHERS.get(i))); } catch (IOException e) { throw new UncheckedIOException(e); }
        return compare("archive " + i, List.of(file), "", true, List.of());
    }

    static void fill(SplittableRandom r, Path folder, int depth) throws IOException {
        Files.createDirectories(folder);
        for (int n = r.nextInt(6); n > 0; n--) {
            Map.Entry<String, byte[]> file = file(r, 0);
            Path at = folder.resolve(file.getKey());
            if (!Files.isDirectory(at)) Files.write(at, file.getValue());
        }
        if (depth < 3) for (int n = r.nextInt(3); n > 0; n--) { Path at = folder.resolve(pick(r, NAMES)); if (!Files.exists(at)) fill(r, at, depth + 1); }
    }

    /** Each run has a folder of its own, since tools/parity.sh runs several at once. */
    static final Path TREES = Path.of("target/data-parity", Long.toString(ProcessHandle.current().pid())).toAbsolutePath();

    static boolean kept;

    static void clear(Path at) {
        if (kept) return;
        try (Stream<Path> all = Files.walk(at)) { for (Path p : all.sorted(Comparator.reverseOrder()).toList()) Files.delete(p); } catch (IOException e) { throw new UncheckedIOException(e); }
    }

    static Stream<TimeFilesParity.Outcome> tree(int i) {
        SplittableRandom r = Seeds.random(i);
        Path root = TREES.resolve("tree" + i);
        try {
            fill(r, root.resolve("one"), 0);
            fill(r, root.resolve("two"), 1);
            Files.write(root.resolve("three.zip"), archive(r, 0));
            List<Path> places = new ArrayList<>(List.of(root.resolve("one"), root.resolve("two"), root.resolve("three.zip")));
            Collections.shuffle(places, Seeds.order(i));
            return Stream.of("", ".all", "finals2000A.all", "x", "nothing").flatMap(end -> Stream.of(true, false).map(all -> compare("tree " + i, places, end, all, List.of()))).toList().stream();
        } catch (IOException e) { throw new UncheckedIOException(e); } finally { clear(root); }
    }

    static TimeFilesParity.Outcome damaged(int i) {
        SplittableRandom r = Seeds.random(i);
        Path file = TREES.resolve("damaged" + i + (i % 2 == 0 ? ".all.gz" : ".zip"));
        try {
            byte[] copy = i % 2 == 0 ? zipped(r, content(r)) : archive(r, 0);
            // no line ends, which no pattern for names fits
            for (int k = r.nextInt(1, 4); k > 0; k--) copy[r.nextBoolean() ? r.nextInt(Math.min(copy.length, 60)) : r.nextInt(copy.length)] = (byte) r.nextInt(14, 256);
            Files.write(file, r.nextInt(6) == 0 ? Arrays.copyOf(copy, r.nextInt(copy.length)) : copy);
            return compare("damaged " + i, List.of(file), "", true, DAMAGED);
        } catch (IOException e) { throw new UncheckedIOException(e); } finally { try { Files.deleteIfExists(file); } catch (IOException e) { throw new UncheckedIOException(e); } }
    }

    /** A line for each day. */
    static byte[] bytes(long[] values) {
        StringBuilder out = new StringBuilder();
        for (int i = 0; i < values.length; i++) out.append(i % RustEarthFrames.ENTRY == 0 ? '\n' : '|').append(i % RustEarthFrames.ENTRY < 3 ? "" + values[i] : Long.toHexString(values[i]));
        return out.toString().getBytes(StandardCharsets.UTF_8);
    }

    static List<EOPEntry> days(List<Path> places, IERSConventions c) {
        LazyLoadedDataContext context = new LazyLoadedDataContext();
        for (Path p : places) context.getDataProvidersManager().addProvider(new DirectoryCrawler(p.toFile()));
        return context.getFrames().getEOPHistory(c, true).getEntries();
    }

    static byte[] orekit(List<Path> places, IERSConventions c) { return bytes(EopFilesParity.flat(days(places, c))); }

    static byte[] rust(List<Path> places, IERSConventions c) throws IOException { try (RustContext context = RustEarthFrames.data(places, c, false)) { return bytes(RustEarthFrames.entries(context)); } }

    /** For the dates in errors. */
    private static RustContext clock;

    /** Orekit leaves out files that it cannot read. Rust refuses them by name, and must read what Orekit does once they are deleted. */
    static TimeFilesParity.Outcome orientation(String name, List<Path> places, IERSConventions c) {
        RustErrors.CLOCK.set(clock);
        TimeFilesParity.Outcome o = TimeFilesParity.compare(name + " " + c, List.of(""), () -> orekit(places, c), () -> rust(places, c));
        byte[] want = null;
        RuntimeException found = null;
        try { want = orekit(places, c); } catch (RuntimeException e) { found = e; }
        RuntimeException thrown = found;
        // both may fail, but Rust for a file that Orekit leaves out
        if (!o.kind().contains("Rust only") && !(o.kind().equals("different") && thrown != null)) return o;
        try {
            List<String> left = new ArrayList<>();
            while (true) try {
                if (left.stream().anyMatch(why -> EopFilesParity.MISREAD.stream().anyMatch(why::contains))) return new TimeFilesParity.Outcome("refused by Rust only (Orekit misreads units)", 0, null);
                if (Arrays.equals(want, rust(places, c))) return new TimeFilesParity.Outcome("refused by Rust only (Orekit leaves out a file)", 0, null);
                if (thrown != null) return new TimeFilesParity.Outcome("different", 0, name + " " + c + ": only Rust reads it without " + left + ", Orekit: " + thrown);
                // it also leaves out the files of the same folder that it would have read after that one
                return Arrays.equals(orekit(places, c), rust(places, c)) ? new TimeFilesParity.Outcome("refused by Rust only (Orekit leaves out a file and those after it)", 0, null) : new TimeFilesParity.Outcome("different", 0, name + " " + c + ": without " + left + "\n  Orekit " + TimeFilesParity.excerpt(want, rust(places, c)) + "\n  Rust " + TimeFilesParity.excerpt(rust(places, c), want));
            } catch (IOException e) {
                // Orekit reads compressed text until it gets to the damage, and may find something wrong before
                if (thrown != null && left.stream().anyMatch(other -> other.endsWith(": this file is damaged") && Pattern.compile(Pattern.quote(TREES.toString()) + "/[^\\s:,]*").matcher(other).results().anyMatch(m -> thrown.getMessage().contains(m.group()))))
                    return new TimeFilesParity.Outcome("refused by both, for damage by Rust", 0, null);
                if (thrown != null && !left.isEmpty() && RustErrors.difference(thrown, null, false) == null) return new TimeFilesParity.Outcome("refused by both, by Rust also before (Orekit leaves out a file)", 0, null);
                // Orekit gives a history without any days then
                if (want != null && want.length == 0 && e.getMessage().endsWith(": there is no file with Earth orientation")) return new TimeFilesParity.Outcome("refused by Rust only (no days in Orekit)", 0, null);
                String why = TimeFilesParity.damage(e.getMessage());
                Path file = Pattern.compile(Pattern.quote(TREES.toString()) + "/[^\\s:,]*").matcher(why).results().map(m -> Path.of(m.group())).findFirst().orElse(Path.of(""));
                // a file within others is named without its place
                java.util.regex.Matcher bare = Pattern.compile("file ([^/\\s]+) is (?:corrupted|not a supported)").matcher(why);
                if (bare.find()) for (Path place : places) try (Stream<Path> all = Files.walk(place)) {
                    file = all.filter(f -> Files.isRegularFile(f) && f.getFileName().toString().startsWith(bare.group(1))).findFirst().orElse(file);
                }
                // Orekit's message does not say which file wants a realization of the ITRF that there is not
                java.util.regex.Matcher frame = Pattern.compile("ITRF frame (ITRF-\\d+) not found").matcher(why);
                if (frame.find()) for (Path place : places) try (Stream<Path> all = Files.walk(place)) {
                    file = all.filter(f -> f.getFileName().toString().startsWith("itrf-versions") || ORIENTATION.matcher(f.getFileName().toString()).matches()).filter(f -> names(f, frame.group(1))).findFirst().orElse(file);
                }
                if (!file.startsWith(TREES) || !Files.isRegularFile(file)) return new TimeFilesParity.Outcome("different", 0, name + " " + c + ": only Orekit reads it (" + (want == null ? thrown : want.length + " bytes") + "), Rust: " + e.getMessage() + ", without " + left);
                left.add(why);
                // Orekit skips lines with leap seconds that it cannot read, but not the file, unless the two dates of a line differ
                java.util.regex.Matcher line = Pattern.compile(" line (\\d+): cannot read (?! \\d{4} [A-Z]{3} +\\d+ =JD [ \\d.]{9} )").matcher(why);
                if (LEAPS.matcher(file.getFileName().toString()).matches() && line.find()) {
                    int layers = file.getFileName().toString().split("\\.gz", -1).length - 1;
                    byte[] content = Files.readAllBytes(file);
                    for (int k = 0; k < layers; k++) content = new java.util.zip.GZIPInputStream(new ByteArrayInputStream(content)).readAllBytes();
                    List<String> lines = new ArrayList<>(new String(content, StandardCharsets.ISO_8859_1).lines().toList());
                    lines.remove(Integer.parseInt(line.group(1)) - 1);
                    content = String.join("\n", lines).getBytes(StandardCharsets.ISO_8859_1);
                    for (int k = 0; k < layers; k++) content = zipped(Seeds.random(k), content);
                    Files.write(file, content);
                    continue;
                }
                Files.delete(file);
                // without the realizations of the ITRF, Orekit leaves out all files but those of EOP C04 with columns, which name it themselves
                if (file.getFileName().toString().startsWith("itrf-versions")) for (Path place : places) try (Stream<Path> all = Files.walk(place)) {
                    for (Path other : all.filter(f -> ORIENTATION.matcher(f.getFileName().toString()).matches() && !f.getFileName().toString().matches("eopc04.*\\.\\d\\d(\\.(gz|Z))*")).toList()) { left.add(place.relativize(other).toString()); Files.delete(other); }
                }
            }
        } catch (IOException e) { throw new UncheckedIOException(e); }
    }

    /** Whether a file, which may be compressed, has the name of a realization of the ITRF, whose year may have two digits. */
    private static boolean names(Path file, String frame) {
        try {
            byte[] content = Files.readAllBytes(file);
            for (int k = file.getFileName().toString().split("\\.gz", -1).length - 1; k > 0; k--) content = new java.util.zip.GZIPInputStream(new ByteArrayInputStream(content)).readAllBytes();
            String text = new String(content, StandardCharsets.ISO_8859_1), year = frame.substring(5);
            return Pattern.compile("ITRF[- ]?(" + year + "|" + year.substring(Math.max(0, year.length() - 2)) + ")(?!\\d)").matcher(text).find();
        } catch (IOException e) { return false; }
    }

    static final Pattern LEAPS = Pattern.compile("(tai-utc.*\\.dat|UTC-TAI.*\\.history|LeapSecond.*\\.dat)(\\.gz)?"), ORIENTATION = Pattern.compile("(finals|eopc04|bulletin[ab]).*");

    /** A file whose first line of values has a day that does not fit its date. */
    static TimeFilesParity.Outcome wrongDay(Path data, Path tests) {
        Path root = TREES.resolve("wrong-day");
        try {
            Files.createDirectories(root);
            for (String name : List.of("tai-utc.dat", "itrf-versions.conf", "Earth-Orientation-Parameters/IAU-2000/finals2000A.all")) Files.copy(data.resolve(name), root.resolve(Path.of(name).getFileName()));
            Files.writeString(root.resolve("eopc04_08_IAU2000.00"), Files.readString(tests.resolve("linear-EOP/eopc04_08_IAU2000.00")).replaceFirst("51584", "21584"));
            return orientation("a first line with the wrong day", List.of(root), IERSConventions.IERS_2010);
        } catch (IOException e) { throw new UncheckedIOException(e); } finally { clear(root); }
    }

    static TimeFilesParity.Outcome orientation(int i, Path data, List<Path> tests) {
        SplittableRandom r = Seeds.random(i);
        Path root = TREES.resolve("orientation" + i);
        IERSConventions c = pick(r, List.of(IERSConventions.values()));
        try { return orientation("orientation " + i, orientation(r, root, c, data, tests, 0), c); } catch (IOException e) { throw new UncheckedIOException(e); } finally { clear(root); }
    }

    /**
     * Files for leap seconds and Earth orientation in two folders: some days of a file with all of them, and some of the files of Orekit's tests, a few with other digits, and so many
     * that are damaged.
     */
    static List<Path> orientation(SplittableRandom r, Path root, IERSConventions c, Path data, List<Path> tests, int damaged) throws IOException {
        List<Path> places = List.of(root.resolve("one"), root.resolve("two")), chosen = new ArrayList<>();
        for (Path p : places) Files.createDirectories(p.resolve("sub.dir"));
        for (Pattern kind : r.nextInt(20) == 0 ? List.of(ORIENTATION) : List.of(LEAPS, ORIENTATION)) {
            List<Path> files = tests.stream().filter(f -> kind.matcher(f.getFileName().toString()).matches()).toList();
            for (int k = r.nextInt(1, kind == LEAPS ? 3 : damaged > 0 ? 4 : 8); k > 0; k--) chosen.add(kind == LEAPS && r.nextInt(3) > 0 ? data.resolve("tai-utc.dat") : pick(r, files));
        }
        if (r.nextInt(4) > 0) chosen.add(data.resolve("itrf-versions.conf"));
        if (damaged > 0 && r.nextInt(5) == 0) chosen.add(data.resolve("itrf-versions.conf"));
        // the same number of files again and again if they are all good
        Set<Integer> bad = new HashSet<>();
        for (int k = 0; k < damaged; k++) bad.add(r.nextInt(chosen.size()));
        for (int k = 0; k < chosen.size(); k++) {
            Path file = chosen.get(k);
            byte[] content = Files.readAllBytes(file);
            if (bad.contains(k) && !file.toString().endsWith("gz") && !file.toString().endsWith("Z")) content = DamagedFilesParity.damaged(new String(content, StandardCharsets.ISO_8859_1)).getBytes(StandardCharsets.ISO_8859_1);
            String name = file.getFileName().toString();
            // the usual name for most files with leap seconds
            if (r.nextInt(8) > 0) name = name.replaceFirst("^(tai-utc|LeapSecond).*\\.dat", "$1.dat");
            if (r.nextInt(20) == 0) content = EopFilesParity.changed(r, content);
            if (r.nextInt(3) == 0) { 
                    name += ".gz";
                    if (!bad.contains(k) || r.nextInt(3) > 0) content = zipped(r, content);
                    else {
                        // how much Java hands on of a damaged file in a compressed one depends on its buffers
                        ByteArrayOutputStream out = new ByteArrayOutputStream();
                        try (OutputStream one = new GZIPOutputStream(out)) { one.write(content); }
                        content = damaged(r, out.toByteArray());
                    }
                }
            Files.write((r.nextInt(5) == 0 ? places.get(1) : places.get(0)).resolve(r.nextBoolean() ? "sub.dir" : ".").resolve(name), content);
        }
        if (r.nextInt(6) > 0) {
            List<String> days = Files.readAllLines(c == IERSConventions.IERS_1996 ? data.resolve("Earth-Orientation-Parameters/IAU-1980/finals.all") : data.resolve("Earth-Orientation-Parameters/IAU-2000/finals2000A.all"));
            if (damaged > 0) days = days.subList(17000, 19500);
            int from = r.nextInt(r.nextInt(4) == 0 ? days.size() : 2000), to = r.nextInt(3) > 0 ? days.size() : r.nextInt(from, days.size()), gap = r.nextInt(from, to + 1);
            days = r.nextInt(3) > 0 ? days.subList(from, to) : Stream.concat(days.subList(from, gap).stream(), days.subList(Math.min(to, gap + r.nextInt(3, 6)), to).stream()).toList();
            Files.write(places.get(0).resolve(c == IERSConventions.IERS_1996 ? "finals.all" : "finals2000A.all"),
                    damaged > 0 && r.nextInt(4) == 0 ? List.of(DamagedFilesParity.damaged(String.join("\n", days))) : days);
        }
        return places;
    }

    /** {@code DataParity 1000 359} runs only case 359 of the Earth orientation and leaves its files in {@code target/data-parity}. */
    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        Path resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources").toAbsolutePath();
        Path data = Setup.orekitData();
        clock = RustEarthFrames.context(data, IERSConventions.IERS_2010, false);
        List<Path> folders, tests;
        try (Stream<Path> all = Files.list(resources)) { folders = all.filter(Files::isDirectory).sorted().toList(); }
        TimeFilesParity.report("folders of the tests", folders.stream().flatMap(f -> Stream.of("", ".history", ".all", ".dat").map(end -> compare(f.getFileName().toString(), List.of(f), end, true, List.of("badclkrst_U")))));
        try (Stream<Path> all = Files.walk(resources)) { tests = all.filter(Files::isRegularFile).sorted().toList(); }
        Files.createDirectories(TREES);
        if (args.length > 1) {
            kept = true;
            TimeFilesParity.report("Earth orientation", Stream.of(orientation(Integer.parseInt(args[1]), data, tests)));
            return;
        }
        TimeFilesParity.report("random trees", IntStream.range(0, n).parallel().boxed().flatMap(DataParity::tree));
        TimeFilesParity.report("archives of other programs", IntStream.range(0, OTHERS.size()).mapToObj(DataParity::other));
        TimeFilesParity.report("damaged files", IntStream.range(0, 10 * n).parallel().mapToObj(DataParity::damaged));
        TimeFilesParity.report("Earth orientation", Stream.concat(IntStream.range(0, n).parallel().mapToObj(i -> orientation(i, data, tests)), Stream.of(wrongDay(data, resources))));
        TimeFilesParity.report("Earth orientation, orekit-data", Stream.of(IERSConventions.values()).map(c -> orientation("orekit-data", List.of(data), c)));
        clear(TREES);
        System.out.println(TimeFilesParity.failures == 0 ? "ALL BIT-IDENTICAL" : TimeFilesParity.failures + " PARTS DIFFER");
        System.exit(TimeFilesParity.failures == 0 ? 0 : 1);
    }
}
