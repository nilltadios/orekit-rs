package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.atomic.*;
import java.util.regex.Pattern;
import java.util.stream.*;
import org.orekit.data.*;
import org.orekit.errors.*;
import org.orekit.files.rinex.HatanakaCompressFilter;

/**
 * Compares where data come from with Orekit: folders, archives, lists of files and filters of the user, by which files are found and in which order, when a search ends, which names count as read, and
 * whether there is an error; also with damaged files, and with files that the one who asks refuses. Then the lists of places in one text, and files that end after some lines.
 */
public final class DataPlacesParity {
    /** A filter that takes one ending from the names of files, or puts another one there, and changes all bytes. */
    record Renaming(String from, String to, int key) implements DataFilter {
        @Override public DataSource filter(DataSource original) {
            if (!original.getName().endsWith(from)) return original;
            return new DataSource(original.getName().substring(0, original.getName().length() - from.length()) + to, () -> {
                // closed only by its reader: closing the stream of an archive goes to its next file, which may be damaged
                InputStream in = original.getOpener().openStreamOnce();
                byte[] content = in.readAllBytes();
                if (key == 0 && content.length % 5 == 4) throw new IOException("not taken");
                for (int i = 0; i < content.length; i++) content[i] ^= (byte) key;
                return new ByteArrayInputStream(content) { @Override public void close() throws IOException { in.close(); } };
            });
        }
    }

    /** Files with names of their own, which are not those on the disk. */
    static final class Contents extends AbstractListCrawler<Map.Entry<String, Path>> {
        @SafeVarargs Contents(Map.Entry<String, Path>... files) { super(files); }
        @Override protected String getCompleteName(Map.Entry<String, Path> file) { return file.getKey(); }
        @Override protected String getBaseName(Map.Entry<String, Path> file) { return file.getKey().substring(file.getKey().lastIndexOf('/') + 1); }
        @Override protected ZipJarCrawler getZipJarCrawler(Map.Entry<String, Path> file) { throw new IllegalStateException(); }
        @Override protected InputStream getStream(Map.Entry<String, Path> file) throws IOException { return Files.newInputStream(file.getValue()); }
    }

    static final Map<String, LongAdder> SEEN = new TreeMap<>();
    static void saw(String what) { synchronized (SEEN) { SEEN.computeIfAbsent(what, k -> new LongAdder()).increment(); } }

    static String line(Object... words) { return Stream.of(words).map(String::valueOf).collect(Collectors.joining("\0")); }

    /** The answers without the reasons of errors. */
    static byte[] plain(String answers) { return answers.replaceAll("(?m)^error\\|.*$", "error").getBytes(StandardCharsets.UTF_8); }

    static void find(DataProvidersManager manager, CrdParity.Lines l, String ending, int most, int fail) {
        int[] n = {0};
        manager.feed("(?s).*" + Pattern.quote(ending), new DataLoader() {
            @Override public boolean stillAcceptsData() { return n[0] < most; }
            @Override public void loadData(InputStream input, String path) throws IOException {
                byte[] content = input.readAllBytes();
                if (fail > 0 && content.length % fail == 0) { saw("a file refused"); throw new OrekitException(OrekitMessages.INTERNAL_ERROR, path); }
                long hash = 0xCBF29CE484222325L;
                for (byte b : content) hash = (hash ^ b & 0xFF) * 0x100000001B3L;
                String name = manager.getFiltersManager().applyRelevantFilters(new DataSource(path.substring(path.lastIndexOf('/') + 1), () -> input)).getName();
                l.add("file", name, path, content.length, hash);
                n[0]++;
                saw("a file");
            }
        });
    }

    /** Asks for files and writes them, and an error if there is one. */
    static void find(DataProvidersManager manager, CrdParity.Lines l, List<String> script, int set, String ending, int most, int fail) {
        script.add(line("find", set, ending, most, fail));
        l.add("-");
        int before = l.all.length();
        try { find(manager, l, ending, most, fail); saw(l.all.length() == before ? "a search that finds nothing" : "a search"); } catch (OrekitException e) { l.add("error"); saw(l.all.length() == before + 6 ? "an error without files" : "an error after files"); }
    }

    static TimeFilesParity.Outcome places(int i, boolean damaged) {
        SplittableRandom r = Seeds.random(125_000_000L + i);
        Path root = DataParity.TREES.resolve("places" + i);
        List<String> script = new ArrayList<>();
        CrdParity.Lines l = new CrdParity.Lines();
        DataProvidersManager manager = new DataProvidersManager();
        FiltersManager filters = manager.getFiltersManager();
        try {
            if (r.nextInt(3) == 0) {
                // before the usual filters or after them, or without them
                int usual = r.nextInt(4);
                filters.clearFilters();
                script.add("no filters");
                for (int k = 0, n = r.nextInt(1, 4); k <= n; k++) {
                    if (k == usual) { filters.addFilter(new GzipFilter()); filters.addFilter(new UnixCompressFilter()); filters.addFilter(new HatanakaCompressFilter()); script.add("usual filters"); }
                    else {
                        Renaming f = DataParity.pick(r, List.of(new Renaming(".all", ".dat", 0), new Renaming(".dat", ".gz", 0), new Renaming(".gz", "", 0), new Renaming("x", "", 85), new Renaming(".all", ".ALL", 3), new Renaming("eop", ".all", 1)));
                        filters.addFilter(f);
                        script.add(line("filter", f.from, f.to, f.key));
                        saw("a filter");
                    }
                }
                for (int k = 0; k < script.size(); k++) l.add("-");
            }
            for (int k = 0, n = r.nextInt(4); k <= n; k++) {
                Path at = root.resolve("place" + k);
                switch (r.nextInt(4)) {
                    case 0 -> { DataParity.fill(r, at, r.nextInt(3)); manager.addProvider(new DirectoryCrawler(at.toFile())); script.add(line("path", at)); l.add("-"); saw("a folder"); }
                    case 1 -> {
                        at = Path.of(at + (r.nextBoolean() ? ".zip" : ".jar"));
                        Files.createDirectories(root);
                        byte[] archive = DataParity.archive(r, 0);
                        if (damaged && r.nextInt(2) == 0) { archive = DataParity.harmed(r, archive); saw("a damaged archive"); }
                        Files.write(at, archive);
                        manager.addProvider(new ZipJarCrawler(at.toFile()));
                        script.add(line("path", at));
                        l.add("-");
                        saw("an archive");
                    }
                    case 2 -> {
                        Files.createDirectories(at);
                        List<File> files = new ArrayList<>();
                        script.add("list");
                        l.add("-");
                        for (int m = r.nextInt(5); m >= 0; m--) {
                            Map.Entry<String, byte[]> file = DataParity.file(r, 0);
                            Path f = at.resolve(file.getKey());
                            if (r.nextInt(12) == 0) saw("a file that is missing"); else Files.write(f, file.getValue());
                            files.add(f.toFile());
                            script.add(line("file", f));
                            l.add("-");
                            if (f.toString().endsWith(".zip") || f.toString().endsWith(".jar")) saw("an archive in a list");
                        }
                        manager.addProvider(new FilesListCrawler(files.toArray(File[]::new)));
                        saw("a list");
                    }
                    default -> {
                        Files.createDirectories(at);
                        Contents contents = new Contents();
                        script.add("list");
                        l.add("-");
                        for (int m = r.nextInt(4); m >= 0; m--) {
                            Map.Entry<String, byte[]> file;
                            do file = DataParity.file(r, 1); while (file.getKey().endsWith("zip") || file.getKey().endsWith("jar"));
                            Path f = at.resolve("" + m);
                            Files.write(f, file.getValue());
                            String name = DataParity.pick(r, List.of("", "memory/", "a.zip/")) + file.getKey();
                            contents.addInput(Map.entry(name, f));
                            script.add(line("bytes", f, name));
                            l.add("-");
                        }
                        manager.addProvider(contents);
                        saw("a list of contents");
                    }
                }
            }
            script.add("set");
            l.add("-");
            for (int k = r.nextInt(1, 6); k > 0; k--) {
                find(manager, l, script, 0, DataParity.pick(r, List.of("", ".all", ".dat", "finals2000A.all", "x", "nothing", "all")), r.nextInt(8) == 0 ? 0 : r.nextBoolean() ? 1 << 20 : r.nextInt(1, 5), r.nextInt(3) == 0 ? r.nextInt(1, 4) : 0);
                if (r.nextInt(3) == 0) {
                    // Orekit has them in no order: the names that both have must be the same
                    script.add(line("loaded", 0));
                    l.add("-");
                    l.add("loaded", manager.getLoadedDataNames().toArray());
                }
                if (r.nextInt(8) == 0) { manager.clearLoadedDataNames(); script.add(line("forget", 0)); l.add("-"); }
            }
            return DataSetParity.compare(i, script, l);
        } catch (IOException e) { throw new UncheckedIOException(e); }
        // a damaged file, or a filter of the user, can leave a content for which the next filter of Orekit does not say that it is wrong but breaks off
        catch (NumberFormatException | IndexOutOfBoundsException | NullPointerException | NegativeArraySizeException e) { return broken(script, e); }
        // by three bytes of a .Z file Orekit makes a table of up to 4 GB; with more memory for Java there are fewer of these
        catch (OutOfMemoryError e) { return broken(script, e); }
        finally { if (Files.exists(root)) DataParity.clear(root); }
    }

    /** Rust must come to an end where Orekit breaks off. */
    static TimeFilesParity.Outcome broken(List<String> script, Throwable e) {
        RustDataSet.session(script);
        return new TimeFilesParity.Outcome("Orekit breaks off with " + e.getClass().getSimpleName(), 0, null);
    }

    /** Lists of places in one text, as in the property {@code orekit.data.path}, one after the other since there is only one such property. */
    static TimeFilesParity.Outcome paths(int i, Path root) {
        SplittableRandom r = Seeds.random(126_000_000L + i);
        String text = IntStream.range(0, r.nextInt(5)).mapToObj(k -> DataParity.pick(r, List.of(root + "/one", root + "/two/", root + "/a.zip", root + "/one", root + "/a.zip", "", root + "/no", root + "/no.zip", root + "/one/x.all", root + "/folder.zip"))).collect(Collectors.joining(":"));
        CrdParity.Lines l = new CrdParity.Lines();
        List<String> script = new ArrayList<>(List.of(line("paths", text), "set"));
        DataProvidersManager manager = new DataProvidersManager();
        System.setProperty(DataProvidersManager.OREKIT_DATA_PATH, text);
        l.add("-");
        boolean good = true;
        try { manager.addDefaultProviders(); saw("a list of paths"); } catch (OrekitException e) { l.add("error"); good = false; saw("a list of paths with an error"); }
        l.add("-");
        System.clearProperty(DataProvidersManager.OREKIT_DATA_PATH);
        try { if (good && !manager.getProviders().isEmpty()) find(manager, l, script, 0, DataParity.pick(r, List.of("", ".all")), 1 << 20, 0); }
        catch (NumberFormatException | IndexOutOfBoundsException | NullPointerException | NegativeArraySizeException e) { return broken(script, e); }
        // by three bytes of a .Z file Orekit makes a table of up to 4 GB; with more memory for Java there are fewer of these
        catch (OutOfMemoryError e) { return broken(script, e); }
        return TimeFilesParity.compare("paths " + text, List.of(), () -> plain(l.all.toString()), () -> plain(RustDataSet.session(script)));
    }

    static TimeFilesParity.Outcome truncated(int i) {
        SplittableRandom r = Seeds.random(127_000_000L + i);
        String text = r.ints(r.nextInt(60), 0, 12).mapToObj(c -> List.of("\n", "\n", "\r\n", "\r", "a", "bc", " ", "\u00e9", "\ud83d\udef0", "\t", "x".repeat(r.nextInt(1, 40)), "\u2028").get(c)).collect(Collectors.joining());
        int lines = r.nextInt(-2, 20);
        return TimeFilesParity.compare("truncated " + i, List.of(), () -> {
            DataSource source = new TruncatingFilter(lines).filter(new DataSource("a name", () -> new StringReader(text)));
            StringBuilder all = new StringBuilder(source.getName()).append('\0');
            try (Reader reader = source.getOpener().openReaderOnce()) {
                char[] some = new char[r.nextInt(1, 30)];
                for (int n; (n = reader.read(some, 0, some.length)) >= 0; ) all.append(some, 0, n);
            }
            return all.toString().getBytes(StandardCharsets.UTF_8);
        }, () -> RustDataSet.truncated("a name", text, lines).getBytes(StandardCharsets.UTF_8));
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 5000;
        DataParity.oneLayer = true;
        Files.createDirectories(DataParity.TREES);
        if (args.length > 1) {
            DataParity.kept = true;
            boolean damaged = Integer.parseInt(args[1]) >= n;
            DataParity.damage = damaged ? 12 : 0;
            TimeFilesParity.report("one case", Stream.of(places(Integer.parseInt(args[1]), damaged)));
            return;
        }
        TimeFilesParity.report("places", IntStream.range(0, n).parallel().mapToObj(i -> places(i, false)));
        DataParity.damage = 12;
        TimeFilesParity.report("places with damaged files", IntStream.range(n, 3 * n).parallel().mapToObj(i -> places(i, true)));
        DataParity.damage = 0;
        Path root = DataParity.TREES.resolve("paths");
        SplittableRandom r = Seeds.random(5);
        for (String folder : List.of("one", "two", "folder.zip")) DataParity.fill(r, root.resolve(folder), 1);
        Files.write(root.resolve("a.zip"), DataParity.archive(r, 0));
        Files.writeString(root.resolve("one/x.all"), "x");
        TimeFilesParity.report("lists of paths", IntStream.range(0, n / 5).mapToObj(i -> paths(i, root)));
        TimeFilesParity.report("truncated texts", IntStream.range(0, n).mapToObj(DataPlacesParity::truncated));
        DataParity.clear(DataParity.TREES);
        System.out.println("  " + SEEN);
        System.out.println(TimeFilesParity.failures == 0 ? "ALL IDENTICAL" : "VALUES DIFFER");
        System.exit(TimeFilesParity.failures == 0 ? 0 : 1);
    }
}
