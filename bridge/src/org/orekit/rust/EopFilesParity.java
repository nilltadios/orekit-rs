package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.Supplier;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import org.orekit.data.*;
import org.orekit.frames.*;
import org.orekit.rust.RustEarthFrames.EopFormat;
import org.orekit.time.*;
import org.orekit.utils.IERSConventions;

/**
 * Compares Earth orientation from Bulletins A and B, XML and CSV files with Orekit's loaders, bit for bit: every value of every day, from the files of Orekit's tests, alone and
 * several together, and from copies with other digits or with damage.
 */
public final class EopFilesParity {
    /** Units in the files of the tests that Orekit misreads. */
    static final List<String> MISREAD = List.of("thousandths of a second", "which Orekit misreads");
    /** Reasons why only Rust refuses files: Orekit loses or invents data there without a message, or the file has a document type, which the port never reads. */
    static final List<String> STRICTER = List.of("thousandths of a second", "before the date of publication", "there are no final values", "there is no column", "which Orekit misreads", "no line between two tables", "final values are missing", "has no length", "but no other values", "fewer than four days",
        "consistent dates", "has the date", "cannot read", "wrong value of", "unexpected end", "are not separated", "document types are not supported", "comes before its date", "outside of a time series", "a date that is not one", "not ASCII");
    static final String[] LOADERS = {"BulletinAFilesLoader", "BulletinBFilesLoader", "EopXmlLoader", "EopCsvFilesLoader", "RapidDataAndPredictionColumnsLoader", "EopC04FilesLoader"};
    static final TimeScales SCALES = DataContext.getDefault().getTimeScales();

    /** The history by Orekit, or null if it fails. */
    static List<EOPEntry> orekit(byte[] versions, IERSConventions c, EopFormat format, Map<String, byte[]> files) {
        try { return read(versions, c, format, files); } catch (RuntimeException e) { return null; }
    }

    static List<EOPEntry> read(byte[] versions, IERSConventions c, EopFormat format, Map<String, byte[]> files) {
        DataProvidersManager manager = new DataProvidersManager();
        manager.addProvider((supported, visitor, m) -> {
            Map<String, byte[]> all = new LinkedHashMap<>(files);
            all.put("itrf-versions.conf", versions);
            boolean loaded = false;
            for (var file : all.entrySet()) if (visitor.stillAcceptsData() && supported.matcher(file.getKey()).matches()) {
                try { visitor.loadData(new ByteArrayInputStream(file.getValue()), file.getKey()); } catch (IOException | java.text.ParseException e) { throw new IllegalStateException(e); }
                loaded = true;
            }
            return loaded;
        });
        EopHistoryLoader loader;
        try {
            var constructor = Class.forName("org.orekit.frames." + LOADERS[format.ordinal()]).getDeclaredConstructors()[0];
            constructor.setAccessible(true);
            List<Object> arguments = new ArrayList<>(List.of("^(?!itrf).*$", manager, (Supplier<TimeScale>) SCALES::getUTC));
            if (format == EopFormat.FINALS) arguments.addFirst(c != IERSConventions.IERS_1996);
            loader = (EopHistoryLoader) constructor.newInstance(arguments.toArray());
        } catch (ReflectiveOperationException e) { throw new LinkageError(LOADERS[format.ordinal()], e); }
        List<EOPEntry> history = new ArrayList<>();
        loader.fillHistory(c.getNutationCorrectionConverter(SCALES), history);
        return new EOPHistory(c, 3, history, true, SCALES).getEntries();
    }

    static long[] flat(List<EOPEntry> days) {
        long[] all = new long[RustEarthFrames.ENTRY * days.size()];
        int i = 0;
        for (EOPEntry e : days) {
            all[i++] = e.getDate().getSeconds(); all[i++] = e.getDate().getAttoSeconds(); all[i++] = e.getITRFType().getYear() + ((long) e.getEopDataType().ordinal() << 16);
            for (double v : new double[] {e.getUT1MinusUTC(), e.getLOD(), e.getX(), e.getY(), e.getXRate(), e.getYRate(), e.getDx(), e.getDy(), e.getDdPsi(), e.getDdEps()}) all[i++] = Double.doubleToLongBits(v);
        }
        return all;
    }

    static byte[] bytes(Path file) throws IOException {
        byte[] all = Files.readAllBytes(file);
        return file.toString().endsWith(".gz") ? new GZIPInputStream(new ByteArrayInputStream(all)).readAllBytes() : all;
    }

    /** Other digits here and there. */
    static byte[] changed(SplittableRandom r, byte[] file) {
        byte[] copy = file.clone();
        for (int rate = 1 << r.nextInt(5, 14), i = r.nextInt(rate); i < copy.length; i += r.nextInt(2 * rate)) if (Character.isDigit(copy[i])) copy[i] = (byte) ('0' + r.nextInt(10)); else i++;
        return copy;
    }

    static long failures;

    static void compare(Path data, byte[] versions, IERSConventions c, EopFormat format, Map<String, byte[]> files, String name, boolean damaged, Map<String, Integer> outcomes, long[] counts) throws Exception {
        List<EOPEntry> want = null;
        RuntimeException thrown = null;
        try { want = read(versions, c, format, files); } catch (RuntimeException e) { thrown = e; }
        long[] got = null;
        String why = "";
        try (RustContext ctx = RustEarthFrames.files(data, c, false, format, files)) {
            got = RustEarthFrames.entries(ctx);
            if (want != null && want.size() > 3) {
                var history = new EOPHistory(c, 3, want, true, SCALES);
                List<AbsoluteDate> dates = new ArrayList<>(List.of(history.getStartDate(), history.getEndDate(), history.getStartDate().shiftedBy(-1), history.getEndDate().shiftedBy(1)));
                double span = history.getEndDate().durationFrom(history.getStartDate());
                for (int i = 0; i < 40; i++) dates.add(history.getStartDate().shiftedBy(span * i / 39.5 + i % 3));
                int[] kinds = RustEarthFrames.kinds(ctx, dates), java = dates.stream().mapToInt(d -> history.getEopDataType(d).ordinal()).toArray();
                counts[0] += java.length;
                if (!Arrays.equals(kinds, java) && Arrays.equals(got, flat(want))) { failures++; System.out.println("  " + name + ", kinds of values: Orekit " + Arrays.toString(java) + ", Rust " + Arrays.toString(kinds)); }
            }
            // a NaN is the same whatever its bits
            for (int k = 0; k < got.length; k++) if (k % RustEarthFrames.ENTRY > 2) got[k] = Double.doubleToLongBits(Double.longBitsToDouble(got[k]));
        } catch (IOException e) { why = e.getMessage(); }
        outcomes.merge(want == null ? got == null ? "refused by both" : "refused by Orekit only" : got == null ? "refused by Rust only" : "read by both", 1, Integer::sum);
        String reason = why, error = want == null && got == null ? RustErrors.difference(thrown, null, true) : null;
        if (error != null) { failures++; System.out.println("  " + name + ": " + error); }
        if (want == null && got == null || want != null && got == null && (damaged ? STRICTER : MISREAD).stream().anyMatch(reason::contains)) return;
        long[] java = want == null ? new long[0] : flat(want);
        counts[0] += java.length;
        if (want != null && Arrays.equals(java, got)) return;
        int k = got == null ? 0 : Arrays.mismatch(java, got), n = RustEarthFrames.ENTRY;
        failures++;
        if (counts[1]++ < 3) System.out.printf("  %s, %s: %d and %d days, first difference in value %d of day %d: Orekit %s, Rust %s %s%n", name, c, java.length / n, got == null ? 0 : got.length / n, k % n, k / n,
            k < java.length ? show(java[k], k % n) : "", got != null && k < got.length ? show(got[k], k % n) : "", why);
    }

    static String show(long v, int column) { return column < 3 ? Long.toString(v) : Double.toString(Double.longBitsToDouble(v)); }

    public static void main(String[] args) throws Exception {
        int copies = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        Path data = Setup.orekitData(), resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        byte[] versions = Files.readAllBytes(data.resolve("itrf-versions.conf"));
        SplittableRandom r = Seeds.random(5);
        List<Path> all = new ArrayList<>();
        try (var tree = Files.walk(resources)) { tree.filter(f -> f.getFileName().toString().matches("bulletin[ab].*|finals.*(xml|daily|all)|eopc04.*(xml|csv)|inconsistent-date.xml|malformed.xml")).sorted().forEach(all::add); }
        Map<EopFormat, Map<String, byte[]>> sets = new EnumMap<>(EopFormat.class);
        for (Path file : all) {
            String name = file.getFileName().toString().replace(".gz", "");
            EopFormat format = name.endsWith(".xml") ? EopFormat.XML : name.endsWith(".csv") ? EopFormat.CSV : name.startsWith("finals") ? EopFormat.FINALS : name.startsWith("bulletina") ? EopFormat.BULLETIN_A : EopFormat.BULLETIN_B;
            byte[] text = bytes(file);
            Map<String, Integer> outcomes = new TreeMap<>();
            long[] counts = new long[2];
            for (IERSConventions c : IERSConventions.values()) compare(data, versions, c, format, Map.of(name, text), name, false, outcomes, counts);
            if (format == EopFormat.XML) {
                // the units that Orekit takes, whatever the file has
                String s = new String(text, StandardCharsets.UTF_8);
                for (String[] u : new String[][] {{"X|Y|x_rate|y_rate", "arcsec"}, {"dX|dY|dPsi|dEpsilon", "marcsec"}, {"LOD", "msec"}, {"UT1-UTC", "sec"}}) s = s.replaceAll("<(" + u[0] + ")>m?(arc)?sec<", "<$1>" + u[1] + "<");
                s = s.replaceAll("([0-9])</Y>", "$1</Y><x_rate>0.001234</x_rate><y_rate>-0.000987</y_rate>");
                text = s.getBytes(StandardCharsets.UTF_8);
                for (IERSConventions c : IERSConventions.values()) compare(data, versions, c, format, Map.of(name, text), name, false, outcomes, counts);
            }
            if (format == EopFormat.CSV) {
                // corrections of the nutation in the columns of the pole offsets
                String s = new String(text, StandardCharsets.UTF_8);
                int end = s.indexOf('\n');
                byte[] other = (s.substring(0, end).replace("dX", "_x").replace("dY", "_y").replace("dPsi", "dX").replace("dEpsilon", "dY").replace("_x", "dPsi").replace("_y", "dEpsilon") + s.substring(end)).getBytes(StandardCharsets.UTF_8);
                other = new String(other, StandardCharsets.UTF_8).replaceFirst(";dX;", ";-;").getBytes(StandardCharsets.UTF_8);
                for (IERSConventions c : IERSConventions.values()) compare(data, versions, c, format, Map.of(name, other), name, false, outcomes, counts);
            }
            if (outcomes.containsKey("read by both")) sets.computeIfAbsent(format, f -> new LinkedHashMap<>()).put(name, text);
            for (int i = 0; i < copies * 20_000L / Math.max(20_000, text.length); i++)
                compare(data, versions, IERSConventions.IERS_2010, format, Map.of(name, i % 2 == 0 ? changed(r, text) : EphemerisFileParity.damaged(text, r, 400)), name + " " + i, true, outcomes, counts);
            System.out.printf("%-4s %s: %s, %,d values, %d differ%n", counts[1] == 0 ? "PASS" : "FAIL", resources.relativize(file), outcomes, counts[0], counts[1]);
        }
        for (var set : sets.entrySet()) {
            Map<String, Integer> outcomes = new TreeMap<>();
            long[] counts = new long[2];
            List<String> names = new ArrayList<>(set.getValue().keySet());
            for (int i = 0; i < copies / 2; i++) {
                Map<String, byte[]> some = new LinkedHashMap<>();
                for (int k = r.nextInt(2, 7); k > 0; k--) { String name = names.get(r.nextInt(names.size())); some.put(name, set.getValue().get(name)); }
                compare(data, versions, IERSConventions.values()[r.nextInt(3)], set.getKey(), some, some.keySet().toString(), false, outcomes, counts);
            }
            System.out.printf("%-4s several files of format %s: %s, %,d values, %d differ%n", counts[1] == 0 ? "PASS" : "FAIL", set.getKey(), outcomes, counts[0], counts[1]);
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
