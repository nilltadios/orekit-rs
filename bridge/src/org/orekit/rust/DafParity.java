package org.orekit.rust;

import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.orekit.data.DataSource;
import org.orekit.files.spice.binary.daf.generic.*;

/** Compares array files of SPICE that Rust reads and writes with those of Orekit, bit for bit: files of Orekit's tests, random ones, and copies with damage. */
public final class DafParity {
    /** Reasons why only Rust refuses files. */
    static final List<String> STRICTER = List.of("unknown order of bytes", "wrong size", "wrong place", "wrong number", "addresses that are too large", "is missing");

    static DAF read(byte[] file) { return new DAFParser().parse(new DataSource("x", () -> new ByteArrayInputStream(file))); }

    static byte[] written(DAF daf, boolean bigEndian) throws IOException {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        new DAFWriter(bigEndian).write(new DataOutputStream(out), daf);
        return out.toByteArray();
    }

    static byte[] text(DAF daf) {
        CrdParity.Lines l = new CrdParity.Lines();
        DAFFileRecord f = daf.getMetadata();
        l.add("file", f.getFileType(), f.getDescription(), f.getNumDoublesSummary(), f.getNumIntsSummary(), f.getFirstSummaryRecNum(), f.getLastSummaryRecNum(), f.getFirstFreeAddress());
        l.add("comments", daf.getComments());
        for (DAFArray a : daf.getArrays()) {
            List<Object> all = new ArrayList<>(List.of(a.getArrayName()));
            for (DoubleBuffer b = a.getArraySummary().getSummaryDoubles(); b.hasRemaining(); ) all.add(b.get());
            for (IntBuffer b = a.getArraySummary().getSummaryInts(); b.hasRemaining(); ) all.add(b.get());
            for (DoubleBuffer b = a.getArrayElements(); b.hasRemaining(); ) all.add(b.get());
            l.add("array", all.toArray());
        }
        return l.all.toString().getBytes(StandardCharsets.UTF_8);
    }

    /** Reads a file, and writes it with both orders of bytes. */
    static Stream<TimeFilesParity.Outcome> compare(String name, byte[] file, List<String> stricter) {
        // Orekit would not end, or take up to 2 GB
        try { RustDaf.text(file); } catch (IOException e) {
            if (e.getMessage().endsWith("in a circle") || e.getMessage().matches(".*wrong (size of the summaries|number of summaries, \\d{4,})")) return Stream.of(new TimeFilesParity.Outcome("not given to Orekit", 0, null));
        }
        DAF[] daf = {null};
        var first = TimeFilesParity.compare(name, stricter, () -> text(daf[0] = read(file)), () -> RustDaf.text(file).getBytes(StandardCharsets.UTF_8));
        if (!first.kind().equals("same")) return Stream.of(first);
        return Stream.concat(Stream.of(first), Stream.of(true, false).map(big -> TimeFilesParity.compare(name + (big ? " big" : " little") + " endian", List.of(), () -> written(daf[0], big), () -> RustDaf.rewritten(file, big))));
    }

    static String words(SplittableRandom r, int length) { return IntStream.range(0, length).mapToObj(i -> "" + (r.nextInt(40) == 0 ? '\n' : (char) r.nextInt(32, 127))).collect(Collectors.joining()); }

    static byte[] random(SplittableRandom r) {
        int doubles = r.nextInt(6), ints = r.nextInt(2, 9), size = doubles + (ints + 1) / 2;
        // often as long as whole records
        String comments = words(r, r.nextInt(4) == 0 ? Math.max(0, 1000 * r.nextInt(4) + r.nextInt(-1, 2)) : r.nextInt(3000));
        List<DAFArray> arrays = new ArrayList<>();
        for (int n = r.nextInt(1, r.nextInt(5) == 0 ? 90 : 8); n > 0; n--) {
            double[] values = r.doubles(r.nextInt(6) == 0 ? 128 * r.nextInt(3) : r.nextInt(300)).map(x -> x < 0.02 ? Double.NaN : x < 0.04 ? -0.0 : (x - 0.5) * 1e9).toArray();
            arrays.add(new DAFArray(r.nextInt(9) == 0 ? null : words(r, r.nextInt(10 * size)), new DAFArraySummary(DoubleBuffer.wrap(r.doubles(doubles).toArray()), IntBuffer.wrap(r.ints(ints).toArray()), 0, 0), DoubleBuffer.wrap(values)));
        }
        int first = 2 + (comments.isEmpty() ? 0 : comments.length() / 1000 + 1) + r.nextInt(3);
        DAFFileRecord head = new DAFFileRecord("DAF/" + List.of("SPK", "PCK", "CK", "", "ABCD").get(r.nextInt(5)), doubles, ints, 8 * size, size, words(r, r.nextInt(61)), first, 0, 0, "", DAFConstants.FTPSTR);
        try { return written(new DAF(head, comments, arrays), r.nextBoolean()); } catch (IOException e) { throw new UncheckedIOException(e); }
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20_000;
        List<byte[]> files = new ArrayList<>();
        for (Path f : TimeFilesParity.files("(?i).*[.](bsp|bpc)")) files.add(Files.readAllBytes(f));
        TimeFilesParity.report("files of the tests", IntStream.range(0, files.size()).boxed().flatMap(i -> compare("file " + i, files.get(i), List.of())));
        TimeFilesParity.report("random files", IntStream.range(0, n).parallel().boxed().flatMap(i -> compare("random " + i, random(Seeds.random(i)), List.of())));
        TimeFilesParity.report("damaged files", IntStream.range(0, 5 * n).parallel().boxed().flatMap(i -> {
            SplittableRandom r = Seeds.random(i);
            byte[] copy = i % 2 == 0 ? files.get(r.nextInt(files.size())).clone() : random(r);
            // most of it in the first records, which have the summaries
            for (int k = r.nextInt(1, 4); k > 0; k--) copy[r.nextInt(3) == 0 ? r.nextInt(copy.length) : 1024 * r.nextInt(copy.length / 1024 < 4 ? 1 : 4) + r.nextInt(r.nextBoolean() ? 96 : 1024)] = (byte) (r.nextInt(3) == 0 ? r.nextInt(6) : r.nextInt(256));
            return compare("damaged " + i, r.nextInt(9) == 0 ? Arrays.copyOf(copy, r.nextInt(copy.length)) : copy, STRICTER);
        }));
        System.out.println(RustErrors.compared());
        System.out.println(TimeFilesParity.failures == 0 ? "ALL BIT-IDENTICAL" : TimeFilesParity.failures + " PARTS DIFFER");
        System.exit(TimeFilesParity.failures == 0 ? 0 : 1);
    }
}
