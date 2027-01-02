package org.orekit.rust;

import java.io.*;
import java.lang.reflect.Field;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.time.DateTimeException;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.errors.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.models.earth.*;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares sets of data with Orekit's lazy contexts: random folders with files of all kinds, good and damaged ones, and random wishes one after the other. For each wish the values must be the same, or
 * there must be an error on both sides, also if the same is asked again. Some cases have several sets, and one made of parts of them.
 */
public final class DataSetParity {
    enum Kind { LEAPS, EARTH, GRAVITY, TIDES, MAGNETIC, BODIES, WEATHER }

    /** A file under the name that it gets in a folder. */
    record Known(String name, byte[] content) { }

    static final Path TESTS = Path.of(System.getProperty("orekit.repo"), "src/test/resources").toAbsolutePath();
    static Path data;
    static final Map<Kind, List<Known>> GOOD = new EnumMap<>(Kind.class), ODD = new EnumMap<>(Kind.class);
    static final String[] BODIES = {CelestialBodyFactory.MERCURY, CelestialBodyFactory.VENUS, CelestialBodyFactory.EARTH_MOON, CelestialBodyFactory.MARS, CelestialBodyFactory.JUPITER, CelestialBodyFactory.SATURN,
        CelestialBodyFactory.URANUS, CelestialBodyFactory.NEPTUNE, CelestialBodyFactory.PLUTO, CelestialBodyFactory.MOON, CelestialBodyFactory.SUN, CelestialBodyFactory.EARTH, CelestialBodyFactory.SOLAR_SYSTEM_BARYCENTER};
    static final IERSConventions[] CONVENTIONS = IERSConventions.values();

    static byte[] read(Path file) { try { return EopFilesParity.bytes(file); } catch (IOException e) { throw new UncheckedIOException(e); } }

    static final List<Integer> DEGREES = List.of(2, 3, 4, 5, 6, 7, 8, 12, 20, 21, 50);

    /** Up to which degree the files with gravity fields have all coefficients: most have been cut for the tests. */
    static final Map<byte[], Integer> COMPLETE = Collections.synchronizedMap(new IdentityHashMap<>());

    static void good(Kind kind, String name, Path file) {
        Known known = new Known(name, read(file));
        GOOD.computeIfAbsent(kind, k -> new ArrayList<>()).add(known);
        if (kind == Kind.GRAVITY) COMPLETE.put(known.content, DEGREES.stream().takeWhile(n -> readable(known, n)).mapToInt(n -> n).max().orElse(0));
    }

    static boolean readable(Known file, int degree) {
        DataProvidersManager manager = new DataProvidersManager();
        manager.addProvider((names, loader, m) -> {
            if (!names.matcher(file.name).matches()) return false;
            try { loader.loadData(new ByteArrayInputStream(file.content), file.name); } catch (IOException | java.text.ParseException e) { throw new IllegalStateException(e); }
            return true;
        });
        try { new LazyLoadedGravityFields(manager, TimeScalesFactory.getTT()).readGravityField(degree, degree); } catch (OrekitException e) {
            // a file that ends below is good
            return e.getSpecifier() == OrekitMessages.NO_GRAVITY_FIELD_DATA_LOADED;
        }
        return true;
    }

    static void odd(Kind kind, String name, Path file) { ODD.computeIfAbsent(kind, k -> new ArrayList<>()).add(new Known(name, read(file))); }

    /** Every n-th line after some at the start. */
    static byte[] thinned(byte[] content, int head, int from, int to) {
        List<String> lines = new String(content, StandardCharsets.UTF_8).lines().toList();
        return (String.join("\n", Stream.concat(lines.subList(0, head).stream(), lines.subList(from, Math.min(to, lines.size())).stream()).toList()) + "\n").getBytes(StandardCharsets.UTF_8);
    }

    /** With zero for the coefficients that are not in a file in the format of the GRGS. */
    static byte[] filled(byte[] content) {
        List<String> lines = new ArrayList<>(new String(content, StandardCharsets.UTF_8).lines().toList());
        Set<String> there = lines.stream().filter(l -> l.matches("\\s*\\d+\\s+\\d+ .*")).map(l -> l.substring(0, 6).trim()).collect(Collectors.toSet());
        int degree = lines.stream().filter(l -> l.startsWith("MAXIMAL")).mapToInt(l -> Integer.parseInt(l.replaceAll(".*DEGREE :\\s*(\\d+).*", "$1"))).findFirst().orElseThrow();
        for (int n = 2; n <= degree; n++) for (int m = 0; m <= n; m++) {
            String place = String.format("%3d%3d", n, m);
            if (!there.contains(place.trim())) lines.add(place + "    0.00000000000000E+00 0.00000000000000E+00  .000000E+00  .000000E+00   ");
        }
        return (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8);
    }

    static void files() throws IOException {
        good(Kind.LEAPS, "tai-utc.dat", data.resolve("tai-utc.dat"));
        good(Kind.LEAPS, "UTC-TAI.history", TESTS.resolve("regular-data/UTC-TAI.history"));
        good(Kind.LEAPS, "LeapSecond.dat", TESTS.resolve("AGI/LeapSecond.dat"));
        for (String s : List.of("only-pre-1972-data", "format-error", "inconsistent-date", "modified-linear", "non-chronological")) odd(Kind.LEAPS, "tai-utc.dat", TESTS.resolve("USNO/tai-utc-" + s + ".dat"));
        for (String s : List.of("format-error", "inconsistent-date", "non-chronological")) odd(Kind.LEAPS, "LeapSecond.dat", TESTS.resolve("AGI/LeapSecond-" + s + ".dat"));
        Path finals = data.resolve("Earth-Orientation-Parameters");
        GOOD.put(Kind.EARTH, new ArrayList<>(List.of(new Known("finals2000A.all", thinned(read(finals.resolve("IAU-2000/finals2000A.all")), 0, 15000, 15600)), new Known("finals.all", thinned(read(finals.resolve("IAU-1980/finals.all")), 0, 15000, 15600)),
            new Known("finals2000A.daily", thinned(read(finals.resolve("IAU-2000/finals2000A.all")), 0, 15590, 15700)))));
        // a line with a point that is no number, and with less numbers than it should have: the first is an end for all files, but the second is found before it (in the columns of Bulletin B, since those of Bulletin A are not looked at then)
        Known point = new Known("finals2000A.data", new String(GOOD.get(Kind.EARTH).getFirst().content, StandardCharsets.UTF_8).replaceFirst("(?m)^(.{134}).{20}", "$1    .               ").getBytes(StandardCharsets.UTF_8));
        // more often than the others, of which there are many
        ODD.computeIfAbsent(Kind.EARTH, k -> new ArrayList<>()).addAll(Collections.nCopies(4, point));
        good(Kind.EARTH, "itrf-versions.conf", data.resolve("itrf-versions.conf"));
        Pattern5.eop().forEach(f -> odd(Kind.EARTH, f.getFileName().toString().replaceAll("\\.(gz|Z)$", ""), f));
        Path p = TESTS.resolve("potential");
        for (String s : List.of("g007_eigen_05c_coef", "eigen-6s-truncated", "EIGEN-6S4-v2-truncated", "jgm85f01.truncated", "shgj180ua01.truncated", "GrazLGM300c.truncated", "dummy_zero_tide_icgem", "dummy_unknown_tide_icgem"))
            good(Kind.GRAVITY, s.endsWith("_coef") ? s : s + ".gfc", p.resolve("icgem-format/" + s));
        good(Kind.GRAVITY, "eigen_cg03c_coef", p.resolve("shm-format/eigen_cg03c_coef"));
        good(Kind.GRAVITY, "eigen-cg01c_coef", p.resolve("shm-format/compressed-eigen-cg01c_coef.gz"));
        good(Kind.GRAVITY, "egm96_to5.ascii", p.resolve("egm-format/egm96_to5.ascii.gz"));
        good(Kind.GRAVITY, "EGM96_to21", p.resolve("egm-format/EGM96-truncated-21x21"));
        good(Kind.GRAVITY, "EGM2008_to2190_TideFree.ascii", p.resolve("egm-format/EGM2008_to2190_TideFree.ascii.gz"));
        good(Kind.GRAVITY, "egm2008_to21", p.resolve("egm-format/EGM96-truncated-21x21"));
        good(Kind.GRAVITY, "grim4_gr", p.resolve("grgs-format/grim4s4_gr"));
        good(Kind.GRAVITY, "grim5_C1.dat", p.resolve("grgs-format/grim5_C1.dat"));
        // the files of the tests leave out what is zero, with which Orekit's usual readers refuse them
        for (String s : List.of("grim5_C1.dat", "grim4s4_gr")) {
            Path file = p.resolve("grgs-format/" + s);
            Known whole = new Known(s.startsWith("grim5") ? "grim5_whole.dat" : "grim4_whole", filled(read(file)));
            GOOD.get(Kind.GRAVITY).add(whole);
            COMPLETE.put(whole.content, DEGREES.stream().takeWhile(n -> readable(whole, n)).mapToInt(n -> n).max().orElse(0));
        }
        good(Kind.GRAVITY, "sha.grgm1200b_5x5", p.resolve("sha-format/sha.grgm1200b_sigma_truncated_5x5"));
        good(Kind.GRAVITY, "reduced-6-eigen-6s4.gfc", p.resolve("icgem-format/reduced-6-eigen-6s4"));
        for (String format : List.of("icgem", "shm", "egm", "grgs", "sha")) try (Stream<Path> all = Files.list(p.resolve(format + "-format"))) {
            for (Path f : all.sorted().filter(f -> f.getFileName().toString().matches("(corrupted|dummy).*")).toList()) {
                String name = f.getFileName().toString();
                odd(Kind.GRAVITY, switch (format) { case "icgem" -> name + ".gfc"; case "shm" -> "eigen_" + name.replaceAll("\\W", "_") + "_coef"; case "egm" -> "egm96_to5" + name; case "grgs" -> "grim5_" + name; default -> "sha." + name; }, f);
            }
        }
        good(Kind.TIDES, "fes2004.dat", TESTS.resolve("tides/fes2004-7x7.dat"));
        good(Kind.TIDES, "fes2004_Cnm-Snm.dat", TESTS.resolve("tides/fes2004_Cnm-Snm-8x8.dat"));
        good(Kind.TIDES, "hf-fes2004.dat", TESTS.resolve("tides/hf-fes2004.dat"));
        GOOD.get(Kind.TIDES).add(new Known("fes2012_Cnm-Snm.dat", thinned(read(data.resolve("fes2004_Cnm-Snm.dat")), 4, 4, 3000)));
        odd(Kind.TIDES, "hf-fes2005.dat", TESTS.resolve("tides/empty-hf-fes2005.dat"));
        odd(Kind.TIDES, "fes2004.dat", TESTS.resolve("tides/fes2004-corrupted-line.dat"));
        odd(Kind.TIDES, "fes2004_Cnm-Snm.dat", TESTS.resolve("tides/fes2004-corrupted-line.dat"));
        good(Kind.MAGNETIC, "IGRF.COF", TESTS.resolve("earth/IGRF.COF"));
        good(Kind.MAGNETIC, "WMM.COF", TESTS.resolve("earth/WMM.COF"));
        good(Kind.MAGNETIC, "WMM.COF", TESTS.resolve("earth/WMM2015.COF"));
        odd(Kind.MAGNETIC, "IGRF.COF", TESTS.resolve("earth/WMM.COF"));
        odd(Kind.MAGNETIC, "WMM.COF", TESTS.resolve("earth/IGRF.COF"));
        odd(Kind.MAGNETIC, "IGRF.COF", TESTS.resolve("earth/UTC-TAI.history"));
        for (String s : List.of("orbit-determination/W3B/lnxp2010.430", "orbit-determination/february-2016/lnxp2016.430", "regular-data/de430-ephemeris/lnxp2023.430", "regular-data/de431-ephemerides/lnxp0000.431", "regular-data/de440-ephemerides/linux_p1550p2650.440",
            "regular-data/de405-ephemerides/unxp0000.405", "regular-data/de405-ephemerides/unxp0001.405", "regular-data/de405-ephemerides/unxp0002.405", "regular-data/de405-ephemerides/unxp0003.405", "regular-data/de406-ephemerides/unxp0000.406",
            "2007/unxp0007.440", "gnss/linux_p2014p2019.440", "inpop/inpop10b_TCB_summer_1969_bigendian.dat", "inpop/inpop10b_TCB_summer_1969_littleendian.dat", "inpop/inpop10b_TDB_summer_1969_bigendian.dat"))
            good(Kind.BODIES, s.replaceFirst(".*/", ""), TESTS.resolve(s));
        Path a = TESTS.resolve("atmosphere");
        good(Kind.WEATHER, "SpaceWeather-All-v1.2.txt", a.resolve("SpaceWeather-All-v1.2_reduced.txt"));
        byte[] cssi = read(a.resolve("SpaceWeather-All-v1.2_snapshot_20200224.txt"));
        GOOD.get(Kind.WEATHER).add(new Known("SW-All.txt", thinned(cssi, 20, 22700, 23201)));
        GOOD.get(Kind.WEATHER).add(new Known("SOLFSMY.TXT", thinned(read(a.resolve("SOLFSMY_trunc.txt")), 0, 0, 500)));
        GOOD.get(Kind.WEATHER).add(new Known("SOLFSMY_2.txt", thinned(read(a.resolve("SOLFSMY_trunc.txt")), 0, 400, 900)));
        GOOD.get(Kind.WEATHER).add(new Known("DTCFILE.TXT", thinned(read(a.resolve("DTCFILE_trunc.TXT")), 0, 0, 600)));
        GOOD.get(Kind.WEATHER).add(new Known("DTCFILE.TXT", thinned(read(a.resolve("DTCFILE_trunc.TXT")), 0, 300, 900)));
        for (String s : List.of("Dec2010F10.txt", "Jan2011F10.txt", "Nov2010F10.txt")) good(Kind.WEATHER, s, a.resolve(s));
        good(Kind.WEATHER, "apr2021f10_prd.txt", data.resolve("MSAFE/apr2021f10_prd.txt"));
        for (String s : List.of("Jan2000F10-edited-data", "Jan2011F10-extra-data", "Jan2011F10-no-data")) odd(Kind.WEATHER, s.substring(0, 10) + ".txt", a.resolve(s + ".txt"));
        for (String s : List.of("SOLFSMY_badparse", "SOLFSMY_double", "SOLFSMY_nodata")) odd(Kind.WEATHER, s + ".txt", a.resolve(s + ".txt"));
        for (String s : List.of("DTCFILE_badparse.TXT", "DTCFILE_double.txt", "DTCFILE_empty.TXT")) odd(Kind.WEATHER, "DTCFILE.TXT", a.resolve(s));
        // the file of all weather without the lines at which the predictions begin
        ODD.get(Kind.WEATHER).add(new Known("SW-Last5Years.txt", new String(cssi, StandardCharsets.UTF_8).lines().skip(23000).filter(l -> !l.startsWith("BEGIN")).collect(Collectors.joining("\n")).getBytes(StandardCharsets.UTF_8)));
    }

    /** Files with Earth orientation of the tests that are not too long. */
    static final class Pattern5 {
        static List<Path> eop() {
            try (Stream<Path> all = Files.walk(TESTS)) {
                return all.filter(Files::isRegularFile).filter(f -> DataParity.ORIENTATION.matcher(f.getFileName().toString()).matches() && f.toFile().length() < 60_000).sorted().toList();
            } catch (IOException e) { throw new UncheckedIOException(e); }
        }
    }

    // files

    /** Some characters changed, a line less, or the end missing. */
    static byte[] damaged(SplittableRandom r, byte[] content, boolean text) {
        if (content.length == 0) return content;
        if (!text || r.nextInt(5) == 0) return Arrays.copyOf(content, r.nextInt(content.length));
        byte[] copy = content.clone();
        for (int k = r.nextInt(1, 4); k > 0; k--) copy[r.nextInt(copy.length)] = (byte) " .-+0123456789xEa\n".charAt(r.nextInt(18));
        return copy;
    }

    /** Whether Orekit's reader for the magnetic field goes on for ever behind the end of a file. */
    static boolean endless(byte[] content) {
        InputStream in = new ByteArrayInputStream(content) {
            int ends;
            @Override public int read(byte[] b, int from, int n) { int k = super.read(b, from, n); if (k < 0 && ++ends > 20_000) throw new IllegalStateException("endless"); return k; }
        };
        try { new GeoMagneticModelParser().parse(new DataSource("WMM.COF", () -> in)); } catch (IllegalStateException e) { return e.getMessage().equals("endless"); } catch (IOException | RuntimeException e) { }
        return false;
    }

    static byte[] plainly(byte[] content) throws IOException {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        try (OutputStream one = new java.util.zip.GZIPOutputStream(out)) { one.write(content); }
        return out.toByteArray();
    }

    /** First and last date of the records of an ephemeris, as days. */
    static double[] span(byte[] file) {
        ByteBuffer b = ByteBuffer.wrap(file);
        if (b.getInt(2840) >>> 15 != 0) b.order(ByteOrder.LITTLE_ENDIAN);
        return new double[] {b.getDouble(2652), b.getDouble(2660)};
    }

    /** Another last digit in the columns with the activity of some days, as in a later version of the file. */
    static byte[] revised(SplittableRandom r, byte[] file) {
        String[] lines = new String(file, StandardCharsets.UTF_8).split("\n", -1);
        for (int i = r.nextInt(3); i < lines.length; i += r.nextInt(1, 4)) {
            StringBuilder line = new StringBuilder(lines[i]);
            for (int at : new int[] {20, 23, 49, 81, 97, 105, 117, 123, 129, 38, 45, 53, 61}) if (at < line.length() && Character.isDigit(line.charAt(at)) && Character.isDigit(lines[i].charAt(0) == ' ' ? lines[i].charAt(2) : lines[i].charAt(0))) line.setCharAt(at, (char) ('0' + r.nextInt(10)));
            lines[i] = line.toString();
        }
        return String.join("\n", lines).getBytes(StandardCharsets.UTF_8);
    }

    /** An ephemeris file with a blank name or a second astronomical unit among its constants, with a unit or a ratio of masses that Orekit refuses, with fewer days in its header, or with a record of other dates; or another kind of INPOP file. */
    static byte[] changed(SplittableRandom r, byte[] file) {
        ByteBuffer b = ByteBuffer.wrap(file.clone());
        if (b.getInt(2840) >>> 15 != 0) b.order(ByteOrder.LITTLE_ENDIAN);
        if (new String(file, 252 + 6 * 3, 12, StandardCharsets.US_ASCII).equals("FORMATUNITE ")) {
            // INPOP: with velocities, for which there is room if there are half as many pieces or terms; or in astronomical units
            int size = 8 * b.getInt(2856);
            boolean velocities = r.nextBoolean();
            if (velocities) for (int at = 2696; at < 2828; at += 12) { int half = b.getInt(at + 8) % 2 == 0 ? at + 8 : at + 4; b.putInt(half, b.getInt(half) / 2); }
            b.putDouble(size + 8 * (velocities ? 3 : 4), velocities ? 2 : 0);
            DataPlacesParity.saw(velocities ? "an INPOP file with velocities" : "an INPOP file in astronomical units");
            return b.array();
        }
        double unit = b.getDouble(2680);
        int name = 0, value = 2864;
        while (name < 400 && !new String(file, 252 + 6 * name, 6, StandardCharsets.US_ASCII).equals("AU    ")) name++;
        while (value + 8 <= file.length && b.getDouble(value) != unit) value += 8;
        if (name == 400 || value + 8 > file.length) return file;
        int size = value - 8 * name, records = file.length / size - 2, kind = r.nextInt(7);
        switch (kind) {
            case 0 -> { b.put(252 + 6 * r.nextInt(name), "      ".getBytes(StandardCharsets.US_ASCII)); b.putDouble(value, unit * 1.00001); }
            case 1 -> { b.put(252 + 6 * (name + 1), "AU    ".getBytes(StandardCharsets.US_ASCII)); b.putDouble(value + 8, unit * 1.00001); }
            case 2 -> b.putDouble(2660, b.getDouble(2660) - b.getDouble(2668) * r.nextInt(1, Math.max(2, records)));
            case 3 -> b.putDouble(2652, b.getDouble(2652) + b.getDouble(2668) * r.nextInt(1, Math.max(2, records)));
            case 4 -> { b.putDouble(2680, unit * 0.9); b.putDouble(value, unit * 0.9); }
            case 5 -> { double ratio = b.getDouble(2688); b.putDouble(2688, ratio - 2); for (int i = size; i < 2 * size; i += 8) if (b.getDouble(i) == ratio) b.putDouble(i, ratio - 2); }
            // the start only to before the first date of the file: in a gap between two records Orekit goes on with the one before, as in one between two files (F439)
            default -> { int at = size * (2 + r.nextInt(records)); if (r.nextBoolean()) b.putDouble(at, b.getDouble(2652) - r.nextInt(1, 41)); else b.putDouble(at + 8, b.getDouble(at + 8) + r.nextInt(-40, 41)); }
        }
        if (kind < 2 && records > 1) {
            SplittableRandom y = Seeds.random(Arrays.hashCode(b.array()));
            int at = size * (3 + y.nextInt(records - 1));
            switch (y.nextInt(4)) {
                // a record that begins a little later, not at a whole second
                case 0 -> { b.putDouble(at, b.getDouble(at) + y.nextDouble(1e-3)); DataPlacesParity.saw("an ephemeris file with a record that begins at a fraction of a second"); }
                case 1 -> { b.putDouble(at + 8 * y.nextInt(2), DataParity.pick(y, List.of(Double.NaN, 1e300, -1e300, 3e9, -3e9, 0.0, Double.longBitsToDouble(y.nextLong())))); DataPlacesParity.saw("an ephemeris file with a record that has no date"); }
                // more or fewer terms or pieces of a body, which makes all records longer or shorter
                case 2 -> { int body = 2696 + 12 * y.nextInt(11) + 4 * y.nextInt(3); b.putInt(body, y.nextInt(4) == 0 ? y.nextInt() : b.getInt(body) + y.nextInt(-2, 3)); DataPlacesParity.saw("an ephemeris file with another size of its records"); }
                default -> { }
            }
        }
        DataPlacesParity.saw(List.of("a blank name in an ephemeris file", "a second value in an ephemeris file", "an ephemeris file that ends too late", "an ephemeris file that begins too early", "an ephemeris file with another astronomical unit", "an ephemeris file with another mass of the Moon", "a record of other dates").get(kind));
        return b.array();
    }

    /** Whether a file of an EGM model has a coefficient with an order above its degree, for which {@code EGMFormatReader} makes room until there is no memory left. */
    static boolean greedy(byte[] content) {
        return new String(content, StandardCharsets.UTF_8).lines().map(l -> l.trim().split("\\s+")).anyMatch(w -> w.length > 1 && w[0].matches("[+]?\\d{1,9}") && w[1].matches("[+]?\\d{1,9}") && Integer.parseInt(w[1]) > Integer.parseInt(w[0]));
    }

    /** A gravity field file with a line twice, or with other digits in one of its dates, which may then be no date. */
    static byte[] wrong(SplittableRandom r, byte[] content) {
        List<String> lines = new ArrayList<>(new String(content, StandardCharsets.UTF_8).lines().toList());
        List<Integer> dated = IntStream.range(0, lines.size()).filter(i -> lines.get(i).matches("(gfct|trnd|dot|asin|acos|GRDOTA).*\\b[12]\\d{7}\\b.*")).boxed().toList();
        if (lines.isEmpty()) return content;
        SplittableRandom y = Seeds.random(Arrays.hashCode(content));
        int data = IntStream.range(0, lines.size()).filter(i -> lines.get(i).matches("\\s*(gfct?|GRCO\\w+|\\d+)\\s+\\d+.*")).findFirst().orElse(-1);
        if (y.nextInt(3) == 0 && data > 0 && lines.size() - data > 8) {
            // little is left behind the header: what is wrong there counts nevertheless, and which mistake comes first
            List<String> some = new ArrayList<>(lines.subList(0, data + y.nextInt(1, 7)));
            if (!dated.isEmpty() && y.nextBoolean()) {
                String line = lines.get(DataParity.pick(y, dated));
                some.add(y.nextBoolean() ? line : line.replaceFirst("\\b([12]\\d{3})\\d{4}\\b", "$1" + DataParity.pick(y, List.of("1301", "0230", "0000", "0631"))));
                DataPlacesParity.saw("a short gravity field file with a date");
            } else {
                some.add(some.get(y.nextInt(data, some.size())));
                DataPlacesParity.saw("a short gravity field file with a line twice");
            }
            String last = lines.get(some.size());
            some.add(y.nextBoolean() ? last : last.substring(0, y.nextInt(last.length() + 1)));
            return String.join("\n", some).getBytes(StandardCharsets.UTF_8);
        }
        if (dated.isEmpty() || r.nextInt(3) == 0) {
            int from = r.nextInt(lines.size());
            lines.add(r.nextInt(from, lines.size()), lines.get(from));
            DataPlacesParity.saw("a line twice in a gravity field file");
        } else {
            int i = DataParity.pick(r, dated);
            var date = java.util.regex.Pattern.compile("\\b[12]\\d{7}\\b").matcher(lines.get(i));
            date.find();
            int at = date.start() + r.nextInt(4, 8);
            lines.set(i, lines.get(i).substring(0, at) + r.nextInt(10) + lines.get(i).substring(at + 1));
            DataPlacesParity.saw("another date in a gravity field file");
        }
        return (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8);
    }

    static double day(AbsoluteDate date) { return date.getComponents(TimeScalesFactory.getTDB()).offsetFrom(DateTimeComponents.JULIAN_EPOCH) / 86400; }

    /** How many days after a date to ask before: a few near it, and those at which Orekit just reads a record of a file, or no longer. */
    static double[] before(Set1 set, double day) {
        DoubleStream near = IntStream.rangeClosed(0, 22).mapToDouble(k -> k == 0 ? 0 : k < 3 ? 40 * (3 - 2 * k) : 10 * ((k - 1) / 2) * (1 - 2 * (k % 2)));
        DoubleStream edges = DoubleStream.concat(set.spans.stream().flatMapToDouble(DoubleStream::of), set.records.stream().flatMap(List::stream).flatMapToDouble(DoubleStream::of)).distinct().flatMap(t -> DoubleStream.of(-52, -49.5, -48, 48, 49.5, 52).map(k -> t + k - day)).filter(t -> Math.abs(t) < 110);
        return DoubleStream.concat(near, edges).distinct().toArray();
    }

    /** Asks for a body, the Moon, the Earth and the two centres of mass at a date, each by itself: a place in GCRF needs them, and Orekit does not come to the second if it has none of the first, although it keeps what it has read. */
    static void ask(CelestialBodies bodies, AbsoluteDate date, String body) {
        for (String name : List.of(CelestialBodyFactory.EARTH_MOON, CelestialBodyFactory.EARTH, CelestialBodyFactory.MOON, CelestialBodyFactory.SOLAR_SYSTEM_BARYCENTER, body)) orNaN(6, () -> { CelestialBody b = bodies.getBody(name); return state(b, date, b.getInertiallyOrientedFrame().getParent()); });
    }

    /** The place of a body, which Orekit may give only if it was asked for other dates before; NaN if it never does. */
    static double[] place(Set1 set, CelestialBody b, int body, AbsoluteDate d, double first) {
        Frame gcrf = FramesFactory.getGCRF();
        double[] row = orNaN(6, () -> state(b, d, gcrf));
        if (Double.isNaN(row[0])) {
            // at the end of a file it is refused if a later file has been used before
            for (double before : before(set, day(d))) {
                if (!Double.isNaN(row[0])) break;
                CelestialBodies fresh = set.fresh();
                // in the first or last record of a file with long records, or of files less than 100 days apart, it is known only if a certain other date was asked for before
                if (before != 0) ask(fresh, d.shiftedBy(before * 86400), BODIES[body]);
                row = orNaN(6, () -> state(fresh.getBody(BODIES[body]), d, gcrf));
            }
            if (Double.isNaN(row[0])) {
                // step by step from the start of the file on
                CelestialBodies fresh = set.fresh();
                AbsoluteDate start = AbsoluteDate.createJDDate((int) first, 0, TimeScalesFactory.getTDB()).shiftedBy(43200 + 10);
                for (AbsoluteDate t = start; t.isBefore(d); t = t.shiftedBy(10 * 86400)) if (d.durationFrom(t) < 400 * 86400.0) { AbsoluteDate now = t; ask(fresh, now, BODIES[body]); }
                row = orNaN(6, () -> state(fresh.getBody(BODIES[body]), d, gcrf));
            }
            if (Double.isNaN(row[0])) {
                // each of the bodies may need another date before; without a record for the date there is no hope
                CelestialBodies last = set.fresh();
                boolean all = set.records.stream().flatMap(List::stream).anyMatch(t -> t[0] - 1 < day(d) && day(d) < t[1] + 1);
                for (String name : List.of(CelestialBodyFactory.EARTH_MOON, CelestialBodyFactory.MOON, CelestialBodyFactory.SOLAR_SYSTEM_BARYCENTER, BODIES[body])) all = all && alone(set, last, d, name);
                if (all) row = orNaN(6, () -> state(last.getBody(BODIES[body]), d, gcrf));
                if (!Double.isNaN(row[0])) DataPlacesParity.saw("a place for which the bodies need different dates before");
            }
            DataPlacesParity.saw(Double.isNaN(row[0]) ? "a date without a place of a body" : "a place of a body that Orekit refuses because of the dates before");
        }
        return row;
    }

    /** The starts of the last pieces of the records before a date, as Orekit has them to the last digit, in the order of the dates. */
    static List<AbsoluteDate> lastPieces(Set1 set, double day) {
        List<AbsoluteDate> starts = new ArrayList<>();
        for (double[] record : set.records.stream().flatMap(List::stream).filter(t -> t[1] < day + 1 && t[1] > day - 110 && t[0] < t[1]).sorted(Comparator.comparing(t -> t[0])).toList()) {
            for (TimeScale scale : List.of(TimeScalesFactory.getTDB(), TimeScalesFactory.getTCB())) {
                double second = record[0] + 0.5 - Math.floor(record[0]);
                AbsoluteDate start = new AbsoluteDate(new DateComponents(DateComponents.JULIAN_EPOCH, (int) Math.floor(record[0]) + (second < 1 ? 0 : 1)), new TimeComponents((second < 1 ? second : second - 1) * 86400), scale);
                for (int n = 1; n < 9; n *= 2) starts.add(new AbsoluteDate(start, new TimeOffset(record[1] - record[0]).divide(n).multiply(86400L).multiply(n - 1), scale));
            }
        }
        return starts;
    }

    /** Asks for one body at dates after which there is a place for it at another one, if there are such dates. */
    static boolean alone(Set1 set, CelestialBodies bodies, AbsoluteDate d, String name) {
        // when Orekit is asked for just the start of the last piece that it has, it takes the next one alone, which it may get although it does not get more
        for (List<AbsoluteDate> then : List.of(List.<AbsoluteDate>of(), lastPieces(set, day(d)))) for (double before : before(set, day(d))) {
            CelestialBodies fresh = set.fresh();
            for (CelestialBodies b : List.of(fresh, bodies)) {
                if (before != 0) orNaN(6, () -> state(b.getBody(name), d.shiftedBy(before * 86400), b.getBody(name).getInertiallyOrientedFrame().getParent()));
                for (AbsoluteDate t : then) orNaN(6, () -> state(b.getBody(name), t, b.getBody(name).getInertiallyOrientedFrame().getParent()));
                if (Double.isNaN(orNaN(6, () -> state(b.getBody(name), d, b.getBody(name).getInertiallyOrientedFrame().getParent()))[0])) break;
                if (b == bodies) {
                    if (!then.isEmpty()) DataPlacesParity.saw("a place that is known only after the start of the last piece was asked for");
                    return true;
                }
            }
        }
        return false;
    }

    /** An ephemeris file that may be compressed and cut off, as far as it goes. */
    static ByteBuffer unpacked(byte[] file) {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        if (file.length > 1 && file[0] == 0x1F && file[1] == (byte) 0x8B) {
            byte[] one = new byte[1];
            try (InputStream in = new GzipFilter().filter(new DataSource("x.gz", () -> new ByteArrayInputStream(file))).getOpener().openStreamOnce()) { while (in.read(one) > 0) out.write(one); } catch (IOException e) { }
        } else out.writeBytes(file);
        ByteBuffer b = ByteBuffer.wrap(out.toByteArray());
        if (b.capacity() >= 2860 && b.getInt(2840) >>> 15 != 0) b.order(ByteOrder.LITTLE_ENDIAN);
        return b;
    }

    /** How long its records are, as Orekit counts them; 0 if there is no header. */
    static int size(ByteBuffer b) {
        if (b.capacity() < 2860) return 0;
        int words = 2;
        for (int i = 0; i < 13; i++) { int at = i == 12 ? 2844 : 2696 + 12 * i; words += b.getInt(at + 4) * b.getInt(at + 8) * (i == 11 ? 2 : 3); }
        return 8 * (b.getInt(2840) == 100 ? b.getInt(2856) : words);
    }

    /** The dates, as days, of the records of an ephemeris file before one that is not whole or has dates outside those of the file. */
    static List<double[]> records(ByteBuffer b) {
        int size = size(b);
        List<double[]> all = new ArrayList<>();
        if (size >= 2860 && size <= b.capacity()) for (int at = 2 * size; at + size <= b.capacity() && b.getDouble(at) >= b.getDouble(2652) && b.getDouble(at + 8) <= b.getDouble(2660); at += size) all.add(new double[] {b.getDouble(at), b.getDouble(at + 8)});
        return all;
    }

    /** Adds the dates of the records that are left of an ephemeris file, and where it should end. */
    static void left(ByteBuffer ephemeris, List<double[]> whole, List<double[]> ends) {
        List<double[]> left = records(ephemeris);
        whole.addAll(left);
        if (!left.isEmpty()) ends.add(new double[] {left.getLast()[1], ephemeris.getDouble(2660)});
    }

    /** The same for all ephemeris files in an archive, which may be cut off. */
    static void leftIn(byte[] archive, List<double[]> whole, List<double[]> ends) {
        byte[] one = new byte[1];
        try (var zip = new java.util.zip.ZipInputStream(new ByteArrayInputStream(archive))) {
            for (var entry = zip.getNextEntry(); entry != null; entry = zip.getNextEntry()) if (entry.getName().matches("(lnx|unx|inpop|linux).*")) {
                ByteArrayOutputStream content = new ByteArrayOutputStream();
                IOException end = null;
                try { while (zip.read(one) > 0) content.write(one); } catch (IOException e) { end = e; }
                left(unpacked(content.toByteArray()), whole, ends);
                if (end != null) throw end;
            }
        } catch (IOException e) { }
    }

    /** Whether a date is between two ephemeris files that Orekit reads together: there it goes on with the last record before, which gives places far outside the solar system (F439). */
    static boolean between(Set1 set, AbsoluteDate date) {
        double day = day(date);
        boolean gap = between(set.spans, day) || set.records.stream().anyMatch(place -> between(place, day)) || between(set.records.stream().flatMap(List::stream).toList(), day) || lost(set, day);
        if (gap) DataPlacesParity.saw("a date between two ephemeris files left out");
        return gap;
    }

    /** Whether the date is behind the end of a file that is cut off, and another file goes on later: of several files for a date Orekit may have used that one. */
    static boolean lost(Set1 set, double day) {
        List<double[]> all = set.records.stream().flatMap(List::stream).toList();
        return all.stream().anyMatch(s -> day < s[0] && s[0] - day < 100) && set.ends.stream().anyMatch(e -> e[0] < day && day <= e[1] && day - e[0] < 100);
    }

    static boolean between(List<double[]> spans, double day) {
        return spans.stream().noneMatch(s -> s[0] <= day && day <= s[1]) && spans.stream().anyMatch(s -> s[1] < day && day - s[1] < 100) && spans.stream().anyMatch(s -> day < s[0] && s[0] - day < 100);
    }

    /** An archive with one to three files of a kind, of which the last one may be wrong, and with one more that nobody wants, cut off somewhere; nothing if its ephemerides do not go with those that there are. */
    static byte[] cutBehind(SplittableRandom r, Kind kind, List<double[]> spans, List<double[]> changed, List<List<double[]>> records, List<double[]> ends) throws IOException {
        List<Known> files = new ArrayList<>(Stream.concat(GOOD.get(kind).stream(), ODD.getOrDefault(kind, List.of()).stream().filter(f -> kind == Kind.EARTH)).filter(f -> kind != Kind.BODIES || f.name.matches("unxp000[012].405")).filter(f -> {
            if (kind != Kind.BODIES) return true;
            double[] span = span(f.content);
            return Stream.concat(spans.stream().filter(s -> !Arrays.equals(s, span)), changed.stream()).noneMatch(s -> s[0] <= span[1] && span[0] <= s[1]);
        }).toList());
        if (files.isEmpty()) return null;
        // files that are read one after the other
        if (kind == Kind.WEATHER && r.nextInt(4) > 0) files.removeIf(f -> f.name.startsWith("S") || f.name.startsWith("D"));
        // its reader comes to an end before that of the file
        if (kind == Kind.EARTH && r.nextInt(4) > 0) files.removeIf(f -> !f.name.startsWith("bulletinb"));
        if (files.isEmpty()) return null;
        ByteArrayOutputStream archive = new ByteArrayOutputStream();
        int data;
        try (var zip = new java.util.zip.ZipOutputStream(archive)) {
            for (int k = r.nextInt(1, 4); k > 0 && !files.isEmpty(); k--) {
                Known file = files.remove(r.nextInt(files.size()));
                byte[] content = file.content;
                files.removeIf(f -> f.name.equals(file.name));
                boolean wrong = k == 1 && r.nextBoolean();
                if (kind == Kind.BODIES) {
                    double[] span = span(content);
                    if (wrong && r.nextBoolean()) {
                        // refused for its astronomical unit, whatever other files there are
                        zip.putNextEntry(new java.util.zip.ZipEntry(file.name));
                        zip.write(refused(content));
                        zip.closeEntry();
                        DataPlacesParity.saw("a refused ephemeris file at the end of an archive");
                        break;
                    }
                    if (wrong && spans.stream().noneMatch(s -> Arrays.equals(s, span))) { content = changed(r, content); changed.add(span(content)); }
                    spans.add(span(content));
                } else if (wrong) content = damaged(r, content, true);
                if (kind == Kind.GRAVITY && file.name.toLowerCase().startsWith("egm") && greedy(content)) continue;
                zip.putNextEntry(new java.util.zip.ZipEntry(file.name));
                zip.write(content);
                zip.closeEntry();
            }
            zip.putNextEntry(new java.util.zip.ZipEntry("notes.txt"));
            zip.flush();
            data = archive.size();
            zip.write("nothing that is wanted, 0123456789".getBytes(StandardCharsets.UTF_8));
        }
        byte[] all = archive.toByteArray();
        all = Arrays.copyOf(all, switch (r.nextInt(6)) { case 0, 1, 2 -> data - r.nextInt(39); case 3 -> data + r.nextInt(5, 20); case 4 -> inHeader(r, all); default -> r.nextInt(all.length / 3, all.length); });
        List<double[]> whole = new ArrayList<>();
        records.add(whole);
        leftIn(all, whole, ends);
        DataPlacesParity.saw("an archive cut off behind wanted files");
        return all;
    }

    static byte[] ephemeris(String name) { return GOOD.get(Kind.BODIES).stream().filter(f -> f.name.equals(name)).findFirst().get().content; }

    /** A compressed ephemeris file that ends within the record behind so many. */
    static byte[] cutZipped(byte[] file, int records) throws IOException {
        byte[] zipped = plainly(file);
        int size = size(unpacked(file)), low = 0, high = zipped.length;
        while (true) {
            int middle = (low + high) / 2, length = unpacked(Arrays.copyOf(zipped, middle)).capacity();
            if (length <= (records + 2) * size) low = middle; else if (length >= (records + 3) * size) high = middle; else return Arrays.copyOf(zipped, middle);
        }
    }

    /** A first place, in which Orekit finds nothing but the constants of the ephemerides, so that it goes on to those behind it for all dates; or the same compressed file cut off at two places. */
    static void ahead(SplittableRandom r, Path at, int kind, List<double[]> spans, List<List<double[]>> records, List<double[]> ends) throws IOException {
        Files.createDirectories(at.resolve("sub.dir"));
        Map<String, byte[]> files = new TreeMap<>();
        if (kind < 2) {
            files.put("unxp0000.405", refused(ephemeris("unxp0000.405")));
            DataPlacesParity.saw("a place with nothing but the constants of the ephemerides");
        } else {
            // Orekit reads the last record of the second file only if it goes on by one piece, for which the first file is enough
            String name = "unxp000" + r.nextInt(2) + ".405";
            files.put("sub.dir/" + name + ".gz", cutZipped(ephemeris(name), 3));
            files.put(name + ".gz", cutZipped(ephemeris(name), 2));
            DataPlacesParity.saw("an ephemeris file cut off at two places");
        }
        for (var f : files.entrySet()) {
            Files.write(at.resolve(f.getKey()), f.getValue());
            if (kind < 2) continue;
            spans.add(span(ephemeris(f.getKey().replaceAll("^.*/|\\.gz$", ""))));
            List<double[]> whole = new ArrayList<>();
            records.add(whole);
            left(unpacked(f.getValue()), whole, ends);
        }
    }

    /** An archive with an ephemeris file and a refused one, that ends in the name of the next: Java does not notice this if there is an error already. */
    static byte[] namesCut(SplittableRandom r, List<double[]> spans, List<List<double[]>> records, List<double[]> ends) throws IOException {
        ByteArrayOutputStream archive = new ByteArrayOutputStream();
        int data;
        byte[] good = ephemeris("unxp0001.405");
        spans.add(span(good));
        try (var zip = new java.util.zip.ZipOutputStream(archive)) {
            zip.putNextEntry(new java.util.zip.ZipEntry("unxp0001.405"));
            zip.write(good);
            zip.closeEntry();
            zip.putNextEntry(new java.util.zip.ZipEntry("unxp0002.405"));
            zip.write(refused(ephemeris("unxp0002.405")));
            zip.closeEntry();
            zip.putNextEntry(new java.util.zip.ZipEntry("notes.txt"));
            zip.flush();
            data = archive.size();
        }
        byte[] all = Arrays.copyOf(archive.toByteArray(), data - r.nextInt(1, 9));
        List<double[]> whole = new ArrayList<>();
        records.add(whole);
        leftIn(all, whole, ends);
        DataPlacesParity.saw("an archive that ends in the name of a file behind a refused one");
        return all;
    }

    static byte[] refused(byte[] file) {
        ByteBuffer b = ByteBuffer.wrap(file.clone());
        if (b.getInt(2840) >>> 15 != 0) b.order(ByteOrder.LITTLE_ENDIAN);
        b.putDouble(2680, 1.0);
        return b.array();
    }

    /** An ephemeris file in which no body is where the header says, or with nonsense for the size of its records, that may be cut off too. */
    static byte[] nonsense(SplittableRandom r, byte[] file) {
        ByteBuffer b = ByteBuffer.wrap(file.clone());
        if (b.getInt(2840) >>> 15 != 0) b.order(ByteOrder.LITTLE_ENDIAN);
        if (r.nextInt(3) == 0) {
            for (int k = 0; k < 11; k++) if (r.nextInt(4) > 0) b.putInt(2696 + 12 * k, r.nextInt(3000));
            DataPlacesParity.saw("an ephemeris file whose bodies are not where the header says");
            return b.array();
        }
        b.putInt(2696 + 12 * r.nextInt(11) + 4 * r.nextInt(3), r.nextBoolean() ? r.nextInt() : r.nextInt(-20, 1));
        DataPlacesParity.saw("an ephemeris file with nonsense for the size of its records");
        return r.nextInt(3) == 0 ? b.array() : Arrays.copyOf(b.array(), r.nextInt(2860, file.length));
    }

    /** A line with a year that no date can have, in a file with storm indices. */
    static byte[] impossible(SplittableRandom r, byte[] file) {
        List<String> lines = new ArrayList<>(new String(file, StandardCharsets.UTF_8).lines().toList());
        if (lines.isEmpty()) return file;
        int at = r.nextInt(lines.size());
        lines.set(at, lines.get(at).replaceFirst("\\d{4}", "2147483647"));
        DataPlacesParity.saw("storm indices for an impossible year");
        return (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8);
    }

    /** An ephemeris file that is cut off behind two records in the wrong order: Orekit reads them only up to the first one that is too late. */
    static byte[] swapped(SplittableRandom r, byte[] file) {
        ByteBuffer b = ByteBuffer.wrap(file);
        if (b.getInt(2840) >>> 15 != 0) b.order(ByteOrder.LITTLE_ENDIAN);
        int size = size(b), records = file.length / size - 2;
        if (records < 4) return file;
        int at = size * (3 + r.nextInt(records - 2));
        byte[] copy = Arrays.copyOf(file, at + 2 * size + r.nextInt(size));
        System.arraycopy(file, at, copy, at + size, size);
        System.arraycopy(file, at + size, copy, at, size);
        DataPlacesParity.saw("records of an ephemeris in the wrong order");
        return copy;
    }

    /** Somewhere in what comes before the data of one of the files in an archive, such as in its name. */
    static int inHeader(SplittableRandom r, byte[] archive) {
        ByteBuffer b = ByteBuffer.wrap(archive).order(ByteOrder.LITTLE_ENDIAN);
        int[] headers = IntStream.range(0, archive.length - 4).filter(i -> b.getInt(i) == 0x04034B50).toArray();
        return Math.min(headers[r.nextInt(headers.length)] + r.nextInt(1, 45), archive.length - 1);
    }

    /** An archive that is cut off in its only file, which nobody wants. */
    static byte[] cut(SplittableRandom r) throws IOException {
        ByteArrayOutputStream archive = new ByteArrayOutputStream();
        try (var zip = new java.util.zip.ZipOutputStream(archive)) { zip.putNextEntry(new java.util.zip.ZipEntry("notes.txt")); zip.write("nothing that is wanted, 0123456789".getBytes(StandardCharsets.UTF_8)); }
        return Arrays.copyOf(archive.toByteArray(), r.nextInt(45, 60));
    }

    /** A folder, and the highest degree for its gravity fields. */
    record Folder(Path path, int degree) { }

    /** The numbers of sets with one kind of files, many of them damaged, start here. */
    static final int WORSE = 2_000_000;
    /** The number of the first set made by hand. */
    static final int HAND = 3_000_000;

    static Kind worse(int i) { return i % 25 == 4 ? Kind.EARTH : List.of(Kind.BODIES, Kind.GRAVITY, Kind.BODIES, Kind.WEATHER, Kind.GRAVITY).get(i % 5); }

    static Folder folder(SplittableRandom r, Path at, Set<Kind> kinds, boolean odd, boolean worse, List<double[]> spans, List<double[]> changed, List<List<double[]>> records, List<double[]> ends) throws IOException {
        Files.createDirectories(at.resolve("sub.dir"));
        List<Known> all = new ArrayList<>();
        // with numbers of its own, so that the others stay as they are
        SplittableRandom x = Seeds.random(31L * at.getParent().getFileName().toString().hashCode() + at.getFileName().toString().hashCode());
        // else the first formats have something for nearly all wishes, and what is wrong in the last ones is not seen
        String only = odd && (worse || x.nextInt(3) == 0) ? DataParity.pick(x, List.of("grim.*", "grim.*", "sha.*", "egm.*", "eigen.*coef", ".*gfc")) : null;
        int degree = 50;
        List<Set<String>> archives = List.of(new HashSet<>(), new HashSet<>());
        for (Kind kind : kinds) {
            if (kind == Kind.LEAPS && r.nextInt(6) > 0) { all.add(GOOD.get(kind).getFirst()); if (r.nextInt(3) > 0) continue; }
            for (int k = kind == Kind.WEATHER ? r.nextInt(3, 9) : r.nextInt(odd ? 0 : 1, worse && kind == Kind.BODIES ? 7 : 5); k > 0; k--) {
                boolean strange = odd && r.nextInt(4) == 0 && ODD.containsKey(kind);
                Known file = DataParity.pick(r, (strange ? ODD : GOOD).get(kind));
                if (kind == Kind.GRAVITY && only != null) {
                    List<Known> some = (strange ? ODD : GOOD).get(kind).stream().filter(f -> f.name.toLowerCase().matches(only)).toList();
                    if (!some.isEmpty()) file = DataParity.pick(x, some);
                    if (x.nextInt(4) == 0) file = new Known(file.name, damaged(x, file.content, true));
                    if (worse && x.nextBoolean()) file = new Known(file.name, wrong(x, file.content));
                    DataPlacesParity.saw("a gravity field in a folder with one format");
                }
                if (strange) DataPlacesParity.saw("a strange file");
                if (kind == Kind.WEATHER && odd && file.name.startsWith("S") && x.nextInt(worse ? 2 : 4) == 0) { file = new Known(file.name, revised(x, file.content)); DataPlacesParity.saw("space weather with other values for the same days"); }
                if (worse && kind == Kind.WEATHER && file.name.startsWith("DTC") && x.nextInt(4) == 0) file = new Known(file.name, impossible(x, file.content));
                if (!odd && kind == Kind.GRAVITY) {
                    // a strict set refuses what is not complete
                    int complete = COMPLETE.get(file.content);
                    if (complete < 2) continue;
                    degree = Math.min(degree, complete);
                }
                if (kind == Kind.BODIES) {
                    // Orekit reads all of them again for each date without a place
                    if (worse && file.content.length > 200_000) continue;
                    // those of which Orekit reads two at once
                    if (worse && x.nextInt(3) > 0) file = DataParity.pick(x, GOOD.get(kind).stream().filter(f -> f.name.matches("unxp000[012].405")).toList());
                    // which of two files counts depends on the dates that were asked for before in Orekit, unless they are the same
                    boolean change = odd && x.nextInt(worse ? 3 : 6) == 0;
                    if (change) file = new Known(file.name, worse && x.nextInt(4) == 0 ? swapped(x, file.content) : changed(x, file.content));
                    double[] span = span(file.content);
                    if (spans.stream().anyMatch(s -> s[0] <= span[1] && span[0] <= s[1] && !Arrays.equals(s, span))) continue;
                    if (spans.stream().anyMatch(s -> s[0] <= span[1] + 100 && span[0] <= s[1] + 100 && !Arrays.equals(s, span))) DataPlacesParity.saw("two ephemeris files less than 100 days from each other");
                    if (spans.stream().anyMatch(s -> Arrays.equals(s, span)) && change || changed.stream().anyMatch(s -> Arrays.equals(s, span))) continue;
                    if (change) changed.add(span);
                    if (spans.stream().anyMatch(s -> Arrays.equals(s, span)) && file.name.startsWith("inpop")) continue;
                    spans.add(span);
                    if (worse && x.nextInt(10) == 0) file = new Known(file.name, nonsense(x, file.content));
                }
                if (odd && r.nextInt(worse ? 4 : 8) == 0) { file = new Known(file.name, damaged(r, file.content, kind != Kind.BODIES)); DataPlacesParity.saw("a damaged file"); }
                if (kind == Kind.GRAVITY && file.name.toLowerCase().startsWith("egm") && greedy(file.content)) { DataPlacesParity.saw("a file left out, for which Orekit takes all memory"); continue; }
                if (kind == Kind.MAGNETIC && endless(file.content)) { DataPlacesParity.saw("a file left out, which Orekit would read for ever"); continue; }
                all.add(file);
            }
        }
        if (odd && x.nextInt(worse ? 4 : 8) == 0) {
            Files.write(at.resolve(DataParity.pick(x, List.of("0.zip", "z.zip", "sub.dir/0.zip"))), cut(x));
            DataPlacesParity.saw("an archive that is cut off");
        }
        List<List<Known>> packed = List.of(new ArrayList<>(), new ArrayList<>());
        List<double[]> whole = new ArrayList<>();
        records.add(whole);
        for (Known file : all) {
            String name = file.name;
            byte[] content = file.content;
            // a strict set refuses what is behind the end of the compressed data
            if (r.nextInt(worse ? 2 : 5) == 0) { name += ".gz"; content = odd ? DataParity.zipped(r, content) : plainly(content); }
            if (name.matches("(lnx|unx|inpop).*gz") && odd && x.nextInt(3) == 0) { content = Arrays.copyOf(content, x.nextInt(content.length / 2, content.length)); DataPlacesParity.saw("a compressed ephemeris file cut off"); }
            Known f = new Known(name, content);
            ByteBuffer ephemeris = name.matches("(lnx|unx|inpop|linux).*") ? unpacked(content) : null;
            if (ephemeris != null && size(ephemeris) > 10_000_000) { DataPlacesParity.saw("an ephemeris file left out, for whose records Orekit takes all memory"); continue; }
            int archive = r.nextInt(worse ? 4 : 12);
            if (archive < 2) { if (archives.get(archive).add(name)) packed.get(archive).add(f); } else {
                if (ephemeris != null) left(ephemeris, whole, ends);
                Path folder = at.resolve(r.nextInt(3) == 0 ? "sub.dir" : DataParity.pick(r, List.of(".", ".", "zerotide", "2008"))).normalize();
                Files.createDirectories(folder);
                Files.write(folder.resolve(name), content);
            }
        }
        for (int k = 0; k < 2; k++) if (!packed.get(k).isEmpty()) {
            ByteArrayOutputStream out = new ByteArrayOutputStream();
            try (var zip = new java.util.zip.ZipOutputStream(out)) { for (Known f : packed.get(k)) { zip.putNextEntry(new java.util.zip.ZipEntry(f.name)); zip.write(f.content); zip.closeEntry(); } }
            byte[] archive = out.toByteArray();
            // what Java hands on of a compressed file that is cut off in it would depend on its buffers, so that these are cut off between two files only
            if (worse && x.nextInt(2) == 0) { archive = Arrays.copyOf(archive, x.nextInt(2) == 0 || packed.get(k).stream().anyMatch(f -> f.name.endsWith(".gz")) ? inHeader(x, archive) : x.nextInt(archive.length / 3, archive.length)); DataPlacesParity.saw("an archive with data that is cut off"); }
            Files.write(at.resolve(k == 0 ? "a.zip" : "z.zip"), archive);
            leftIn(archive, whole, ends);
        }
        return new Folder(at, degree);
    }

    // wishes

    /** What was made of a context, as the classes for the weather are not in it. */
    static final class Weather {
        final DataProvidersManager manager;
        final Supplier<TimeScale> utc;
        CssiSpaceWeatherData observed;
        JB2008SpaceEnvironmentData indices;
        final MarshallSolarActivityFutureEstimation[] forecasts = new MarshallSolarActivityFutureEstimation[3];

        Weather(LazyLoadedDataContext context) { manager = context.getDataProvidersManager(); utc = () -> context.getTimeScales().getUTC(); }

        CssiSpaceWeatherData observed() {
            if (observed == null) {
                CssiSpaceWeatherData read = new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES, manager, utc.get());
                // without the lines at which the predictions begin there are no indices at all, but a null pointer
                read.getThreeHourlyKP(read.getMinDate());
                read.getAverageFlux(read.getMinDate());
                observed = read;
            }
            return observed;
        }

        JB2008SpaceEnvironmentData indices() {
            if (indices == null) indices = new JB2008SpaceEnvironmentData(JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_SOLFSMY, JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_DTC, manager, utc.get());
            return indices;
        }

        MarshallSolarActivityFutureEstimation forecast(int strength) {
            if (forecasts[strength] == null) forecasts[strength] = new MarshallSolarActivityFutureEstimation(MarshallSolarActivityFutureEstimation.DEFAULT_SUPPORTED_NAMES, MarshallSolarActivityFutureEstimation.StrengthLevel.values()[strength], manager, utc.get(),
                // with the second one Orekit keeps what lies between two dates, also if the later one came first
                100, 86400.0 * (strength == 1 ? 3000 : 31), strength == 1 ? 86400.0 * 1000 : 0, 86400.0 * 27);
            return forecasts[strength];
        }
    }

    record Set1(DataContext context, LazyLoadedDataContext frames, LazyLoadedDataContext bodies, Weather weather, List<double[]> spans, boolean strict, int degree, boolean own, double[] part, boolean worse, List<List<double[]>> records, List<double[]> ends) {
        /** The bodies as this set finds them, without what was asked for before. */
        CelestialBodies fresh() {
            LazyLoadedCelestialBodies fresh = new LazyLoadedCelestialBodies(bodies.getDataProvidersManager(), bodies.getTimeScales(), FramesFactory.getGCRF());
            if (own) fresh.addDefaultCelestialBodyLoader(OWN_BODIES);
            return fresh;
        }
    }

    static final String OWN_BODIES = "^(lnx|unx|inpop).*$";

    /** Other names than the usual ones, other formats first, coefficients that may be missing and another longest gap (s): the same as in {@code own} of the port. */
    static void own(LazyLoadedDataContext context, int gap) {
        DataProvidersManager manager = context.getDataProvidersManager();
        context.getTimeScales().addUTCTAIOffsetsLoader(new AGILeapSecondFilesLoader(AGILeapSecondFilesLoader.DEFAULT_SUPPORTED_NAMES, manager));
        context.getTimeScales().addUTCTAIOffsetsLoader(new TAIUTCDatFilesLoader("^tai.*$", manager));
        LazyLoadedFrames frames = context.getFrames();
        frames.addDefaultEOP2000HistoryLoaders("^finals2000A[.]all$", null, "^eopc04_.*$", null, null, null);
        frames.addDefaultEOP1980HistoryLoaders(null, null, null, null, null, null);
        frames.setEOPContinuityThreshold(gap);
        context.getCelestialBodies().addDefaultCelestialBodyLoader(OWN_BODIES);
        LazyLoadedGravityFields fields = context.getGravityFields();
        TimeScale tt = context.getTimeScales().getTT();
        fields.addPotentialCoefficientsReader(new EGMFormatReader("(?i)^.*egm.*$", true, true));
        fields.addPotentialCoefficientsReader(new ICGEMFormatReader("^.*[.]gfc$", true, tt));
        fields.addPotentialCoefficientsReader(new GRGSFormatReader("^grim.*$", true, tt));
    }


    static Object[] row(double... values) { return DoubleStream.of(values).boxed().toArray(); }

    static AbsoluteDate at(DateComponents day, double seconds) { return new AbsoluteDate(day, TimeScalesFactory.getTT()).shiftedBy(seconds); }

    static List<AbsoluteDate> dates(SplittableRandom r, int n, int from, int to) {
        return IntStream.range(0, n).mapToObj(i -> at(new DateComponents(DateComponents.MODIFIED_JULIAN_EPOCH, r.nextInt(from, to)), r.nextBoolean() ? 43167.816 : r.nextDouble(86400))).toList();
    }

    static Object[] words(List<AbsoluteDate> dates) { return dates.stream().flatMap(d -> Stream.<Object>of(d.getSeconds(), d.getAttoSeconds())).toArray(); }

    static String line(Object[] first, Object... more) { return DataPlacesParity.line(Stream.concat(Arrays.stream(first), Arrays.stream(more)).toArray()); }

    static Object[] o(Object... all) { return all; }

    static final Field[] WAVE = Stream.of("cPlus", "sPlus", "cMinus", "sMinus").map(n -> { try { Field f = OceanTidesWave.class.getDeclaredField(n); f.setAccessible(true); return f; } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); } }).toArray(Field[]::new);

    /** Counts how often there is weather for a date. */
    static void given(String what, Supplier<Double> value) {
        boolean there;
        try { there = !Double.isNaN(value.get()); } catch (OrekitException | OrekitIllegalStateException | OrekitIllegalArgumentException e) { there = false; }
        DataPlacesParity.saw(what + (there ? " for a date" : ", none for a date"));
    }

    static void orNone(CrdParity.Lines l, String name, Supplier<double[]> values) {
        Object[] row;
        try { row = row(values.get()); } catch (OrekitException e) { row = o("none"); }
        l.all.append(name);
        for (Object v : row) l.all.append('|').append(v instanceof Double x ? x.isNaN() ? "NaN" : Long.toHexString(Double.doubleToRawLongBits(x)) : v);
    }

    /** Without data for a date there are several kinds of exceptions. */
    static double[] orNaN(int n, Supplier<double[]> values) { try { return values.get(); } catch (OrekitException | OrekitIllegalStateException | OrekitIllegalArgumentException e) {
        if (e instanceof OrekitIllegalArgumentException a && a.getSpecifier() == OrekitMessages.OUT_OF_RANGE_SECONDS_NUMBER_DETAIL) throw new DateTimeException("no date");
        if (DataParity.kept) System.out.println("Orekit, no value: " + e); return IntStream.range(0, n).mapToDouble(i -> Double.NaN).toArray(); } }

    /** Asks a set for something, and writes what it says. The line for Rust is added before anything can go wrong. */
    static void wish(SplittableRandom r, Kind kind, Set1 set, int number, List<String> script, CrdParity.Lines l) throws ReflectiveOperationException {
        switch (kind) {
            case LEAPS -> {
                List<AbsoluteDate> dates = dates(r, 6, 36000, 62000);
                script.add(line(o("utc", number), words(dates)));
                TimeScale utc = set.context.getTimeScales().getUTC();
                l.add("utc");
                for (AbsoluteDate d : dates) { TimeOffset x = utc.offsetFromTAI(d); l.all.append('|').append(x.getSeconds()).append('|').append(x.getAttoSeconds()); }
            }
            case EARTH -> {
                IERSConventions c = CONVENTIONS[r.nextInt(3)];
                int year = List.of(1996, 2003, 2010).get(c.ordinal());
                boolean tides = r.nextBoolean();
                if (r.nextInt(3) == 0) {
                    int id = List.of(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11).get(r.nextInt(11));
                    // these have no corrections
                    boolean bare = id <= 2 || id >= 10 || (id == 3 || id == 4) && c == IERSConventions.IERS_1996 && r.nextInt(4) == 0;
                    script.add(DataPlacesParity.line("frame", number, id == 11 ? 1996 : year, bare ? "none" : tides ? "tides" : "simple", id));
                    Frames f = set.context.getFrames();
                    // the tree of the port needs the leap seconds
                    if (bare) set.frames.getTimeScales().getUTC(); else history(set, c, tides);
                    Frame frame = switch (id) {
                        case 1 -> f.getEME2000();
                        case 2 -> c == IERSConventions.IERS_1996 ? f.getMOD(false) : f.getMOD(c);
                        case 3 -> bare ? f.getTOD(false) : f.getTOD(c, !tides);
                        case 4 -> bare ? f.getGTOD(false) : f.getGTOD(c, !tides);
                        case 5 -> f.getITRFEquinox(c, !tides);
                        case 6 -> f.getCIRF(c, !tides);
                        case 7 -> f.getTIRF(c, !tides);
                        case 8 -> f.getITRF(c, !tides);
                        case 9 -> f.getPZ9011(c, !tides);
                        case 10 -> f.getEcliptic(c);
                        default -> f.getVeis1950();
                    };
                    l.add("frame", frame.getName(), frame.isPseudoInertial());
                    return;
                }
                List<AbsoluteDate> dates = tides ? List.of() : dates(r, 5, 54000, 60000);
                script.add(line(o("earth", number, year, tides ? "tides" : "simple"), words(dates)));
                EOPHistory h = history(set, c, tides);
                for (EOPEntry e : h.getEntries()) l.add("day", e.getDate(), e.getITRFType().getYear(), e.getUT1MinusUTC(), e.getLOD(), e.getX(), e.getY(), e.getXRate(), e.getYRate(), e.getDx(), e.getDy(), e.getDdPsi(), e.getDdEps());
                for (AbsoluteDate d : dates) l.add("at", h.getUT1MinusUTC(d), h.getPoleCorrection(d).getXp(), h.getPoleCorrection(d).getYp());
            }
            case GRAVITY -> {
                int degree = Math.min(set.degree, DataParity.pick(r, DEGREES)), order = r.nextInt(3) > 0 ? degree : r.nextInt(degree + 2);
                boolean normalized = r.nextBoolean(), constant = r.nextInt(3) == 0;
                List<AbsoluteDate> dates = dates(r, constant ? 1 : 3, 45000, 60000);
                script.add(line(o("gravity", number, degree, order, normalized ? "normalized" : "plain"), words(dates)));
                GravityFields f = set.context.getGravityFields();
                AbsoluteDate frozen = dates.getFirst();
                if (normalized) {
                    var p = constant ? f.getConstantNormalizedProvider(degree, order, frozen) : f.getNormalizedProvider(degree, order);
                    l.add("gravity", tides(p.getTideSystem()), p.getMaxDegree(), Math.min(p.getMaxDegree(), p.getMaxOrder()), p.getAe(), p.getMu());
                    for (AbsoluteDate d : dates) { var h = p.onDate(constant ? AbsoluteDate.J2000_EPOCH : d); field(l, p.getMaxDegree(), p.getMaxOrder(), h::getNormalizedCnm, h::getNormalizedSnm); }
                } else {
                    var p = constant ? f.getConstantUnnormalizedProvider(degree, order, frozen) : f.getUnnormalizedProvider(degree, order);
                    l.add("gravity", tides(p.getTideSystem()), p.getMaxDegree(), Math.min(p.getMaxDegree(), p.getMaxOrder()), p.getAe(), p.getMu());
                    for (AbsoluteDate d : dates) { var h = p.onDate(constant ? AbsoluteDate.J2000_EPOCH : d); field(l, p.getMaxDegree(), p.getMaxOrder(), h::getUnnormalizedCnm, h::getUnnormalizedSnm); }
                }
            }
            case TIDES -> {
                int degree = r.nextInt(3) == 0 ? r.nextInt(2, 11) : DataParity.pick(r, List.of(2, 4, 6, 7, 8)), order = r.nextInt(4) > 0 ? degree : r.nextInt(degree + 1);
                script.add(DataPlacesParity.line("tides", number, degree, order));
                for (OceanTidesWave w : set.context.getGravityFields().getOceanTidesWaves(degree, order)) {
                    l.add("wave", w.getDoodson());
                    double[][][] terms = new double[4][][];
                    for (int k = 0; k < 4; k++) terms[k] = (double[][]) WAVE[k].get(w);
                    for (int n = 0; n <= w.getMaxDegree(); n++) for (int m = 0; m <= Math.min(n, w.getMaxOrder()); m++) for (int k = 0; k < 4; k++) number(l, terms[k][n][m]);
                }
            }
            case MAGNETIC -> {
                boolean igrf = r.nextBoolean();
                double year = r.nextInt(3) == 0 ? r.nextInt(1895, 2035) : r.nextDouble(1995, 2027);
                List<GeodeticPoint> points = IntStream.range(0, 4).mapToObj(i -> new GeodeticPoint(r.nextDouble(-1.5, 1.5), r.nextDouble(-3.1, 3.1), r.nextDouble(-1000, 800_000))).toList();
                script.add(line(o("magnetic", number, igrf ? "igrf" : "wmm", year), points.stream().flatMap(p -> Stream.<Object>of(p.getLatitude(), p.getLongitude(), p.getAltitude())).toArray()));
                GeoMagneticField f = igrf ? set.context.getGeoMagneticFields().getIGRF(year) : set.context.getGeoMagneticFields().getWMM(year);
                for (GeodeticPoint p : points) l.add("magnetic", row(MagneticParity.row(f.calculateField(p.getLatitude(), p.getLongitude(), p.getAltitude()))));
            }
            case BODIES -> {
                if (r.nextInt(4) == 0) {
                    script.add(DataPlacesParity.line("constants", number, "AU", "EMRAT", "CLIGHT", "DENUM", "FORMAT", "nothing"));
                    OrekitException last = null;
                    for (String names : set.own ? List.of(OWN_BODIES) : List.of(JPLEphemeridesLoader.DEFAULT_DE_SUPPORTED_NAMES, JPLEphemeridesLoader.DEFAULT_DE_2021_SUPPORTED_NAMES, JPLEphemeridesLoader.DEFAULT_INPOP_SUPPORTED_NAMES)) try {
                        var loader = new JPLEphemeridesLoader(names, JPLEphemeridesLoader.EphemerisType.SUN, set.bodies.getDataProvidersManager(), set.bodies.getTimeScales(), set.bodies.getFrames().getGCRF(), set.bodies.getCelestialBodies());
                        double au = loader.getLoadedAstronomicalUnit();
                        loader.loadCelestialBody(CelestialBodyFactory.SUN);
                        l.add("constants", au, loader.getLoadedEarthMoonMassRatio());
                        for (String name : BODIES) number(l, set.context.getCelestialBodies().getBody(name).getGM());
                        for (String name : List.of("AU", "EMRAT", "CLIGHT", "DENUM", "FORMAT", "nothing")) number(l, loader.getLoadedConstant(name));
                        return;
                    } catch (OrekitException e) { last = e; }
                    throw last;
                }
                int body = r.nextInt(11);
                double[] span = set.spans.isEmpty() ? new double[] {2.45e6, 2.4501e6} : DataParity.pick(r, set.spans);
                // also near the ends of a file and outside
                List<double[]> places = set.records.stream().filter(p -> !p.isEmpty()).map(List::getLast).toList();
                // more often in the last record before the damage
                List<AbsoluteDate> dates = IntStream.range(0, set.worse ? 2 : 5).mapToObj(i -> set.worse && !places.isEmpty() && r.nextBoolean() ? AbsoluteDate.createJDDate((int) DataParity.pick(r, places)[0], r.nextDouble() * 34 * 86400, TimeScalesFactory.getTDB()) : AbsoluteDate.createJDDate((int) (r.nextInt(5) > 0 ? span[0] + r.nextDouble() * (span[1] - span[0]) : span[r.nextInt(2)] + r.nextDouble(-20, 20)), r.nextBoolean() ? 0 : r.nextDouble(86400), TimeScalesFactory.getTDB())).filter(d -> !between(set, d)).filter(d -> set.part == null || set.part[0] <= day(d) && day(d) <= set.part[1]).toList();
                script.add(line(o("body", number, body), words(dates)));
                CelestialBody b = set.context.getCelestialBodies().getBody(BODIES[body]);
                Frame gcrf = FramesFactory.getGCRF();
                for (AbsoluteDate d : dates) {
                    l.add("body", row(place(set, b, body, d, span[0])));
                }
                if (!set.worse && set.part == null && span[1] - span[0] > 40) {
                    // exactly where a piece begins, in both scales that files have: which one is it to the last digit of a date? Asked for before all others, since the last piece in memory is not used at its start (F441)
                    SplittableRandom e = Seeds.random(dates.isEmpty() ? body : dates.getFirst().getSeconds());
                    List<AbsoluteDate> starts = Stream.<TimeScale>of(TimeScalesFactory.getTDB(), TimeScalesFactory.getTCB()).map(scale -> {
                        AbsoluteDate record = AbsoluteDate.createJDDate((int) span[0] + 32 * e.nextInt((int) (span[1] - span[0]) / 32 - 1), span[0] % 1 * 86400, scale);
                        return new AbsoluteDate(record, new TimeOffset(86400L * 4 * e.nextInt(1, 8), 0L), scale);
                    }).toList();
                    for (AbsoluteDate d : starts) {
                        double[] row = orNaN(6, () -> state(set.fresh().getBody(BODIES[body]), d, gcrf));
                        // whether there is a place is seen above
                        if (Double.isNaN(row[0])) { DataPlacesParity.saw("the begin of a piece that is known only after other dates left out"); continue; }
                        script.add(line(o("body", number, body), words(List.of(d))));
                        l.add("-");
                        l.add("body", row(row));
                        DataPlacesParity.saw("a date at which a piece of an ephemeris begins");
                    }
                }
            }
            case WEATHER -> {
                switch (r.nextInt(3)) {
                    case 0 -> {
                        List<AbsoluteDate> dates = Stream.concat(dates(r, 6, 58600, 59400).stream(), dates(r, 6, 36100, 36120).stream()).toList();
                        script.add(line(o("observed", number), words(dates)));
                        CssiSpaceWeatherData w = set.weather.observed();
                        for (AbsoluteDate d : dates) {
                            given("observed weather", () -> w.getDailyFlux(d));
                            l.add("observed");
                            orNone(l, "", () -> new double[] {w.getDailyFlux(d), w.getAverageFlux(d), w.getAp(d)[0]});
                            orNone(l, "", () -> new double[] {w.getInstantFlux(d), w.getMeanFlux(d), w.getThreeHourlyKP(d), w.get24HoursKp(d)});
                        }
                    }
                    case 1 -> {
                        List<AbsoluteDate> dates = dates(r, 12, 52990, 54110);
                        script.add(line(o("indices", number), words(dates)));
                        JB2008SpaceEnvironmentData w = set.weather.indices();
                        for (AbsoluteDate d : dates) { l.add("indices"); given("indices", () -> w.getY10(d)); orNone(l, "", () -> new double[] {w.getF10(d), w.getF10B(d), w.getS10(d), w.getS10B(d), w.getXM10(d), w.getXM10B(d), w.getY10(d), w.getY10B(d), w.getDSTDTC(d)}); }
                    }
                    default -> {
                        List<AbsoluteDate> dates = dates(r, 10, 54800, 62000);
                        int strength = r.nextInt(3);
                        script.add(line(o("forecast", number, strength), words(dates)));
                        MarshallSolarActivityFutureEstimation w = set.weather.forecast(strength);
                        for (AbsoluteDate d : dates) {
                            given("a forecast", () -> w.getInstantFlux(d));
                            l.add("forecast", row(orNaN(1, () -> new double[] {w.getInstantFlux(d)})[0], orNaN(1, () -> new double[] {w.getAp(d)[3]})[0], orNaN(1, () -> new double[] {w.getAverageFlux(d)})[0]));
                            try { DateComponents f = w.getFileDate(d); l.all.append('|').append(f.getYear()).append('|').append(f.getMonth()).append('|').append(f.getDay()); } catch (OrekitException e) { l.all.append("|none"); }
                        }
                    }
                }
            }
        }
    }

    static double[] state(CelestialBody body, AbsoluteDate d, Frame frame) {
        PVCoordinates pv = body.getPVCoordinates(d, frame);
        var p = pv.getPosition();
        var v = pv.getVelocity();
        double[] row = {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()};
        if (!Arrays.stream(row).allMatch(Double::isFinite)) throw new Beyond();
        return row;
    }

    /** A place too far away for any number, as other bytes than coefficients were read. Infinite numbers are no numbers after a rotation, even one by nothing, which the port leaves out. */
    static final class Beyond extends RuntimeException { }

    /** Without any day it is an error in a strict set. */
    static EOPHistory history(Set1 set, IERSConventions c, boolean tides) {
        EOPHistory h = set.context.getFrames().getEOPHistory(c, !tides);
        if (set.strict && h.getEntries().isEmpty()) throw new OrekitException(OrekitMessages.NO_DATA_IN_FILE, "any file");
        return h;
    }

    static void number(CrdParity.Lines l, double x) { l.all.append('|').append(Double.isNaN(x) ? "NaN" : Long.toHexString(Double.doubleToRawLongBits(x))); }

    static String tides(TideSystem s) { return switch (s) { case TIDE_FREE -> "TideFree"; case ZERO_TIDE -> "ZeroTide"; default -> "Unknown"; }; }

    interface Coefficients { double at(int n, int m); }

    static void field(CrdParity.Lines l, int degree, int order, Coefficients c, Coefficients s) {
        l.add("at");
        for (int n = 0; n <= degree; n++) for (int m = 0; m <= Math.min(n, order); m++) { number(l, c.at(n, m)); number(l, s.at(n, m)); }
    }

    /** An ephemeris file with other dates in its header. */
    static byte[] dated(byte[] file, double from, double to) {
        ByteBuffer b = ByteBuffer.wrap(file.clone());
        b.putDouble(2652, from);
        b.putDouble(2660, to);
        return b.array();
    }

    /** Sets made by hand for what random ones hardly ever show: one or two places, and what is asked for. */
    static TimeFilesParity.Outcome byHand(int i) {
        SplittableRandom r = Seeds.random(131_000_000_000L + i);
        Path root = DataParity.TREES.resolve("set" + i);
        try {
            LazyLoadedDataContext context = new LazyLoadedDataContext();
            CrdParity.Lines l = new CrdParity.Lines();
            List<String> script = new ArrayList<>();
            List<double[]> spans = new ArrayList<>(), whole = new ArrayList<>(), ends = new ArrayList<>();
            Map<String, byte[]> files = new TreeMap<>();
            int kind = (i - HAND) % 4, degree = DataParity.pick(r, List.of(20, 21, 50));
            files.put("one/tai-utc.dat", GOOD.get(Kind.LEAPS).getFirst().content);
            String name = kind == 3 ? "unxp0003.405" : "unxp0000.405";
            byte[] good = ephemeris(name);
            double start = span(good)[0];
            int size = size(unpacked(good));
            double from = start, to = start + 128;
            switch (kind) {
                case 0 -> {
                    // little more than the header of a gravity field, with a date that is impossible or not, before a good one
                    List<Known> dated = GOOD.get(Kind.GRAVITY).stream().filter(f -> f.name.matches(".*gfc|eigen.*coef") && text(f).anyMatch(DataSetParity::isDated) && COMPLETE.get(f.content) >= 20).toList();
                    Known f = DataParity.pick(r, dated);
                    List<String> lines = text(f).toList();
                    int data = IntStream.range(0, lines.size()).filter(k -> lines.get(k).matches("(gfct?|GRCO\\w+)\\s+\\d+.*")).findFirst().getAsInt();
                    List<String> some = new ArrayList<>(lines.subList(0, data + r.nextInt(1, 5)));
                    // without the remarks, which could be coefficients by their length
                    if (f.name.endsWith("gfc")) some.removeIf(t -> !t.matches("(product_type|format|\\w*gravity_constant|radius|max_degree|errors|norm|tide_system|end_of_head|gfc).*"));
                    String line = DataParity.pick(r, lines.stream().filter(DataSetParity::isDated).toList());
                    some.add(r.nextInt(3) == 0 ? line : line.replaceFirst("\\b([12]\\d{3})\\d{4}\\b", "$1" + DataParity.pick(r, List.of("1301", "0230", "0000", "0631"))));
                    files.put("one/" + f.name, String.join("\n", some).getBytes(StandardCharsets.UTF_8));
                    Known other = DataParity.pick(r, GOOD.get(Kind.GRAVITY).stream().filter(g -> COMPLETE.get(g.content) >= degree).toList());
                    files.put("two/" + other.name, other.content);
                }
                case 1 -> {
                    // a file that is enough for some dates without the damaged one behind it, but not for the first date that is asked for
                    files.put("one/sub.dir/unxp0000.405", Arrays.copyOf(dated(good, start, start + 96), 5 * size));
                    files.put("one/unxp0000.405.gz", cutZipped(dated(good, start, start + r.nextInt(33, 46)), r.nextInt(2)));
                    to = start + 40;
                }
                case 2 -> {
                    // the last record before the damage ends before it begins, and another damaged file ends before all dates
                    byte[] file = good.clone();
                    int end = r.nextInt(50, 62);
                    ByteBuffer.wrap(file).putDouble(4 * size + 8, start + end);
                    files.put("one/sub.dir/unxp0000.405.gz", cutZipped(file, 3));
                    files.put("one/unxp0000.405.gz", cutZipped(dated(good, start - 500, start + end - 100 + r.nextInt(64 - end)), 0));
                    to = start + 20;
                    if ((i - HAND) % 8 == 6) {
                        // nothing is cut off, and the last record ends before it begins, mostly so long before that Orekit never takes it
                        files.clear();
                        files.put("one/tai-utc.dat", GOOD.get(Kind.LEAPS).getFirst().content);
                        file = good.clone();
                        ByteBuffer.wrap(file).putDouble(5 * size + 8, r.nextBoolean() ? 0 : start + 96 - r.nextInt(1, 200));
                        files.put("one/unxp0000.405", file);
                        from = start + 60;
                        to = start + 128;
                    }
                }
                default -> {
                    // Orekit does not come to the damage if a record before it is too late already, so that the file counts as loaded
                    int left = r.nextInt(3, 8);
                    byte[] file = good.clone();
                    ByteBuffer.wrap(file).putDouble((2 + left) * size + 8 * r.nextInt(2), Double.NaN);
                    if (r.nextBoolean()) files.put("one/" + name, file); else files.put("one/" + name + ".gz", cutZipped(good, left));
                    // the constants come from another file, and Orekit counts that as loaded in any case
                    files.put("one/a/unxp0002.405", ephemeris("unxp0002.405"));
                    to = start + 32 * (left - 1) - 51;
                }
            }
            for (var f : files.entrySet()) {
                Path path = root.resolve(f.getKey());
                Files.createDirectories(path.getParent());
                Files.write(path, f.getValue());
                if (!f.getKey().contains("unxp")) continue;
                left(unpacked(f.getValue()), whole, ends);
            }
            for (String place : List.of("one", "two")) if (Files.exists(root.resolve(place))) {
                context.getDataProvidersManager().addProvider(new DirectoryCrawler(root.resolve(place).toFile()));
                script.add(DataPlacesParity.line("path", root.resolve(place)));
                l.add("-");
            }
            script.add(DataPlacesParity.line("set", "like Orekit", ""));
            l.add("-");
            spans.add(new double[] {start, start + 128});
            Set1 set = new Set1(context, context, context, new Weather(context), spans, false, degree, false, null, true, List.of(whole), ends);
            if (kind == 0) {
                AbsoluteDate d = AbsoluteDate.J2000_EPOCH.shiftedBy(r.nextInt(100_000_000));
                script.add(line(o("gravity", 0, degree, degree, "normalized"), words(List.of(d))));
                l.add("-");
                try {
                    var p = context.getGravityFields().getNormalizedProvider(degree, degree);
                    CrdParity.Lines given = new CrdParity.Lines();
                    given.add("gravity", tides(p.getTideSystem()), p.getMaxDegree(), Math.min(p.getMaxDegree(), p.getMaxOrder()), p.getAe(), p.getMu());
                    var h = p.onDate(d);
                    field(given, p.getMaxDegree(), p.getMaxOrder(), h::getNormalizedCnm, h::getNormalizedSnm);
                    l.all.append(given.all);
                    DataPlacesParity.saw("a gravity field behind a short file");
                } catch (RuntimeException e) {
                    if (!(e instanceof LocalizedException)) {
                        // the port has an error or goes on
                        DataPlacesParity.saw("a short gravity field file with which Orekit breaks off");
                        l.all.setLength(l.all.length() - 2);
                        script.removeLast();
                        return compare(i, script, l);
                    }
                    l.add("error");
                    DataPlacesParity.saw("a short gravity field file that ends the search");
                }
            } else for (int k = 0; k < 4; k++) {
                int body = r.nextInt(11);
                AbsoluteDate d = AbsoluteDate.createJDDate((int) start, r.nextDouble(from - start, to - start) * 86400 + 43200, TimeScalesFactory.getTDB());
                script.add(line(o("body", 0, body), words(List.of(d))));
                l.add("-");
                CelestialBody b = context.getCelestialBodies().getBody(BODIES[body]);
                double[] row = kind == 3 ? orNaN(6, () -> state(b, d, FramesFactory.getGCRF())) : place(set, b, body, d, start);
                l.add("body", row(row));
                DataPlacesParity.saw(Double.isNaN(row[0]) ? "no place in a set made by hand" : "a place in a set made by hand");
            }
            if (kind != 1 && kind != 2) { script.add(DataPlacesParity.line("loaded", 0)); l.add("-"); l.add("loaded", context.getDataProvidersManager().getLoadedDataNames().toArray()); }
            return compare(i, script, l);
        } catch (IOException e) { throw new UncheckedIOException(e); } finally { if (!DataParity.kept) DataParity.clear(root); }
    }

    static Stream<String> text(Known file) { return new String(file.content, StandardCharsets.UTF_8).lines(); }

    static boolean isDated(String line) { return line.matches("(gfct|trnd|dot|asin|acos|GRDOTA).*\\b[12]\\d{7}\\b.*"); }

    static TimeFilesParity.Outcome compare(int i, List<String> script, CrdParity.Lines l) {
        if (DataParity.kept) {
            // each question with both answers, for looking at them
            String[] want = l.all.toString().split("\n-", -1), got = RustDataSet.session(script).split("\n-", -1);
            for (int k = 0; k < script.size(); k++) {
                boolean same = new String(DataPlacesParity.plain(got[k + 1]), StandardCharsets.UTF_8).equals(want[k + 1]);
                System.out.println((same ? "same " : "DIFF ") + script.get(k).replace('\0', ' '));
                if (!same || want[k + 1].contains("\nerror")) System.out.println("   Orekit " + want[k + 1].lines().limit(6).map(x -> x.substring(0, Math.min(300, x.length()))).toList() + "\n   Rust   " + got[k + 1].lines().limit(6).map(x -> x.substring(0, Math.min(300, x.length()))).toList());
            }
        }
        return TimeFilesParity.compare("set " + i, List.of(), () -> DataPlacesParity.plain(l.all.toString()), () -> DataPlacesParity.plain(RustDataSet.session(script)));
    }

    static TimeFilesParity.Outcome wishes(int i, boolean strict) {
        SplittableRandom r = Seeds.random(128_000_000L + i), x = Seeds.random(129_000_000_000L + i);
        Path root = DataParity.TREES.resolve("set" + i);
        List<String> script = new ArrayList<>();
        CrdParity.Lines l = new CrdParity.Lines();
        List<Set1> sets = new ArrayList<>();
        try {
            Set<Kind> kinds = EnumSet.of(Kind.LEAPS);
            boolean worse = i >= WORSE;
            if (worse) kinds.add(worse(i)); else for (int k = r.nextInt(1, 3); k > 0; k--) kinds.add(Kind.values()[r.nextInt(7)]);
            int several = r.nextInt(worse ? 20 : 4) == 0 ? r.nextInt(2, 4) : 1;
            for (int s = 0; s < several; s++) {
                LazyLoadedDataContext context = new LazyLoadedDataContext();
                List<double[]> spans = new ArrayList<>(), changed = new ArrayList<>();
                // of the ephemerides in each place
                List<List<double[]>> records = new ArrayList<>();
                // the last date that is left of each of them, and that of the whole file
                List<double[]> ends = new ArrayList<>();
                int degree = 50;
                // first of all, after all others, or in the last folder: Orekit looks for the constants of the ephemerides before all else, and an archive that ends too early behind them is an error then
                int where = worse && x.nextInt(3) > 0 ? x.nextInt(6) : 9;
                Kind damaged = worse ? worse(i) : null;
                List<double[]> all = spans;
                Consumer<Path> behind = path -> {
                    try {
                        byte[] archive = cutBehind(x, damaged, all, changed, records, ends);
                        if (archive == null) return;
                        Files.createDirectories(path.getParent());
                        Files.write(path, archive);
                    } catch (IOException e) { throw new UncheckedIOException(e); }
                    if (path.getParent() != root) return;
                    context.getDataProvidersManager().addProvider(new ZipJarCrawler(path.toFile()));
                    script.add(DataPlacesParity.line("path", path));
                    l.add("-");
                };
                if (worse && kinds.contains(Kind.BODIES) && x.nextInt(5) == 0) {
                    Path ahead = root.resolve("set" + s + "ahead");
                    int kind = x.nextInt(3);
                    ahead(x, ahead, kind, spans, records, ends);
                    context.getDataProvidersManager().addProvider(new DirectoryCrawler(ahead.toFile()));
                    script.add(DataPlacesParity.line("path", ahead));
                    l.add("-");
                    if (kind == 1) where = 10;
                }
                if (where == 10) {
                    Path archive = root.resolve("set" + s + "refused.zip");
                    Files.write(archive, namesCut(x, spans, records, ends));
                    context.getDataProvidersManager().addProvider(new ZipJarCrawler(archive.toFile()));
                    script.add(DataPlacesParity.line("path", archive));
                    l.add("-");
                }
                if (where == 0) behind.accept(root.resolve("set" + s + "first.zip"));
                for (int k = r.nextInt(3); k >= 0; k--) {
                    Folder f = folder(r, root.resolve("set" + s + "place" + k), kinds, !strict, worse, spans, changed, records, ends);
                    context.getDataProvidersManager().addProvider(new DirectoryCrawler(f.path.toFile()));
                    script.add(DataPlacesParity.line("path", f.path));
                    l.add("-");
                    degree = Math.min(degree, f.degree);
                    if (kinds.contains(Kind.BODIES) && !worse) break;
                }
                if (where == 1 || where == 2) behind.accept(root.resolve("set" + s + "last.zip"));
                if (where > 2 && where < 9) behind.accept(root.resolve("set" + s + "place0").resolve("zz.zip"));
                if (!strict && x.nextInt(4) == 0) {
                    Path archive = root.resolve("set" + s + "cut.zip");
                    Files.write(archive, cut(x));
                    context.getDataProvidersManager().addProvider(new ZipJarCrawler(archive.toFile()));
                    script.add(DataPlacesParity.line("path", archive));
                    l.add("-");
                    DataPlacesParity.saw("a place that is an archive cut off");
                }
                boolean gegout = r.nextInt(4) == 0;
                if (gegout) context.getGravityFields().configureOceanLoadDeformationCoefficients(OceanLoadDeformationCoefficients.GEGOUT);
                boolean own = r.nextInt(4) == 0;
                double[] part = null;
                if (own) {
                    // the longest gap is five days if nothing else is said
                    int gap = DataParity.pick(r, List.of(86399, 86400, 5 * 86400, 400 * 86400, 40000 * 86400));
                    own(context, gap);
                    List<Object> words = new ArrayList<>(List.of("set", strict ? "strict" : "like Orekit", gegout ? "gegout" : "", "own", gap));
                    if (r.nextBoolean() && !spans.isEmpty()) {
                        double[] span = DataParity.pick(r, spans);
                        double from = r.nextDouble(span[0], span[1]);
                        part = new double[] {from, r.nextDouble(from, span[1])};
                        for (double day : part) { AbsoluteDate d = AbsoluteDate.createJDDate((int) day, day % 1 * 86400, TimeScalesFactory.getTDB()); words.add(d.getSeconds()); words.add(d.getAttoSeconds()); }
                        // what is asked for has to be well inside
                        part = new double[] {part[0] + 1e-3, part[1] - 1e-3};
                        spans = new ArrayList<>(List.of(part));
                        DataPlacesParity.saw("a set with a part of the ephemerides");
                    }
                    script.add(DataPlacesParity.line(words.toArray()));
                    DataPlacesParity.saw("a set with own names");
                } else script.add(DataPlacesParity.line("set", strict ? "strict" : "like Orekit", gegout ? "gegout" : ""));
                l.add("-");
                sets.add(new Set1(context, context, context, new Weather(context), spans, strict, degree, own, part, worse, records, ends));
            }
            if (several > 1) {
                int[] of = r.ints(6, 0, several).toArray();
                DataContext mixed = new CompositeDataContext(sets.get(of[0]).context.getTimeScales(), sets.get(of[1]).context.getFrames(), sets.get(of[2]).context.getCelestialBodies(), sets.get(of[3]).context.getGravityFields(), sets.get(of[4]).context.getGeoMagneticFields());
                script.add(DataPlacesParity.line("mix", of[0], of[1], of[2], of[3], of[4], of[5]));
                l.add("-");
                sets.add(new Set1(mixed, sets.get(of[1]).frames, sets.get(of[2]).bodies, sets.get(of[5]).weather, sets.get(of[2]).spans, strict, sets.get(of[3]).degree, sets.get(of[2]).own, sets.get(of[2]).part, worse, sets.get(of[2]).records, sets.get(of[2]).ends));
                DataPlacesParity.saw("a mixed set");
            }
            List<Kind> wanted = List.copyOf(kinds);
            for (int k = r.nextInt(2, 9); k > 0; k--) {
                int s = r.nextInt(sets.size());
                Kind kind = r.nextInt(12) == 0 ? Kind.values()[r.nextInt(7)] : DataParity.pick(r, wanted);
                int start = l.all.length(), lines = script.size();
                l.add("-");
                int before = l.all.length();
                try { wish(r, kind, sets.get(s), s, script, l); DataPlacesParity.saw(kind + " given"); } catch (RuntimeException e) {
                    boolean unmarked = e instanceof NullPointerException && Arrays.stream(e.getStackTrace()).anyMatch(t -> t.getClassName().endsWith("CssiSpaceWeatherData"));
                    if (unmarked && strict) {
                        // a strict set takes the end of the file for the lines at which the predictions begin
                        DataPlacesParity.saw("weather without the beginning of the predictions, which only a strict set takes");
                        l.all.setLength(start);
                        script.subList(lines, script.size()).clear();
                        return compare(i, script, l);
                    }
                    if (e instanceof Beyond) {
                        DataPlacesParity.saw("a place beyond all numbers left out");
                        l.all.setLength(start);
                        script.subList(lines, script.size()).clear();
                        continue;
                    }
                    if (!(e instanceof LocalizedException || unmarked)) {
                        // a file with which its reader breaks off, so that no other file is read; what was before is compared
                        DataPlacesParity.saw(kind + ", Orekit breaks off with " + e.getClass().getSimpleName());
                        l.all.setLength(start);
                        script.subList(lines, script.size()).clear();
                        return compare(i, script, l);
                    }
                    if (DataParity.kept) System.out.println("Orekit: " + e);
                    // Rust says that there is an error before any values
                    l.all.setLength(before);
                    l.add("error");
                    DataPlacesParity.saw(kind + " with an error");
                }
            }
            if (!kinds.contains(Kind.BODIES)) for (int s = 0; s < several; s++) { script.add(DataPlacesParity.line("loaded", s)); l.add("-"); l.add("loaded", sets.get(s).bodies.getDataProvidersManager().getLoadedDataNames().toArray()); }
            return compare(i, script, l);
        } catch (IOException | ReflectiveOperationException e) { throw new IllegalStateException(e); } finally { if (!DataParity.kept) DataParity.clear(root); }
    }

    /** {@code DataSetParity 1000 17} runs only case 17 (or several, if there are more numbers), with the answers of both, and leaves the files in {@code target/data-parity}; {@code DataSetParity 1000 damaged} runs only those with many damaged files, {@code DataSetParity 1000 damaged bodies} only those of them with ephemerides. */
    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 6000;
        data = Setup.orekitData();
        Files.createDirectories(DataParity.TREES);
        files();
        COMPLETE.forEach((content, degree) -> GOOD.get(Kind.GRAVITY).stream().filter(f -> f.content == content).forEach(f -> System.out.println("  " + f.name + " is complete up to degree " + degree)));
        boolean damaged = args.length > 1 && args[1].equals("damaged");
        if (args.length > 1 && !damaged) {
            // nothing may be left of a run before
            for (String i : List.of(args).subList(1, args.length)) if (Files.exists(DataParity.TREES.resolve("set" + i))) DataParity.clear(DataParity.TREES.resolve("set" + i));
            DataParity.kept = true;
            TimeFilesParity.report("chosen sets", Arrays.stream(args).skip(1).map(Integer::parseInt).map(i -> i >= HAND ? byHand(i) : wishes(i, i >= 1_000_000 && i < WORSE)));
            System.out.println(TimeFilesParity.failures == 0 ? "ALL IDENTICAL" : "VALUES DIFFER");
            System.exit(TimeFilesParity.failures == 0 ? 0 : 1);
        }
        if (!damaged) TimeFilesParity.report("sets", IntStream.range(0, n).parallel().mapToObj(i -> wishes(i, false)));
        if (!damaged) TimeFilesParity.report("strict sets of good files", IntStream.range(1_000_000, 1_000_000 + n / 3).parallel().mapToObj(i -> wishes(i, true)));
        if (!damaged) TimeFilesParity.report("sets made by hand", IntStream.range(HAND, HAND + n / 5).parallel().mapToObj(i -> byHand(i)));
        TimeFilesParity.report("sets with many damaged files", IntStream.range(WORSE, WORSE + n).filter(i -> !damaged || args.length < 3 || worse(i).name().equalsIgnoreCase(args[2])).parallel().mapToObj(i -> wishes(i, false)));
        DataParity.clear(DataParity.TREES);
        System.out.println("  " + DataPlacesParity.SEEN);
        System.out.println(TimeFilesParity.failures == 0 ? "ALL IDENTICAL" : "VALUES DIFFER");
        System.exit(TimeFilesParity.failures == 0 ? 0 : 1);
    }
}
