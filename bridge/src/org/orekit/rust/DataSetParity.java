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
        // a line with a point that is no number, and with less numbers than it should have: the first is an end for all files, but the second is found before it
        ODD.computeIfAbsent(Kind.EARTH, k -> new ArrayList<>()).add(new Known("finals2000A.data", new String(GOOD.get(Kind.EARTH).getFirst().content, StandardCharsets.UTF_8).replaceFirst("(?m)^(.{18}).{9}(.{10}).{9}", "$1    .    $2         ").getBytes(StandardCharsets.UTF_8)));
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
            // the start only to before the first date of the file: in a gap between two records Orekit goes on with the one before, as in one between two files (NEW-8)
            default -> { int at = size * (2 + r.nextInt(records)); if (r.nextBoolean()) b.putDouble(at, b.getDouble(2652) - r.nextInt(1, 41)); else b.putDouble(at + 8, b.getDouble(at + 8) + r.nextInt(-40, 41)); }
        }
        DataPlacesParity.saw(List.of("a blank name in an ephemeris file", "a second value in an ephemeris file", "an ephemeris file that ends too late", "an ephemeris file that begins too early", "an ephemeris file with another astronomical unit", "an ephemeris file with another mass of the Moon", "a record of other dates").get(kind));
        return b.array();
    }

    /** Whether a file of an EGM model has a coefficient with an order above its degree, for which {@code EGMFormatReader} makes room until there is no memory left. */
    static boolean greedy(byte[] content) {
        return new String(content, StandardCharsets.UTF_8).lines().map(l -> l.trim().split("\\s+")).anyMatch(w -> w.length > 1 && w[0].matches("\\d{1,9}") && w[1].matches("[+]?\\d{1,9}") && Integer.parseInt(w[1]) > Integer.parseInt(w[0]));
    }

    /** A gravity field file with a line twice, or with other digits in one of its dates, which may then be no date. */
    static byte[] wrong(SplittableRandom r, byte[] content) {
        List<String> lines = new ArrayList<>(new String(content, StandardCharsets.UTF_8).lines().toList());
        List<Integer> dated = IntStream.range(0, lines.size()).filter(i -> lines.get(i).matches("(gfct|trnd|dot|asin|acos|GRDOTA).*\\b[12]\\d{7}\\b.*")).boxed().toList();
        if (lines.isEmpty()) return content;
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
        DoubleStream edges = DoubleStream.concat(set.spans.stream().flatMapToDouble(DoubleStream::of), set.records.stream().flatMap(List::stream).flatMapToDouble(DoubleStream::of)).distinct().flatMap(t -> DoubleStream.of(-52, -48, 48, 52).map(k -> t + k - day)).filter(t -> Math.abs(t) < 110);
        return DoubleStream.concat(near, edges).distinct().toArray();
    }

    /** Asks for a body, the Moon, the Earth and the two centres of mass at a date, each by itself: a place in GCRF needs them, and Orekit does not come to the second if it has none of the first, although it keeps what it has read. */
    static void ask(CelestialBodies bodies, AbsoluteDate date, String body) {
        for (String name : List.of(CelestialBodyFactory.EARTH_MOON, CelestialBodyFactory.EARTH, CelestialBodyFactory.MOON, CelestialBodyFactory.SOLAR_SYSTEM_BARYCENTER, body)) orNaN(6, () -> { CelestialBody b = bodies.getBody(name); return state(b, date, b.getInertiallyOrientedFrame().getParent()); });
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

    /** Whether a date is between two ephemeris files that Orekit reads together: there it goes on with the last record before, which gives places far outside the solar system (NEW-8). */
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
                    if (change) file = new Known(file.name, changed(x, file.content));
                    double[] span = span(file.content);
                    if (spans.stream().anyMatch(s -> s[0] <= span[1] && span[0] <= s[1] && !Arrays.equals(s, span))) continue;
                    if (spans.stream().anyMatch(s -> s[0] <= span[1] + 100 && span[0] <= s[1] + 100 && !Arrays.equals(s, span))) DataPlacesParity.saw("two ephemeris files less than 100 days from each other");
                    if (spans.stream().anyMatch(s -> Arrays.equals(s, span)) && change || changed.stream().anyMatch(s -> Arrays.equals(s, span))) continue;
                    if (change) changed.add(span);
                    if (spans.stream().anyMatch(s -> Arrays.equals(s, span)) && file.name.startsWith("inpop")) continue;
                    spans.add(span);
                }
                if (odd && r.nextInt(8) == 0) { file = new Known(file.name, damaged(r, file.content, kind != Kind.BODIES)); DataPlacesParity.saw("a damaged file"); }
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
            // what Java hands on of compressed files in it would depend on its buffers
            if (worse && x.nextInt(3) == 0 && packed.get(k).stream().noneMatch(f -> f.name.endsWith(".gz"))) { archive = Arrays.copyOf(archive, x.nextInt(archive.length / 3, archive.length)); DataPlacesParity.saw("an archive with data that is cut off"); }
            Files.write(at.resolve(k == 0 ? "a.zip" : "z.zip"), archive);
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
            if (forecasts[strength] == null) forecasts[strength] = new MarshallSolarActivityFutureEstimation(MarshallSolarActivityFutureEstimation.DEFAULT_SUPPORTED_NAMES, MarshallSolarActivityFutureEstimation.StrengthLevel.values()[strength], manager, utc.get());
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
                List<AbsoluteDate> dates = IntStream.range(0, set.worse ? 2 : 5).mapToObj(i -> AbsoluteDate.createJDDate((int) (r.nextInt(5) > 0 ? span[0] + r.nextDouble() * (span[1] - span[0]) : span[r.nextInt(2)] + r.nextDouble(-20, 20)), r.nextBoolean() ? 0 : r.nextDouble(86400), TimeScalesFactory.getTDB())).filter(d -> !between(set, d)).filter(d -> set.part == null || set.part[0] <= day(d) && day(d) <= set.part[1]).toList();
                script.add(line(o("body", number, body), words(dates)));
                CelestialBody b = set.context.getCelestialBodies().getBody(BODIES[body]);
                Frame gcrf = FramesFactory.getGCRF();
                for (AbsoluteDate d : dates) {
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
                            AbsoluteDate start = AbsoluteDate.createJDDate((int) span[0], 0, TimeScalesFactory.getTDB()).shiftedBy(43200 + 10);
                            for (AbsoluteDate t = start; t.isBefore(d); t = t.shiftedBy(10 * 86400)) if (d.durationFrom(t) < 400 * 86400.0) { AbsoluteDate now = t; ask(fresh, now, BODIES[body]); }
                            row = orNaN(6, () -> state(fresh.getBody(BODIES[body]), d, gcrf));
                        }
                        DataPlacesParity.saw(Double.isNaN(row[0]) ? "a date without a place of a body" : "a place of a body that Orekit refuses because of the dates before");
                    }
                    l.add("body", row(row));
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
        return new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()};
    }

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

    static TimeFilesParity.Outcome compare(int i, List<String> script, CrdParity.Lines l) {
        if (DataParity.kept) {
            // each question with both answers, for looking at them
            String[] want = l.all.toString().split("\n-"), got = RustDataSet.session(script).split("\n-");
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
            if (worse) kinds.add(List.of(Kind.BODIES, Kind.GRAVITY, Kind.BODIES, Kind.WEATHER, Kind.GRAVITY).get(i % 5)); else for (int k = r.nextInt(1, 3); k > 0; k--) kinds.add(Kind.values()[r.nextInt(7)]);
            int several = r.nextInt(worse ? 20 : 4) == 0 ? r.nextInt(2, 4) : 1;
            for (int s = 0; s < several; s++) {
                LazyLoadedDataContext context = new LazyLoadedDataContext();
                List<double[]> spans = new ArrayList<>(), changed = new ArrayList<>();
                // of the ephemerides in each place
                List<List<double[]>> records = new ArrayList<>();
                // the last date that is left of each of them, and that of the whole file
                List<double[]> ends = new ArrayList<>();
                int degree = 50;
                for (int k = r.nextInt(3); k >= 0; k--) {
                    Folder f = folder(r, root.resolve("set" + s + "place" + k), kinds, !strict, worse, spans, changed, records, ends);
                    context.getDataProvidersManager().addProvider(new DirectoryCrawler(f.path.toFile()));
                    script.add(DataPlacesParity.line("path", f.path));
                    l.add("-");
                    degree = Math.min(degree, f.degree);
                    if (kinds.contains(Kind.BODIES) && !worse) break;
                }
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

    /** {@code DataSetParity 1000 17} runs only case 17 (or several, if there are more numbers), with the answers of both, and leaves the files in {@code target/data-parity}; {@code DataSetParity 1000 damaged} runs only those with many damaged files. */
    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 6000;
        data = Setup.orekitData();
        Files.createDirectories(DataParity.TREES);
        files();
        COMPLETE.forEach((content, degree) -> GOOD.get(Kind.GRAVITY).stream().filter(f -> f.content == content).forEach(f -> System.out.println("  " + f.name + " is complete up to degree " + degree)));
        boolean damaged = args.length > 1 && args[1].equals("damaged");
        if (args.length > 1 && !damaged) {
            DataParity.kept = true;
            TimeFilesParity.report("chosen sets", Arrays.stream(args).skip(1).map(Integer::parseInt).map(i -> wishes(i, i >= 1_000_000 && i < WORSE)));
            System.out.println(TimeFilesParity.failures == 0 ? "ALL IDENTICAL" : "VALUES DIFFER");
            System.exit(TimeFilesParity.failures == 0 ? 0 : 1);
        }
        if (!damaged) TimeFilesParity.report("sets", IntStream.range(0, n).parallel().mapToObj(i -> wishes(i, false)));
        if (!damaged) TimeFilesParity.report("strict sets of good files", IntStream.range(1_000_000, 1_000_000 + n / 3).parallel().mapToObj(i -> wishes(i, true)));
        TimeFilesParity.report("sets with many damaged files", IntStream.range(WORSE, WORSE + n).parallel().mapToObj(i -> wishes(i, false)));
        DataParity.clear(DataParity.TREES);
        System.out.println("  " + DataPlacesParity.SEEN);
        System.out.println(TimeFilesParity.failures == 0 ? "ALL IDENTICAL" : "VALUES DIFFER");
        System.exit(TimeFilesParity.failures == 0 ? 0 : 1);
    }
}
