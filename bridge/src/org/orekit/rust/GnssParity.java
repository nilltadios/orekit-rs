package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.data.*;
import org.orekit.files.rinex.navigation.*;
import org.orekit.frames.*;
import org.orekit.gnss.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares broadcast orbits, clocks and RINEX navigation files with Orekit, bit for bit; then the speed. */
public final class GnssParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static SplittableRandom R = Seeds.random(11);
    static Frame itrf;
    static RustContext ctx;
    static Arena arena;
    static long compared, differ, failures;

    static void check(double want, double got) { compared++; if (Double.doubleToLongBits(want) != Double.doubleToLongBits(got)) differ++; }

    static void report(String what) {
        if (differ != 0 || compared == 0) failures++;
        System.out.printf("%s %s: %,d values, %,d differ%n", differ == 0 && compared > 0 ? "PASS" : "FAIL", what, compared, differ);
        if (!RustErrors.COMPARED.isEmpty()) System.out.println("     " + RustErrors.compared());
        compared = differ = 0;
    }

    /** What Orekit refused the last file for. */
    static Exception thrown;

    /** Compares the errors of a file that both refuse. */
    static void errors(String file) {
        String difference = RustErrors.difference(thrown, ctx, "x", true);
        if (difference != null) { differ++; System.out.println("     " + file + ": " + difference); }
    }

    /** The messages of a file as Orekit gives them, by satellite. */
    record Messages(List<GNSSOrbitalElements<?>> broadcasts, List<GLONASSFdmaNavigationMessage> glonass, List<SBASNavigationMessage> sbas) {
        int size() { return broadcasts.size() + glonass.size() + sbas.size(); }
    }

    static Messages java(String text) throws IOException { return messages(file(text)); }

    static RinexNavigation file(String text) throws IOException {
        return new RinexNavigationParser(DataContext.getDefault().getTimeScales(), GCRF, itrf)
            .parse(new DataSource("x", () -> new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8))));
    }

    static Messages messages(RinexNavigation n) {
        List<GNSSOrbitalElements<?>> all = new ArrayList<>();
        for (var map : List.of(n.getGPSLegacyNavigationMessages(), n.getGPSCivilianNavigationMessages(), n.getGalileoNavigationMessages(), n.getBeidouLegacyNavigationMessages(),
            n.getBeidouCivilianNavigationMessages(), n.getQZSSLegacyNavigationMessages(), n.getQZSSCivilianNavigationMessages(), n.getNavICLegacyNavigationMessages(), n.getNavICL1NVNavigationMessages()))
            for (var list : map.values()) all.addAll(list);
        return new Messages(all, n.getGlonassNavigationMessages().values().stream().flatMap(List::stream).toList(), n.getSBASNavigationMessages().values().stream().flatMap(List::stream).toList());
    }

    static long[] words(MemorySegment all, long size, int i) { return all.asSlice(size * i, size).toArray(JAVA_LONG); }

    /** Which list of Orekit a message is in; within these lists the order is that of the file. */
    static long list(long[] m) {
        int type = (int) (m[0] >> 32);
        return (m[0] & 0xF) << 40 | (type >= 2 && type <= 5 || type == 10 ? 1L << 32 : 0) | m[1] & 0xFFFFFFFFL;
    }

    static long[] state(AbstractEphemerisMessage m, int channel, double time, double clock, double rate) {
        double[] v = {time, m.getX(), m.getY(), m.getZ(), m.getXDot(), m.getYDot(), m.getZDot(), m.getXDotDot(), m.getYDotDot(), m.getZDotDot(), clock, rate, m.getHealth()};
        // a file that ends right after the name of a message says nothing about its date
        AbsoluteDate date = m.getDate();
        return LongStream.concat(LongStream.of(m.getPRN() & 0xFFFFFFFFL | (long) channel << 32, date == null ? 0 : date.getSeconds(), date == null ? -0xFF : date.getAttoSeconds()),
            DoubleStream.of(v).mapToLong(Double::doubleToLongBits)).toArray();
    }

    static void compare(List<long[]> want, List<long[]> got, int doubles) {
        want = new ArrayList<>(want); got = new ArrayList<>(got);
        Comparator<long[]> order = Comparator.comparingLong(doubles > 3 ? GnssParity::list : m -> m[0] & 0xFFFFFFFFL);
        want.sort(order); got.sort(order);
        compared++;
        if (want.size() != got.size()) { differ++; return; }
        for (int i = 0; i < want.size(); i++) for (int k = 0; k < want.get(i).length; k++) {
            long a = want.get(i)[k], b = got.get(i)[k];
            // NaN has many forms
            boolean number = k >= doubles || doubles > 3 && (k == 3 || k == 7 || k == 11);
            compared++;
            if (a != b && !(number && Double.isNaN(Double.longBitsToDouble(a)) && Double.isNaN(Double.longBitsToDouble(b)))) {
                if (differ++ == 0) System.out.printf("     first difference: message %d, word %d: %x (%s) and %x (%s)%n", i, k, a, Double.longBitsToDouble(a), b, Double.longBitsToDouble(b));
            }
        }
    }

    static void compare(Messages java, RustGnss rust) {
        compare(java.broadcasts.stream().map(RustGnss::fields).toList(), IntStream.range(0, (int) (rust.broadcasts.byteSize() / RustGnss.BROADCAST)).mapToObj(i -> words(rust.broadcasts, RustGnss.BROADCAST, i)).toList(), 14);
        compare(java.glonass.stream().map(m -> state(m, m.getFrequencyNumber(), m.getTime(), -m.getTN(), m.getGammaN())).toList(),
            IntStream.range(0, (int) (rust.glonass.byteSize() / RustGnss.STATE)).mapToObj(i -> words(rust.glonass, RustGnss.STATE, i)).toList(), 3);
        compare(java.sbas.stream().map(m -> state(m, 0, m.getTime(), m.getAGf0(), m.getAGf1())).toList(),
            IntStream.range(0, (int) (rust.sbas.byteSize() / RustGnss.STATE)).mapToObj(i -> words(rust.sbas, RustGnss.STATE, i)).toList(), 3);
    }

    static GNSSPropagator<?> propagator(GNSSOrbitalElements<?> m, Frame earth) { return typed(m, earth); }

    @SuppressWarnings("unchecked")
    private static <O extends GNSSOrbitalElements<O>> GNSSPropagator<O> typed(GNSSOrbitalElements<?> m, Frame earth) {
        return new GNSSPropagator<>((O) m, GCRF, earth, FrameAlignedProvider.of(GCRF), 1000);
    }

    /** Orbits and clocks of messages, with the messages as Rust has them, at the given dates; returns how many satellites Orekit could not propagate. */
    static int orbits(List<GNSSOrbitalElements<?>> java, List<AbsoluteDate> dates) {
        int n = java.size(), m = dates.size(), failed = 0;
        try (Arena a = Arena.ofConfined()) {
            MemorySegment messages = RustGnss.messages(a, java), epochs = RustTles.epochs(a, dates), spins = a.allocate(56L * m, 8);
            RustFrames.transforms(ctx, RustFrames.Change.ITRF_TO_GCRF, m, epochs, spins, 1);
            MemorySegment fixed = a.allocate(48L * n * m, 8), inertial = a.allocate(48L * n * m, 8), clocks = a.allocate(24L * n * m, 8);
            RustGnss.states(false, messages, m, epochs, null, fixed, 1);
            RustGnss.states(false, messages, m, epochs, spins, inertial, 3);
            RustGnss.clocks(messages, m, epochs, inertial, clocks, 2);
            for (int i = 0; i < n; i++) {
                GNSSPropagator<?> p;
                try { p = propagator(java.get(i), itrf); } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException e) { failed++; continue; }
                var clock = new ClockCorrectionsProvider(java.get(i), java.get(i).getCycleDuration());
                for (int j = 0; j < m; j++) {
                    long at = (long) i * m + j;
                    PVCoordinates pv = p.propagateInEcef(dates.get(j)), pvi = itrf.getTransformTo(GCRF, dates.get(j)).transformPVCoordinates(pv);
                    SpacecraftState s = null;
                    // the orbit object refuses states that are not those of an orbit
                    try { s = new SpacecraftState(p.propagateOrbit(dates.get(j))); pvi = s.getPVCoordinates(); } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException e) { failed++; }
                    double[] c = s == null ? null : clock.getAdditionalData(s);
                    for (int k = 0; k < 3; k++) {
                        check(pv.getPosition().toArray()[k], fixed.getAtIndex(JAVA_DOUBLE, 6 * at + k));
                        check(pv.getVelocity().toArray()[k], fixed.getAtIndex(JAVA_DOUBLE, 6 * at + 3 + k));
                        check(pvi.getPosition().toArray()[k], inertial.getAtIndex(JAVA_DOUBLE, 6 * at + k));
                        check(pvi.getVelocity().toArray()[k], inertial.getAtIndex(JAVA_DOUBLE, 6 * at + 3 + k));
                        if (c != null) check(c[k], clocks.getAtIndex(JAVA_DOUBLE, 3 * at + k));
                    }
                }
            }
        }
        return failed;
    }

    static void sbas(List<SBASNavigationMessage> java, MemorySegment messages, List<AbsoluteDate> dates) {
        // the order is that of the file on one side and by satellite on the other, so go through the messages one by one
        int m = dates.size();
        try (Arena a = Arena.ofConfined()) {
            MemorySegment epochs = RustTles.epochs(a, dates), spins = a.allocate(56L * m, 8), fixed = a.allocate(48L * m, 8), inertial = a.allocate(48L * m, 8);
            RustFrames.transforms(ctx, RustFrames.Change.ITRF_TO_GCRF, m, epochs, spins, 1);
            for (SBASNavigationMessage message : java) {
                long[] w = state(message, 0, message.getTime(), message.getAGf0(), message.getAGf1());
                MemorySegment one = a.allocate(RustGnss.STATE, 8).copyFrom(MemorySegment.ofArray(w));
                RustGnss.states(true, one, m, epochs, null, fixed, 1);
                RustGnss.states(true, one, m, epochs, spins, inertial, 1);
                SBASPropagator p = message.getPropagator(FramesFactory.getFrames(), FrameAlignedProvider.of(GCRF), GCRF, itrf, 1000, Constants.EIGEN5C_EARTH_MU);
                for (int j = 0; j < m; j++) {
                    PVCoordinates pv = p.propagateInEcef(dates.get(j)), pvi = p.propagateOrbit(dates.get(j)).getPVCoordinates();
                    for (int k = 0; k < 3; k++) {
                        check(pv.getPosition().toArray()[k], fixed.getAtIndex(JAVA_DOUBLE, 6L * j + k));
                        check(pv.getVelocity().toArray()[k], fixed.getAtIndex(JAVA_DOUBLE, 6L * j + 3 + k));
                        check(pvi.getPosition().toArray()[k], inertial.getAtIndex(JAVA_DOUBLE, 6L * j + k));
                        check(pvi.getVelocity().toArray()[k], inertial.getAtIndex(JAVA_DOUBLE, 6L * j + 3 + k));
                    }
                }
            }
        }
    }

    /** Dates near a reference one, and up to the given number of weeks away. */
    static List<AbsoluteDate> dates(AbsoluteDate near, int n, double weeks) {
        List<AbsoluteDate> out = new ArrayList<>(List.of(near));
        while (out.size() < n) out.add(near.shiftedBy((R.nextDouble() * 2 - 1) * (out.size() % 2 == 0 ? 7200 : 604800 * weeks)));
        return out;
    }

    static void files(List<Path> files) throws IOException {
        int accepted = 0, refused = 0, unpropagated = 0;
        for (Path file : files) {
            String text = Files.readString(file), name = file.getFileName().toString(), why = null;
            Messages java = null;
            try { java = java(text); } catch (RuntimeException e) { thrown = e; why = e.getMessage(); }
            try (RustGnss rust = new RustGnss(ctx, text.getBytes(StandardCharsets.UTF_8))) {
                compare(java == null ? new Messages(List.of(), List.of(), List.of()) : java, rust);
                if (java == null) { System.out.println("     only Orekit refuses it: " + why); differ++; }
            } catch (IOException e) {
                compared++;
                if (java != null) { System.out.println("     " + e.getMessage()); differ++; } else errors(name);
            }
            if (java == null) { refused++; report(name + " refused by both"); continue; }
            accepted++;
            for (var m : java.broadcasts) unpropagated += orbits(List.of(m), dates(m.getDate(), 40, 2));
            for (var m : java.sbas) sbas(List.of(m), null, dates(m.getDate(), 40, 0.1));
            report(name + ", " + java.size() + " messages");
        }
        if (unpropagated > 0) System.out.println("note: Orekit has no orbit for " + unpropagated + " of the states");
        System.out.println(accepted + " files read, " + refused + " refused by both");
        if (accepted == 0) failures++;
    }

    static double near(double x) { return x * (R.nextDouble() * 2 - 1); }

    /** A message with random contents, within and beyond what satellites send. */
    static GNSSOrbitalElements<?> random(int system, boolean wild) {
        SatelliteSystem s = RustGnss.SYSTEMS.get(system);
        TimeScales t = DataContext.getDefault().getTimeScales();
        GNSSDate toe = new GNSSDate(R.nextInt(s == SatelliteSystem.BEIDOU ? 1200 : 2500), R.nextInt(5) == 0 ? R.nextInt(2) * 604800.0 : R.nextDouble() * 604800, s, t);
        GNSSDate toc = R.nextInt(4) == 0 ? new GNSSDate(toe.getWeekNumber() + R.nextInt(3) - 1, R.nextInt(604800), s, t) : toe;
        double mu = s == SatelliteSystem.GALILEO || s == SatelliteSystem.BEIDOU ? 3.986004418e14 : 3.986005e14;
        double e = wild ? switch (R.nextInt(5)) { case 0 -> 0; case 1 -> 1 - Math.pow(10, -1 - 5 * R.nextDouble()); case 2 -> 1e-9 * R.nextDouble(); default -> R.nextDouble() * 0.95; } : 0.02 * R.nextDouble();
        double mean = wild ? switch (R.nextInt(5)) { case 0 -> near(0.2); case 1 -> near(1e-3); case 2 -> near(100); case 3 -> R.nextInt(5) * Math.PI / 2; default -> near(Math.PI); } : near(Math.PI);
        double a = wild ? 6.4e6 + 5e7 * R.nextDouble() : 2.6e7 + near(4e6);
        KeplerianOrbit o = new KeplerianOrbit(a, e, wild ? R.nextDouble() * Math.PI : 0.96 + near(0.05), near(Math.PI), near(Math.PI), mean, PositionAngleType.MEAN, GCRF, toe.getDate(), mu);
        double k = wild ? 10 : 1;
        double[] v = {R.nextBoolean() ? near(0.01) : 0, near(5e-9 * k), R.nextBoolean() ? near(1e-13) : 0, near(1e-9), near(9e-9), near(1e-5 * k), near(1e-5 * k), near(400 * k), near(200 * k), near(4e-7 * k), near(4e-7 * k),
            near(1e-3), near(1e-10), near(1e-17), near(1e-8)};
        int prn = 1 + R.nextInt(60);
        return switch (system) {
            case 0 -> R.nextBoolean()
                ? new GPSLegacyNavigationMessage(t, "LNAV", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 1, 1, 2, 0, 4, 0, 0)
                : new GPSCivilianNavigationMessage(true, t, "CNV2", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
            case 1 -> new GalileoNavigationMessage(t, "INAV", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 1, 0, 1e-9, 2e-9, 3, 0);
            case 2 -> new BeidouLegacyNavigationMessage(false, t, "D1", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 1, 1, 0, 1e-9, 2e-9, 2);
            case 3 -> new QZSSLegacyNavigationMessage(t, "LNAV", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 1, 1, 2, 0, 4, 0, 0);
            default -> new NavICLegacyNavigationMessage(t, "LNAV", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 1, 1, 2, 0, 4, 0, 0);
        };
    }

    /** The lines whose contents are read. */
    static List<Integer> linesRead(List<String> lines) {
        List<Integer> out = new ArrayList<>();
        boolean orbit = true;
        for (int i = 0; i < lines.size(); i++) {
            String line = lines.get(i);
            if (line.startsWith(">")) orbit = !line.contains("OC");
            if (orbit) out.add(i);
        }
        return out;
    }

    /** Whether a message has an eccentricity of 1, no date, or a week number or time in the week beyond all reason, which only Orekit accepts. */
    static boolean absurd(Messages messages) {
        return messages.broadcasts.stream().anyMatch(m -> m.getOrbit().getE() == 1) || messages.glonass.stream().anyMatch(m -> m.getDate() != null && (m.getDate().getAttoSeconds() == 1_000_000_000_000_000_000L - 255 || m.getDate().getAttoSeconds() < 0)) || messages.broadcasts.stream().map(RustGnss::fields).anyMatch(w -> Double.isNaN(Double.longBitsToDouble(w[7])) || IntStream.of(2, 6, 10).anyMatch(k -> Math.abs(w[k]) > 900_000 || Math.abs(Double.longBitsToDouble(w[k + 1])) > 1e12));
    }

    /** Damages files at random places: both sides must refuse the same ones, and read the same from the others. */
    static void damaged(List<Path> files, int rounds) throws IOException {
        int accepted = 0, refused = 0;
        Map<String, Integer> only = new TreeMap<>();
        String[] symbols = {" ", "0", "9", "-", ".", "D", "E", "x", "\t", "\u00e9", "G", "R", "+", "N", "d"};
        for (Path file : files) {
            List<String> original = Files.readAllLines(file);
            // enough of the longest file
            if (original.size() > 200) original = original.subList(0, 200);
            List<Integer> places = linesRead(original);
            if (places.isEmpty()) continue;
            for (int round = 0; round < rounds; round++) {
                List<String> lines = new ArrayList<>(original);
                int at = places.get(R.nextInt(places.size()));
                if (at >= lines.size()) continue;
                String line = lines.get(at);
                int column = line.isEmpty() ? 0 : R.nextInt(line.length());
                int kind = R.nextInt(8);
                switch (kind) {
                    case 0 -> lines.remove(at);
                    case 1 -> lines.add(at, line);
                    case 2 -> lines.set(at, line.substring(0, column));
                    case 3 -> lines.set(at, line.substring(0, column) + " " + line.substring(column));
                    case 4 -> lines.set(at, "");
                    default -> { if (!line.isEmpty()) lines.set(at, line.substring(0, column) + symbols[R.nextInt(symbols.length)] + line.substring(column + 1)); }
                }
                String text = String.join(R.nextInt(3) == 0 ? "\r\n" : "\n", lines) + "\n";
                Messages java = null;
                String why = "";
                try { java = java(text); } catch (RuntimeException e) { thrown = e; why = e.toString(); }
                try (RustGnss rust = new RustGnss(ctx, text.getBytes(StandardCharsets.UTF_8))) {
                    if (java == null) { only.merge("Rust only: " + file.getFileName() + " kind " + kind + " line " + at + " [" + lines.get(at) + "] " + why, 1, Integer::sum); compared++; differ++; }
                    else { accepted++; long before = differ; compare(java, rust); if (differ != before) only.merge("differs: " + file.getFileName() + " kind " + kind + " [" + line + "] -> [" + lines.get(at) + "]", 1, Integer::sum); }
                } catch (IOException e) {
                    compared++;
                    if (java == null) { refused++; errors(file.getFileName() + " line " + at + " [" + line + "] -> [" + (at < lines.size() ? lines.get(at) : "") + "]"); }
                    // deliberate differences
                    else if (!absurd(java)) { only.merge("Orekit only: " + file.getFileName() + " " + e.getMessage(), 1, Integer::sum); differ++; }
                }
            }
        }
        only.keySet().stream().limit(25).forEach(s -> System.out.println("     " + s));
        report("damaged files, " + accepted + " read and " + refused + " refused by both");
        if (accepted == 0 || refused == 0) failures++;
    }

    /** Files where every zero, or every whole number below 10, on the lines of a message is another small number, so that no field can be missed or taken for its neighbour. */
    static void filled(List<Path> files, int rounds) throws IOException {
        int read = 0, refused = 0;
        for (Path file : files) for (int round = 0; round < rounds; round++) {
            List<String> lines = new ArrayList<>(Files.readAllLines(file).stream().limit(200).toList());
            // a message of the longest file must not be cut
            while (lines.size() == 200 && !lines.removeLast().matches(" ?\\d+ 22 .*")) { }
            int from = 0;
            while (!lines.get(from++).contains("END OF HEADER")) { }
            String small = round % 2 == 0 ? " *-?0?\\.0+[DEde][+-]00" : " *-?\\d?\\.0+[DEde][+-]00";
            int indent = lines.getFirst().trim().startsWith("2") ? 3 : 4;
            // another version of the same layout
            if (round % 4 == 1 && !lines.getFirst().trim().startsWith("4")) {
                String[] versions = indent == 3 ? new String[] {"2.00", "2.01", "2.10", "2.11"} : new String[] {"3.00", "3.01", "3.02", "3.03", "3.04"};
                lines.set(0, "     " + versions[R.nextInt(versions.length)] + lines.getFirst().substring(9));
            }
            for (int i = from; i < lines.size(); i++) {
                StringBuilder line = new StringBuilder(lines.get(i));
                for (int at = indent; line.toString().startsWith("   ") && at + 19 <= line.length(); at += 19)
                    if (line.substring(at, at + 19).matches(small)) line.replace(at, at + 19, String.format("%19d", 1 + R.nextInt(18)));
                // orbits that are nearly open
                if (round % 4 == 2 && i >= from + 2 && line.toString().startsWith("   ") && !lines.get(i - 2).startsWith("   ") && lines.get(i - 1).startsWith("   ") && line.length() >= indent + 76 && R.nextInt(4) == 0)
                    line.replace(indent + 19, indent + 38, String.format("%19s", "9.900000000000E-01"));
                // other years, where two digits have to do for them
                if (indent == 3 && round % 4 == 3 && line.toString().matches("[ \\d]\\d [ \\d]\\d .*")) line.replace(3, 5, String.format("%2d", new int[] {79, 80, 81, 99, 0, 21, 40}[R.nextInt(7)]));
                // reference times before and after the week
                if (round % 4 == 2 && i >= from + 3 && line.toString().startsWith("   ") && !lines.get(i - 3).startsWith("   ") && lines.get(i - 2).startsWith("   ") && lines.get(i - 1).startsWith("   ") && line.length() >= indent + 19 && R.nextBoolean())
                    line.replace(indent, indent + 19, String.format("%19s", R.nextBoolean() ? "-6.000000000000E+02" : "6.048010000000E+05"));
                lines.set(i, line.toString());
            }
            String text = String.join("\n", lines) + "\n";
            Messages java = null;
            try { java = java(text); } catch (RuntimeException e) { thrown = e; refused++; }
            try (RustGnss rust = new RustGnss(ctx, text.getBytes(StandardCharsets.UTF_8))) {
                compare(java == null ? new Messages(List.of(), List.of(), List.of()) : java, rust);
                if (java == null) differ++; else read++;
            } catch (IOException e) { compared++; if (java != null) differ++; if (java != null) System.out.println("     " + file.getFileName() + ": " + e.getMessage()); else errors(file.getFileName().toString()); }
        }
        report("files with other small numbers, " + read + " read and " + refused + " refused by both");
    }

    /** Files that stop early, after a line or within one: their last message has the values where Orekit starts from for what is missing. */
    static void truncated(List<Path> files) throws IOException {
        int read = 0, refused = 0;
        for (Path file : files) {
            List<String> lines = Files.readAllLines(file);
            for (int n = 0; n < Math.min(lines.size(), 120); n++) for (boolean within : new boolean[] {false, true}) {
                String text = String.join("\n", lines.subList(0, n)) + "\n" + (within ? lines.get(n).substring(0, R.nextInt(lines.get(n).length() + 1)) : "");
                Messages java = null;
                try { java = java(text); } catch (RuntimeException e) { thrown = e; }
                try (RustGnss rust = new RustGnss(ctx, text.getBytes(StandardCharsets.UTF_8))) {
                    compare(java == null ? new Messages(List.of(), List.of(), List.of()) : java, rust);
                    if (java == null) differ++;
                    read++;
                } catch (IOException e) { refused++; compared++; if (java != null && !absurd(java)) { differ++; System.out.println("     Orekit only: " + file.getFileName() + " cut after line " + n + ": " + e.getMessage()); } if (java == null) errors(file.getFileName() + " cut after line " + n); }
            }
        }
        report("files cut after any line or within it, " + read + " read and " + refused + " refused by both");
    }

    /** Same files with another idea of which weeks the numbers mean. */
    static void rollover(List<Path> files) throws IOException {
        DateComponents before = GNSSDate.getRolloverReference();
        for (DateComponents reference : List.of(new DateComponents(1990, 1, 1), new DateComponents(2045, 6, 1))) {
            GNSSDate.setRolloverReference(reference);
            for (Path file : files) {
                byte[] text = Files.readAllBytes(file);
                try (RustGnss rust = new RustGnss(ctx, RustGnss.Format.RINEX, text, reference)) { compare(java(new String(text, StandardCharsets.UTF_8)), rust); }
            }
        }
        GNSSDate.setRolloverReference(before);
        report("files with other references for the week number");
    }

    /** An almanac as Orekit reads it. */
    static List<GPSAlmanac> almanacs(boolean sem, byte[] text) throws IOException, java.text.ParseException {
        var context = DataContext.getDefault();
        if (sem) { SEMParser p = new SEMParser(null, context.getDataProvidersManager(), context.getTimeScales(), GCRF, itrf); p.loadData(new ByteArrayInputStream(text), "x"); return p.getAlmanacs(); }
        YUMAParser p = new YUMAParser(null, context.getDataProvidersManager(), context.getTimeScales(), GCRF, itrf);
        p.loadData(new ByteArrayInputStream(text), "x");
        return p.getAlmanacs();
    }

    /** Almanacs: the files of Orekit's tests, and the same with lines swapped, removed or damaged. */
    static void almanacs(Path folder, int rounds) throws IOException {
        int accepted = 0, refused = 0;
        for (String name : List.of("yuma.txt", "q2019034.alm", "20160331.alm", "wrong_yuma.txt", "current.al3", "wrong_sem.txt")) {
            String original = Files.readString(folder.resolve(name));
            boolean sem = name.contains("al3") || name.contains("sem");
            int before = accepted;
            for (int round = 0; round < rounds; round++) {
                List<String> lines = new ArrayList<>(original.lines().limit(round == 0 ? 100_000 : 45).toList());
                if (round > 0) {
                    if (sem) lines.set(0, "3 X");
                    // the first two rounds are not damaged
                    int at = R.nextInt(lines.size()), kind = round == 1 ? 9 : R.nextInt(8);
                    String line = lines.get(at);
                    int column = line.isEmpty() ? 0 : R.nextInt(line.length());
                    if (kind == 0) lines.remove(at);
                    else if (kind == 1) Collections.swap(lines, at, Math.min(lines.size() - 1, at + 1 + R.nextInt(11)));
                    else if (kind == 2) lines.set(at, line.substring(0, column));
                    else if (kind < 6 && !line.isEmpty()) lines.set(at, line.substring(0, column) + ": 9-x.\t".charAt(R.nextInt(7)) + line.substring(column + 1));
                    // negative numbers, and those with a letter of Java
                    else if (kind == 6) lines.set(at, line.replaceFirst("(?<=:\\s{0,9}) (?=\\d)", "-"));
                    else if (kind == 7) lines.set(at, line.stripTrailing() + "dDfF".charAt(R.nextInt(4)));
                }
                byte[] text = String.join("\n", lines).getBytes(StandardCharsets.UTF_8);
                List<GPSAlmanac> java = null;
                String why = "", damage = "";
                for (int i = 0; i < lines.size() && round > 0; i++) if (!original.contains(lines.get(i))) damage += "[" + lines.get(i) + "]";
                try {
                    java = almanacs(sem, text);
                    thrown = null;
                    if (java.isEmpty()) java = null;
                } catch (RuntimeException | IOException | java.text.ParseException e) { why = e.toString(); thrown = e; }
                try (RustGnss rust = new RustGnss(ctx, sem ? RustGnss.Format.SEM : RustGnss.Format.YUMA, text, null)) {
                    accepted++;
                    if (java == null) { differ++; compared++; System.out.println("     only Orekit refuses " + name + ": " + why); continue; }
                    compare(new Messages(new ArrayList<>(java), List.of(), List.of()), rust);
                    if (round == 0) orbits(new ArrayList<>(java), dates(java.getFirst().getDate(), 20, 2));
                } catch (IOException e) {
                    refused++; compared++;
                    if (java == null && thrown != null) errors(name + " " + damage);
                    // deliberate differences
                    if (java != null && !absurd(new Messages(new ArrayList<>(java), List.of(), List.of())) && !e.getMessage().contains("within an entry")) { differ++; System.out.println("     only Rust refuses " + name + ": " + e.getMessage() + " " + damage); }
                }
            }
            if (name.startsWith("wrong") != (accepted == before)) { differ++; System.out.println("     " + name + ": " + (accepted - before) + " read"); }
        }
        report("almanacs, whole and damaged, " + accepted + " read and " + refused + " refused");
    }

    /** Orekit's data, but the frame of GLONASS results stands in for the inertial one, so that they come out as they are. */
    static DataContext glonassContext() { return glonassContext(FramesFactory.getEME2000()); }

    /** Orekit's data with another frame PZ-90.11. */
    static DataContext glonassContext(Frame ground) {
        DataContext usual = DataContext.getDefault();
        Frames frames = (Frames) java.lang.reflect.Proxy.newProxyInstance(Frames.class.getClassLoader(), new Class<?>[] {Frames.class},
            (proxy, method, a) -> method.getName().equals("getPZ9011") ? ground : method.invoke(usual.getFrames(), a));
        return new DataContext() {
            public TimeScales getTimeScales() { return usual.getTimeScales(); }
            public Frames getFrames() { return frames; }
            public org.orekit.bodies.CelestialBodies getCelestialBodies() { return usual.getCelestialBodies(); }
            public org.orekit.forces.gravity.potential.GravityFields getGravityFields() { return usual.getGravityFields(); }
            public org.orekit.models.earth.GeoMagneticFields getGeoMagneticFields() { return usual.getGeoMagneticFields(); }
        };
    }

    static MemorySegment messages(Arena a, List<GLONASSFdmaNavigationMessage> java) {
        MemorySegment out = a.allocate(RustGnss.STATE * java.size(), 8);
        for (int i = 0; i < java.size(); i++) {
            var m = java.get(i);
            out.asSlice(RustGnss.STATE * i, RustGnss.STATE).copyFrom(MemorySegment.ofArray(state(m, m.getFrequencyNumber(), m.getTime(), -m.getTN(), m.getGammaN())));
        }
        return out;
    }

    /** GLONASS satellites from files, with the accelerations they send and without, through dates on both sides of the message. */
    static void glonass(List<Path> files, int rounds) throws IOException {
        List<Messages> all = new ArrayList<>();
        for (Path file : files) { Messages m = java(Files.readString(file)); if (m.glonass.size() > 0) all.add(m); }
        DataContext context = glonassContext();
        int runs = 0;
        try (Arena a = Arena.ofConfined()) {
            Frame inertial = context.getFrames().getPZ9011(IERSConventions.IERS_2010, true);
            for (int round = 0; round < rounds; round++) {
                List<GLONASSFdmaNavigationMessage> group = new ArrayList<>();
                AbsoluteDate near = null;
                for (int k = 0; k < 4; k++) {
                    var m = all.get(R.nextInt(all.size())).glonass;
                    var one = UpstreamFindings.copy(m.get(R.nextInt(m.size())));
                    // some at midnight in Moscow, some in other years, also before the first one of the formulas
                    if (near == null) near = switch (round % 6) {
                        case 1 -> new AbsoluteDate(R.nextInt(1970, 2100), R.nextInt(1, 13), R.nextInt(1, 29), 21, 0, 0.0, TimeScalesFactory.getUTC());
                        case 2 -> new AbsoluteDate(R.nextInt(1995, 2060), 12, 31, 21, 0, R.nextInt(-1, 2) == 0 ? 0.0 : 0.5, TimeScalesFactory.getUTC());
                        case 3 -> new AbsoluteDate(R.nextInt(1970, 2100), R.nextInt(1, 13), R.nextInt(1, 29), TimeScalesFactory.getUTC()).shiftedBy(86400 * R.nextDouble());
                        default -> one.getDate();
                    };
                    one.setDate(near.shiftedBy(R.nextInt(5) * 900.0));
                    if (R.nextBoolean()) one.setTime(R.nextInt(96) * 900.0);
                    if (R.nextBoolean()) { one.setXDotDot(0); one.setYDotDot(0); one.setZDotDot(0); }
                    group.add(one);
                }
                double step = new double[] {60, 30, 450, 77.7}[round % 4];
                // forward or backward over some hours, sometimes across midnight, and back past the message
                List<AbsoluteDate> dates = new ArrayList<>();
                double t = 0, sign = R.nextBoolean() ? 1 : -1;
                for (int j = 0; j < 12; j++) { dates.add(near.shiftedBy(t)); t += j == 8 ? -3 * t : sign * (R.nextInt(3) == 0 ? step * R.nextInt(20) : 7200 * R.nextDouble()); }
                int m = dates.size();
                MemorySegment epochs = RustTles.epochs(a, dates), out = a.allocate(48L * 4 * m, 8);
                RustGnss.glonass(ctx, messages(a, group), step, m, epochs, out, 1 + round % 3);
                for (int k = 0; k < 4; k++) {
                    var p = group.get(k).getPropagator(step, context, FrameAlignedProvider.of(inertial), inertial, 1000);
                    for (int j = 0; j < m; j++) {
                        PVCoordinates pv = p.propagate(dates.get(j)).getPVCoordinates();
                        for (int i = 0; i < 3; i++) {
                            check(pv.getPosition().toArray()[i], out.getAtIndex(JAVA_DOUBLE, 6L * (k * m + j) + i));
                            check(pv.getVelocity().toArray()[i], out.getAtIndex(JAVA_DOUBLE, 6L * (k * m + j) + 3 + i));
                        }
                    }
                    runs++;
                }
            }
            report("GLONASS integration, " + runs + " satellites");
            // speed: one day, one state per 5 minutes
            List<GLONASSFdmaNavigationMessage> some = java(Files.readString(files.getFirst().resolveSibling("brdc0130.22g"))).glonass.subList(0, 24);
            List<AbsoluteDate> dates = IntStream.range(0, 288).mapToObj(j -> some.getFirst().getDate().shiftedBy(300.0 * (j + 1))).toList();
            MemorySegment epochs = RustTles.epochs(a, dates), out = a.allocate(48L * 24 * 288, 8), messages = messages(a, some);
            double[] best = {1e18, 1e18, 1e18};
            for (int round = 0; round < 6; round++) {
                long t0 = System.nanoTime();
                for (var one : some) { var p = one.getPropagator(60, context, FrameAlignedProvider.of(inertial), inertial, 1000); for (var d : dates) p.propagate(d); }
                long t1 = System.nanoTime();
                RustGnss.glonass(ctx, messages, 60, 288, epochs, out, 1);
                long t2 = System.nanoTime();
                RustGnss.glonass(ctx, messages, 60, 288, epochs, out, 4);
                long t3 = System.nanoTime();
                best[0] = Math.min(best[0], t1 - t0); best[1] = Math.min(best[1], t2 - t1); best[2] = Math.min(best[2], t3 - t2);
            }
            System.out.printf("24 GLONASS satellites over a day in steps of 60 s: Orekit %.1f ms, Rust %.2f ms (%.0fx), with 4 threads %.2f ms (%.0fx)%n",
                best[0] / 1e6, best[1] / 1e6, best[0] / best[1], best[2] / 1e6, best[0] / best[2]);
        }
    }

    static void speed(Path file) throws IOException {
        byte[] text = Files.readAllBytes(file);
        List<GNSSOrbitalElements<?>> satellites = new ArrayList<>();
        for (int i = 0; i < 32; i++) satellites.add(random(i % 5, false));
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        int m = 1000, n = satellites.size();
        List<AbsoluteDate> dates = IntStream.range(0, m).mapToObj(i -> start.shiftedBy(30.0 * i)).toList();
        Frame usual = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        List<GNSSPropagator<?>> propagators = new ArrayList<>();
        for (var e : satellites) propagators.add(propagator(e, usual));
        double[] best = new double[8];
        Arrays.fill(best, 1e18);
        double sum = 0;
        try (Arena a = Arena.ofConfined()) {
            MemorySegment messages = RustGnss.messages(a, satellites), epochs = RustTles.epochs(a, dates), spins = a.allocate(56L * m, 8), out = a.allocate(48L * n * m, 8), clocks = a.allocate(24L * n * m, 8);
            for (int round = 0; round < 12; round++) {
                long[] t = new long[9];
                t[0] = System.nanoTime();
                sum += java(new String(text, StandardCharsets.UTF_8)).size();
                t[1] = System.nanoTime();
                new RustGnss(ctx, text).close();
                t[2] = System.nanoTime();
                for (var p : propagators) for (AbsoluteDate d : dates) sum += p.propagateInEcef(d).getPosition().getX();
                t[3] = System.nanoTime();
                RustGnss.states(false, messages, m, epochs, null, out, 1);
                t[4] = System.nanoTime();
                for (int i = 0; i < n; i++) {
                    var clock = new ClockCorrectionsProvider(satellites.get(i), satellites.get(i).getCycleDuration());
                    for (AbsoluteDate d : dates) sum += clock.getAdditionalData(new SpacecraftState(propagators.get(i).propagateOrbit(d)))[0];
                }
                t[5] = System.nanoTime();
                for (int threads : new int[] {1, 4}) {
                    RustFrames.transforms(ctx, RustFrames.Change.ITRF_TO_GCRF, m, epochs, spins, threads);
                    RustGnss.states(false, messages, m, epochs, spins, out, threads);
                    RustGnss.clocks(messages, m, epochs, out, clocks, threads);
                    t[threads == 1 ? 6 : 7] = System.nanoTime();
                }
                for (int k = 0; k < 7; k++) best[k] = Math.min(best[k], t[k + 1] - t[k]);
            }
        }
        System.out.printf("reading %.0f kB: Orekit %.1f ms, Rust %.2f ms (%.0fx)%n", text.length / 1e3, best[0] / 1e6, best[1] / 1e6, best[0] / best[1]);
        System.out.printf("%d satellites at %d dates, ns per point: Earth-fixed Orekit %.0f, Rust %.0f (%.0fx); GCRF and clocks Orekit %.0f, Rust %.0f (%.0fx), with 4 threads %.0f (%.0fx)%s%n", n, m,
            best[2] / n / m, best[3] / n / m, best[2] / best[3], best[4] / n / m, best[5] / n / m, best[4] / best[5], best[6] / n / m, best[4] / best[6], sum == 0 ? "!" : "");
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData(), folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss/navigation");
        int size = args.length > 0 && Character.isDigit(args[0].charAt(0)) ? Integer.parseInt(args[0]) : 1;
        if (args.length > 1) R = new SplittableRandom(Long.parseLong(args[1]));
        ctx = new RustContext(data);
        arena = Arena.ofConfined();
        itrf = new Frame(GCRF, new ExactEarth(false), "exact ITRF");
        List<Path> files;
        try (var list = Files.list(folder)) { files = list.sorted().toList(); }

        // with the argument "almanacs", "glonass" or "filled" only those
        if (args.length > 0 && args[0].equals("filled")) { filled(files.stream().filter(GnssParity::good).toList(), 20); finish(); }
        if (args.length > 0 && args[0].equals("almanacs")) { almanacs(folder.getParent(), 150); finish(); }
        if (args.length > 0 && args[0].equals("glonass")) { glonass(files.stream().filter(GnssParity::good).toList(), 30); finish(); }
        for (boolean wild : new boolean[] {false, true}) for (int system = 0; system < 5; system++) {
            int failed = 0;
            for (int i = 0; i < 40 * size; i++) {
                List<GNSSOrbitalElements<?>> group = new ArrayList<>();
                for (int k = 0; k < 5; k++) group.add(random(system, wild));
                AbsoluteDate near = group.getFirst().getDate();
                List<AbsoluteDate> dates = dates(near, 41, 1);
                // whole and half cycles of week numbers away, where the time since the reference jumps
                double cycle = group.getFirst().getCycleDuration();
                for (double x : new double[] {0.5, -0.5, 1, -1, 1.5}) { dates.add(near.shiftedBy(x * cycle)); dates.add(near.shiftedBy(x * cycle + near(1))); }
                failed += orbits(group, dates);
            }
            report("random " + RustGnss.SYSTEMS.get(system) + (wild ? " elements of any shape" : " elements like those broadcast") + (failed > 0 ? " (" + failed + " without orbit in Orekit)" : ""));
        }
        files(files);
        List<Path> good = files.stream().filter(GnssParity::good).toList();
        rollover(good);
        truncated(good);
        filled(good, 20 * size);
        damaged(good, 60 * size);
        almanacs(folder.getParent(), 150 * size);
        glonass(good, 30 * size);
        speed(folder.resolve("brdc0130.22g"));
        finish();
    }

    static boolean good(Path file) { try { java(Files.readString(file)); return true; } catch (Exception e) { return false; } }

    static void finish() {
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED");
        System.exit(failures == 0 ? 0 : 1);
    }
}
