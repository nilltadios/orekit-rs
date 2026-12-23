package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.gnss.SatInSystem;
import org.orekit.gnss.metric.messages.*;
import org.orekit.gnss.metric.messages.common.*;
import org.orekit.gnss.metric.messages.rtcm.correction.*;
import org.orekit.gnss.metric.messages.rtcm.ephemeris.*;
import org.orekit.gnss.metric.messages.rtcm.msm.*;
import org.orekit.gnss.metric.messages.rtcm.msm.headers.*;
import org.orekit.gnss.metric.messages.ssr.*;
import org.orekit.gnss.metric.messages.ssr.igm.*;
import org.orekit.gnss.metric.messages.ssr.subtype.*;
import org.orekit.gnss.metric.parser.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares messages of RTCM 3 and of the IGS with Orekit, bit for bit: those of Orekit's tests and random ones, also cut off and with fields without data. */
public final class GnssMessageParity {
    static final int[] EPHEMERIDES = {1019, 1020, 1042, 1044, 1045, 1046}, OBSERVATIONS = {1077, 1087, 1097, 1107, 1117, 1127}, CORRECTIONS = {1057, 1058, 1060, 1063, 1064, 1066, 1240, 1241, 1243};
    static RustContext ctx;
    static TimeScales scales;
    static Frame gcrf;
    /** Null for the usual one, the last day of the Earth orientation parameters. */
    static DateComponents rollover;
    static long compared, differ, failures, whole, cut, unknown, crowded, lost;

    /** Collects the contents of Orekit's messages in the order of the Rust side. */
    static final class Values {
        final List<Double> v = new ArrayList<>();
        Values add(double... x) { for (double d : x) v.add(d); return this; }
        Values add(boolean b) { return add(b ? 1 : 0); }
        Values none(int n) { for (int i = 0; i < n; i++) add(Double.NaN); return this; }
        Values orbit(OrbitCorrection o) {
            return add(o.getDeltaOrbitRadial(), o.getDeltaOrbitAlongTrack(), o.getDeltaOrbitCrossTrack(), o.getDotOrbitDeltaRadial(), o.getDotOrbitDeltaAlongTrack(), o.getDotOrbitDeltaCrossTrack());
        }
        Values clock(ClockCorrection c) { return add(c.getDeltaClockC0(), c.getDeltaClockC1(), c.getDeltaClockC2()); }
        /** What follows orbit and clock for a satellite, if there is nothing. */
        Values rest() { return none(1).add(0, 0).none(2).add(0, 0); }
        double[] all() { return v.stream().mapToDouble(d -> d).toArray(); }
    }

    static double[] legacy(int number, LegacyNavigationMessage<?> m) { return new double[] {number, m.getIODC(), m.getL2Codes(), m.getL2PFlags(), m.getFitInterval(), 0}; }

    /** The orbit or state goes to {@code orbit}. */
    static double[] values(ParsedMessage message, long[][] orbit) throws Exception {
        int number = message.getTypeCode();
        Values v = new Values().add(number);
        switch (message) {
            case Rtcm1019 m -> { var n = m.getEphemerisData().getGpsNavigationMessage(); orbit[0] = RustGnss.fields(n); return legacy(number, n); }
            case Rtcm1044 m -> { var n = m.getEphemerisData().getQzssNavigationMessage(); orbit[0] = RustGnss.fields(n); return legacy(number, n); }
            case Rtcm1042 m -> { var n = m.getEphemerisData().getBeidouNavigationMessage(); orbit[0] = RustGnss.fields(n); return v.add(n.getAODC(), 0, 0, 0, 0).all(); }
            case Rtcm1045 m -> { orbit[0] = RustGnss.fields(m.getEphemerisData().getGalileoNavigationMessage()); return v.add(0, 0, 0, 0, m.getEphemerisData().getGalileoDataValidityStatus()).all(); }
            case Rtcm1046 m -> { orbit[0] = RustGnss.fields(m.getEphemerisData().getGalileoNavigationMessage()); return v.add(0, 0, 0, 0, 0).all(); }
            case Rtcm1020 m -> {
                Rtcm1020Data d = m.getEphemerisData();
                var field = Rtcm1020Data.class.getDeclaredField("glonassNavigationMessage");
                field.setAccessible(true);
                GLONASSFdmaNavigationMessage n = (GLONASSFdmaNavigationMessage) field.get(d);
                boolean dated = true;
                try { d.getGlonassNavigationMessage(scales); } catch (OrekitIllegalArgumentException e) { dated = false; n.setDate(AbsoluteDate.J2000_EPOCH); }
                orbit[0] = GnssParity.state(n, n.getFrequencyNumber(), n.getTime(), -n.getTN(), n.getGammaN());
                if (!dated) orbit[0][2] = -0xFF;
                return v.add(d.isHealthAvailable()).add(d.getP1(), d.getTk(), d.getBN(), d.getP2(), d.getP3(), d.getP(), d.getLNThirdString(), d.getLNFifthString(), d.getDeltaTN(), d.getEn(), d.getP4(),
                    d.getFT(), d.getAccuracyProvider().getAccuracy(), d.getNt(), d.getM()).add(d.areAdditionalDataAvailable()).add(d.getNA(), d.getTauC(), d.getN4(), d.getTauGps()).all();
            }
            case RtcmMsmMessage<?> m -> {
                RtcmMsmHeader h = m.getHeader();
                v.add("GRESJC".charAt((number - 1077) / 10), Integer.parseInt(h.getReferenceStation()), h instanceof RtcmMsmGlonassHeader g ? g.getDayOfWeek() : 0, h.getEpochTime()).add(h.getMultipleMessageFlag())
                    .add(h.getIssueofDataStation(), h.getClockSteeringIndicator(), h.getExternalClockIndicator()).add(h.getDivergenceFreeSmoothingIndicator()).add(h.getSmoothingInterval());
                for (long mask : new long[] {h.getSatellitesMask(), h.getSignalsMask(), h.getCellsMask()}) v.add(mask >>> 32, mask & 0xFFFFFFFFL);
                v.add(m.getData().size());
                for (RtcmMsmCellData c : m.getData()) {
                    RtcmMsmSatelliteData s = c.getSatelliteData();
                    RtcmMsmSignalData x = c.getSignalData();
                    var type = x.getSignalId().getCodeType();
                    v.add(s.getSatellite().getPRN(), type == null ? 0 : type.getName().charAt(1), type == null ? 0 : type.getName().charAt(2), s.getIntMillisRoughRange(), s.getModMillisRoughRange(), s.getRoughPhaserangeRate(),
                        s.getExtendedSatelliteData(), x.getFinePseudorange(), x.getFinePhaserange(), x.getFinePhaserangeRate(), x.getLockTimeIndicator()).add(x.getHalfCycleAmbiguityIndicator()).add(x.getCnr());
                }
                return v.all();
            }
            case RtcmCorrectionMessage<?, ?> m -> {
                RtcmCorrectionHeader h = m.getHeader();
                v.add(h.getEpochTime1s(), h.getSsrUpdateInterval().getUpdateInterval(), h.getMultipleMessageIndicator(), h.getIodSsr(), h.getSsrProviderId(), h.getSsrSolutionId(),
                    h instanceof RtcmOrbitCorrectionHeader o ? o.getSatelliteReferenceDatum() : 0, 0, 0, h.getNumberOfSatellites());
                for (RtcmCorrectionData d : m.getData()) {
                    v.add(m.getSatelliteSystem().getKey(), d.getSatelliteID());
                    switch (d) {
                        case RtcmOrbitCorrectionData o -> v.add(o.getGnssIod()).orbit(o.getOrbitCorrection()).none(3);
                        case RtcmClockCorrectionData c -> v.add(0).none(6).clock(c.getClockCorrection());
                        case RtcmCombinedCorrectionData c -> v.add(c.getGnssIod()).orbit(c.getOrbitCorrection()).clock(c.getClockCorrection());
                        default -> throw new IllegalStateException();
                    }
                    v.rest();
                }
                return v.all();
            }
            case SsrIm201 m -> {
                header(v, m.getHeader(), 0);
                v.add(m.getHeader().getVtecQualityIndicator(), m.getHeader().getNumberOfIonosphericLayers());
                for (SsrIm201Data d : m.getData()) {
                    v.add(d.getHeightIonosphericLayer(), d.getSphericalHarmonicsDegree(), d.getSphericalHarmonicsOrder());
                    for (double[] row : d.getCnm()) v.add(row);
                    for (double[] row : d.getSnm()) v.add(row);
                }
                return v.all();
            }
            case SsrIgmMessage<?, ?> m -> {
                header(v, m.getHeader(), m instanceof SsrIgm01 a ? a.getHeader().getCrsIndicator() : m instanceof SsrIgm03 a ? a.getHeader().getCrsIndicator() : 0);
                if (m.getHeader() instanceof SsrIgm06Header h) v.add(h.isConsistencyMaintained()).add(h.isMelbourneWubbenaConsistencyMaintained()); else v.add(0, 0);
                v.add(m.getHeader().getNumberOfSatellites());
                for (SsrIgmData d : m.getData()) {
                    v.add(m.getSatelliteSystem().getKey(), d.getSatelliteID());
                    switch (d) {
                        case SsrIgm01Data x -> v.add(x.getGnssIod()).orbit(x.getOrbitCorrection()).none(3).rest();
                        case SsrIgm02Data x -> v.add(0).none(6).clock(x.getClockCorrection()).rest();
                        case SsrIgm03Data x -> v.add(x.getGnssIod()).orbit(x.getOrbitCorrection()).clock(x.getClockCorrection()).rest();
                        case SsrIgm04Data x -> v.add(0).none(9).add(x.getHighRateClockCorrection(), 0, 0).none(2).add(0, 0);
                        case SsrIgm05Data x -> {
                            v.add(0).none(10).add(0, x.getNumberOfBiasesProcessed()).none(2).add(x.getCodeBiases().size());
                            for (CodeBias b : new TreeMap<>(x.getCodeBiases()).values()) v.add(b.getSignalID(), b.getCodeBias());
                            v.add(0);
                        }
                        case SsrIgm06Data x -> {
                            v.add(0).none(10).add(0, x.getNumberOfBiasesProcessed(), x.getYawAngle(), x.getYawRate(), 0, x.getPhaseBiases().size());
                            for (PhaseBias b : new TreeMap<>(x.getPhaseBiases()).values())
                                v.add(b.getSignalID()).add(b.isSignalInteger()).add(b.getSignalWideLaneIntegerIndicator(), b.getDiscontinuityCounter(), b.getPhaseBias());
                        }
                        case SsrIgm07Data x -> v.add(0).none(10).add(x.getSsrUra(), 0).none(2).add(0, 0);
                        default -> throw new IllegalStateException();
                    }
                }
                return v.all();
            }
            default -> throw new IllegalStateException(message.getClass().getName());
        }
    }

    static void header(Values v, SsrHeader h, int datum) {
        v.add(h.getSsrEpoch1s(), h.getSsrUpdateInterval(), h.getSsrMultipleMessageIndicator(), h.getIodSsr(), h.getSsrProviderId(), h.getSsrSolutionId(), datum);
    }

    static boolean same(double a, double b) { return Double.doubleToLongBits(a) == Double.doubleToLongBits(b); }

    static void compare(boolean igs, byte[] bytes) throws Exception {
        double[] want = null;
        long[][] orbit = {null};
        String why = null;
        EncodedMessage encoded = new ByteArrayEncodedMessage(bytes);
        encoded.start();
        try {
            List<Integer> all = List.of(0);
            // the Earth-fixed frame, slow to make, is not part of the contents
            want = values((igs ? new IgsSsrMessagesParser(all, scales, gcrf, gcrf) : new RtcmMessagesParser(all, scales, gcrf, gcrf)).parse(encoded, false), orbit);
        } catch (OrekitException e) {
            why = e.getSpecifier() == OrekitMessages.END_OF_ENCODED_MESSAGE ? "END" : e.getSpecifier() == OrekitMessages.UNKNOWN_ENCODED_MESSAGE_NUMBER ? "UNKNOWN"
                : e.getSpecifier() == OrekitMessages.TOO_LARGE_DATA_TYPE ? "TOO_MANY_SIGNALS" : e.toString();
        } catch (NullPointerException e) { why = "no data"; }
        RustGnssMessages.Message got = null;
        String reason = null;
        long[] words = null;
        try (Arena arena = Arena.ofConfined()) {
            got = RustGnssMessages.read(ctx, arena, igs, bytes, rollover);
            if (got.orbit() != null) words = got.orbit().toArray(JAVA_LONG);
        } catch (RustGnssMessages.MessageException e) { reason = e.reason.toString(); }
        compared++;
        String where = null;
        if ("no data".equals(why)) {
            lost++;
            // without a number somewhere, or it also ends too early
            boolean none = got != null && (Arrays.stream(got.values()).anyMatch(Double::isNaN) || words != null && Arrays.stream(words).skip(14).anyMatch(w -> Double.isNaN(Double.longBitsToDouble(w))));
            // or it is about a satellite without observations
            if (got != null && !none && got.number() > 1070 && got.number() < 1130) {
                Set<Double> seen = new HashSet<>();
                for (int i = 18; i < got.values().length; i += 13) seen.add(got.values()[i]);
                none = seen.size() < Long.bitCount((long) got.values()[11]) + Long.bitCount((long) got.values()[12]);
            }
            if (!none && !"END".equals(reason)) where = "no data in Orekit, " + reason;
        } else if (!Objects.equals(why, reason)) where = why + " and " + reason;
        else if (why != null) { switch (why) { case "END" -> cut++; case "UNKNOWN" -> unknown++; default -> crowded++; } }
        else {
            whole++;
            if (want.length != got.values().length || (orbit[0] == null) != (words == null)) where = want.length + " and " + got.values().length + " values";
            else {
                compared += want.length;
                for (int i = 0; i < want.length; i++) if (!same(want[i], got.values()[i])) { where = "value " + i + ", " + want[i] + " and " + got.values()[i]; break; }
                if (words != null) {
                    compared += orbit[0].length;
                    boolean state = orbit[0].length == 16, undated = state && orbit[0][2] == -0xFF;
                    for (int i = 0; i < orbit[0].length; i++) {
                        boolean date = state && (i == 1 || i == 2);
                        // the marks of dates that do not exist
                        if (undated && date) { if (i == 2 && words[2] >= 0) where = "there is a date"; continue; }
                        long a = orbit[0][i], b = words[i];
                        if (a != b && !(Double.isNaN(Double.longBitsToDouble(a)) && Double.isNaN(Double.longBitsToDouble(b)))) { where = "word " + i + " of the orbit, " + Double.longBitsToDouble(a) + " and " + Double.longBitsToDouble(b); break; }
                    }
                }
            }
        }
        if (where != null && differ++ < 3) System.out.println("  " + (got == null ? "message" : got.number()) + ": " + where);
    }

    static void report(String what) {
        if (differ != 0 || whole == 0) failures++;
        System.out.printf("%s %s: %,d whole messages, %,d cut off, %,d of unknown types, %,d with too many signals, %,d that Orekit loses for a field without data; %,d values, %,d differ%n",
            differ == 0 && whole > 0 ? "PASS" : "FAIL", what, whole, cut, unknown, crowded, lost, compared, differ);
        compared = differ = whole = cut = unknown = crowded = lost = 0;
    }

    static void put(byte[] bytes, int at, int n, long value) {
        for (int i = 0; i < n; i++) {
            int bit = at + i, mask = 0x80 >> (bit & 7);
            if ((value >>> (n - 1 - i) & 1) != 0) bytes[bit >> 3] |= (byte) mask; else bytes[bit >> 3] &= (byte) ~mask;
        }
    }

    /** A mask with few bits. */
    static long few(SplittableRandom r, int bits, int most) {
        long mask = 0;
        for (int i = r.nextInt(most + 1); i > 0; i--) mask |= 1L << r.nextInt(bits);
        return mask;
    }

    static void random(String what, boolean igs, int passes, int bits, int... numbers) throws Exception {
        SplittableRandom r = new SplittableRandom(what.hashCode());
        DateComponents usual = GNSSDate.getRolloverReference();
        for (int k = 0; k < passes; k++) {
            int number = numbers[k % numbers.length];
            byte[] bytes = new byte[bits / 8 + 1];
            r.nextBytes(bytes);
            // lowest numbers of fields, zeros and ones
            for (int i = r.nextInt(3) == 0 ? r.nextInt(8) : 0; i > 0; i--) {
                int n = 1 + r.nextInt(40);
                put(bytes, 60 + r.nextInt(bits - 100), n, switch (r.nextInt(3)) { case 0 -> 1L << (n - 1); case 1 -> 0; default -> -1; });
            }
            if (igs) { put(bytes, 0, 12, 4076); put(bytes, 15, 8, number); } else put(bytes, 0, 12, number);
            if (numbers == OBSERVATIONS) {
                put(bytes, 73, 64, r.nextInt(50) == 0 ? r.nextLong() : few(r, 64, 14));
                put(bytes, 137, 32, few(r, 32, 5));
            }
            if (number == 1019 && r.nextInt(3) == 0) {
                // weeks for which the time decides about the cycle of 1024 weeks, counted from another day
                rollover = new DateComponents(usual, -r.nextInt(1000));
                GNSSDate.setRolloverReference(rollover);
                int day = rollover.getJ2000Day() - DateComponents.GPS_EPOCH.getJ2000Day();
                put(bytes, 18, 10, Math.floorMod(day / 7 + 512 + r.nextInt(-2, 3), 1024));
            }
            compare(igs, r.nextInt(10) == 0 ? Arrays.copyOf(bytes, r.nextInt(bytes.length)) : bytes);
            if (rollover != null) { rollover = null; GNSSDate.setRolloverReference(usual); }
        }
        report(what);
    }

    /** Strings of bits in the sources of Orekit's tests. */
    static void tests(Path folder) throws Exception {
        List<Path> files;
        try (var all = Files.walk(folder)) { files = all.filter(p -> p.getFileName().toString().matches("(Rtcm1|SsrI).*Test.java")).sorted().toList(); }
        Pattern bits = Pattern.compile("(?:\"[01]+\"\\s*\\+?\\s*)+"), part = Pattern.compile("[01]+");
        for (Path file : files) {
            Matcher m = bits.matcher(Files.readString(file).replaceAll("//.*", ""));
            while (m.find()) {
                StringBuilder all = new StringBuilder();
                for (Matcher p = part.matcher(m.group()); p.find();) all.append(p.group());
                byte[] bytes = new byte[(all.length() + 7) / 8];
                for (int i = 0; i < all.length(); i++) put(bytes, i, 1, all.charAt(i) - '0');
                compare(file.getFileName().toString().startsWith("Ssr"), bytes);
            }
        }
        report("messages of Orekit's tests");
    }

    /** Frames in a recorded stream, by their checksums. */
    static void stream(Path file) throws Exception {
        byte[] all = Files.readAllBytes(file);
        for (int at = 0; at + 6 < all.length; at++) {
            if (all[at] != (byte) 0xD3) continue;
            int n = (all[at + 1] & 3) << 8 | all[at + 2] & 0xFF, crc = 0;
            if (at + 6 + n > all.length) continue;
            for (int i = 0; i < n + 6; i++) {
                crc ^= (all[at + i] & 0xFF) << 16;
                for (int j = 0; j < 8; j++) { crc <<= 1; if ((crc & 0x1000000) != 0) crc ^= 0x1864CFB; }
            }
            if (crc == 0) compare(false, Arrays.copyOfRange(all, at + 3, at + 3 + n));
        }
        report("stream of broadcast ephemerides");
    }

    public static void main(String[] args) throws Throwable {
        int passes = args.length > 0 ? 100 * Integer.parseInt(args[0]) : 200000;
        ctx = new RustContext(Setup.orekitData());
        scales = DataContext.getDefault().getTimeScales();
        gcrf = FramesFactory.getGCRF();
        Path repo = Path.of(System.getProperty("orekit.repo"));
        tests(repo.resolve("src/test/java/org/orekit/gnss/metric/messages"));
        stream(repo.resolve("src/test/resources/gnss/ntrip/RTCM3EPH01.dat"));
        random("ephemerides", false, passes, 512, EPHEMERIDES);
        random("observations", false, passes, 7000, OBSERVATIONS);
        random("corrections of RTCM", false, passes / 10, 14000, CORRECTIONS);
        List<Integer> numbers = new ArrayList<>();
        for (int system = 20; system <= 120; system += 20) for (int kind = 1; kind <= 7; kind++) numbers.add(system + kind);
        random("corrections of the IGS", true, passes / 10, 66000, numbers.stream().mapToInt(i -> i).toArray());
        random("ionosphere of the IGS", true, passes / 100, 40000, 201);
        random("any number, RTCM", false, passes / 10, 20000, new SplittableRandom(1).ints(4096, 0, 4096).toArray());
        random("any number, IGS", true, passes / 10, 66000, new SplittableRandom(1).ints(256, 0, 256).toArray());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED, VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
