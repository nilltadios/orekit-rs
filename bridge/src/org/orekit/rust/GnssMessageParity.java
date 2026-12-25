package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import java.util.stream.IntStream;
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

    /** The names of the Rust side for what Orekit does not read. */
    static String why(OrekitException e) {
        return e.getSpecifier() == OrekitMessages.END_OF_ENCODED_MESSAGE ? "END" : e.getSpecifier() == OrekitMessages.UNKNOWN_ENCODED_MESSAGE_NUMBER ? "UNKNOWN"
            : e.getSpecifier() == OrekitMessages.TOO_LARGE_DATA_TYPE ? "TOO_MANY_SIGNALS" : e.toString();
    }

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
        } catch (OrekitException e) { why = why(e); } catch (NullPointerException e) { why = "no data"; }
        compare(igs, bytes, want, orbit[0], why);
    }

    /** Compares a message with what Orekit reads from it, or with why it does not. */
    static void compare(boolean igs, byte[] bytes, double[] want, long[] orbit, String why) {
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
            if (want.length != got.values().length || (orbit == null) != (words == null)) where = want.length + " and " + got.values().length + " values";
            else {
                compared += want.length;
                for (int i = 0; i < want.length; i++) if (!same(want[i], got.values()[i])) { where = "value " + i + ", " + want[i] + " and " + got.values()[i]; break; }
                if (words != null) {
                    compared += orbit.length;
                    boolean state = orbit.length == 16, undated = state && orbit[2] == -0xFF;
                    for (int i = 0; i < orbit.length; i++) {
                        boolean date = state && (i == 1 || i == 2);
                        // the marks of dates that do not exist
                        if (undated && date) { if (i == 2 && words[2] >= 0) where = "there is a date"; continue; }
                        long a = orbit[i], b = words[i];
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

    /** A frame around a message. */
    static byte[] frame(byte[] message) {
        byte[] f = new byte[message.length + 6];
        put(f, 0, 8, 0xD3);
        put(f, 14, 10, message.length);
        System.arraycopy(message, 0, f, 3, message.length);
        return checked(f);
    }

    /** With the right checksum at its end. */
    static byte[] checked(byte[] f) {
        int crc = 0;
        for (int i = 0; i < f.length - 3; i++) {
            crc ^= (f[i] & 0xFF) << 16;
            for (int j = 0; j < 8; j++) { crc <<= 1; if ((crc & 0x1000000) != 0) crc ^= 0x1864CFB; }
        }
        put(f, 8 * f.length - 24, 24, crc);
        return f;
    }

    /** A message that is mostly whole. */
    static byte[] message(SplittableRandom r, boolean igs) {
        int[] kind = igs || r.nextInt(3) == 0 ? CORRECTIONS : r.nextBoolean() ? EPHEMERIDES : OBSERVATIONS;
        byte[] bytes = new byte[kind == EPHEMERIDES ? 64 : r.nextInt(5) == 0 ? 1023 : 600 + r.nextInt(424)];
        r.nextBytes(bytes);
        if (igs) { put(bytes, 0, 12, 4076); put(bytes, 15, 8, 20 * r.nextInt(1, 7) + r.nextInt(1, 8)); put(bytes, 72, 4, 0); return bytes; }
        put(bytes, 0, 12, kind[r.nextInt(kind.length)]);
        if (kind == CORRECTIONS) put(bytes, 62, 2, 0);
        if (kind == OBSERVATIONS) { put(bytes, 73, 64, few(r, 64, 8)); put(bytes, 137, 32, few(r, 32, 3)); }
        return bytes;
    }

    /** Streams with whole and damaged frames and other bytes between them, in pieces of any size. */
    static void frames(int passes) throws Exception {
        SplittableRandom r = new SplittableRandom(17);
        record Found(double[] values, long[] orbit) { }
        int frames = 0, given = 0, stopped = 0;
        long size = 0;
        for (int k = 0; k < passes; k++) {
            boolean igs = r.nextInt(3) == 0, ignore = r.nextInt(3) > 0;
            ByteArrayOutputStream out = new ByteArrayOutputStream();
            // the longest are longer than Orekit's buffer of 16384 bytes
            for (int i = r.nextInt(4) == 0 ? r.nextInt(80) : r.nextInt(12); i > 0; i--) {
                byte[] f = frame(message(r, igs));
                switch (r.nextInt(20)) {
                    // one bit is wrong, also of the length or the checksum
                    case 0, 1 -> { int at = r.nextInt(3) == 0 ? r.nextInt(24) : r.nextInt(8 * f.length); f[at / 8] ^= (byte) (0x80 >> at % 8); }
                    case 2 -> f = Arrays.copyOf(f, r.nextInt(f.length));
                    case 3 -> f = Arrays.copyOfRange(f, r.nextInt(f.length), f.length);
                    case 4 -> { f = new byte[r.nextInt(300)]; r.nextBytes(f); }
                    // many starts of frames
                    case 5 -> { f = new byte[r.nextInt(300)]; for (int j = 0; j < f.length; j++) f[j] = (byte) (r.nextInt(3) == 0 ? 0xD3 : r.nextInt(3)); }
                    // the start of a longer frame just before a good one
                    case 6 -> out.write(new byte[] {(byte) 0xD3, (byte) r.nextInt(256), (byte) r.nextInt(256)});
                    // bits without meaning are not 0
                    case 7, 8 -> { put(f, 8, 6, r.nextInt(64)); checked(f); }
                    // a type that Orekit does not know, or not in this place
                    case 9 -> { if (ignore || r.nextInt(5) == 0) { put(f, 24, 12, igs ? 4076 : r.nextInt(4096)); if (igs) put(f, 39, 8, r.nextInt(256)); checked(f); } }
                    // a frame around one, which is found if the outer one is damaged
                    case 10 -> { byte[] inner = message(r, igs); if (inner.length < 1000) { f = frame(frame(inner)); if (!ignore || r.nextInt(4) > 0) f[f.length - 1] ^= 1; } }
                    case 11 -> { if (r.nextInt(6) == 0) f = frame(new byte[r.nextInt(3)]); }
                    default -> { }
                }
                out.write(f);
            }
            byte[] stream = out.toByteArray();
            size += stream.length;
            int[] wanted = igs || r.nextInt(3) > 0 ? new int[] {0} : new int[] {1019, OBSERVATIONS[r.nextInt(6)], CORRECTIONS[r.nextInt(9)]};
            List<Found> found = new ArrayList<>();
            Map<Integer, org.orekit.gnss.metric.ntrip.MessageObserver> observers = new HashMap<>();
            for (int number : wanted) observers.put(number, (mountPoint, message) -> {
                long[][] orbit = {null};
                try { found.add(new Found(values(message, orbit), orbit[0])); } catch (Exception e) { throw new IllegalStateException(e); }
            });
            String why = null;
            int most = List.of(1, 5, 100, 1500, 20000).get(r.nextInt(5));
            try {
                OrekitException e = CannedStream.read(stream, n -> r.nextInt(1, most + 1), igs ? org.orekit.gnss.metric.ntrip.Type.IGS_SSR : org.orekit.gnss.metric.ntrip.Type.RTCM, ignore, observers);
                if (e != null) why = why(e);
            } catch (NullPointerException e) { why = "no data"; }
            // the same with the frames of Rust, up to the message where Orekit stops
            RustGnssMessages.Frames reader = new RustGnssMessages.Frames();
            int next = 0;
            boolean ended = false;
            for (int at = 0; at < stream.length && !ended;) {
                int to = Math.min(stream.length, at + r.nextInt(1, 1 + List.of(1, 5, 100, 1500, 20000).get(r.nextInt(5))));
                for (byte[] message : reader.add(Arrays.copyOfRange(stream, at, to))) {
                    frames++;
                    boolean known = true;
                    try (Arena arena = Arena.ofConfined()) { RustGnssMessages.read(ctx, arena, igs, message, null); } catch (RustGnssMessages.MessageException e) { known = e.reason != RustGnssMessages.Reason.UNKNOWN; }
                    if (!known && ignore) continue;
                    int number = message.length < 2 ? -1 : (message[0] & 0xFF) << 4 | (message[1] & 0xFF) >> 4;
                    if (known && number >= 0 && wanted[0] != 0 && Arrays.stream(wanted).noneMatch(w -> w == number)) continue;
                    ended = next == found.size();
                    if (ended) compare(igs, message, null, null, why == null ? "nothing in Orekit" : why);
                    else { compare(igs, message, found.get(next).values, found.get(next).orbit, null); next++; }
                    if (ended) break;
                }
                at = to;
            }
            compared++;
            if (next != found.size() || ended != (why != null)) { if (differ++ < 3) System.out.println("  stream " + k + ": " + next + " messages of " + found.size() + ", " + why); }
            int half = r.nextInt(stream.length + 1);
            same(stream, List.of(Arrays.copyOf(stream, half), Arrays.copyOfRange(stream, half, stream.length)), "stream " + k);
            given += found.size();
            if (why != null) stopped++;
        }
        report(String.format("%,d streams in pieces, %.1f MB, with %,d frames, %,d messages for observers, %,d where Orekit stops", passes, size / 1e6, frames, given, stopped));
    }

    /** The messages in the frames of a stream, found in a plain way; at last the start of a frame that is not complete. */
    static List<byte[]> plain(byte[] all) {
        List<byte[]> messages = new ArrayList<>();
        int at = 0;
        while (at < all.length) {
            if (all[at] != (byte) 0xD3) { at++; continue; }
            int n = at + 3 > all.length ? 1 << 20 : (all[at + 1] & 3) << 8 | all[at + 2] & 0xFF;
            if (at + 6 + n > all.length) break;
            byte[] f = Arrays.copyOfRange(all, at, at + 6 + n);
            if (!Arrays.equals(f, checked(f.clone()))) { at++; continue; }
            messages.add(Arrays.copyOfRange(f, 3, 3 + n));
            at += 6 + n;
        }
        messages.add(Arrays.copyOfRange(all, at, all.length));
        return messages;
    }

    /** Compares the frames of Rust with these, also where Orekit has stopped. */
    static void same(byte[] all, List<byte[]> pieces, String what) {
        List<byte[]> want = plain(all), got = new ArrayList<>();
        RustGnssMessages.Frames reader = new RustGnssMessages.Frames();
        pieces.forEach(p -> got.addAll(reader.add(p)));
        compared++;
        if (got.size() != want.size() - 1 || reader.waiting() != want.getLast().length || !IntStream.range(0, got.size()).allMatch(i -> Arrays.equals(got.get(i), want.get(i)))) {
            if (differ++ < 3) System.out.println("  " + what + ": " + got.size() + " and " + (want.size() - 1) + " frames, " + reader.waiting() + " and " + want.getLast().length + " bytes left");
        }
    }

    /** Frames in a recorded stream, by their checksums. */
    static void stream(Path file) throws Exception {
        byte[] all = Files.readAllBytes(file);
        List<byte[]> messages = plain(all);
        for (byte[] message : messages.subList(0, messages.size() - 1)) compare(false, message);
        same(all, List.of(all), "recorded stream");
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
        frames(passes / 100);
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
