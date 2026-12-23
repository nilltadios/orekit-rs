package org.orekit.rust;

import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import org.orekit.errors.*;
import org.orekit.gnss.metric.parser.ByteArrayEncodedMessage;
import org.orekit.gnss.rflink.gps.*;

/** Compares subframes of GPS with Orekit, bit for bit: those of Orekit's tests and random ones of all kinds, also cut off, with wrong bits and of unknown kinds. */
public final class GpsSubFrameParity {
    static long compared, differ, failures, cut, broken, invalid;
    static final Map<String, Long> KINDS = new TreeMap<>();

    static double[] values(SubFrame f) {
        List<Double> v = new ArrayList<>();
        add(v, f.getMessage(), f.getIntegrityStatus(), f.getTow(), f.getAlert(), f.getAntiSpoofing(), f.getId());
        if (f instanceof SubFrame45 x) add(v, x.getDataId(), x.getSvId()); else add(v, 0, 0);
        switch (f) {
            case SubFrame1 x -> add(v, x.getWeekNumber(), x.getCaOrPFlag(), x.getUraIndex(), x.getSvHealth(), x.getIODC(), x.getL2PDataFlag(), x.getReserved04(), x.getReserved05(), x.getReserved06(), x.getReserved07(),
                x.getTGD(), x.getTOC(), x.getAF0(), x.getAF1(), x.getAF2());
            case SubFrame2 x -> add(v, x.getIODE(), x.getCrs(), x.getDeltaN(), x.getM0(), x.getCuc(), x.getE(), x.getCus(), x.getSqrtA(), x.getToe(), x.getFitInterval(), x.getAODO());
            case SubFrame3 x -> add(v, x.getCic(), x.getUppercaseOmega0(), x.getCis(), x.getI0(), x.getCrc(), x.getLowercaseOmega(), x.getOmegaDot(), x.getIODE(), x.getIDot());
            case SubFrameAlmanac x -> {
                if (x.getPRN() != x.getSvId()) throw new IllegalStateException();
                add(v, x.getE(), x.getToaA(), x.getDeltai(), x.getOmegaDot(), x.getSvHealth(), x.getSqrtA(), x.getUppercaseOmega0(), x.getLowercaseOmega(), x.getM0(), x.getAF0(), x.getAF1());
            }
            case SubFrameDummyAlmanac _ -> { }
            case SubFrame4A x -> add(v, x.getReserved03(), x.getReserved04(), x.getReserved05(), x.getReserved06(), x.getReserved07(), x.getReserved08(), x.getReservedA09(), x.getReservedB09(), x.getReserved10());
            case SubFrame4B x -> add(v, x.getReserved03(), x.getReserved04(), x.getReserved05(), x.getReserved06(), x.getReserved07(), x.getReserved08(), x.getReserved09(), x.getReserved10(), 0);
            case SubFrame4C x -> {
                // Orekit has no getter for the availability, the first two bits after the number of the page
                add(v, Double.NaN);
                for (int i = 1; i <= SubFrame4C.NB_ERD; i++) add(v, x.getERD(i));
            }
            case SubFrame4D x -> add(v, x.getAlpha0(), x.getAlpha1(), x.getAlpha2(), x.getAlpha3(), x.getBeta0(), x.getBeta1(), x.getBeta2(), x.getBeta3(), x.getA0(), x.getA1(), x.getTot(), x.getWeekNumberT(), x.getDeltaTLs(),
                x.getWeekNumberLsf(), x.getDn(), x.getDeltaTLsf(), x.getReserved10());
            case SubFrame4E x -> {
                for (int i = 1; i <= SubFrame4E.NB_AS; i++) add(v, x.getAntiSpoofing(i));
                add(v, x.getReserved8(), x.getReserved10());
                for (int i = 1; i <= SubFrame4E.NB_SVH; i++) add(v, x.getSvHealth(i));
            }
            case SubFrame5B x -> {
                add(v, x.getTOA(), x.getWeekNumber());
                for (int i = 1; i <= 24; i++) add(v, x.getSvHealth(i));
                add(v, x.getReservedA10(), x.getReservedB10());
            }
            default -> throw new IllegalStateException(f.getClass().getName());
        }
        return v.stream().mapToDouble(d -> d).toArray();
    }

    static void add(List<Double> v, double... x) { for (double d : x) v.add(d); }

    static void compare(byte[] bytes) {
        double[] want = null, got = null;
        String why = null, reason = null, kind = "";
        try {
            SubFrame f = SubFrame.parse(new ByteArrayEncodedMessage(bytes));
            kind = f.getClass().getSimpleName();
            want = values(f);
            if (f instanceof SubFrame4C) want[8] = bytes[8] >> 2 & 3;
        } catch (OrekitException e) {
            why = e.getSpecifier() == OrekitMessages.END_OF_ENCODED_MESSAGE ? "END 0" : (e.getSpecifier() == OrekitMessages.GNSS_PARITY_ERROR ? "PARITY " : e.getSpecifier() == OrekitMessages.INVALID_GNSS_DATA ? "INVALID " : "? ") + e.getParts()[0];
        }
        try { got = RustGpsSubFrames.read(bytes); } catch (RustGpsSubFrames.SubFrameException e) { reason = e.getMessage(); }
        String where = null;
        compared++;
        if (!Objects.equals(why, reason)) where = why + " and " + reason;
        else if (why != null) { if (why.startsWith("E")) cut++; else if (why.startsWith("P")) broken++; else invalid++; }
        else {
            KINDS.merge(kind, 1L, Long::sum);
            compared += want.length;
            if (want.length != got.length) where = want.length + " and " + got.length + " values";
            else for (int i = 0; i < want.length; i++) if (Double.doubleToRawLongBits(want[i]) != Double.doubleToRawLongBits(got[i])) { where = "value " + i + ", " + want[i] + " and " + got[i]; break; }
        }
        if (where != null && differ++ < 5) System.out.println("  " + kind + ": " + where);
    }

    static void report(String what, int kinds) {
        boolean fine = differ == 0 && KINDS.size() == kinds;
        if (!fine) failures++;
        System.out.printf("%s %s: %s, %,d cut off, %,d with a wrong parity, %,d of no kind; %,d values, %,d differ%n", fine ? "PASS" : "FAIL", what, KINDS, cut, broken, invalid, compared, differ);
        compared = differ = cut = broken = invalid = 0;
        KINDS.clear();
    }

    /** A word with the bits of its parity. */
    static int word(int previous, int data) {
        for (int parity = 0; parity < 64; parity++) if (SubFrame.checkParity(previous, data & ~0x3F | parity)) return data & ~0x3F | parity;
        throw new IllegalStateException();
    }

    static byte[] bytes(int[] words) {
        byte[] bytes = new byte[38];
        for (int i = 0; i < 300; i++) if ((words[i / 30] >>> 29 - i % 30 & 1) != 0) bytes[i / 8] |= (byte) (0x80 >> i % 8);
        return bytes;
    }

    static void random(int passes) {
        SplittableRandom r = new SplittableRandom(7);
        for (int k = 0; k < passes; k++) {
            int[] words = new int[10];
            for (int i = 0; i < 10; i++) {
                int data = switch (r.nextInt(12)) { case 0 -> 0; case 1 -> 0x3FFFFFFF; case 2 -> 1 << r.nextInt(30); default -> r.nextInt() & 0x3FFFFFFF; };
                if (i == 0 && r.nextInt(50) != 0) data = data & 0x3FFFFF | 0x8b << 22;
                if (i == 1 && r.nextInt(50) != 0) data = data & ~0x700 | (r.nextInt(3) > 0 ? 4 + r.nextInt(2) : 1 + r.nextInt(3)) << 8;
                if (i == 2 && r.nextInt(3) > 0) data = data & ~(0x3F << 22) | (r.nextInt(12) == 0 ? 0 : 25 + r.nextInt(39)) << 22;
                words[i] = word(i == 0 ? 0 : words[i - 1], data);
            }
            byte[] bytes = bytes(words);
            // one wrong bit, or words that are missing
            if (r.nextInt(20) == 0) { int bit = r.nextInt(300); bytes[bit / 8] ^= (byte) (0x80 >> bit % 8); }
            compare(r.nextInt(50) == 0 ? Arrays.copyOf(bytes, r.nextInt(38)) : bytes);
        }
        report("random subframes", 12);
    }

    /** Hexadecimal strings in the source of Orekit's tests. */
    static void tests(Path file) throws Exception {
        Matcher m = Pattern.compile("EncodedMessage\\(\"([0-9a-fA-F]{70,})\"").matcher(Files.readString(file));
        while (m.find()) compare(HexFormat.of().parseHex(m.group(1)));
        report("subframes of Orekit's tests", 11);
    }

    public static void main(String[] args) throws Throwable {
        int passes = args.length > 0 ? 1000 * Integer.parseInt(args[0]) : 2000000;
        tests(Path.of(System.getProperty("orekit.repo"), "src/test/java/org/orekit/gnss/rflink/gps/SubFramesTest.java"));
        random(passes);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED, VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
