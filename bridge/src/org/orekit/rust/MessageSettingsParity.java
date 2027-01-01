package org.orekit.rust;

import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.function.Function;
import java.util.regex.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.files.ccsds.ndm.ParsedUnitsBehavior;
import org.orekit.files.ccsds.ndm.adm.acm.*;
import org.orekit.files.ccsds.utils.lexical.*;
import org.orekit.rust.CcsdsParity.Input;
import org.orekit.rust.RustCcsds.Kind;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.TimeStampedAngularCoordinates;

/**
 * Compares CCSDS messages read with other settings than the usual ones: which units count, and filters that leave out, rename or replace
 * parts of a message. The messages are those of Orekit's tests, with other units and with keys changed at random. Argument: copies of each file.
 */
public final class MessageSettingsParity {
    /** The changes that {@link RustCcsds} knows, as a filter of Orekit. */
    static Function<ParseToken, List<ParseToken>> filter(String changes) {
        List<String[]> all = changes.lines().map(l -> l.split("\t", -1)).toList();
        return t -> {
            if (t.getType() == TokenType.RAW_LINE) return List.of(t);
            List<String[]> own = all.stream().filter(c -> c[0].equals(t.getName())).toList();
            if (own.isEmpty()) return List.of(t);
            return own.stream().filter(c -> c.length > 1)
                .map(c -> new ParseToken(t.getType(), c[1], c.length > 2 ? c[2] : t.getRawContent(), t.getUnits(), t.getLineNumber(), t.getFileName())).toList();
        };
    }

    private static final Pattern UNIT = Pattern.compile("(?<=\\[)[^\\]\\[]+(?=\\])|(?<=units=\")[^\"]+(?=\")");
    private static final Map<String, List<String>> UNITS = Map.of(
        "km", List.of("km", "m", "cm", "n/a", "km/s", "1000*m"), "km/s", List.of("km/s", "m/s", "km/h", "km", "km.s⁻¹"), "deg", List.of("deg", "rad", "°", "'", "km", "1/360.rev"),
        "s", List.of("s", "min", "h", "d", "m"), "kg", List.of("kg", "g", "t", "m"), "km**2", List.of("km**2", "m**2", "km*m", "km"), "%", List.of("%", "1", "n/a"));

    static byte[] otherUnits(byte[] text, SplittableRandom random) {
        return UNIT.matcher(new String(text, StandardCharsets.UTF_8)).replaceAll(m -> {
            List<String> others = UNITS.get(m.group());
            return Matcher.quoteReplacement(others == null || random.nextInt(4) > 0 ? m.group() : others.get(random.nextInt(random.nextInt(3) == 0 ? others.size() : Math.min(3, others.size()))));
        }).getBytes(StandardCharsets.UTF_8);
    }

    private static final Pattern ENTRY = Pattern.compile("(?m)^\\s*([A-Z][A-Z0-9_]*)\\s*=\\s*(.*?)\\s*(?:\\[.*)?$|<([A-Z][A-Z0-9_]*)(?: [^>]*)?>([^<]*)</");

    /** Some keys of the message, left out, renamed, doubled, or with a value of this or another key. */
    static String changes(byte[] text, SplittableRandom random) {
        List<String[]> entries = new ArrayList<>();
        for (Matcher m = ENTRY.matcher(new String(text, StandardCharsets.UTF_8)); m.find(); ) entries.add(m.group(1) != null ? new String[] {m.group(1), m.group(2)} : new String[] {m.group(3), m.group(4)});
        if (entries.isEmpty()) return "";
        StringBuilder out = new StringBuilder();
        for (int i = random.nextInt(1, 4); i > 0; i--) {
            String[] a = entries.get(random.nextInt(entries.size())), b = entries.get(random.nextInt(entries.size()));
            out.append(a[0]).append(switch (random.nextInt(8)) {
                case 0, 1, 2 -> "";
                case 3 -> "\t" + b[0];
                case 4 -> "\t" + a[0] + "\n" + a[0] + "\tCOMMENT";
                case 5 -> "\tCOMMENT\tleft out";
                case 6 -> "\t" + a[0] + "\t";
                default -> "\t" + a[0] + "\t" + entries.stream().filter(e -> e[0].equals(a[0])).skip(random.nextInt((int) entries.stream().filter(e -> e[0].equals(a[0])).count())).findFirst().orElseThrow()[1];
            }).append('\n');
        }
        return out.toString();
    }

    /** The numbers of all kinds of attitudes and rates for motions, some of them about an axis of the frame. */
    static long elements(SplittableRandom r, int n) {
        long differ = 0;
        for (int i = 0; i < n; i++) {
            Rotation q = r.nextInt(8) == 0 ? new Rotation(List.of(Vector3D.PLUS_I, Vector3D.PLUS_J, Vector3D.PLUS_K).get(r.nextInt(3)), r.nextInt(8) * Math.PI / 4, RotationConvention.FRAME_TRANSFORM)
                : new Rotation(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, true);
            Vector3D rate = r.nextInt(8) == 0 ? Vector3D.ZERO : new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
            AttitudeElementsType kind = AttitudeElementsType.values()[r.nextInt(3)];
            RateElementsType rates = RateElementsType.values()[r.nextInt(5)];
            RotationOrder order = RotationOrder.values()[r.nextInt(RotationOrder.values().length)];
            TimeStampedAngularCoordinates motion = new TimeStampedAngularCoordinates(AbsoluteDate.J2000_EPOCH, q, rate, Vector3D.ZERO);
            double[] want;
            try { want = java.util.stream.DoubleStream.concat(Arrays.stream(kind.toRawElements(q, order)), Arrays.stream(rates.toRawElements(motion, order))).toArray(); } catch (org.orekit.errors.OrekitException e) { want = null; }
            double[] got = RustCcsds.elements(kind, rates, order, CcsdsParity.motion(motion));
            if (!Arrays.equals(want, got) && differ++ < 5) System.out.printf("  %s %s %s: Orekit %s, Rust %s%n", kind, rates, order, Arrays.toString(want), Arrays.toString(got));
        }
        return differ;
    }

    /** An ACM in XML, of which Orekit's tests have none, as Orekit writes it. */
    static Input inXml(SplittableRandom r) {
        while (true) {
            Input text = CcsdsParity.attitudes(AttitudeElementsType.values()[r.nextInt(3)], RateElementsType.values()[r.nextInt(5)]);
            try {
                return new Input(text.kind(), "made-up", CcsdsParity.write(CcsdsParity.java(text), r.nextBoolean() ? RustCcsds.Style.XML : RustCcsds.Style.XML_WITH_UNITS, 0).getBytes(StandardCharsets.UTF_8));
            } catch (java.io.IOException | RuntimeException e) { /* another one */ }
        }
    }

    public static void main(String[] args) throws Exception {
        CcsdsParity.start();
        CcsdsParity.ctx = new RustContext(Setup.orekitData(), true);
        CcsdsParity.data = MessageTimesParity.exact();
        int copies = args.length > 0 ? Integer.parseInt(args[0]) : 30, failed = 0;
        SplittableRandom random = Seeds.random(94);
        List<Input> files = CcsdsParity.files();
        for (ParsedUnitsBehavior units : ParsedUnitsBehavior.values()) for (boolean filtered : new boolean[] {false, true}) {
            CcsdsParity.compared = CcsdsParity.differ = 0;
            Map<String, Integer> outcomes = new TreeMap<>();
            for (Input f : files) for (int i = 0; i < copies; i++) {
                byte[] text = i == 0 ? f.text() : otherUnits(f.text(), random);
                CcsdsParity.units = units;
                CcsdsParity.changes = filtered ? changes(f.text(), random) : "";
                // the port has no use for it in an OEM and reads one whose center is not known
                CcsdsParity.withoutMu = i % 3 == 1 && f.kind() != Kind.OEM;
                long before = CcsdsParity.differ;
                String outcome = CcsdsParity.compare(new Input(f.kind(), f.name(), text));
                if (before == 0 && CcsdsParity.differ > 0) System.out.println("--- " + f.name() + ", " + outcome + ", first: " + CcsdsParity.first + "; changes:\n" + CcsdsParity.changes);
                outcomes.merge(CcsdsParity.reason(outcome), 1, Integer::sum);
            }
            boolean good = CcsdsParity.differ == 0 && outcomes.keySet().stream().anyMatch(o -> o.startsWith("read by both"));
            if (!good) failed++;
            System.out.printf("%s units %s%s: %s; %,d values, %,d differ%s%n", good ? "PASS" : "FAIL", units, filtered ? " and parts changed" : "", outcomes, CcsdsParity.compared, CcsdsParity.differ,
                good ? "" : "; first: " + CcsdsParity.first);
        }
        CcsdsParity.units = ParsedUnitsBehavior.CONVERT_COMPATIBLE;
        CcsdsParity.withoutMu = false;
        // messages with comments of their own, whose parts go through the filter twice
        List<Input> xml = CcsdsParity.xml();
        failed += CcsdsParity.madeUp("NDM with parts changed", 40 * copies, () -> {
            Input one = CcsdsParity.several(xml);
            String some = changes(one.text(), random);
            CcsdsParity.changes = switch (random.nextInt(5)) { case 0 -> "COMMENT\n"; case 1 -> "COMMENT\tCOMMENT\tother\n"; case 2 -> "COMMENT\tCOMMENT\nCOMMENT\tCOMMENT\tmore\n"; default -> some; };
            if (random.nextInt(3) > 0) return one;
            return new Input(one.kind(), one.name(), new String(one.text(), StandardCharsets.UTF_8).replaceFirst("<COMMENT>made_up  \\d</COMMENT>", "<COMMENT/>").getBytes(StandardCharsets.UTF_8));
        });
        CcsdsParity.changes = "";
        failed += CcsdsParity.madeUp("ACM in XML", 20 * copies, () -> inXml(random));
        failed += CcsdsParity.madeUp("NDM with ACM", 10 * copies, () -> CcsdsParity.several(java.util.stream.Stream.generate(() -> inXml(random)).limit(3).toList()));
        // orbits around several bodies in one message, which alone say how strong the attraction is
        List<Input> orbits = files.stream().filter(f -> f.kind() == Kind.OCM && new String(f.text(), StandardCharsets.UTF_8).split("TRAJ_START").length > 2).toList();
        CcsdsParity.withoutMu = true;
        failed += CcsdsParity.madeUp("OCM with several centers", 2 * copies, () -> {
            Input f = orbits.get(random.nextInt(orbits.size()));
            String[] bodies = {"EARTH", "MOON", "MARS", "SUN", "ZZ"};
            String text = Pattern.compile("(CENTER_NAME\\s*= )EARTH").matcher(new String(f.text(), StandardCharsets.UTF_8)).replaceAll(m -> m.group(1) + bodies[random.nextInt(random.nextInt(4) + 2)]);
            return new Input(f.kind(), f.name(), (random.nextBoolean() ? text : text.replaceAll("(?m)^GM .*\\R", "")).getBytes(StandardCharsets.UTF_8));
        });
        CcsdsParity.withoutMu = false;
        // tables in XML, which Orekit's tests have for few kinds of messages; Orekit loses some values when it writes, but what is left is a message
        List<Input> tables = new ArrayList<>();
        for (Input f : files) if (f.kind() == Kind.OCM) try {
            String text = CcsdsParity.write(CcsdsParity.java(f), RustCcsds.Style.XML, 0);
            if (text.contains("<cov>") || text.contains("<man>")) tables.add(new Input(f.kind(), f.name(), text.getBytes(StandardCharsets.UTF_8)));
        } catch (java.io.IOException | RuntimeException e) { /* one with an error */ }
        failed += CcsdsParity.madeUp("OCM in XML", 2 * copies, () -> { Input f = tables.get(random.nextInt(tables.size())); return new Input(f.kind(), f.name(), otherUnits(f.text(), random)); });
        long differ = elements(random, 2000 * copies);
        if (differ > 0) failed++;
        System.out.printf("%s numbers of an ACM for motions: %,d differ%n", differ == 0 ? "PASS" : "FAIL", differ);
        System.out.println(failed == 0 ? "ALL BIT-IDENTICAL" : failed + " TESTS FAILED");
        System.exit(failed == 0 ? 0 : 1);
    }
}
