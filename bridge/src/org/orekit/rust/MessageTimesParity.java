package org.orekit.rust;

import java.io.IOException;
import java.lang.reflect.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.Collectors;
import java.util.regex.*;
import org.orekit.bodies.CelestialBodies;
import org.orekit.data.DataContext;
import org.orekit.files.ccsds.ndm.adm.acm.*;
import org.orekit.files.ccsds.ndm.odm.ocm.OrbitElementsType;
import org.orekit.forces.gravity.potential.GravityFields;
import org.orekit.frames.*;
import org.orekit.models.earth.GeoMagneticFields;
import org.orekit.rust.CcsdsParity.Input;
import org.orekit.rust.RustCcsds.*;
import org.orekit.time.*;
import org.orekit.utils.IERSConventions;

/**
 * Compares messages with dates in the rarer time systems (GMST, UT1, MET, MRT and SCLK), and with dates that count from that of a mission or from EPOCH_TZERO: what is read,
 * and what is written of it. The messages are examples and made-up ones of all kinds with other time systems and dates, also around leap seconds.
 */
public final class MessageTimesParity {
    static final SplittableRandom r = new SplittableRandom(71);
    static TimeScale utc;
    /** Whether some times are NaN, which only the port refuses when it reads strictly. */
    static boolean noTimes = true;
    static final Pattern DATE = Pattern.compile("\\d{4}-(?:\\d\\d-\\d\\d|\\d{3})T\\d\\d:\\d\\d:\\d\\d(?:\\.\\d+)?Z?");
    static final Pattern SYSTEM = Pattern.compile("(TIME_SYSTEM *(?:=|>) *)\\w+");

    /** Orekit's UT1 and GMST keep tidal corrections that are interpolated; these do not. */
    static DataContext exact() throws ReflectiveOperationException {
        DataContext own = DataContext.getDefault();
        EOPHistory history = FramesFactory.getEOPHistory(IERSConventions.IERS_2010, false).getEOPHistoryWithoutCachedTidalCorrection();
        Constructor<UT1Scale> ut1 = UT1Scale.class.getDeclaredConstructor(EOPHistory.class, UTCScale.class);
        Constructor<GMSTScale> gmst = GMSTScale.class.getDeclaredConstructor(UT1Scale.class);
        ut1.setAccessible(true);
        gmst.setAccessible(true);
        UT1Scale universal = ut1.newInstance(history, TimeScalesFactory.getUTC());
        GMSTScale sidereal = gmst.newInstance(universal);
        TimeScales scales = (TimeScales) Proxy.newProxyInstance(TimeScales.class.getClassLoader(), new Class<?>[] {TimeScales.class}, (proxy, method, args) -> {
            if (args != null && args.length == 2 && args[0] instanceof IERSConventions) {
                if (args[0] != IERSConventions.IERS_2010 || (Boolean) args[1]) throw new IllegalStateException("another UT1");
                return method.getName().equals("getUT1") ? universal : sidereal;
            }
            try { return method.invoke(own.getTimeScales(), args); } catch (InvocationTargetException e) { throw e.getCause(); }
        });
        return new DataContext() {
            @Override public TimeScales getTimeScales() { return scales; }
            @Override public Frames getFrames() { return own.getFrames(); }
            @Override public CelestialBodies getCelestialBodies() { return own.getCelestialBodies(); }
            @Override public GravityFields getGravityFields() { return own.getGravityFields(); }
            @Override public GeoMagneticFields getGeoMagneticFields() { return own.getGeoMagneticFields(); }
        };
    }

    static String system() { return r.nextInt(6) == 0 ? List.of("UTC", "TAI", "GPS", "TT", "TDB", "TCB", "TCG").get(r.nextInt(7)) : List.of("UT1", "GMST", "MET", "MRT", "SCLK").get(r.nextInt(5)); }

    /** The message in another time system, and a date for the mission. */
    static Input timed(Input f) { return new Input(f.kind(), f.name(), timed(f.kind(), new String(f.text(), StandardCharsets.UTF_8)).getBytes(StandardCharsets.UTF_8)); }

    static String timed(Kind kind, String text) {
        List<String> lines = new ArrayList<>(text.lines().toList());
        while (lines.size() > 400 && kind != Kind.NDM && !text.contains("</")) lines.subList(200, lines.size() - 100).clear();
        boolean own = kind == Kind.OCM || kind == Kind.ACM;
        // dates that begin just before a leap second, or stay where they are
        AbsoluteDate first = lines.stream().filter(MessageTimesParity::dated).flatMap(l -> DATE.matcher(l).results()).findFirst().map(m -> new AbsoluteDate(m.group(), utc)).orElse(AbsoluteDate.J2000_EPOCH);
        double shift = r.nextInt(3) > 0 ? 0 : new AbsoluteDate(r.nextBoolean() ? 2016 : 1998, 12, 31, 23, 59, r.nextInt(50, 61), utc).durationFrom(first);
        AbsoluteDate zero = own ? null : first.shiftedBy(shift).shiftedBy(r.nextInt(4) == 0 ? 0 : r.nextInt(2) == 0 ? r.nextInt(-90, 90) : r.nextDouble(-1e6, 1e6));
        CcsdsParity.mission = r.nextInt(8) == 0 ? null : own ? AbsoluteDate.J2000_EPOCH : zero;
        if (own) zero = lines.stream().filter(l -> l.contains("EPOCH_TZERO")).flatMap(l -> DATE.matcher(l).results()).findFirst().map(m -> new AbsoluteDate(m.group(), utc).shiftedBy(shift)).orElse(first);
        int counted = kind == Kind.TDM ? r.nextInt(20) == 0 ? 1 : 0 : r.nextInt(3) * 10;
        boolean whole = r.nextBoolean();
        String system = system();
        for (int i = 0; i < lines.size(); i++) {
            AbsoluteDate origin = zero;
            // seldom, because nothing can be read then
            int limit = lines.get(i).contains("EPOCH_TZERO") ? r.nextInt(30) == 0 ? 20 : 0 : counted;
            String l = SYSTEM.matcher(lines.get(i)).replaceAll(m -> m.group(1) + (r.nextInt(40) == 0 ? system() : system));
            if (dated(l)) l = DATE.matcher(l).replaceAll(m -> {
                AbsoluteDate date = new AbsoluteDate(m.group(), utc).shiftedBy(shift);
                if (r.nextInt(20) < limit) { double x = noTimes && r.nextInt(300) == 0 ? Double.NaN : date.durationFrom(origin); return whole && !Double.isNaN(x) ? Long.toString(Math.round(x)) : Double.toString(r.nextInt(5) == 0 ? x + r.nextDouble() : x); }
                return spelled(shift == 0 ? m.group() : date.getComponents(utc).toStringWithoutUtcOffset());
            });
            lines.set(i, l);
        }
        if (own) arrange(lines, system, kind == Kind.OCM || r.nextInt(20) == 0);
        return String.join("\n", lines) + "\n";
    }

    /** Seldom, a date without separators, or with an offset from UTC. */
    static String spelled(String date) {
        return switch (r.nextInt(60)) {
            case 0 -> date.replaceAll("[-:]", "");
            case 1 -> date.replace("Z", "") + List.of("+01:30", "-00:45", "+12:00").get(r.nextInt(3));
            default -> date;
        };
    }

    /** Whether the dates in the line are in the time system of the message. */
    static boolean dated(String line) { return !line.contains("CREATION_DATE") && !line.contains("LAUNCH_DATE") && !line.contains("COMMENT"); }

    /** EPOCH_TZERO before or after TIME_SYSTEM, or after dates, and what the clock of the satellite shows. */
    static void arrange(List<String> lines, String system, boolean clock) {
        int at = find(lines, "TIME_SYSTEM");
        if (at < 0) return;
        int zero = find(lines, "EPOCH_TZERO");
        boolean xml = lines.get(at).contains("<");
        if (zero >= 0 && r.nextInt(3) > 0) {
            String l = lines.remove(zero);
            at = find(lines, "TIME_SYSTEM");
            lines.add(at, l);
            at++;
        }
        if (r.nextInt(5) == 0 && system.equals("SCLK")) return;
        lines.removeIf(l -> l.contains("SCLK_"));
        if (!clock) return;
        at = Math.max(find(lines, "TIME_SYSTEM"), find(lines, "EPOCH_TZERO"));
        List<String> keys = new ArrayList<>();
        if (r.nextInt(6) > 0) keys.add(entry("SCLK_OFFSET_AT_EPOCH", r.nextInt(3) == 0 ? 0 : r.nextDouble(-1e4, 1e9), xml));
        if (r.nextInt(6) > 0) keys.add(entry("SCLK_SEC_PER_SI_SEC", r.nextInt(3) == 0 ? 1 : 1 + r.nextDouble(-1, 1) * Math.pow(10, -r.nextInt(9)), xml));
        if (r.nextInt(8) == 0) Collections.reverse(keys);
        lines.addAll(at + 1, keys);
    }

    static String entry(String key, double value, boolean xml) { return xml ? "<" + key + ">" + value + "</" + key + ">" : key + " = " + value + (r.nextBoolean() ? " [s]" : ""); }

    static int find(List<String> lines, String key) { for (int i = 0; i < lines.size(); i++) if (lines.get(i).strip().matches("<?" + key + "\\b.*")) return i; return -1; }

    /** An OCM whose last block has maneuvers so many seconds after EPOCH_TZERO. */
    static Input maneuvers() {
        Input f = CcsdsParity.orbits(OrbitElementsType.values()[r.nextInt(OrbitElementsType.values().length)]);
        String times = r.doubles(r.nextInt(1, 9), -1e5, 1e5).sorted().mapToObj(t -> t + "\n").collect(Collectors.joining());
        return new Input(f.kind(), f.name(), (new String(f.text(), StandardCharsets.UTF_8)
            + "MAN_START\nMAN_ID = 1\nMAN_DEVICE_ID = ALL\nMAN_COMPOSITION = TIME_RELATIVE\n" + times + "MAN_STOP\n").getBytes(StandardCharsets.UTF_8));
    }

    static int check(String what, int n, Supplier<Input> of) { return CcsdsParity.madeUp(what, n, false, () -> timed(of.get())); }

    /** An OEM with a date of the mission, read and written as an ephemeris file and as a message. */
    static int files(int n) throws IOException {
        int read = 0;
        for (int i = 0; i < n; i++) {
            EphemerisFileParity.Input made = EphemerisFileParity.oem(r.nextBoolean());
            Input f = timed(new Input(Kind.OEM, "OEM", made.text()));
            String message, file;
            try (RustCcsds m = CcsdsParity.rust(f)) { message = m.write(Style.TEXT, 0); } catch (IOException e) { message = e.getMessage(); }
            try (RustReading how = RustReading.likeOrekit(); RustEphemerisFile m = new RustEphemerisFile(CcsdsParity.ctx, RustEphemerisFile.Format.OEM, f.text(), 1, CcsdsParity.mission, how)) { file = new String(m.write(Style.TEXT), StandardCharsets.UTF_8); read++; }
            catch (IOException e) { file = e.getMessage(); }
            if (!message.equals(file)) { System.out.println("FAIL OEM as an ephemeris file: " + message + " / " + file); return 1; }
        }
        System.out.printf("%s OEM as ephemeris files: %,d read%n", read > n / 3 ? "PASS" : "FAIL", read);
        return read > n / 3 ? 0 : 1;
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 100, failed = 0;
        CcsdsParity.start();
        utc = TimeScalesFactory.getUTC();
        CcsdsParity.ctx = MessageStreamParity.ctx = EphemerisFileParity.ctx = new RustContext(Setup.orekitData(), true);
        List<Input> files = CcsdsParity.files();
        files.removeIf(f -> CcsdsParity.compare(f).startsWith("refused"));
        CcsdsParity.data = exact();
        for (Kind kind : Kind.values()) {
            List<Input> of = files.stream().filter(f -> f.kind() == kind && kind != Kind.CDM).toList();
            if (!of.isEmpty()) failed += check("copies of " + kind, 12 * n, () -> of.get(r.nextInt(of.size())));
        }
        failed += check("OEM", 12 * n, () -> new Input(Kind.OEM, "OEM", EphemerisFileParity.oem(false).text()));
        failed += check("OEM in XML", 6 * n, () -> new Input(Kind.OEM, "OEM", EphemerisFileParity.oem(true).text()));
        failed += check("APM", 6 * n, CcsdsParity::attitude);
        failed += check("AEM", 9 * n, () -> CcsdsParity.attitudes(CcsdsParity.TYPES[r.nextInt(CcsdsParity.TYPES.length)]));
        failed += check("AEM in XML", 9 * n, () -> CcsdsParity.inXml(CcsdsParity.attitudes(CcsdsParity.TYPES[r.nextInt(CcsdsParity.TYPES.length)])));
        failed += check("OCM", 6 * n, MessageTimesParity::maneuvers);
        failed += check("ACM", 6 * n, () -> CcsdsParity.attitudes(AttitudeElementsType.values()[r.nextInt(AttitudeElementsType.values().length)], RateElementsType.values()[r.nextInt(RateElementsType.values().length)]));
        failed += files(3 * n);
        noTimes = false;
        MessageStreamParity.change = t -> timed(t.contains("CCSDS_OCM") ? Kind.OCM : t.contains("CCSDS_AEM") ? Kind.AEM : Kind.OEM, t);
        MessageStreamParity.check("orbits as they come, as OEM", n, () -> MessageStreamParity.repeat(3 * n, () -> MessageStreamParity.stream(Kind.OEM, null, null)));
        MessageStreamParity.check("orbits as they come, as OCM", n, () -> MessageStreamParity.repeat(5 * n, () -> MessageStreamParity.stream(Kind.OCM, OrbitElementsType.CARTPV, null)));
        MessageStreamParity.check("attitudes as they come, as AEM", n, () -> MessageStreamParity.repeat(3 * n, () -> MessageStreamParity.stream(Kind.AEM, null, "QUATERNION")));
        failed += MessageStreamParity.failed;
        System.out.println(failed == 0 ? "ALL BIT-IDENTICAL" : failed + " TESTS FAILED");
        System.exit(failed == 0 ? 0 : 1);
    }
}
