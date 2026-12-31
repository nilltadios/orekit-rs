package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.orekit.files.sp3.SP3Coordinate;
import org.orekit.forces.gravity.potential.ICGEMFormatReader;
import org.orekit.time.*;
import static java.lang.foreign.ValueLayout.JAVA_DOUBLE;

/** Short files with changes at a column, a date or the end of a satellite's orbit. */
public final class BoundaryFilesParity {
    private static byte[] bytes(String s) { return s.getBytes(StandardCharsets.US_ASCII); }

    private static void same(String label, double a, double b) {
        if (Double.doubleToLongBits(a) != Double.doubleToLongBits(b)) throw new AssertionError(label + " Java " + a + " Rust " + b);
    }

    private static void observations(RustContext ctx) throws IOException {
        var types = List.of("C1C", "L1C", "D1C", "S1C", "C2W", "L2W", "D2W", "S2W", "C5Q", "L5Q", "D5Q", "S5Q", "C1W");
        for (int n : new int[]{0, 1, 11, 12}) {
            String list = n == 0 ? "" : " " + String.join(" ", types.subList(0, n));
            String factor = "G %4d  %2d".formatted(10, n) + list;
            String header = "%-60sSYS / SCALE FACTOR%n%-60sSYS / PHASE SHIFT%n".formatted(factor, "G L1C  0.25000   1 G02");
            String file = GnssFilesParity.Observations.oneRow('G', types)
                .replace("                                                            END OF HEADER", header + " ".repeat(60) + "END OF HEADER");
            var java = GnssFilesParity.Observations.java(file);
            if (java.getObservationDataSets().size() != 1 || java.getHeader().getScaleFactorCorrections(org.orekit.gnss.SatelliteSystem.GPS).size() != 1)
                throw new AssertionError("missing observations or scale factor");
            try (var rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.OBSERVATIONS, bytes(file))) {
                GnssFilesParity.Observations.compare(java, rust);
            }
        }
        GnssFilesParity.report("RINEX scales and satellite phase shift");
    }

    private static String line(String data, String label) { return "%-60s%s%n".formatted(data, label); }

    private static void antenna(RustContext ctx) throws IOException {
        GnssFilesParity.GPS = TimeScalesFactory.getGPS();
        String text = line("     1.4            M", "ANTEX VERSION / SYST") + line("A", "PCV TYPE / REFANT")
            + line("", "END OF HEADER") + line("", "START OF ANTENNA") + line("TRM59800.00     NONE", "TYPE / SERIAL NO")
            + line("ROBOT               TEST                 1    01-JAN-24", "METH / BY / # / DATE")
            + line("     0.0", "DAZI") + line("     0.0  90.0  30.0", "ZEN1 / ZEN2 / DZEN") + line("     1", "# OF FREQUENCIES")
            + line("   G01", "START OF FREQUENCY") + line("      1.25     -1.25     72.50", "NORTH / EAST / UP")
            + line("   NOAZI    0.00    0.11   -0.75    2.00", "") + line("   G01", "END OF FREQUENCY")
            + line("   G01", "START OF FREQ RMS") + line("      0.20      0.30      0.40", "NORTH / EAST / UP")
            + line("   NOAZI    0.01    0.02    0.03    0.04", "") + line("   G01", "END OF FREQ RMS") + line("", "END OF ANTENNA");
        try (var rust = new RustGnssFiles(ctx, RustGnssFiles.Kind.ANTENNAS, bytes(text))) {
            GnssFilesParity.Antennas.compare(GnssFilesParity.Antennas.java(text), rust);
        }
        GnssFilesParity.report("ANTEX frequency followed by RMS");
    }

    private static void gravity() throws Exception {
        byte[] file = bytes("""
            begin_of_head
            modelname example
            product_type gravity_field
            earth_gravity_constant 3.986004415D+14
            radius 6378136.46
            max_degree 2
            errors no
            format icgem2.0
            norm fully_normalized
            tide_system tide_free
            end_of_head
            gfc 0 0 1 0
            gfc 1 0 0 0
            gfc 1 1 0 0
            gfct 2 0 -4.84e-4 0 20160101.0000 20170101.0000
            trnd 2 0 1e-11 0 20160101.0000 20170101.0000
            asin 2 0 3e-10 0 20160101.0000 20170101.0000 0.5
            gfct 2 0 -4.83e-4 0 20170101.0000 20180101.0000
            acos 2 0 -1e-10 0 20170101.0000 20180101.0000 1.0
            gfc 2 1 -2e-10 1e-10
            gfc 2 2 2e-6 -1e-6
            """);
        var reader = new ICGEMFormatReader("", false);
        reader.loadData(new ByteArrayInputStream(file), "example.gfc");
        var field = GravityFileParity.wrap(reader.getProvider(true, 2, 2));
        var t = new AbsoluteDate(2017, 1, 1, TimeScalesFactory.getTT());
        for (double dt : new double[]{0, 1e-18, -1e-18, -1, 1, 86400, -86400, 0}) {
            var d = t.shiftedBy(dt);
            var a = RustGravity.copy(field, d);
            var b = RustGravity.read(file, 2, 2, d);
            same("radius", a.ae(), b.ae());
            same("mu", a.mu(), b.mu());
            if (a.degree() != b.degree() || a.order() != b.order() || a.cs().length != b.cs().length) throw new AssertionError("size");
            for (int i = 0; i < a.cs().length; i++) same("coefficient " + i + " at " + dt, a.cs()[i], b.cs()[i]);
        }
        System.out.println("PASS ICGEM change of trend and periodic terms at eight dates");
    }

    private static void sp3(RustContext ctx) throws IOException {
        Path source = Path.of(System.getProperty("orekit.repo"), "src/test/resources/sp3/example-c-2.sp3");
        var lines = Files.readAllLines(source);
        int count = 0;
        for (int i = 0; i < lines.size(); i++) {
            String line = lines.get(i);
            if (line.startsWith("PG")) lines.set(i, line.substring(0, 60) + "  1 99  2 999 EP  MP");
        }
        byte[] file = bytes(String.join("\n", lines) + "\n");
        var a = Sp3Parity.java(file, 1);
        try (var b = new RustSp3(ctx, file); var arena = Arena.ofConfined()) {
            String written = Sp3Parity.written(a), rust = Sp3Parity.written(b);
            if (written.equals("refused") || !written.equals(rust)) throw new AssertionError(Sp3Parity.difference(written, rust));
            if (!b.satellites.equals(new ArrayList<>(a.getSatellites().keySet()))) throw new AssertionError("satellites");
            var out = arena.allocate(88, 8);
            for (int i = 0; i < b.satellites.size(); i++) {
                var orbit = a.getSatellites().get(b.satellites.get(i));
                for (var segment : orbit.getSegments()) for (SP3Coordinate c : segment.getCoordinates()) {
                    var p = c.getPosition();
                    var v = c.getVelocity();
                    double[] expected = {p.getX(), p.getY(), p.getZ(), c.getClockCorrection(), v.getX(), v.getY(), v.getZ(), c.getClockRateChange()};
                    b.states(i, 1, 1, RustTles.epochs(arena, List.of(c.getDate())), out);
                    for (int k = 0; k < expected.length; k++) same("SP3 satellite " + i + " component " + k, expected[k], out.getAtIndex(JAVA_DOUBLE, k));
                    count++;
                }
            }
        }
        System.out.println("PASS SP3 flags, accuracy exponents and " + count + " states");
    }

    public static void main(String[] args) throws Exception {
        try (var ctx = new RustContext(Setup.orekitData())) {
            observations(ctx);
            antenna(ctx);
            gravity();
            sp3(ctx);
        }
        if (GnssFilesParity.failures != 0) throw new AssertionError("observations");
        System.out.println("ALL BIT-IDENTICAL");
    }
}
