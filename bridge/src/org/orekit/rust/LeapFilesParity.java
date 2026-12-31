package org.orekit.rust;

import java.io.ByteArrayInputStream;
import java.lang.foreign.Arena;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.frames.*;
import org.orekit.models.earth.ionosphere.GlobalIonosphereMapModel;
import org.orekit.time.*;
import org.orekit.rust.RustEphemerisFile.Format;
import org.orekit.utils.IERSConventions;

import static java.lang.foreign.ValueLayout.JAVA_DOUBLE;
import static org.orekit.rust.IonosphereParity.*;

/** Orbit files, Earth orientation and ionospheric delay across the end of 2016. */
public final class LeapFilesParity {
    private static byte[] bytes(String text) { return text.getBytes(StandardCharsets.US_ASCII); }

    private static void orbit(Format format, String text) {
        var input = new EphemerisFileParity.Input(format, "leap." + format, bytes(text));
        EphemerisFileParity.compared = EphemerisFileParity.differ = 0;
        String result = EphemerisFileParity.compare(input, 16);
        if (!result.equals("read by both") || EphemerisFileParity.differ != 0)
            throw new AssertionError(format + " " + result + " " + EphemerisFileParity.first);
        System.out.println("PASS " + format + " " + EphemerisFileParity.compared + " values");
    }

    private static void orbits() {
        StringBuilder cpf = new StringBuilder("""
            H1 CPF  2  TST 2016 12 31 12  3661 1 lageos1 NONE
            H2  7603901 1155 8820 2016 12 31 23 59 54 2017 1 1 0 0 5 1 1 1 0 0 1 1
            H5 0.251
            H9
            00 Samples across the leap second
            """);
        StringBuilder oem = new StringBuilder("""
            CCSDS_OEM_VERS = 2.0
            CREATION_DATE = 2016-366T12:00:00
            ORIGINATOR = TEST
            META_START
            OBJECT_NAME = LAGEOS1
            OBJECT_ID = 1976-039A
            CENTER_NAME = EARTH
            REF_FRAME = EME2000
            TIME_SYSTEM = UTC
            START_TIME = 2016-366T23:59:54
            STOP_TIME = 2017-001T00:00:05
            INTERPOLATION = HERMITE
            INTERPOLATION_DEGREE = 5
            META_STOP
            """);
        for (int i = -6; i <= 5; i++) {
            String epoch = i <= 0 ? "2016-366T23:59:" + (60 + i) : "2017-001T00:00:0" + (i - 1);
            oem.append(epoch).append(" 12200 ").append(5 * i).append(" 1 -0.0 5 2\n");
            cpf.append("10 0 ").append(i <= 0 ? "57753 " + (86400 + i) + ".000000 0" : "57754 " + (i - 1) + ".000000 1")
                .append(" 12200000.000 ").append(5000 * i).append(".000 1000.000\n20 0 -0.000000 5000.000000 2000.000000\n");
        }
        orbit(Format.CPF, cpf.append("99\n").toString());
        orbit(Format.OEM, oem.append("""
            COVARIANCE_START
            EPOCH = 2016-366T23:59:60.500000000
            COV_REF_FRAME = EME2000
            1e-6
            -1e-8 2e-6
            0 0 3e-6
            0 0 0 4e-12
            0 0 0 0 5e-12
            0 0 0 0 0 6e-12
            COVARIANCE_STOP
            """).toString());
    }

    private static void orientation(Path data) throws Exception {
        StringBuilder csv = new StringBuilder("MJD;Year;Month;Day;Type;x_pole;sigma_x_pole;y_pole;sigma_y_pole;x_rate;sigma_x_rate;y_rate;sigma_y_rate;Type;UT1-UTC;sigma_UT1-UTC;LOD;sigma_LOD;Type;dPsi;sigma_dPsi;dEpsilon;sigma_dEpsilon;dX;sigma_dX;dY;sigma_dY\n");
        for (int i = -3; i < 3; i++) {
            csv.append(57754 + i).append(i < 0 ? ";2016;12;" + (32 + i) : ";2017;01;0" + (i + 1))
                .append(";;0.054651;0.000076;0.276982;0.000055;-0.001480;0.000084;0.000936;0.000094;;")
                .append(i < 0 ? "-0.4105073" : "0.5894927")
                .append(";0.0000134;-0.0000314;0.0000313;;;;;;0.000066;0.000053;-0.000221;0.000056\n");
        }
        var versions = Files.readAllBytes(data.resolve("itrf-versions.conf"));
        var files = Map.of("eopc04_20.2016-now.csv", bytes(csv.toString()));
        for (var c : IERSConventions.values()) {
            long[] counts = new long[2];
            Map<String, Integer> outcomes = new TreeMap<>();
            EopFilesParity.compare(data, versions, c, RustEarthFrames.EopFormat.CSV, files, "leap", false, outcomes, counts);
            if (!outcomes.equals(Map.of("read by both", 1)) || EopFilesParity.failures != 0 || counts[0] != 6 * RustEarthFrames.ENTRY + 44)
                throw new AssertionError(c + " " + outcomes + " " + counts[0]);
            System.out.println("PASS EOP " + c + " " + counts[0] + " values");
        }
    }

    /** A coarse grid including both poles, with a missing TEC cell and a separate RMS map. */
    private static void ionosphere(RustContext ctx) throws Exception {
        StringBuilder s = new StringBuilder();
        java.util.function.BiConsumer<String, String> line = (v, k) -> s.append("%-60s%s%n".formatted(v, k));
        line.accept("     1.0            IONOSPHERE MAPS     GPS", "IONEX VERSION / TYPE");
        line.accept("TEST                TEST                01-JAN-17 01:00", "PGM / RUN BY / DATE");
        String[] times = {"  2016    12    31    23     0     0", "  2017     1     1     0     0     0"};
        line.accept(times[0], "EPOCH OF FIRST MAP");
        line.accept(times[1], "EPOCH OF LAST MAP");
        line.accept("  3600", "INTERVAL");
        line.accept("     2", "# OF MAPS IN FILE");
        line.accept("  NONE", "MAPPING FUNCTION");
        line.accept("     0.0", "ELEVATION CUTOFF");
        line.accept("", "OBSERVABLES USED");
        line.accept("  6371.0", "BASE RADIUS");
        line.accept("     2", "MAP DIMENSION");
        line.accept("   350.0 350.0   0.0", "HGT1 / HGT2 / DHGT");
        line.accept("    90.0 -90.0 -90.0", "LAT1 / LAT2 / DLAT");
        line.accept("  -180.0 180.0  90.0", "LON1 / LON2 / DLON");
        line.accept("    -2", "EXPONENT");
        line.accept("", "END OF HEADER");
        for (String kind : List.of("TEC", "RMS")) for (int i = 0; i < 2; i++) {
            String number = "     " + (i + 1);
            line.accept(number, "START OF " + kind + " MAP");
            line.accept(times[i], "EPOCH OF CURRENT MAP");
            for (String lat : List.of("  90.0", "   0.0", " -90.0")) {
                line.accept("  " + lat + "-180.0 180.0  90.0 350.0", "LAT/LON1/LON2/DLON/H");
                int x = kind.equals("RMS") ? 25 : (i + 1) * 500;
                s.append("%5d%5d%5d%5d%5d%n".formatted(x, x, lat.equals("   0.0") && i == 0 ? 9999 : x, x, x));
            }
            line.accept(number, "END OF " + kind + " MAP");
        }
        line.accept("", "END OF FILE");
        byte[] file = bytes(s.toString());
        var utc = TimeScalesFactory.getUTC();
        var end = new AbsoluteDate(2017, 1, 1, utc);
        var earth = new OneAxisEllipsoid(AE, F, new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF"));
        List<AbsoluteDate> dates = new ArrayList<>();
        List<IonosphereParity.Signal> paths = new ArrayList<>();
        for (int lat : new int[]{-90, 0, 90}) for (int lon : new int[]{-180, -90, 0, 90, 180}) {
            var point = new GeodeticPoint(Math.toRadians(lat), Math.toRadians(lon), 0);
            var frame = new TopocentricFrame(earth, point, "receiver");
            for (double dt : new double[]{-3601, -1800.5, -1, -0.5, 0, -1, -3601}) {
                dates.add(end.shiftedBy(dt));
                paths.add(new IonosphereParity.Signal(frame, Vector3D.ZERO, new Vector3D(0, 0, 2e7)));
            }
        }
        try (var arena = Arena.ofConfined(); var maps = new RustIonosphere.Maps(ctx, null, file)) {
            var rows = arena.allocateFrom(JAVA_DOUBLE, paths.stream().flatMapToDouble(p -> Arrays.stream(p.row())).toArray());
            var out = arena.allocate(JAVA_DOUBLE, dates.size());
            for (var how : RustIonosphere.Interpolation.values()) {
                var model = new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.valueOf(how.name()),
                    new DataSource("leap.16i", () -> new ByteArrayInputStream(file)));
                maps.delay(AE, F, how, L1, dates.size(), RustTles.epochs(arena, dates), rows, out, 1);
                for (int i = 0; i < dates.size(); i++) {
                    double want = paths.get(i).delay(model, dates.get(i));
                    double got = out.getAtIndex(JAVA_DOUBLE, i);
                    if (Double.doubleToLongBits(want) != Double.doubleToLongBits(got))
                        throw new AssertionError(how + " " + i + " Java " + want + " Rust " + got);
                }
                System.out.println("PASS IONEX " + how + " " + dates.size() + " delays");
            }
        }
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData();
        GroundParity.frames();
        try (var ctx = new RustContext(data); var tides = new RustContext(data, true)) {
            EphemerisFileParity.ctx = ctx;
            EphemerisFileParity.tides = tides;
            EphemerisFileParity.tidalItrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(true), "exact ITRF with tides");
            orbits();
            orientation(data);
            ionosphere(ctx);
        }
        System.out.println("ALL BIT-IDENTICAL");
    }
}
