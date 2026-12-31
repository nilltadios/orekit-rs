package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.orekit.frames.*;
import org.orekit.rust.RustEphemerisFile.Format;
import org.orekit.utils.IERSConventions;

/** Positions, velocities, covariance and Earth orientation across the end of 2016. */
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

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData();
        GroundParity.frames();
        try (var ctx = new RustContext(data); var tides = new RustContext(data, true)) {
            EphemerisFileParity.ctx = ctx;
            EphemerisFileParity.tides = tides;
            EphemerisFileParity.tidalItrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(true), "exact ITRF with tides");
            orbits();
            orientation(data);
        }
        System.out.println("ALL BIT-IDENTICAL");
    }
}
