package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.nonstiff.ClassicalRungeKuttaIntegrator;
import org.orekit.data.*;
import org.orekit.files.ccsds.ndm.ParserBuilder;
import org.orekit.files.iirv.*;
import org.orekit.files.ilrs.*;
import org.orekit.files.spice.binary.daf.generic.*;
import org.orekit.frames.FramesFactory;
import org.orekit.gnss.antenna.AntexLoader;
import org.orekit.orbits.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.propagation.numerical.cr3bp.CR3BPMultipleShooter;
import org.orekit.time.*;
import org.orekit.time.clocks.ClockOffset;
import org.orekit.utils.*;

/** Messages of Orekit that say something wrong, and errors without one: NEW-3 to NEW-16 in docs/UPSTREAM-FINDINGS.md. Only Orekit is used. */
public final class ErrorFindings {
    interface Try { Object run() throws Exception; }
    static void show(String what, Try t) {
        try { System.out.println(what + ": no error, " + t.run()); } catch (Exception e) { System.out.println(what + ": " + e.getClass().getSimpleName() + ": " + e.getMessage()); }
    }
    static DataSource source(String name, String text) { return new DataSource(name, () -> new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8))); }

    public static void main(String[] args) throws Exception {
        DataContext.getDefault().getDataProvidersManager().addProvider(new DirectoryCrawler(new File(System.getProperty("orekit.data"))));
        UTCScale utc = TimeScalesFactory.getUTC();
        Path tests = Path.of(System.getProperty("orekit.repo"), "src/test/resources");

        String antex = Files.readString(tests.resolve("antex/igs14-small.atx"), StandardCharsets.ISO_8859_1);
        List<String> lines = new ArrayList<>(antex.lines().toList());
        int at = -1;
        for (int i = 0; i < lines.size() && at < 0; i++) if (lines.get(i).endsWith("ZEN1 / ZEN2 / DZEN  ") || lines.get(i).contains("ZEN1 / ZEN2 / DZEN")) at = i;
        lines.set(at, lines.get(at).replaceFirst("\\d\\.\\d", "x.x"));
        System.out.println("the damaged line: " + lines.get(at).trim());
        show("AntexLoader", () -> new AntexLoader(source("a.atx", String.join("\n", lines) + "\n"), TimeScalesFactory.getGPS()));

        String iirv = Files.readString(tests.resolve("iirv/Test-IIRV-Metadata-All-Vectors.iirv"));
        List<IIRVVector> vectors = new IIRVParser(2024, utc).parse(source("x", iirv)).getIIRV().getVectors();
        System.out.println("vectors with the sequence numbers " + vectors.stream().map(v -> v.getSequenceNumber().value()).toList());
        show("IIRVMessage.add of the first after the second", () -> { IIRVMessage m = new IIRVMessage(vectors.get(1)); m.add(vectors.get(0)); return m.size(); });
        show("new IIRVMessage with the same two", () -> new IIRVMessage(vectors.get(1), vectors.get(0)));

        // one blank line is missing after the third line of the second vector
        List<String> l = new ArrayList<>(iirv.lines().toList());
        l.remove(18 + 6 + 1);
        show("IIRVParser without a blank line after the third line of the second vector", () -> new IIRVParser(2024, utc).parse(source("b.iirv", String.join("\n", l) + "\n")));

        show("DAFFileRecord", () -> new DAFFileRecord("DAF/SPK", 2, 6, 40, 5, "what the file is about", 4, 4, 1000, "LTL-IEEE", "damaged"));

        String cpf = Files.readString(tests.resolve("ilrs/jason3_cpf_180613_16401.cne")), crd = Files.readString(tests.resolve("ilrs/lageos1-test.npt"));
        show("CPFParser with a line of blanks", () -> new CPFParser().parse(source("c", cpf.replaceFirst("\n", "\n   \n"))));
        show("CPFParser with an empty line", () -> new CPFParser().parse(source("c", cpf.replaceFirst("\n", "\n\n"))));
        show("CPFParser with a comment without text", () -> new CPFParser().parse(source("c", cpf.replaceFirst("\n", "\n00\n"))));
        show("CRDParser with a line of blanks", () -> new CRDParser().parse(source("d", crd.replaceFirst("\n", "\n   \n"))));
        show("CRDParser with an empty line", () -> new CRDParser().parse(source("d", crd.replaceFirst("\n", "\n\n"))));
        // the codes 97 and 256, of 9 bits each: the letter a, then the table is cleared
        byte[] cleared = {0x1F, (byte) 0x9D, (byte) 0x90, 97, 0, 2};
        InputStream old = new UnixCompressFilter().filter(new DataSource("a.Z", () -> new ByteArrayInputStream(cleared))).getOpener().openStreamOnce();
        byte[] content = new byte[100];
        int n = 0;
        while (n < 100) n += old.read(content, n, 100 - n);
        System.out.println("UnixCompressFilter with a file of 6 bytes that ends where the table is cleared: " + Arrays.toString(content));
        show("the rest of it", old::readAllBytes);
        show("CRDHeader.DataType", () -> CRDHeader.DataType.getDataType(7));

        String opm = Files.readString(tests.resolve("ccsds/odm/opm/OPMExample3.txt"));
        show("OPM with a covariance without CZ_Z", () -> new ParserBuilder().buildOpmParser().parseMessage(source("message.txt", opm.replaceFirst("(?m)^CZ_Z .*\\R", ""))));
        String cdm = Files.readString(tests.resolve("ccsds/cdm/CDMExample1.txt")).replaceFirst("CCSDS_CDM_VERS *= *1.0", "CCSDS_CDM_VERS = 2.0").replace("TCA ", "SCREEN_TYPE = PC\nTCA ");
        show("CDM with a screen without its threshold", () -> new ParserBuilder().buildCdmParser().parseMessage(source("message.txt", cdm)));

        String start = " = 3.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nOBJECT_NAME = A\nTIME_SYSTEM = UTC\nEPOCH_TZERO = 2021-04-13T00:00:00\n", ocm = "CCSDS_OCM_VERS" + start, leap = "NEXT_LEAP_EPOCH = 2022-01-01T00:00:00\n";
        for (String gm : List.of("", "PERT_START\nGM = 42828.37\nPERT_STOP\n")) show("OCM around Phobos " + (gm.isEmpty() ? "without" : "with") + " GM", () -> new ParserBuilder().buildOcmParser().parseMessage(
            source("message.txt", ocm + "META_STOP\nTRAJ_START\nCENTER_NAME = PHOBOS\nTRAJ_TYPE = CARTPV\n0 7000 0 0 0 7.5 0\nTRAJ_STOP\n" + gm)));
        show("OCM without NEXT_LEAP_TAIMUTC", () -> new ParserBuilder().buildOcmParser().parseMessage(source("message.txt", ocm + leap + "META_STOP\nPHYS_START\nPHYS_STOP\n")));
        show("ACM without NEXT_LEAP_TAIMUTC", () -> new ParserBuilder().buildAcmParser().parseMessage(source("message.txt", "CCSDS_ACM_VERS" + start.replace("3.0", "2.0") + leap
            + "META_STOP\nATT_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nNUMBER_STATES = 4\nATT_TYPE = QUATERNION\n0 0 0 0 1\nATT_STOP\n")));
        show("OCM with MAN_STOP alone", () -> new ParserBuilder().buildOcmParser().parseMessage(source("message.txt", ocm + "META_STOP\nMAN_STOP\n")));

        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        show("ClockOffset with four coefficients", () -> new ClockOffset(date, new double[] {1, 2, 3, 4}));
        show("InvalidPVProvider", () -> new AggregatedPVCoordinatesProvider.InvalidPVProvider().getPVCoordinates(date, FramesFactory.getGCRF()));
        // one evaluation is not enough to find the node
        CartesianOrbit orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 1e6), new Vector3D(0, 5e3, 5.5e3)), FramesFactory.getGCRF(), date, Constants.EIGEN5C_EARTH_MU);
        NodeDetector node = new NodeDetector(orbit, FramesFactory.getGCRF()).withMaxIter(1);
        show("a node with one evaluation", () -> { KeplerianPropagator p = new KeplerianPropagator(orbit); p.addEventDetector(node); return p.propagate(date.shiftedBy(6000)); });
        show("the same with derivatives", () -> {
            GradientField field = GradientField.getField(1);
            var same = new FieldCartesianOrbit<>(field, orbit);
            var p = new FieldKeplerianPropagator<>(same);
            p.addEventDetector(new FieldNodeDetector<>(same, FramesFactory.getGCRF()).withMaxIter(1));
            return p.propagate(new FieldAbsoluteDate<>(field, date.shiftedBy(6000)));
        });
        show("two orbits at the same date", () -> new OrbitHermiteInterpolator(2, FramesFactory.getGCRF()).interpolate(date, List.of(orbit, orbit)));
        show("the same with derivatives", () -> {
            FieldOrbit<Gradient> same = new FieldCartesianOrbit<>(GradientField.getField(1), orbit);
            return new FieldOrbitHermiteInterpolator<Gradient>(2, FramesFactory.getGCRF()).interpolate(same.getDate(), List.of(same, same));
        });
        SpacecraftState state = new SpacecraftState(new AbsolutePVCoordinates(FramesFactory.getGCRF(), date, PVCoordinates.ZERO));
        show("CR3BPMultipleShooter.setEpochFreedom", () -> { new CR3BPMultipleShooter(List.of(state, state), List.of(new NumericalPropagator(new ClassicalRungeKuttaIntegrator(1))), List.of(), 1, 1).setEpochFreedom(0, true); return ""; });
    }
}
