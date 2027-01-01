package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.orekit.data.*;
import org.orekit.files.iirv.*;
import org.orekit.files.ilrs.*;
import org.orekit.files.spice.binary.daf.generic.*;
import org.orekit.gnss.antenna.AntexLoader;
import org.orekit.time.*;

/** Messages of Orekit that say something wrong, and errors without one: NEW-3 to NEW-9 in docs/UPSTREAM-FINDINGS.md. Only Orekit is used. */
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
    }
}
