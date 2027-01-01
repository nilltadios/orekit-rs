package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.orekit.data.DataSource;
import org.orekit.files.ilrs.CRDParser;
import org.orekit.time.TimeScalesFactory;

/** Interpolate up to a weather record after a missing humidity, then return to it from the other side. */
public final class CrdHistoryParity {
    public static void main(String[] args) throws IOException {
        try (var ctx = new RustContext(Setup.orekitData())) {
            byte[] file = """
                H1 CRD 2 2022 06 06 12
                H2 SISL 7838 36 3 4 ILRS
                H3 lageos1 7603901 1155 8820 0 1 -1
                H4 0 2022 06 06 12 00 00 2022 06 06 12 00 20 0 0 0 0 1 0 2 0
                C0 0 532.000 std
                10 43200.0000000 0.044490825842 std 2 0 0 0 na na
                20 43200.000 988.50 292.50 na 0
                20 43210.000 988.50 292.50 80 0
                10 43220.0000000 0.044516958122 std 2 0 0 0 na na
                20 43220.000 988.50 292.50 90 0
                H8
                H9
                """.getBytes(StandardCharsets.US_ASCII);
            var block = new CRDParser(TimeScalesFactory.getUTC()).parse(
                new DataSource("example.frd", () -> new ByteArrayInputStream(file))).getDataBlocks().getFirst();
            var meteo = block.getMeteoData();
            var t = meteo.getData().get(1).getDate();
            var dates = List.of(t.shiftedBy(-5), t, t, t.shiftedBy(5), t);
            String all = RustCrd.text(ctx, file, dates);
            if (!CrdParity.orekit(file, dates).equals(all)) throw new AssertionError("fresh weather or another field");
            var rows = RustCrd.text(ctx, file, dates, true).lines().filter(row -> row.startsWith("weather|")).toList();
            int bad = 0;
            Counted.values(5L * dates.size());
            for (int i = 0; i < dates.size(); i++) {
                var date = dates.get(i);
                var w = meteo.getMeteo(date);
                var expected = new CrdParity.Lines();
                expected.add("weather", w.getDate(), w.getPressure(), w.getTemperature(), w.getHumidity(), w.getOriginOfValues());
                String got = rows.get(meteo.getData().size() + i);
                if (!expected.all.toString().strip().equals(got)) {
                    System.out.println(date + " Java" + expected.all + "\nRust\n" + got);
                    bad++;
                }
            }
            System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " VALUES DIFFER");
            if (bad != 0) System.exit(1);
        }
    }
}
