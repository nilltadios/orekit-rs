package org.orekit.rust;

import java.io.ByteArrayInputStream;
import java.nio.file.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.time.AbsoluteDate;

/** Compares gravity coefficients read by Rust and by Orekit, bit for bit, at several dates; then the reading speed. */
public final class GravityFileParity {
    public static void main(String[] args) throws Exception {
        byte[] file = Files.readAllBytes(Setup.orekitData().resolve("Potential/eigen-6s.gfc"));
        long failures = 0, best = Long.MAX_VALUE, bestJava = Long.MAX_VALUE;
        for (int[] size : new int[][] {{240, 240}, {60, 60}, {50, 7}, {2, 0}}) for (double years : new double[] {-40, 0, 5.3, 24.9}) {
            AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(years * 31557600);
            for (int round = 0; round < (size[0] == 240 ? 8 : 1); round++) {
                long t0 = System.nanoTime();
                ICGEMFormatReader reader = new ICGEMFormatReader("eigen", false);
                reader.setMaxParseDegree(size[0]);
                reader.setMaxParseOrder(size[1]);
                reader.loadData(new ByteArrayInputStream(file), "eigen");
                var provider = (NormalizedSphericalHarmonicsProvider) wrap(reader.getProvider(true, size[0], size[1]));
                RustGravity.Coefficients want = RustGravity.copy(provider, date);
                long t1 = System.nanoTime();
                RustGravity.Coefficients got = RustGravity.read(file, size[0], size[1], date);
                long t2 = System.nanoTime();
                if (size[0] == 240) { bestJava = Math.min(bestJava, t1 - t0); best = Math.min(best, t2 - t1); }
                long bad = want.ae() != got.ae() || want.mu() != got.mu() || want.degree() != got.degree() || want.order() != got.order() ? 1 : 0;
                for (int i = 0; i < want.cs().length; i++) if (want.cs()[i] != got.cs()[i]) bad++;
                failures += bad;
                if (round == 0) System.out.printf("%-4s %dx%d, %.1f years from 2000: %,d coefficients, %,d differ%n", bad == 0 ? "PASS" : "FAIL", size[0], size[1], years, want.cs().length, bad);
            }
        }
        System.out.printf("reading EIGEN-6S to 240x240: Orekit %.1f ms, Rust %.1f ms (%.1fx)%n", bestJava / 1e6, best / 1e6, (double) bestJava / best);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }

    /** The file is already normalized, so its raw coefficients are the normalized ones. */
    static NormalizedSphericalHarmonicsProvider wrap(RawSphericalHarmonicsProvider raw) {
        return new NormalizedSphericalHarmonicsProvider() {
            public int getMaxDegree() { return raw.getMaxDegree(); }
            public int getMaxOrder() { return raw.getMaxOrder(); }
            public double getMu() { return raw.getMu(); }
            public double getAe() { return raw.getAe(); }
            public AbsoluteDate getReferenceDate() { return raw.getReferenceDate(); }
            public TideSystem getTideSystem() { return raw.getTideSystem(); }
            public NormalizedSphericalHarmonics onDate(AbsoluteDate date) {
                var h = raw.onDate(date);
                return new NormalizedSphericalHarmonics() {
                    public double getNormalizedCnm(int n, int m) { return h.getRawCnm(n, m); }
                    public double getNormalizedSnm(int n, int m) { return h.getRawSnm(n, m); }
                    public AbsoluteDate getDate() { return date; }
                };
            }
        };
    }
}
