package org.orekit.rust;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.time.*;

/** Test satellites: Orekit's own test elements plus random ones aimed at each branch of SGP4/SDP4. */
final class Satellites {
    static final String[] KINDS = {"bundled", "low orbit", "low perigee", "near-circular", "geosynchronous", "12 h eccentric", "deep random", "near-equatorial"};

    static List<TLE> bundled(TimeScale utc) throws IOException {
        List<String> l = Files.readAllLines(Path.of(System.getProperty("orekit.repo"), "src/test/resources/tle/extrapolationTest-data/SatCode-entry"));
        List<TLE> out = new ArrayList<>();
        for (int i = 0; i + 1 < l.size(); i++) {
            String a = l.get(i), b = l.get(i + 1);
            if (a.startsWith("1 ") && b.startsWith("2 ") && a.length() >= 69 && b.length() >= 69) out.add(new TLE(a.substring(0, 69), b.substring(0, 69), utc));
        }
        return out;
    }

    static TLE random(int kind, SplittableRandom r, TimeScale utc) {
        return random(kind, r, utc, new AbsoluteDate(1962 + r.nextInt(90), 1 + r.nextInt(12), 1 + r.nextInt(28), r.nextInt(24), r.nextInt(60), r.nextDouble() * 60, utc));
    }

    static TLE random(int kind, SplittableRandom r, TimeScale utc, AbsoluteDate epoch) {
        double rev, e, inc = Math.toRadians(r.nextDouble() * 179);
        switch (kind) {
            case 1 -> { rev = 12 + r.nextDouble() * 3.5; e = r.nextDouble() * 0.02; }
            case 2 -> { rev = 15.8 + r.nextDouble() * 0.6; e = r.nextDouble() * 0.015; }
            case 3 -> { rev = 14 + r.nextDouble(); e = r.nextDouble() * 2e-4; }
            case 4 -> { rev = 0.99 + r.nextDouble() * 0.03; e = r.nextDouble() * 0.01; }
            case 5 -> { rev = 1.95 + r.nextDouble() * 0.12; e = 0.5 + r.nextDouble() * 0.25; }
            case 6 -> { rev = 0.3 + r.nextDouble() * 6; e = r.nextDouble() * 0.7; }
            default -> { rev = 0.8 + r.nextDouble() * 6; e = r.nextDouble() * 0.3; inc = Math.toRadians(r.nextDouble() * 4); }
        }
        TLE t = new TLE(1 + r.nextInt(99999), 'U', 2000, 1, "A", 0, 999, epoch, rev * 2 * Math.PI / 86400, 0, 0, e, inc,
            r.nextDouble() * 6.28, r.nextDouble() * 6.28, r.nextDouble() * 6.28, 1, (r.nextDouble() * 2 - 0.5) * 1e-4, utc);
        return new TLE(t.getLine1(), t.getLine2(), utc); // keep only what the text can hold
    }
}
