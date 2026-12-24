package org.orekit.rust;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.time.*;

/** Test satellites: Orekit's own test elements plus random ones aimed at each branch of SGP4/SDP4. */
final class Satellites {
    static final String[] KINDS = {"bundled", "low orbit", "low perigee", "near-circular", "geosynchronous", "12 h eccentric", "deep random", "near-equatorial"};
    /** Number of one more kind, with elements around the values where the model changes its formulas. */
    static final int LIMITS = 8;

    static List<TLE> bundled(TimeScale utc) throws IOException {
        List<String> l = Files.readAllLines(Path.of(System.getProperty("orekit.repo"), "src/test/resources/tle/extrapolationTest-data/SatCode-entry"));
        List<TLE> out = new ArrayList<>();
        for (int i = 0; i + 1 < l.size(); i++) {
            String a = l.get(i), b = l.get(i + 1);
            if (a.startsWith("1 ") && b.startsWith("2 ") && a.length() >= 69 && b.length() >= 69) out.add(new TLE(a.substring(0, 69), b.substring(0, 69), utc));
        }
        return out;
    }

    /** One of some values, or close to it. */
    private static double near(SplittableRandom r, double width, double... values) {
        double v = values[r.nextInt(values.length)];
        return r.nextInt(4) == 0 ? v : v + (r.nextDouble() * 2 - 1) * width;
    }

    static TLE random(int kind, SplittableRandom r, TimeScale utc) {
        return random(kind, r, utc, new AbsoluteDate(kind == LIMITS ? 1957 + r.nextInt(100) : 1962 + r.nextInt(90), 1 + r.nextInt(12), 1 + r.nextInt(28), r.nextInt(24), r.nextInt(60), r.nextDouble() * 60, utc));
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
            case LIMITS -> {
                int limit = r.nextInt(9);
                rev = switch (limit) {
                    case 0, 1 -> 0;
                    case 2 -> 14 + r.nextDouble();
                    case 3 -> near(r, 0.02, 6.4);
                    // resonances with the rotation of the Earth, in radians per minute
                    case 4 -> near(r, 1e-5, 0.0034906585, 0.0052359877) * 1440 / (2 * Math.PI);
                    case 5 -> near(r, 1e-5, 0.00826, 0.00924) * 1440 / (2 * Math.PI);
                    case 6 -> 1.95 + r.nextDouble() * 0.12;
                    case 8 -> 0.05 + r.nextDouble() * 6;
                    default -> 0.8 + r.nextDouble() * 5;
                };
                e = switch (limit) {
                    case 0, 1, 3 -> r.nextDouble() * 0.2;
                    case 2 -> near(r, 3e-7, 1e-4);
                    case 5 -> 0.5 + r.nextDouble() * 0.25;
                    case 6 -> near(r, r.nextBoolean() ? 3e-7 : 0.01, 0.5, 0.65, 0.7, 0.715);
                    // more than any satellite has: up to 0.9999999
                    case 8 -> 1 - Math.pow(10, -7 * r.nextDouble());
                    default -> r.nextDouble() * 0.3;
                };
                // height of the perigee in kilometres
                if (limit < 2) rev = Math.pow((6378.135 + near(r, limit == 0 ? 8 : 100, 98, 156, 220)) / (1 - e) / 42241.1, -1.5);
                if (limit == 7) inc = Math.toRadians(r.nextBoolean() ? near(r, 2e-4, 3) : near(r, 1, Math.toDegrees(0.2)));
            }
            default -> { rev = 0.8 + r.nextDouble() * 6; e = r.nextDouble() * 0.3; inc = Math.toRadians(r.nextDouble() * 4); }
        }
        TLE t = new TLE(1 + r.nextInt(99999), 'U', 2000, 1, "A", 0, 999, epoch, rev * 2 * Math.PI / 86400, 0, 0, e, inc,
            r.nextDouble() * 6.28, r.nextDouble() * 6.28, r.nextDouble() * 6.28, 1, (r.nextDouble() * 2 - 0.5) * 1e-4, utc);
        return new TLE(t.getLine1(), t.getLine2(), utc); // keep only what the text can hold
    }
}
