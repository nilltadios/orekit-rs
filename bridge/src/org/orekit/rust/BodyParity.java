package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Compares positions and velocities of the Sun, the Moon and the planets with Orekit, bit for bit. */
public final class BodyParity {
    public static void main(String[] args) throws Throwable {
        var data = Setup.orekitData();
        TimeScale tdb = TimeScalesFactory.getTDB();
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, tdb), to = new AbsoluteDate(2030, 1, 1, tdb);
        long failures = 0;
        int each = args.length > 0 ? Integer.parseInt(args[0]) : 300;
        try (RustEphemeris rust = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), from, to); Arena arena = Arena.ofConfined()) {
            // dates in clusters of increasing time, because Orekit reads its file again for each new hundred days
            SplittableRandom r = Seeds.random(3);
            List<AbsoluteDate> dates = new ArrayList<>();
            for (int year = 1995; year < 2030; year += 5) for (int i = 0; i < each; i++) {
                AbsoluteDate day = new AbsoluteDate(new DateComponents(year, 3, 1), new TimeComponents(0, 0, 0.0), tdb).shiftedBy(r.nextInt(45) * 86400.0);
                dates.add(switch (i % 3) { case 0 -> day; case 1 -> day.shiftedBy((r.nextDouble() - 0.5) * 1e-6); default -> day.shiftedBy(r.nextDouble() * 86400); });
            }
            int n = dates.size();
            MemorySegment e = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_DOUBLE, 6L * n);
            Frame gcrf = FramesFactory.getGCRF();
            String[] names = {CelestialBodyFactory.MERCURY, CelestialBodyFactory.VENUS, CelestialBodyFactory.EARTH_MOON, CelestialBodyFactory.MARS, CelestialBodyFactory.JUPITER,
                CelestialBodyFactory.SATURN, CelestialBodyFactory.URANUS, CelestialBodyFactory.NEPTUNE, CelestialBodyFactory.PLUTO, CelestialBodyFactory.MOON, CelestialBodyFactory.SUN};
            for (var body : RustEphemeris.Body.values()) {
                CelestialBody b = CelestialBodyFactory.getBody(names[body.ordinal()]);
                double gm = rust.states(body, n, e, out);
                long bad = gm == b.getGM() ? 0 : 1;
                String first = bad == 0 ? "" : " GM java=" + b.getGM() + " rust=" + gm;
                for (int i = 0; i < n; i++) {
                    PVCoordinates pv = b.getPVCoordinates(dates.get(i), gcrf);
                    double[] p = b.getPosition(dates.get(i), gcrf).toArray(), v = pv.getVelocity().toArray(), q = pv.getPosition().toArray();
                    for (int j = 0; j < 6; j++) {
                        double want = j < 3 ? p[j] : v[j - 3], got = out.getAtIndex(JAVA_DOUBLE, 6L * i + j);
                        if ((!MathParity.identical(want, got) || j < 3 && !MathParity.identical(q[j], got)) && bad++ == 0) first = " " + dates.get(i).toString(tdb) + " value " + j + " java=" + want + " rust=" + got;
                    }
                }
                failures += bad;
                System.out.printf("%-4s %-10s %,d dates, %d values differ%s%n", bad == 0 ? "PASS" : "FAIL", body, n, bad, first);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
