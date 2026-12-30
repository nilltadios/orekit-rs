package org.orekit.rust;

import java.lang.foreign.Arena;
import java.util.*;
import org.orekit.bodies.LazyLoadedCelestialBodies;
import org.orekit.data.*;
import org.orekit.frames.FramesFactory;
import org.orekit.time.*;
import static java.lang.foreign.ValueLayout.JAVA_DOUBLE;

/** Exact comparison for the documented difference F441. Run separately since the second history differs. */
public final class EphemerisHistory {
    public static void main(String[] args) throws Exception {
        var data = Setup.orekitData();
        var tdb = TimeScalesFactory.getTDB();
        var gcrf = FramesFactory.getGCRF();
        var first = new AbsoluteDate(2003, 4, 1, tdb);
        var date = new AbsoluteDate(2003, 4, 23, tdb);
        int bad = 0;
        for (var dates : List.of(List.of(date), List.of(first, date))) {
            var manager = new DataProvidersManager();
            manager.addProvider(new DirectoryCrawler(data.resolve("DE-440-ephemerides").toFile()));
            var mars = new LazyLoadedCelestialBodies(manager, TimeScalesFactory.getTimeScales(), gcrf).getMars();
            var body = RustEphemeris.Body.MARS;
            try (var rust = new RustEphemeris(Setup.ephemeris(data), Set.of(body), first, date.shiftedBy(86400));
                 var arena = Arena.ofConfined()) {
                var out = arena.allocate(JAVA_DOUBLE, 6);
                for (var d : dates) {
                    double x = mars.getPosition(d, gcrf).getX();
                    rust.states(body, 1, RustTles.epochs(arena, List.of(d)), out);
                    double y = out.get(JAVA_DOUBLE, 0);
                    System.out.println(d.toString(tdb) + " Mars x (m) Java " + x + " Rust " + y);
                    if (Double.doubleToLongBits(x) != Double.doubleToLongBits(y)) bad++;
                }
            }
        }
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " VALUES DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }
}
