package org.orekit.rust;

import java.util.Map;
import java.util.function.BiConsumer;
import org.hipparchus.util.FastMath;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.analytical.tle.generation.FixedPointTleGenerationAlgorithm;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;

/** The parts of {@link RefusalsParity} about two-line elements. */
final class RefusedTles {
    private static final String SOME = " 0123456789.+-AIOZabz\t,";

    private RefusedTles() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        parts.put("two-line elements", (p, n) -> { for (int i = 0; i < n; i++) text(p); });
        parts.put("two-line elements in numbers", (p, n) -> { for (int i = 0; i < n; i++) numbers(p); });
    }

    private static String[] written(RefusalsParity.Part p) {
        while (true) {
            TLE t = Satellites.random(1 + p.below(8), p.r, TimeScalesFactory.getUTC());
            try { return new String[] {t.getLine1(), t.getLine2()}; } catch (OrekitException e) { }
        }
    }

    /** Lines with other characters in them, most with the right sums; or the lines of two satellites; and elements that get too eccentric. */
    private static void text(RefusalsParity.Part p) {
        String[] lines = written(p);
        StringBuilder[] l = {new StringBuilder(lines[0]), new StringBuilder(lines[1])};
        int what = p.below(4);
        if (what == 3 && p.one(2)) l[1].replace(26, 33, String.valueOf(9_000_000 + p.below(999_999)));
        else if (p.one(6)) l[1] = new StringBuilder(written(p)[1]);
        else for (int k = p.below(3); k > 0; k--) l[p.below(2)].setCharAt(2 + p.below(67), SOME.charAt(p.below(SOME.length())));
        if (what == 3 || !p.one(4)) for (StringBuilder s : l)
            s.setCharAt(68, (char) ('0' + s.substring(0, 68).chars().map(x -> x >= '0' && x <= '9' ? x - '0' : x == '-' ? 1 : 0).sum() % 10));
        String one = l[0].toString(), two = l[1].toString();
        UTCScale utc = TimeScalesFactory.getUTC();
        double minutes = p.within(-1e6, 1e7);
        // the constructor takes lines of any form, and this port only those that isFormatOK accepts
        boolean fine;
        try { fine = TLE.isFormatOK(one, two); } catch (RuntimeException e) { fine = false; }
        if (what == 1 && fine) p.ask("two lines", () -> new TLE(one, two, utc), one, two);
        else if (what > 1 && fine) p.ask("propagated lines", () -> {
            TLE t = new TLE(one, two, utc);
            TLEPropagator.selectExtrapolator(t).getPVCoordinates(t.getDate().shiftedBy(60 * minutes));
        }, one, two, minutes);
        else p.ask("form of two lines", () -> TLE.isFormatOK(one, two), one, two);
    }

    /** Numbers of which some are too large for their fields, as lines; and elements for a state. */
    private static void numbers(RefusalsParity.Part p) {
        UTCScale utc = TimeScalesFactory.getUTC();
        // letters stand for numbers up to 339,999
        int satellite = p.one(40) ? 339_999 + p.below(2) : p.below(p.one(20) ? 400_000 : 99_999), element = p.below(p.one(10) ? 20_000 : 9999), revolution = p.below(p.one(10) ? 200_000 : 99_999);
        AbsoluteDate date = new AbsoluteDate(2000 + p.below(25), 1 + p.below(12), 1 + p.below(28), p.below(24), p.below(60), p.within(0, 60), utc);
        double n = p.within(1, p.one(10) ? 200 : 16) * 2 * FastMath.PI / 86400, slope = p.within(-1, 1) * (p.one(8) ? 1e-7 : 1e-9), bend = p.within(-1, 1) * (p.one(8) ? 1e3 : 1e-15);
        double star = p.within(-1, 1) * (p.one(8) ? 1e12 : 1e-3), e = p.within(0, 0.99);
        double[] x = {n, slope, bend, e, p.within(0, 3), p.within(0, 6), p.within(0, 6), p.within(0, 6), star};
        boolean state = p.one(3);
        double[] place = state ? java.util.Arrays.copyOf(RefusedOrbits.place(p), 6) : new double[0];
        p.ask("elements in lines", () -> {
            TLE t = new TLE(satellite, 'U', 1998, 67, "A", 0, element, date, x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], revolution, star, utc);
            if (!state) { t.getLine1(); t.getLine2(); return; }
            var pv = new PVCoordinates(new Vector3D(place[0], place[1], place[2]), new Vector3D(place[3], place[4], place[5]));
            new FixedPointTleGenerationAlgorithm(t).generate(new SpacecraftState(new CartesianOrbit(pv, FramesFactory.getTEME(), date, TLEPropagator.getMU())), t);
        }, satellite, element, revolution, date, x, state ? 1 : 0, place);
    }
}
