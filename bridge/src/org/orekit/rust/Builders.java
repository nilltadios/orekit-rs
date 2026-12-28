package org.orekit.rust;

import java.util.*;
import java.util.concurrent.ConcurrentSkipListMap;
import java.util.concurrent.atomic.AtomicLong;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.orekit.frames.*;
import org.orekit.utils.*;

/** What the comparisons of builders and factories have in common: the frames, bodies and fields of both sides, and how random cases are run and counted. */
final class Builders {
    /** What a script begins with where builders and factories take the place of a propagator. */
    static final long BUILD = -1;

    private Builders() { }

    /** Fills a script with one random case and says what kind of case it is. */
    interface Maker { String make(PropagatorParity.World w, PropagatorParity.Script s, SplittableRandom r, int i); }

    interface Body { void run(PropagatorParity.World w) throws Exception; }

    static void world(Body body) throws Exception {
        ForceParity.compare((ctx, few, field, gravity) -> {
            Frame gcrf = FramesFactory.getGCRF(), itrf = ForceParity.earth.getBodyFrame();
            GnssParity.itrf = itrf;
            StateChangeParity.gcrf = gcrf;
            try (RustFrameTree tree = new RustFrameTree(ctx); RustContext versions = RustEarthFrames.context(Setup.orekitData(), IERSConventions.IERS_2010, false);
                 RustEphemeris planets = new RustEphemeris(Setup.ephemeris(Setup.orekitData()), EnumSet.allOf(RustEphemeris.Body.class), ForceParity.DATE.shiftedBy(-1000 * 86400.0), ForceParity.DATE.shiftedBy(1000 * 86400.0))) {
                tree.earth(ctx, RustEarthFrames.Name.EME2000.ordinal()); tree.teme(); tree.earth(ctx, RustEarthFrames.Name.ITRF.ordinal());
                Frame ground = FrameTreeParity.World.exact(FramesFactory.getPZ9011(IERSConventions.IERS_2010, true),
                    new EarthFramesParity.Exact(IERSConventions.IERS_2010, false, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true)), new HashMap<>());
                int pz90 = tree.earth(versions, RustEarthFrames.Name.PZ90_11.ordinal());
                List<Frame> frames = List.of(gcrf, FramesFactory.getEME2000(), EventParity.exact(FramesFactory.getTEME()), itrf, ground);
                // these tables of Hipparchus break if several threads fill them, see F93
                for (int v = 0; v <= 40; v++) for (int k = 0; k <= 40; k++) PolynomialsUtils.createJacobiPolynomial(1, v, k);
                body.run(new PropagatorParity.World(ctx, tree, planets, frames, field, gravity, MeanElementsParity.World.of(ForceParity.DATE, ForceParity.earth, planets, ForceParity.rustWeather),
                    List.of(), List.of(), planets, GnssParity.glonassContext(ground), pz90));
            }
        });
    }

    /** Runs random cases on both sides and prints how many of each kind there were, and in how many orders both sides failed; -Dcase=7 runs only that one. */
    static void compare(PropagatorParity.World w, String name, int cases, long seed, Maker maker) {
        PropagatorParity.Count n = new PropagatorParity.Count();
        Map<String, AtomicLong> kinds = new ConcurrentSkipListMap<>();
        int only = EventParity.ONE;
        IntStream.range(only < 0 ? 0 : only, only < 0 ? cases : only + 1).parallel().forEach(i -> {
            SplittableRandom r = Seeds.random(seed + i);
            var s = new PropagatorParity.Script(w, r, PropagatorParity.Kind.KEPLER);
            s.header = new long[] {0, BUILD};
            String differs;
            try {
                String kind = maker.make(w, s, r, i);
                if (only >= 0) System.out.println(kind + ": " + s.story);
                differs = s.compare(n);
                kinds.computeIfAbsent(kind, k -> new AtomicLong()).incrementAndGet();
                if (s.refused > 0) kinds.computeIfAbsent(kind + ", with something refused", k -> new AtomicLong()).incrementAndGet();
            } catch (RuntimeException | Error e) { differs = "" + e; synchronized (n) { if (n.bad == 0) e.printStackTrace(); } }
            if (differs != null) synchronized (n) { if (n.bad++ == 0) n.first = "case " + i + ": " + differs; if (Boolean.getBoolean("all")) System.out.println("case " + i + ": " + differs); }
        });
        ForceParity.failures += n.bad;
        System.out.printf("%-4s %s: %,d cases, %,d orders, %,d values (%,d orders refused by both), %,d cases differ%n%s", n.bad == 0 ? "PASS" : "FAIL", name, n.cases, n.calls, n.values, n.refused, n.bad, n.bad == 0 ? "" : "  first: " + n.first + "\n");
        System.out.println("     " + kinds.entrySet().stream().map(e -> e.getKey() + ": " + e.getValue()).collect(Collectors.joining("; ")));
    }

    /** Writes a parameter of Orekit down as src/ffi/builders.rs does. */
    static void driver(PropagatorParity.Log log, org.orekit.utils.drivers.ParameterDriver d) {
        d.getName().getBytes(java.nio.charset.StandardCharsets.UTF_8);
        for (byte b : d.getName().getBytes(java.nio.charset.StandardCharsets.UTF_8)) log.mark(b & 0xFF);
        log.numbers(d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue(), d.getValue(), d.getNormalizedValue());
        log.mark(d.isSelected() ? 1 : 0); log.mark(d.getValidity().getStartDate().equals(org.orekit.time.AbsoluteDate.PAST_INFINITY) && d.getValidity().getEndDate().equals(org.orekit.time.AbsoluteDate.FUTURE_INFINITY) ? 1 : 0); log.mark(d.getReferenceDate() == null ? 1 : 0);
    }

    /** Changes one parameter of Orekit as the numbers say. */
    static void change(org.orekit.utils.drivers.ParameterDriver d, int what, double x) {
        switch (what) {
            case 0 -> d.setValue(x); case 1 -> d.setNormalizedValue(x); case 2 -> d.setReferenceValue(x); case 3 -> d.setScale(x);
            case 4 -> d.setSelected(x != 0); case 5 -> d.setMinValue(x); default -> d.setMaxValue(x);
        }
    }
}
