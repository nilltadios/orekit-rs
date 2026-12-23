package org.orekit.rust;

import java.io.File;
import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import org.orekit.data.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.analytical.tle.generation.FixedPointTleGenerationAlgorithm;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares SGP4/SDP4 positions and velocities with Orekit, bit for bit. */
public final class TleParity {
    /** Elements for states: those of other elements, and any others. */
    static long generation(Path data, int n, UTCScale utc, Frame teme) throws Exception {
        long failures = 0;
        for (int kind = 1; kind < Satellites.KINDS.length; kind++) {
            SplittableRandom r = new SplittableRandom(100 + kind);
            List<TLE> templates = new ArrayList<>();
            List<TimeStampedPVCoordinates> states = new ArrayList<>();
            while (states.size() < n) {
                TLE tle = Satellites.random(kind, r, utc), template = Satellites.random(kind, r, utc, tle.getDate());
                AbsoluteDate date = r.nextInt(5) == 0 ? tle.getDate() : tle.getDate().shiftedBy(86400 * 60 * (r.nextDouble() - 0.1));
                try {
                    TimeStampedPVCoordinates pv = TLEPropagator.selectExtrapolator(tle, teme).propagateOrbit(tle.getDate()).getPVCoordinates();
                    double change = r.nextBoolean() ? 0 : 1e-3 * r.nextDouble();
                    states.add(new TimeStampedPVCoordinates(date, pv.getPosition().scalarMultiply(1 + change), pv.getVelocity().scalarMultiply(1 - change / 2)));
                    templates.add(template);
                } catch (OrekitException e) { }
            }
            List<RustTles.Made> made;
            try (RustContext ctx = new RustContext(data)) { made = RustTles.fromStates(ctx, templates, states); }
            long bad = 0, refused = 0, unwritten = 0;
            String first = "";
            for (int i = 0; i < n; i++) {
                double[] want = new double[6];
                String lines = " ".repeat(138);
                try {
                    var state = new SpacecraftState(new CartesianOrbit(states.get(i), teme, TLEPropagator.getMU()));
                    TLE t = new FixedPointTleGenerationAlgorithm(templates.get(i)).generate(state, templates.get(i));
                    want = new double[] {t.getMeanMotion(), t.getE(), t.getI(), t.getPerigeeArgument(), t.getRaan(), t.getMeanAnomaly()};
                    lines = t.getLine1() + t.getLine2();
                } catch (RuntimeException e) {
                    if (want[0] == 0) refused++; else unwritten++;
                    Arrays.fill(want, Double.NaN);
                }
                RustTles.Made got = made.get(i);
                boolean same = lines.equals(got.line1() + got.line2());
                for (int k = 0; k < 6; k++) same &= MathParity.same(want[k], got.elements()[k]);
                if (!same && bad++ == 0) first = "\n java " + Arrays.toString(want) + "\n " + lines.substring(0, 69) + "\n " + lines.substring(69) + "\n rust " + Arrays.toString(got.elements()) + "\n " + got.line1() + "\n " + got.line2();
            }
            failures += bad;
            System.out.printf("%-4s elements for states, %-15s %,d states (%,d refused by both, %,d do not fit the lines), %,d differ%s%n", bad == 0 ? "PASS" : "FAIL", Satellites.KINDS[kind], n, refused, unwritten, bad, first);
        }
        return failures;
    }

    public static void main(String[] args) throws Throwable {
        int perKind = args.length > 0 ? Integer.parseInt(args[0]) : 1500, n = 40;
        Path data = Path.of(System.getProperty("orekit.data"));
        DataContext.getDefault().getDataProvidersManager().addProvider(new DirectoryCrawler(new File(data.toString())));
        UTCScale utc = TimeScalesFactory.getUTC();
        Frame teme = FramesFactory.getTEME();
        long failures = 0;
        try (RustContext ctx = new RustContext(data)) {
            for (int kind = 0; kind < Satellites.KINDS.length; kind++) {
                SplittableRandom r = new SplittableRandom(kind);
                List<TLE> tles = new ArrayList<>();
                if (kind == 0) tles = Satellites.bundled(utc); else for (int i = 0; i < perKind; i++) tles.add(Satellites.random(kind, r, utc));
                long bad = 0, rejected = 0, deep = 0, points = 0;
                String first = "";
                for (TLE tle : tles) {
                    // unordered times on both sides of the epoch, some on whole resonance steps
                    List<AbsoluteDate> dates = new ArrayList<>();
                    for (int i = 0; i < n; i++) dates.add(tle.getDate().shiftedBy(i % 5 == 0 ? 43200.0 * r.nextInt(-20, 21) : (r.nextDouble() * 2 - 1) * 86400 * (i % 2 == 0 ? 30 : 2)));
                    if (r.nextBoolean()) Collections.sort(dates);
                    TLEPropagator java = TLEPropagator.selectExtrapolator(tle, teme);
                    if (java instanceof DeepSDP4) deep++;
                    try (Arena arena = Arena.ofConfined(); RustTles rust = new RustTles(ctx, List.of(tle))) {
                        MemorySegment out = arena.allocate(JAVA_DOUBLE, 6L * n);
                        rust.propagate(RustTles.epochs(arena, dates), n, out, 1);
                        for (int i = 0; i < n; i++) {
                            points++;
                            double[] want = new double[6];
                            try {
                                PVCoordinates pv = java.getPVCoordinates(dates.get(i));
                                System.arraycopy(pv.getPosition().toArray(), 0, want, 0, 3);
                                System.arraycopy(pv.getVelocity().toArray(), 0, want, 3, 3);
                            } catch (OrekitException e) { Arrays.fill(want, Double.NaN); rejected++; }
                            for (int j = 0; j < 6; j++) {
                                double got = out.getAtIndex(JAVA_DOUBLE, 6L * i + j);
                                if (!MathParity.same(want[j], got)) {
                                    if (bad++ == 0) first = "\n first: " + tle + "\n t=" + dates.get(i).durationFrom(tle.getDate()) + " value " + j + " java=" + want[j] + " rust=" + got;
                                }
                            }
                        }
                    }
                }
                failures += bad;
                System.out.printf("%-4s %-15s %,d satellites (%,d deep space), %,d points, %,d rejected by both, %,d values differ%s%n",
                    bad == 0 ? "PASS" : "FAIL", Satellites.KINDS[kind], tles.size(), deep, points, rejected, bad, first);
            }
        }
        failures += generation(data, perKind, utc, teme);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
