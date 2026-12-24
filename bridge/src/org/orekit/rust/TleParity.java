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
    static final int KINDS = Satellites.LIMITS + 1;
    static String name(int kind) { return kind == Satellites.LIMITS ? "near the limits" : Satellites.KINDS[kind]; }

    /** The same elements with any values in the fields that the model does not use, some written with blanks for zeros. */
    static TLE dressed(TLE t, SplittableRandom r, UTCScale utc) {
        int launched = r.nextInt(4) == 0 ? t.getLaunchYear() : 1957 + r.nextInt(100);
        String piece = "" + (char) ('A' + r.nextInt(26)) + (r.nextBoolean() ? "" : (char) ('A' + r.nextInt(26)));
        TLE d = new TLE(r.nextInt(r.nextBoolean() ? 1000 : 340000), "UCS".charAt(r.nextInt(3)), launched, r.nextInt(1000), piece, r.nextInt(5), r.nextInt(10000),
            t.getDate(), t.getMeanMotion(), (r.nextDouble() * 2 - 1) * Math.pow(10, -16 - r.nextInt(8)), (r.nextDouble() * 2 - 1) * Math.pow(10, -20 - r.nextInt(12)),
            t.getE(), t.getI(), t.getPerigeeArgument(), t.getRaan(), t.getMeanAnomaly(), r.nextInt(100000), (r.nextDouble() * 2 - 1) * Math.pow(10, -r.nextInt(14)), utc);
        StringBuilder one = new StringBuilder(d.getLine1()), two = new StringBuilder(d.getLine2());
        if (r.nextBoolean()) {
            blank(one, 24, 32);
            blank(two, 26, 33);
        }
        // numbers left out, and fewer digits after a sign
        if (r.nextInt(5) == 0) one.replace(64, 68, "    ");
        if (r.nextInt(5) == 0) two.replace(63, 68, "     ");
        if (r.nextInt(5) == 0) one.replace(33, 43, " " + one.substring(33, 42));
        return new TLE(checked(one), checked(two), utc);
    }

    /** What is read of the lines, with other numbers in them. */
    static long fields(RustContext ctx, int perKind, UTCScale utc) {
        SplittableRandom r = new SplittableRandom(41);
        List<TLE> tles = new ArrayList<>();
        for (int i = 0; i < 4 * perKind; i++) tles.add(dressed(Satellites.random(1 + i % Satellites.LIMITS, r, utc), r, utc));
        long bad = 0;
        String first = "";
        try (RustTles rust = new RustTles(ctx, tles)) {
            double[] all = new double[12 * tles.size()];
            rust.fields(all);
            for (int i = 0; i < tles.size(); i++) {
                TLE t = tles.get(i);
                double[] want = {t.getSatelliteNumber(), t.getMeanMotion(), t.getMeanMotionFirstDerivative(), t.getMeanMotionSecondDerivative(), t.getE(), t.getI(), t.getPerigeeArgument(),
                    t.getRaan(), t.getMeanAnomaly(), t.getBStar(), t.getElementNumber(), t.getRevolutionNumberAtEpoch()}, got = Arrays.copyOfRange(all, 12 * i, 12 * i + 12);
                if (!Arrays.equals(want, got) && bad++ == 0) first = "\n first: " + t + "\n java=" + Arrays.toString(want) + "\n rust=" + Arrays.toString(got);
            }
        }
        System.out.printf("%-4s fields of %,d element sets, %,d differ%s%n", bad == 0 ? "PASS" : "FAIL", tles.size(), bad, first);
        return bad;
    }

    /** Writes the zeros at the start of a field as blanks. */
    static void blank(StringBuilder line, int from, int to) { for (int i = from; i < to && line.charAt(i) == '0'; i++) line.setCharAt(i, ' '); }

    static String checked(StringBuilder line) {
        int sum = 0;
        for (int i = 0; i < 68; i++) sum += line.charAt(i) == '-' ? 1 : Character.isDigit(line.charAt(i)) ? line.charAt(i) - '0' : 0;
        return line.replace(68, 69, "" + sum % 10).toString();
    }

    static boolean refuses(TLEPropagator java, AbsoluteDate date) {
        try { java.getPVCoordinates(date); return false; } catch (OrekitException e) { return true; }
    }

    /** Puts dates close to the one where the eccentricity gets too large in the place of the first ones, if there is one. */
    static void aroundRefusal(TLEPropagator java, List<AbsoluteDate> dates) {
        AbsoluteDate good = null, bad = null;
        for (AbsoluteDate d : dates) if (refuses(java, d)) bad = d; else good = d;
        if (good == null || bad == null) return;
        for (int i = 0; i < 40; i++) {
            AbsoluteDate middle = good.shiftedBy(bad.durationFrom(good) / 2);
            if (refuses(java, middle)) bad = middle; else good = middle;
            dates.set(i % 20, middle);
        }
    }

    /** Elements for states: those of other elements, and any others. */
    static long generation(Path data, int n, UTCScale utc, Frame teme) throws Exception {
        long failures = 0;
        for (int kind = 1; kind < KINDS; kind++) {
            SplittableRandom r = new SplittableRandom(100 + kind);
            List<TLE> templates = new ArrayList<>();
            List<TimeStampedPVCoordinates> states = new ArrayList<>();
            while (states.size() < n) {
                TLE tle = Satellites.random(kind, r, utc), template = dressed(Satellites.random(kind, r, utc, tle.getDate()), r, utc);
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
            System.out.printf("%-4s elements for states, %-15s %,d states (%,d refused by both, %,d do not fit the lines), %,d differ%s%n", bad == 0 ? "PASS" : "FAIL", name(kind), n, refused, unwritten, bad, first);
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
            failures += fields(ctx, perKind, utc);
            for (int kind = 0; kind < KINDS; kind++) {
                SplittableRandom r = new SplittableRandom(kind);
                List<TLE> tles = new ArrayList<>();
                if (kind == 0) tles = Satellites.bundled(utc); else for (int i = 0; i < perKind; i++) tles.add(Satellites.random(kind, r, utc));
                long bad = 0, rejected = 0, deep = 0, points = 0;
                String first = "";
                for (TLE tle : tles) {
                    // unordered times on both sides of the epoch, some on whole resonance steps
                    List<AbsoluteDate> dates = new ArrayList<>();
                    for (int i = 0; i < n; i++) dates.add(tle.getDate().shiftedBy(i % 5 == 0 ? 43200.0 * r.nextInt(-20, 21) : (r.nextDouble() * 2 - 1) * 86400 * (i % 2 == 0 ? 30 : 2)));
                    // Orekit refuses at once what is too eccentric at the epoch
                    TLEPropagator java = null;
                    try { java = TLEPropagator.selectExtrapolator(tle, teme); } catch (OrekitException e) { if (kind != Satellites.LIMITS) throw e; }
                    if (java == null) Collections.fill(dates, tle.getDate()); else if (kind == Satellites.LIMITS) aroundRefusal(java, dates);
                    if (r.nextBoolean()) Collections.sort(dates);
                    if (java instanceof DeepSDP4) deep++;
                    try (Arena arena = Arena.ofConfined(); RustTles rust = new RustTles(ctx, List.of(tle))) {
                        MemorySegment out = arena.allocate(JAVA_DOUBLE, 6L * n);
                        rust.propagate(RustTles.epochs(arena, dates), n, out, 1);
                        for (int i = 0; i < n; i++) {
                            points++;
                            double[] want = new double[6];
                            if (java == null) { Arrays.fill(want, Double.NaN); rejected++; } else try {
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
                    bad == 0 ? "PASS" : "FAIL", name(kind), tles.size(), deep, points, rejected, bad, first);
            }
        }
        failures += generation(data, perKind, utc, teme);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
