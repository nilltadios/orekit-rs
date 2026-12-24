package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.linear.RealMatrix;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.time.*;
import org.orekit.utils.TimeStampedPVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Compares the state transition matrices of SGP4 and SDP4, the derivatives by B*, and those by the elements, with those of Orekit's TLEHarvester, bit for bit. */
public final class TleMatricesParity {
    static final int DATES = 11;

    static TLEPropagator propagator(TLE tle, boolean drag) {
        TLEPropagator p = TLEPropagator.selectExtrapolator(tle, FramesFactory.getTEME());
        p.getParametersDrivers().getFirst().setSelected(drag);
        return p;
    }

    static List<AbsoluteDate> dates(AbsoluteDate start, SplittableRandom r) {
        List<AbsoluteDate> dates = new ArrayList<>();
        // some on whole steps of the resonance terms, others in order so that these steps can be used again
        for (int j = 0; j < DATES; j++) dates.add(start.shiftedBy(switch (r.nextInt(5)) {
            case 0 -> 43200.0 * r.nextInt(-8, 9); case 1 -> 86400 * (120 * r.nextDouble() - 60); case 2 -> 100 * r.nextDouble(); default -> 86400 * (8 * r.nextDouble() - 4); }));
        if (r.nextBoolean()) Collections.sort(dates);
        if (r.nextInt(4) == 0) Collections.reverse(dates);
        if (r.nextBoolean()) dates.set(0, start);
        dates.set(DATES / 2, start);
        return dates;
    }

    /** The derivatives by the elements at each date, null where Orekit throws. */
    static double[][] byElements(TLE tle, List<AbsoluteDate> dates) {
        TLEPropagator p = propagator(tle, false);
        MatricesHarvester harvester = p.setupMatricesComputation("stm", null, null);
        double[][] all = new double[dates.size()][];
        for (int j = 0; j < all.length; j++) {
            try {
                TimeStampedPVCoordinates pv = p.propagateOrbit(dates.get(j)).getPVCoordinates();
                RealMatrix m = harvester.getStateJacobianVsBuilderParameters(new SpacecraftState(new CartesianOrbit(pv, p.getFrame(), TLEPropagator.getMU())));
                all[j] = Arrays.stream(m.getData()).flatMapToDouble(Arrays::stream).toArray();
            } catch (OrekitException | OrekitIllegalArgumentException e) { }
        }
        return all;
    }

    public static void main(String[] args) throws java.io.IOException {
        Setup.orekitData();
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 400;
        UTCScale utc = TimeScalesFactory.getUTC();
        long failures = 0;
        try (RustContext ctx = new RustContext(Path.of(System.getProperty("orekit.data"))); Arena arena = Arena.ofShared()) {
            for (int kind = 0; kind <= Satellites.KINDS.length; kind++) {
                List<TLE> tles;
                String name;
                SplittableRandom random = new SplittableRandom(1000 + kind);
                if (kind == Satellites.KINDS.length) { tles = IntStream.range(0, n).mapToObj(i -> edge(random, utc)).toList(); name = "edge cases"; }
                else {
                    int k = kind;
                    tles = kind == 0 ? Satellites.bundled(utc) : IntStream.range(0, n).mapToObj(i -> Satellites.random(k, random, utc)).toList();
                    name = Satellites.KINDS[kind];
                }
                List<List<AbsoluteDate>> dates = tles.stream().map(t -> dates(t.getDate(), random)).toList();
                MemorySegment epochs = RustTles.epochs(arena, dates.stream().flatMap(List::stream).toList());
                try (RustTles rust = new RustTles(ctx, tles)) {
                    for (boolean drag : new boolean[] {false, true}) {
                        int width = drag ? 7 : 6;
                        List<MatricesParity.Answers> java = IntStream.range(0, tles.size()).parallel()
                            .mapToObj(i -> MatricesParity.Answers.of(propagator(tles.get(i), drag), dates.get(i), i % 8 == 0)).toList();
                        MemorySegment out = arena.allocate(48L * width * tles.size() * DATES, 8);
                        failures += MatricesParity.compare(name + (drag ? " with B*" : ""), width, java, RustMatrices.compute(rust, drag, epochs, DATES, out, 4), out,
                            (i, j) -> tles.get(i) + " after " + dates.get(i).get(j).durationFrom(tles.get(i).getDate()) + " s");
                    }
                    double[][][] java = IntStream.range(0, tles.size()).parallel().mapToObj(i -> byElements(tles.get(i), dates.get(i))).toArray(double[][][]::new);
                    MemorySegment out = arena.allocate(288L * tles.size() * DATES, 8);
                    RustMatrices.byElements(ctx, rust, epochs, DATES, out, 4);
                    long bad = 0, thrown = 0;
                    for (int i = 0; i < java.length; i++) for (int j = 0; j < DATES; j++) {
                        if (java[i][j] == null) thrown++;
                        for (int k = 0; k < 36; k++) {
                            double x = out.getAtIndex(JAVA_DOUBLE, 36L * (DATES * i + j) + k), y = java[i][j] == null ? Double.NaN : java[i][j][k];
                            if (!MathParity.same(x, y) && bad++ == 0)
                                System.out.println("first: " + tles.get(i) + " after " + dates.get(i).get(j).durationFrom(tles.get(i).getDate()) + " s, row " + k / 6 + ", column " + k % 6 + " java=" + y + " rust=" + x);
                        }
                    }
                    failures += bad;
                    System.out.printf("%-4s %s by elements: %,d matrices, %,d thrown on, %,d values differ%n", bad == 0 ? "PASS" : "FAIL", name, tles.size() * DATES, thrown, bad);
                }
            }
            if (args.length == 0) for (int kind : new int[] {1, 4}) {
                SplittableRandom r = new SplittableRandom(kind);
                List<TLE> tles = IntStream.range(0, 20).mapToObj(i -> Satellites.random(kind, r, utc)).toList();
                try (RustTles rust = new RustTles(ctx, tles)) {
                    MatricesParity.timing(Satellites.KINDS[kind], tles.stream().map(t -> propagator(t, false)).toList(), (dates, out) -> RustMatrices.compute(rust, false, dates, 100, out, 1));
                }
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }

    /** Elements close to the limits of the models: perigees near 98, 156 and 220 km, circular and equatorial orbits, those close to 12 or 24 hours, and large drag. */
    static TLE edge(SplittableRandom r, TimeScale utc) {
        double e = 0, i = Math.toRadians(180 * r.nextDouble()), rev = 14;
        switch (r.nextInt(6)) {
            case 0 -> { double perigee = new double[] {98, 156, 220}[r.nextInt(3)] + 4 * r.nextDouble() - 2, a = 6378.135 + perigee + 2000 * r.nextDouble(); e = 1 - (6378.135 + perigee) / a; rev = 86400 / (2 * Math.PI * Math.sqrt(a * a * a / 398600.8)); }
            case 1 -> { e = 2e-4 * r.nextInt(3); i = r.nextInt(3) * Math.PI / 2; }
            case 2 -> { rev = 1 + (r.nextBoolean() ? 0.22 : -0.2) * (0.95 + 0.1 * r.nextDouble()); e = 0.8 * r.nextDouble(); }
            case 3 -> { rev = r.nextBoolean() ? 1.89 + 0.01 * r.nextDouble() : 2.11 + 0.01 * r.nextDouble(); e = 0.49 + 0.02 * r.nextDouble(); }
            case 4 -> { rev = 6.35 + 0.1 * r.nextDouble(); e = 0.4 * r.nextDouble(); }
            default -> { rev = 2 + 0.01 * r.nextDouble(); e = new double[] {0.65, 0.7, 0.715}[r.nextInt(3)]; i = Math.toRadians(r.nextBoolean() ? 63.4 : 3 + 0.01 * r.nextInt(-1, 2)); }
        }
        TLE t = new TLE(1, 'U', 2000, 1, "A", 0, 999, new AbsoluteDate(1970 + r.nextInt(60), 1, 1 + r.nextInt(28), 12, 0, r.nextInt(60), utc), rev * 2 * Math.PI / 86400, 0, 0, e, i,
            r.nextInt(5) * Math.PI / 2, 6.28 * r.nextDouble(), r.nextInt(5) * Math.PI / 2, 1, r.nextInt(4) == 0 ? 0 : (r.nextDouble() - 0.3) * Math.pow(10, -5 + 4 * r.nextDouble()), utc);
        return new TLE(t.getLine1(), t.getLine2(), utc);
    }
}
