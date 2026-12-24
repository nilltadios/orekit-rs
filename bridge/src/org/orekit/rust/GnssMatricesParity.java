package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.linear.RealMatrix;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.gnss.GNSSPropagator;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.drivers.ParameterDriver;

import static java.lang.foreign.ValueLayout.*;

/** Compares the state transition matrices of navigation satellites, the derivatives by the corrections in their messages, and those by the elements, with those of
 * Orekit's GnssHarvester, bit for bit. */
public final class GnssMatricesParity {
    static final int DATES = 6, ALL = 6 + RustMatrices.GNSS_PARAMETERS;

    @SuppressWarnings("unchecked")
    static <O extends GNSSOrbitalElements<O>> GNSSPropagator<O> propagator(GNSSOrbitalElements<?> m, Frame inertial, Frame earth) {
        return new GNSSPropagator<>((O) m, inertial, earth, FrameAlignedProvider.of(inertial), 1000);
    }

    /** Almost circular and equatorial orbits, for which the elements are hard to find, satellites at the perigee, and large corrections. */
    static GNSSOrbitalElements<?> edge(SplittableRandom r) {
        GNSSOrbitalElements<?> m = GnssParity.random(0, false);
        KeplerianOrbit o = m.getOrbit();
        double e = switch (r.nextInt(4)) { case 0 -> 0; case 1 -> Math.pow(10, -12 + 10 * r.nextDouble()); case 2 -> 0.7 * r.nextDouble(); default -> o.getE(); };
        double small = Math.pow(10, -10 + 9 * r.nextDouble()), i = switch (r.nextInt(5)) { case 0 -> 0; case 1 -> small; case 2 -> Math.PI - small; case 3 -> Math.PI / 2; default -> o.getI(); };
        double[] v = new double[11];
        // at the perigee without corrections, position and velocity are perpendicular
        boolean perigee = r.nextInt(4) == 0;
        double[] sizes = {0.1, 1e-7, 1e-14, 1e-8, 1e-7, 1e-3, 1e-3, 1e4, 1e4, 1e-3, 1e-3};
        for (int k = 0; k < 11; k++) v[k] = perigee || r.nextInt(3) == 0 ? 0 : sizes[k] * Math.pow(10, -4 * r.nextDouble()) * (2 * r.nextDouble() - 1);
        KeplerianOrbit k = new KeplerianOrbit(r.nextInt(3) == 0 ? 42164e3 : 2.6e7, e, i, o.getPeriapsisArgument(), o.getRightAscensionOfAscendingNode(), perigee ? 0 : o.getMeanAnomaly(), PositionAngleType.MEAN,
            o.getFrame(), o.getDate(), 3.986005e14);
        return new GPSLegacyNavigationMessage(org.orekit.data.DataContext.getDefault().getTimeScales(), "LNAV", 1, m.getTimeOfEphemeris(), k, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10],
            0, 0, 0, 0, m.getTimeOfClock(), m.getTimeOfEphemeris(), 1, 1, 2, 0, 4, 0, 0);
    }

    static List<AbsoluteDate> dates(GNSSOrbitalElements<?> m, SplittableRandom r) {
        List<AbsoluteDate> dates = new ArrayList<>();
        // also where the time since the reference jumps by a cycle of the week numbers
        for (int j = 0; j < DATES; j++) dates.add(m.getDate().shiftedBy(switch (r.nextInt(6)) {
            case 0 -> 1e-3 * r.nextDouble(); case 1 -> 1e6 * (r.nextDouble() - 0.5); case 2 -> (0.5 * r.nextInt(-3, 4)) * m.getCycleDuration() + r.nextInt(-1, 2) * r.nextDouble(); default -> 14400 * (r.nextDouble() - 0.5); }));
        if (r.nextBoolean()) dates.set(0, m.getDate());
        dates.set(DATES / 2, m.getDate());
        return dates;
    }

    static long compare(RustContext ctx, String name, List<GNSSOrbitalElements<?>> messages, boolean eme2000, Frame earth, SplittableRandom r) {
        Frame inertial = eme2000 ? FramesFactory.getEME2000() : FramesFactory.getGCRF();
        int n = messages.size();
        List<List<AbsoluteDate>> dates = messages.stream().map(m -> dates(m, r)).toList();
        long failures = 0;
        try (Arena arena = Arena.ofShared()) {
            MemorySegment words = RustGnss.messages(arena, messages), epochs = RustTles.epochs(arena, dates.stream().flatMap(List::stream).toList());
            for (boolean parameters : new boolean[] {false, true}) {
                int width = parameters ? ALL : 6;
                int[] chosen = IntStream.range(0, n).map(i -> !parameters ? 0 : r.nextInt(20) == 0 ? 0x7fff : 1 << r.nextInt(12) | 1 << r.nextInt(15)).toArray();
                MemorySegment out = arena.allocate(48L * width * n * DATES, 8);
                RustAnalytical.Status[] rust = RustMatrices.compute(ctx, words, eme2000, parameters, epochs, DATES, out, 4);
                List<MatricesParity.Answers> java = IntStream.range(0, n).parallel().mapToObj(i -> {
                    GNSSPropagator<?> p = propagator(messages.get(i), inertial, earth);
                    List<ParameterDriver> drivers = p.getParametersDrivers();
                    for (int k = 0; k < drivers.size(); k++) drivers.get(k).setSelected((chosen[i] >> k & 1) != 0);
                    MatricesParity.Answers a = MatricesParity.Answers.of(p, dates.get(i), i % 8 == 0);
                    return parameters ? spread(a, drivers, chosen[i], out, i) : a;
                }).toList();
                failures += MatricesParity.compare(name + (eme2000 ? " in EME2000" : "") + (parameters ? " with parameters" : ""), width, java, rust, out,
                    (i, j) -> messages.get(i).getOrbit() + " after " + dates.get(i).get(j).durationFrom(messages.get(i).getDate()) + " s");
            }
            MemorySegment out = arena.allocate(288L * n, 8);
            RustMatrices.byElements(ctx, words, eme2000, out, 4);
            long bad = 0;
            for (int i = 0; i < n; i++) {
                GNSSPropagator<?> p = propagator(messages.get(i), inertial, earth);
                RealMatrix m = p.setupMatricesComputation("stm", null, null).getStateJacobianVsBuilderParameters(p.getInitialState());
                for (int k = 0; k < 36; k++) if (!MathParity.same(m.getEntry(k / 6, k % 6), out.getAtIndex(JAVA_DOUBLE, 36L * i + k)) && bad++ == 0)
                    System.out.println("first: " + messages.get(i).getOrbit() + ", row " + k / 6 + ", column " + k % 6 + " java=" + m.getEntry(k / 6, k % 6) + " rust=" + out.getAtIndex(JAVA_DOUBLE, 36L * i + k));
            }
            System.out.printf("%-4s %s by elements: %,d matrices, %,d values differ%n", bad == 0 ? "PASS" : "FAIL", name, n, bad);
            return failures + bad;
        }
    }

    /** Orekit's columns, which are sorted by name, at the places of the Rust ones; those of parameters that were not chosen are taken from there. */
    static MatricesParity.Answers spread(MatricesParity.Answers a, List<ParameterDriver> drivers, int chosen, MemorySegment out, int i) {
        List<String> names = IntStream.range(0, drivers.size()).filter(k -> (chosen >> k & 1) != 0).mapToObj(k -> drivers.get(k).getName()).sorted().toList();
        double[][] wide = new double[DATES][];
        for (int j = 0; j < DATES; j++) {
            if (a.matrices()[j] == null || a.matrices()[j].length == 0) { wide[j] = a.matrices()[j]; continue; }
            wide[j] = new double[6 * ALL];
            for (int row = 0; row < 6; row++) for (int k = 0; k < ALL; k++) {
                int from = k < 6 ? k : names.indexOf(drivers.get(k - 6).getName());
                wide[j][ALL * row + k] = from < 0 ? out.getAtIndex(JAVA_DOUBLE, 6L * ALL * (DATES * i + j) + ALL * row + k) : a.matrices()[j][(6 + names.size()) * row + (k < 6 ? k : 6 + from)];
            }
        }
        return new MatricesParity.Answers(a.status(), wide);
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData(), folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss/navigation");
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20;
        SplittableRandom r = new SplittableRandom(5);
        GnssParity.itrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        long failures = 0;
        try (RustContext ctx = new RustContext(data)) {
            for (int system = 0; system < 5; system++) for (boolean wild : new boolean[] {false, true}) {
                int s = system;
                failures += compare(ctx, RustGnss.SYSTEMS.get(system) + (wild ? " of any shape" : ""), IntStream.range(0, n).<GNSSOrbitalElements<?>>mapToObj(i -> GnssParity.random(s, wild)).toList(), system % 2 == 1, GnssParity.itrf, r);
            }
            for (boolean eme2000 : new boolean[] {false, true})
                failures += compare(ctx, "edge cases", IntStream.range(0, 2 * n).<GNSSOrbitalElements<?>>mapToObj(i -> edge(r)).toList(), eme2000, GnssParity.itrf, r);
            List<GNSSOrbitalElements<?>> sent = new ArrayList<>();
            try (var files = Files.list(folder)) {
                for (Path file : files.sorted().toList()) try { sent.addAll(GnssParity.java(Files.readString(file)).broadcasts().stream().limit(20).toList()); } catch (RuntimeException e) { }
            }
            failures += compare(ctx, "messages of files", sent, false, GnssParity.itrf, r);
            if (args.length == 0) {
                List<GNSSOrbitalElements<?>> usual = IntStream.range(0, 4).<GNSSOrbitalElements<?>>mapToObj(i -> GnssParity.random(0, false)).toList();
                try (Arena arena = Arena.ofConfined()) {
                    MemorySegment words = RustGnss.messages(arena, usual);
                    MatricesParity.timing("GPS", usual.stream().map(m -> propagator(m, FramesFactory.getGCRF(), GnssParity.itrf)).toList(), (dates, out) -> RustMatrices.compute(ctx, words, false, false, dates, 100, out, 1));
                }
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
