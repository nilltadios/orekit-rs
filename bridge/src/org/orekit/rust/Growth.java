package org.orekit.rust;

import java.lang.management.ManagementFactory;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.concurrent.atomic.*;
import java.util.regex.*;
import java.util.stream.IntStream;
import javax.management.*;
import org.orekit.forces.gravity.potential.GravityFieldFactory;
import org.orekit.frames.FramesFactory;
import org.orekit.orbits.*;
import org.orekit.propagation.ToleranceProvider;
import org.orekit.rust.RustBodyFrames.Detail;
import org.orekit.rust.RustCcsds.Kind;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Looks for memory of the Rust library that grows without end: does the same again and again and says how much of the C library's heap is in use after each round, and how much a long
 * propagation takes at most, for three lengths. Java's objects are not in that heap. What the JVM takes from it for itself, tens of MB that come and go with its compiler, is left out: it says so itself with
 * {@code JAVA_OPTS="-Xmx2g -XX:NativeMemoryTracking=summary"}, which this needs. Arguments: names of the parts, all without any.
 */
public final class Growth {
    private static final int ROUNDS = 8;
    private static boolean grows = false;

    private static final Pattern TAKEN = Pattern.compile("malloc: (\\d+)");

    /** What is in use of the C library's heap, without what the JVM says that it has. */
    static long used() {
        try {
            String told = (String) ManagementFactory.getPlatformMBeanServer().invoke(new ObjectName("com.sun.management:type=DiagnosticCommand"), "vmNativeMemory",
                new Object[] {new String[] {"summary", "scale=B"}}, new String[] {String[].class.getName()});
            Matcher m = TAKEN.matcher(told);
            if (!m.find()) throw new IllegalStateException("needs -XX:NativeMemoryTracking=summary: " + told);
            return CcsdsBench.process() - Long.parseLong(m.group(1));
        } catch (JMException e) { throw new IllegalStateException(e); }
    }

    interface Work { void run() throws Throwable; }

    /** The first rounds fill what is kept on purpose. Growth is what the second half adds: less than 1 MB and a hundredth is none. */
    static void again(String what, Work work) throws Throwable {
        double[] used = new double[ROUNDS + 1];
        used[0] = used() / 1e6;
        for (int i = 1; i <= ROUNDS; i++) { work.run(); System.gc(); Thread.sleep(50); used[i] = used() / 1e6; }
        double more = used[ROUNDS] - used[ROUNDS / 2];
        boolean bad = more > 1 + used[ROUNDS] / 100;
        grows |= bad;
        StringBuilder all = new StringBuilder();
        for (double u : used) all.append(String.format(" %.1f", u));
        System.out.printf("%s %s, MB in use before and after %d rounds:%s%n", bad ? "GROWS" : "ok   ", what, ROUNDS, all);
    }

    /** The most that is in use while something runs, looked at every few milliseconds, beyond what was in use before (MB). */
    static double most(Work work) throws Throwable {
        long before = used();
        AtomicLong most = new AtomicLong(before);
        AtomicBoolean ends = new AtomicBoolean();
        Thread watcher = new Thread(() -> { while (!ends.get()) { most.accumulateAndGet(used(), Math::max); try { Thread.sleep(1); } catch (InterruptedException e) { return; } } });
        watcher.start();
        try { work.run(); } finally { ends.set(true); watcher.join(); }
        return (most.get() - before) / 1e6;
    }

    static void propagators() throws Throwable {
        PropagatorParity.instead = w -> {
            for (var kind : PropagatorParity.Kind.values()) {
                int cases = kind.integrates() ? 12 : 60;
                try {
                    again(cases + " random scripts with a propagator of the kind " + kind, () -> {
                        var n = new PropagatorParity.Count();
                        GnssParity.R = new SplittableRandom(5);
                        for (int i = 0; i < cases; i++) PropagatorParity.one(w, kind, new SplittableRandom(i), kind == PropagatorParity.Kind.NAVIGATION ? GnssParity.random(i % 5, i % 3 == 0) : null, i, false, PropagatorParity.Focus.CALLS, n);
                    });
                } catch (Throwable e) { throw new IllegalStateException(e); }
            }
            // the comparison whose world this is ends the program
            System.out.println(grows ? "SOMETHING GROWS" : "NOTHING GROWS");
            System.exit(grows ? 1 : 0);
        };
        PropagatorParity.compare(new String[] {"1"}, PropagatorParity.Focus.CALLS);
    }

    static void flights(RustContext ctx, AbsoluteDate date) throws Throwable {
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, date);
        var orbit = new CartesianOrbit(new KeplerianOrbit(7.0e6, 0.001, 1, 2, 3, 4, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, field.getMu()));
        double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(orbit, OrbitParamsType.CARTESIAN);
        try (RustGravity g = new RustGravity(field, date)) {
            var settings = RustPropagation.Settings.of(g, field.getMu(), true, 1);
            java.util.function.DoubleFunction<List<RustPropagation.Job>> days = d -> List.of(new RustPropagation.Job(date, orbit.getPVCoordinates(), 500, tolerances, date.shiftedBy(86400 * d)));
            again("numerical propagation of 2 days, and with matrices", () -> { RustPropagation.run(ctx, settings, days.apply(2), List.of()); RustPartials.run(ctx, settings, days.apply(2), List.of(), List.of()); });
            for (boolean matrices : new boolean[] {false, true}) {
                double[] most = new double[3];
                for (int k = 0; k < 3; k++) {
                    var jobs = days.apply(new double[] {10, 100, 1000}[k]);
                    most[k] = most(() -> { if (matrices) RustPartials.run(ctx, settings, jobs, List.of(), List.of()); else RustPropagation.run(ctx, settings, jobs, List.of()); });
                }
                boolean bad = most[2] > 1 + 2 * most[0];
                grows |= bad;
                System.out.printf("%s numerical propagation%s of 10, 100 and 1000 days: at most %.2f, %.2f and %.2f MB more than before%n", bad ? "GROWS" : "ok   ", matrices ? " with matrices" : "", most[0], most[1], most[2]);
            }
        }
    }

    static void frames(AbsoluteDate date) throws Throwable {
        IERSConventions c = IERSConventions.IERS_2010;
        try (var world = new FrameTreeParity.World(Setup.orekitData(), date.shiftedBy(-86400), date.shiftedBy(400 * 86400.0)); var tree = new RustFrameTree(world.context(c, false))) {
            int earth = tree.earth(world.context(c, false), RustEarthFrames.Name.ITRF.ordinal());
            int kept = tree.interpolated(RustFrameTree.GCRF, earth, false, 6, new int[] {2, 2}, new double[] {300, 10, 30 * 86400, 0.5 * 86400}, "interpolated", false);
            int[] round = {0};
            again("one tree of frames at ever new dates, 78,000 a round, which fill the 10 slots of an interpolated frame in the first half", () -> {
                int of = round[0]++;
                var dates = IntStream.range(0, 78_000).mapToObj(i -> date.shiftedBy(86400.0 * 90 * of + 100.0 * i)).toList();
                tree.transforms(Detail.FULL, RustFrameTree.GCRF, earth, dates);
                tree.transforms(Detail.FULL, RustFrameTree.GCRF, kept, dates);
            });
        }
    }

    static void files(RustContext ctx) throws Throwable {
        GnssFilesParity.ctx = ctx;
        byte[] day = GnssFilesParity.text(GnssFilesParity.find("rinex/DJIG*").getFirst()).getBytes(StandardCharsets.UTF_8);
        again("RINEX observations of a day", () -> { for (int i = 0; i < 4; i++) new RustGnssFiles(ctx, RustGnssFiles.Kind.OBSERVATIONS, day).close(); });
        byte[] antennas = GnssFilesParity.text(GnssFilesParity.find("antex/igs20-small.atx").getFirst()).getBytes(StandardCharsets.UTF_8);
        again("ANTEX files", () -> { for (int i = 0; i < 100; i++) new RustGnssFiles(ctx, RustGnssFiles.Kind.ANTENNAS, antennas).close(); });
        CcsdsParity.start();
        var tdm = CcsdsBench.table(Kind.TDM, "CCSDS_TDM_VERS = 2.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = UTC\nPARTICIPANT_1 = A\nRANGE_UNITS = km\nMETA_STOP\nDATA_START\n", "DATA_STOP\n", 100_000,
            new String[] {"ANGLE_1", "ANGLE_2", "RANGE", "DOPPLER_INSTANTANEOUS"}, 1);
        again("CCSDS TDM of 100,000 observations, read and written", () -> { for (int i = 0; i < 4; i++) try (RustCcsds r = CcsdsParity.rust(tdm)) { r.write(RustCcsds.Style.TEXT, 0); } });
        for (String name : List.of("odm/opm/OPMExample2.txt", "odm/omm/OMMExample2.txt", "cdm/CDMExample1.xml")) {
            var f = CcsdsBench.file(name.contains("OPM") ? Kind.OPM : name.contains("OMM") ? Kind.OMM : Kind.CDM, name);
            again("CCSDS " + name, () -> { for (int i = 0; i < 500; i++) CcsdsParity.rust(f).close(); });
        }
    }

    public static void main(String[] args) throws Throwable {
        Set<String> wanted = args.length > 0 ? Set.of(args) : Set.of("contexts", "flights", "frames", "files", "propagators");
        Path data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2023, 1, 1, TimeScalesFactory.getUTC());
        if (wanted.contains("contexts")) again("opening and closing the data", () -> { for (int i = 0; i < 3; i++) new RustContext(data).close(); });
        try (RustContext ctx = new RustContext(data)) {
            if (wanted.contains("flights")) flights(ctx, date);
            if (wanted.contains("frames")) frames(date);
            if (wanted.contains("files")) files(ctx);
        }
        if (wanted.contains("propagators")) propagators();
        System.out.println(grows ? "SOMETHING GROWS" : "NOTHING GROWS");
        System.exit(grows ? 1 : 0);
    }
}
