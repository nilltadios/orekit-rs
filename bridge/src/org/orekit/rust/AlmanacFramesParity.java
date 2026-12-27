package org.orekit.rust;

import java.lang.reflect.Proxy;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.*;
import org.orekit.attitudes.*;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.propagation.Propagator;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.analytical.intelsat.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares the propagators from GLONASS almanacs, from Intelsat's elements and from SBAS messages with Orekit's, bit for bit, in any frames of a tree: the inertial frame and the Earth-fixed one of the user, with any law and mass. Then
 * everything that an almanac says, in any time scale, and which almanacs and frames Orekit refuses.
 * Arguments: trees of each kind; -Dcase=7 runs only that case of each tree and tells what differs.
 */
public final class AlmanacFramesParity {
    static final int CASES = 60;

    /** How often each kind of case occurs, and where the first difference is. */
    static final class Tally {
        final Map<String, Integer> seen = new TreeMap<>();
        final Set<String> wanted = new TreeSet<>();
        synchronized void add(String what) { seen.merge(what, 1, Integer::sum); }
        /** Kinds that must occur. */
        void want(String... kinds) { wanted.addAll(List.of(kinds)); }
        void report() {
            System.out.println("     cases: " + seen.entrySet().stream().map(e -> String.format("%,d %s", e.getValue(), e.getKey())).collect(Collectors.joining(", ")));
            wanted.removeAll(seen.keySet());
            if (wanted.isEmpty()) return;
            System.out.println("FAIL these never occur: " + wanted);
            ForceParity.failures++;
        }
    }

    /** A satellite, how Rust reads it, its date, its elements if it is one of GLONASS, and what makes the propagator from frames, law and mass. */
    record Satellite(String what, long[] code, AbsoluteDate at, GLONASSOrbitalElements elements, Maker maker) { }
    interface Maker { Propagator make(Frame inertial, Frame ground, AttitudeProvider law, double mass); }

    /** The scales in the order of the Rust side; the one of GLONASS is the last. */
    static List<TimeScale> scales() {
        TimeScales t = DataContext.getDefault().getTimeScales();
        return List.of(t.getTAI(), t.getTT(), t.getTDB(), t.getTCG(), t.getTCB(), t.getGPS(), t.getBDT(), t.getUTC(), t.getUT1(IERSConventions.IERS_2010, true), t.getGMST(IERSConventions.IERS_2010, true), t.getGLONASS());
    }

    /** An almanac with all that it says, and how Rust reads it. Some have a day or a time of the day that does not exist. */
    record Given(GLONASSAlmanac java, long[] rust, String kind) {
        static Given random(SplittableRandom r, AbsoluteDate near, List<TimeScale> scales, Tally tally) {
            int scale = r.nextInt(3) > 0 ? RustAlmanacs.GLONASS_TIME : r.nextInt(scales.size());
            DateComponents day = near.getComponents(scales.get(scale)).getDate();
            int y = day.getYear(), m = day.getMonth(), d = day.getDay();
            GLONASSAlmanac like = AlmanacParity.almanac(r, 1);
            double time = like.getTime(), e = like.getE();
            String kind = scale == RustAlmanacs.GLONASS_TIME ? "almanacs in the time of GLONASS" : "almanacs in other scales";
            if (r.nextInt(25) == 0) { y = 2000 + 4 * r.nextInt(8); m = 1; d = 27; }
            switch (r.nextInt(30)) {
                case 0 -> { kind = "days that do not exist"; switch (r.nextInt(3)) { case 0 -> { m = 2; d = 30; } case 1 -> m = r.nextBoolean() ? 0 : 13; default -> d = r.nextBoolean() ? 0 : 32; } }
                case 1 -> { time = List.of(-1.0, -1e-9, 86401.0, 1e9, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY).get(r.nextInt(7)); kind = "times that do not exist"; }
                case 2 -> { time = 86400 + (r.nextBoolean() ? 0 : r.nextDouble()); kind = "times in the second after a day"; }
                case 3 -> { time = r.nextBoolean() ? -0.0 : Math.nextDown(86400.0); kind = "times at the ends of a day"; }
                // not from 1 on, nor what is not a number: Orekit looks for the semi-major axis for ever then
                case 4 -> { e = -0.3 * r.nextDouble(); kind = "negative eccentricities"; }
                default -> { }
            }
            tally.add(kind);
            var java = new GLONASSAlmanac(r.nextInt(-7, 25), r.nextInt(2), d, m, y, time, like.getLambda(), like.getDeltaI(), like.getPa(), e, like.getDeltaT(), like.getDeltaTDot(),
                AlmanacParity.some(r, 1), AlmanacParity.some(r, 1e-3), AlmanacParity.some(r, 1e-3), scales.get(scale));
            return new Given(java, RustAlmanacs.code(java, y, m, d, scale), kind);
        }
    }

    /** What an almanac says in the order of the Rust side, or null where Orekit has no date. */
    static long[] about(GLONASSAlmanac a) {
        try {
            return RustEvents.code(a.getDate(), a.getNa(), a.getN4(), a.getFrequencyChannel(), a.getHealth(), a.getTime(), a.getLambda(), a.getDeltaI(), a.getPa(), a.getE(), a.getDeltaT(), a.getDeltaTDot(),
                a.getGlo2UTC(), a.getGPS2Glo(), a.getGloOffset());
        } catch (OrekitException | OrekitIllegalArgumentException e) { return null; }
    }

    /** Dates, numbers of days and all other parts of many almanacs, over more years than the propagators. */
    static void parts(RustContext ctx, int n) {
        SplittableRandom r = Seeds.random(155);
        List<TimeScale> scales = scales();
        Tally tally = new Tally();
        long values = 0, refused = 0, bad = 0;
        String first = "";
        for (int i = 0; i < n; i++) {
            // mostly days around the end of a year, where intervals begin
            AbsoluteDate near = r.nextBoolean() ? new AbsoluteDate(r.nextInt(1960, 2100), 12, 31, scales.get(10)).shiftedBy(86400.0 * r.nextInt(-1, 3)) : new AbsoluteDate(1996, 1, 1, scales.get(10)).shiftedBy(3e9 * r.nextDouble());
            Given a = Given.random(r, near, scales, tally);
            long[] want = about(a.java), got = RustAlmanacs.about(ctx, a.rust);
            if (want == null) refused++; else values += want.length;
            if (!Arrays.equals(want, got) && bad++ == 0) first = "; first: " + a.kind + " java=" + Arrays.toString(want) + " rust=" + Arrays.toString(got);
        }
        ForceParity.failures += bad;
        System.out.printf("%-4s parts of almanacs: %,d almanacs, %,d values, %,d refused by both, %,d differ%s%n", bad == 0 ? "PASS" : "FAIL", n, values, refused, bad, first);
        tally.want("almanacs in the time of GLONASS", "almanacs in other scales", "days that do not exist", "times that do not exist", "times in the second after a day", "times at the ends of a day");
        tally.report();
    }

    static Satellite glonass(SplittableRandom r, AbsoluteDate near, List<TimeScale> scales, Tally tally) {
        if (r.nextInt(8) == 0) {
            // whose time of the day has nothing to do with its date
            GLONASSAlmanac like = AlmanacParity.almanac(r, 1);
            GLONASSOrbitalElements e = (GLONASSOrbitalElements) Proxy.newProxyInstance(GLONASSOrbitalElements.class.getClassLoader(), new Class<?>[] {GLONASSOrbitalElements.class}, (proxy, method, a) ->
                method.getName().equals("getDate") ? near : method.invoke(like, a));
            tally.add("other elements of GLONASS");
            return new Satellite("elements at " + near + " and " + like.getTime() + " s", RustAlmanacs.code(e), near, e,
                (i, g, law, mass) -> new GLONASSAnalyticalPropagatorBuilder(e).mass(mass).eci(i).ecef(g).attitudeProvider(law).build());
        }
        Given a = Given.random(r, near, scales, tally);
        AbsoluteDate at;
        try { at = a.java.getDate(); } catch (OrekitException | OrekitIllegalArgumentException e) { at = near; }
        boolean direct = r.nextBoolean();
        return new Satellite(a.kind + " at " + at, a.rust, at, a.java, (i, g, law, mass) -> direct ? a.java.getPropagator(DataContext.getDefault(), law, i, g, mass)
            : new GLONASSAnalyticalPropagatorBuilder(a.java).mass(mass).eci(i).ecef(g).attitudeProvider(law).build());
    }

    static Satellite intelsat(SplittableRandom r, AbsoluteDate at) {
        double[] x = new double[11], size = {360, 0.05, 0.002, 0.05, 0.001, 0.05, 0.001, 0.1, 0.002, 0.1, 0.002};
        // drifts of a transfer orbit now and then, for which the elements are not made; Orekit does not look at them
        double wide = r.nextInt(6) == 0 ? 100 : 1;
        for (int k = 0; k < 11; k++) x[k] = AlmanacParity.some(r, size[k] * (k == 0 ? 1 : wide));
        var e = new IntelsatElevenElements(at, x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8], x[9], x[10]);
        return new Satellite("drift " + x[1], RustEvents.code(at, x), at, null, (i, g, law, mass) -> new IntelsatElevenElementsPropagator(e, i, g, law, mass));
    }

    /** With a constant acceleration in the frame fixed to the Earth, now and then none. */
    static Satellite sbas(SplittableRandom r, AbsoluteDate at) {
        double[] x = new double[9];
        double[] p = AttitudeParity.vector(r).normalize().scalarMultiply(4.2e7).toArray();
        double most = r.nextInt(4) == 0 ? 0 : 1e-3;
        for (int k = 0; k < 3; k++) { x[k] = p[k]; x[3 + k] = r.nextDouble(-100, 100); x[6 + k] = most * r.nextDouble(-1, 1); }
        var m = new SBASNavigationMessage();
        m.setX(x[0]); m.setY(x[1]); m.setZ(x[2]); m.setXDot(x[3]); m.setYDot(x[4]); m.setZDot(x[5]); m.setXDotDot(x[6]); m.setYDotDot(x[7]); m.setZDotDot(x[8]);
        m.setDate(at);
        double mu = PropagatorParity.MU;
        return new Satellite("message at " + at, RustEvents.code(at, mu, x), at, null, (i, g, law, mass) -> new SBASPropagatorBuilder(m).mu(mu).mass(mass).eci(i).ecef(g).attitudeProvider(law).build());
    }

    /** Without interpolation, but with the frames between, unlike that of {@link ExactEarth}: from GCRF both give the same, but the last bits of ways on into other frames differ. */
    static Frame itrf() throws Exception {
        IERSConventions c = IERSConventions.IERS_2010;
        return FrameTreeParity.World.exact(FramesFactory.getITRF(c, true), new EarthFramesParity.Exact(c, false, FramesFactory.getEOPHistory(c, true)), new HashMap<>());
    }

    /** The frames, law and mass that Orekit takes if nobody says others, with its ready-made ITRF replaced by an exact one. */
    static DataContext exact(Frame itrf) {
        DataContext usual = DataContext.getDefault();
        Frames frames = (Frames) Proxy.newProxyInstance(Frames.class.getClassLoader(), new Class<?>[] {Frames.class},
            (proxy, method, a) -> method.getName().equals("getITRF") ? itrf : method.invoke(usual.getFrames(), a));
        return (DataContext) Proxy.newProxyInstance(DataContext.class.getClassLoader(), new Class<?>[] {DataContext.class}, (proxy, method, a) -> method.getName().equals("getFrames") ? frames : method.invoke(usual, a));
    }

    /** One tree with what hangs in it; frames of Orekit by the numbers of Rust, null where the tree has one that is not used. */
    static List<Pair> plant(SplittableRandom r, RustFrameTree tree, List<Known> known, List<Frame> frames, AbsoluteDate near) {
        List<Pair> all = new ArrayList<>();
        for (int i = 0; i < 4; i++) all.add(new Pair(frames.get(i), i));
        for (int i = 0; i < 14; i++) all.add(known.get(r.nextInt(known.size())).in(tree));
        for (int i = 0; i < 14; i++) {
            Pair parent = all.get(r.nextInt(all.size()));
            if (r.nextInt(5) > 0) { all.add(hang(r, tree, parent, near, "frame " + i)); continue; }
            var point = new org.orekit.bodies.GeodeticPoint(r.nextDouble(-1.5, 1.5), r.nextDouble(-3, 3), r.nextDouble(0, 1e4));
            all.add(new Pair(new TopocentricFrame(new org.orekit.bodies.OneAxisEllipsoid(6378137, 1 / 298.257, parent.orekit()), point, "station " + i), tree.station(parent.rust(), 6378137, 1 / 298.257, point, "station " + i)));
        }
        for (Pair p : all) {
            while (frames.size() <= p.rust()) frames.add(null);
            frames.set(p.rust(), p.orekit());
        }
        return all;
    }

    /**
     * Hangs a frame whose changes with and without rates are the same motion. {@link FrameTreeParity} also has some where they contradict each other; the interface for propagators takes the change with one rate
     * for velocities, Orekit's getPVCoordinates that with two, which are the same for all others.
     */
    static Pair hang(SplittableRandom r, RustFrameTree tree, Pair parent, AbsoluteDate near, String name) {
        FrameTreeParity.Way way = FrameTreeParity.Way.random(r, near);
        while (way.changes().length > 1) way = FrameTreeParity.Way.random(r, near);
        boolean inertial = r.nextBoolean();
        Frame frame = new Frame(parent.orekit(), way.provider(), name, inertial);
        return new Pair(frame, way.from() == null ? tree.fixed(parent.rust(), way.changes()[0], name, inertial) : tree.moving(parent.rust(), way.from(), name, inertial, way.changes()));
    }

    static String kind(Frame f) {
        if (f instanceof TopocentricFrame) return "stations";
        if (f.getName().startsWith("frame ")) return "frames of the user";
        return f.getName().contains("/") && !f.getName().contains("-based ITRF") && !f.getName().matches("(MOD|TOD|GTOD|CIRF|TIRF|Ecliptic)/.*") ? "frames of bodies" : "frames of the Earth";
    }

    static void one(PropagatorParity.World w, List<Pair> all, SplittableRandom r, Kind kind, AbsoluteDate near, List<TimeScale> scales, DataContext exact, Count n, Tally tally, String where) {
        Script s = new Script(w, r, kind);
        AbsoluteDate date = near.shiftedBy(86400 * r.nextDouble(-8, 8));
        Satellite one = kind == Kind.GLONASS ? glonass(r, date, scales, tally) : kind == Kind.SBAS ? sbas(r, date) : intelsat(r, date);
        List<Pair> inertial = all.stream().filter(p -> p.orekit().isPseudoInertial()).toList();
        boolean usual = r.nextInt(12) == 0 && kind == Kind.GLONASS, wrong = !usual && r.nextInt(15) == 0;
        Pair ground = usual || r.nextInt(3) == 0 ? all.get(PropagatorParity.GROUND) : all.get(r.nextInt(all.size())),
            frame = usual ? all.get(1) : wrong ? all.stream().filter(p -> !p.orekit().isPseudoInertial()).skip(r.nextInt(2)).findFirst().orElse(all.get(3)) : inertial.get(r.nextInt(inertial.size()));
        double mass = usual ? Propagator.DEFAULT_MASS : r.nextDouble(1, 5000);
        // what laws there are does not depend on a frame that is refused
        GuidanceParity.Both law = usual ? new GuidanceParity.Both("aligned", RustGuidance.Provider.of(RustAttitudes.Law.fixed(org.hipparchus.geometry.euclidean.threed.Rotation.IDENTITY)), null)
            : GuidanceParity.law(r, one.at, 1e4, wrong ? w.frames().getFirst() : frame.orekit());
        tally.add(wrong ? "frames that are not inertial" : usual ? "with the usual frames" : "in " + kind(frame.orekit()));
        if (!usual) { tally.add("fixed to " + kind(ground.orekit())); tally.add(ground.rust() == PropagatorParity.GROUND ? "fixed as the tree says" : "fixed to other frames"); tally.add("laws: " + law.name().replaceAll(" .*", "")); }
        s.frame = wrong ? w.frames().getFirst() : frame.orekit();
        s.f = frame.rust();
        s.span = r.nextInt(4) == 0 ? 1e6 : 2e4;
        Supplier<Propagator> java = usual ? () -> new GLONASSAnalyticalPropagatorBuilder(one.elements, exact).build() : () -> one.maker.make(frame.orekit(), ground.orekit(), law.java(), mass);
        s.add(where + ": " + kind + ", " + one.what + " in " + frame.orekit() + ", fixed to " + ground.orekit() + " with " + law.name(),
            RustEvents.code(kind, frame.rust(), law.rust(), mass, ground.rust(), one.code), () -> s.attempt(-1, () -> s.p = java.get()));
        AbsoluteDate last = one.at;
        for (int k = r.nextInt(2, 8); k > 0; k--) {
            int f = all.get(r.nextInt(all.size())).rust();
            AbsoluteDate from = last;
            switch (r.nextInt(12)) {
                case 0, 1, 2 -> s.propagate(last = PropagatorParity.date(r, last, s.span));
                case 3 -> { from = PropagatorParity.date(r, one.at, s.span); s.propagate(from, last = PropagatorParity.date(r, from, s.span)); }
                case 4, 5 -> { s.initial(); s.look(f, r.nextInt(8) == 0 ? 0 : r.nextDouble(-600, 600)); }
                case 6 -> s.reset(PropagatorParity.start(s, kind, last));
                case 7 -> s.position(last = PropagatorParity.date(r, last, s.span), f);
                case 8, 9 -> s.velocity(last = PropagatorParity.date(r, last, s.span), f);
                case 10 -> s.law(GuidanceParity.law(r, last, s.span, s.frame));
                default -> { s.ephemeris(); s.propagate(from.shiftedBy(r.nextDouble(-10, 10))); }
            }
        }
        String differs = s.compare(n);
        if (s.p == null) tally.add("propagators refused by both");
        if (differs != null) synchronized (n) { if (n.bad++ == 0) n.first = differs; if (Boolean.getBoolean("all")) System.out.println(differs); }
    }

    public static void main(String[] args) throws Exception {
        int trees = args.length > 0 ? Integer.parseInt(args[0]) : 60, only = EventParity.ONE;
        ForceParity.compare((ctx, few, field, gravity) -> {
            if (only < 0) parts(ctx, 500 * trees);
            TimeScale tdb = TimeScalesFactory.getTDB();
            AbsoluteDate from = new AbsoluteDate(1995, 1, 1, tdb), to = new AbsoluteDate(2035, 1, 1, tdb);
            List<TimeScale> scales = scales();
            Frame itrf = itrf();
            DataContext exact = exact(itrf);
            try (var world = new FrameTreeParity.World(Setup.orekitData(), from, to)) {
                List<Known> known = Stream.concat(world.earth().stream(), world.bodies().stream()).toList();
                // that below the same frames as the others
                Frame teme = known.stream().map(Known::orekit).filter(f -> f.getName().contains("TEME")).findFirst().orElseThrow();
                for (Kind kind : List.of(Kind.GLONASS, Kind.INTELSAT, Kind.SBAS)) {
                    Count n = new Count();
                    Tally tally = new Tally();
                    for (int t = 0; t < trees; t++) try (RustFrameTree tree = new RustFrameTree(ctx)) {
                        SplittableRandom r = Seeds.random(7919L * t + kind.ordinal());
                        AbsoluteDate near = from.shiftedBy(86400 * 365.25 * r.nextDouble(1.1, 38.9));
                        tree.earth(ctx, RustEarthFrames.Name.EME2000.ordinal()); tree.teme(); tree.earth(ctx, RustEarthFrames.Name.ITRF.ordinal());
                        // those between have numbers too
                        List<Frame> frames = new ArrayList<>(List.of(FramesFactory.getGCRF(), FramesFactory.getEME2000(), teme, itrf));
                        List<Pair> all = plant(r, tree, known, frames, near);
                        var w = new PropagatorParity.World(ctx, tree, world.ephemeris, frames, null, null, null, null, null, null, null, 0);
                        long seed = r.nextLong();
                        String where = "tree " + t + ", case ";
                        IntStream.range(only < 0 ? 0 : only, only < 0 ? CASES : only + 1).parallel().forEach(i -> one(w, all, new SplittableRandom(seed + 1_000_003L * i), kind, near, scales, exact, n, tally, where + i));
                    }
                    ForceParity.failures += n.bad;
                    System.out.printf("%-4s %s in any frames: %,d propagators, %,d values (%,d calls refused by both), %,d propagators differ%n%s", n.bad == 0 ? "PASS" : "FAIL", kind, n.cases, n.values, n.refused, n.bad, n.bad == 0 ? "" : "  first: " + n.first + "\n");
                    tally.want("frames that are not inertial", "in frames of the Earth", "in frames of bodies", "in frames of the user", "fixed to frames of the Earth", "fixed to frames of bodies", "fixed to frames of the user", "fixed to stations", "fixed as the tree says", "fixed to other frames", "propagators refused by both");
                    if (kind == Kind.GLONASS) tally.want("with the usual frames", "other elements of GLONASS", "almanacs in the time of GLONASS", "almanacs in other scales", "days that do not exist", "times that do not exist", "times in the second after a day", "negative eccentricities");
                    if (only < 0) tally.report();
                }
            }
        });
    }
}
