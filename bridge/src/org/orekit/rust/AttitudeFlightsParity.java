package org.orekit.rust;

import java.lang.foreign.Arena;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.atomic.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.forces.maneuvers.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.EventDetector;
import org.orekit.rust.BodyFramesParity.*;
import org.orekit.rust.FreeManeuverParity.World;
import org.orekit.rust.FreeMotionParity.Trip;
import org.orekit.rust.RustBodyFrames.Axes;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.RustGuidance.*;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares propagations of satellites whose attitude laws work in any frame, those of {@link AttitudeFramesParity}, with Orekit, bit for bit: with forces on an orbit as in {@link GuidanceParity} and without a
 * central body in frames of any body, and on analytical models as in {@link ImpulseParity}. With forces laws follow each other, some engines and impulses have laws of their own, and detectors look at the attitude. Compared are the states, the attitudes at some dates and at the
 * end, and the events.
 * Arguments: number of propagations, a number for other random cases, and which kind alone, from 0 (4 for laws and frames that remember, 5 for detectors that give impulses, 6 for motion without a central body, 7 for analytical models). With -Dcase=7 only that one.
 */
public final class AttitudeFlightsParity {
    private static final int SAMPLES = 4, FREE = 6, ANALYTICAL = 7;

    /** Frames for all propagations. */
    record Frames(FrameTreeParity.World world, List<FrameTreeParity.Known> known) {
        RustFrameTree tree() { return new RustFrameTree(world.context(IERSConventions.IERS_2010, false)); }
    }

    /** Laws for one propagation. */
    record Drawn(AttitudeFramesParity laws, RustGuidance.In in) implements GuidanceParity.Elsewhere {
        @Override public GuidanceParity.Both law(ForceParity.Around around) { return laws.usable().guided(); }
        @Override public AbsoluteDate failing() { return laws.remembers() ? laws.failing : null; }
    }

    private static void near(Frames f, EventParity.Tools t, org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider field, RustGravity gravity, int i, boolean prompted, long seed, GuidanceParity.Count[] counts) throws Exception {
        // the same first numbers as in GuidanceParity.one, which give the length and the start
        SplittableRandom ahead = Seeds.random(seed);
        double length = (ahead.nextInt(5) < 2 ? -1 : 1) * ForceParity.uniform(ahead, 500, ahead.nextInt(4) == 0 ? 25000 : 8000);
        AbsoluteDate middle = ForceParity.DATE.shiftedBy(ForceParity.uniform(ahead, 0, 1e6)).shiftedBy(length / 2);
        try (RustFrameTree tree = f.tree()) {
            var laws = new AttitudeFramesParity(f.world, f.known, tree, Seeds.random(seed + 1), middle, counts[0] == counts[1]);
            // these compute their own date anew, which can put a transition just after its event
            if (!prompted && i == 0 && Math.floorMod(seed, 4) == 3) laws.only = law -> law.kind().equals("a constant rate");
            GuidanceParity.one(t, field, gravity, i, prompted, seed, counts, new Drawn(laws, new RustGuidance.In(tree, RustFrameTree.GCRF, FramesFactory.getGCRF())));
        }
    }

    static final class Count { final AtomicLong events = new AtomicLong(), stopped = new AtomicLong(), changes = new AtomicLong(), engines = new AtomicLong(), impulses = new AtomicLong(), left = new AtomicLong(); }

    /** The detectors that can look at this satellite. */
    private static EventParity.Asked asked(SplittableRandom r, EventParity.Satellite s, AbsoluteDate from, AbsoluteDate to) {
        List<String> kinds = EventParity.common().stream().filter(k -> !k.equals("position angle") && !k.equals("later or earlier") && EventParity.allowed(s, k)).toList();
        while (true) {
            try { return EventParity.asked(r, s, List.of(), from, to, r.nextInt(3) == 0 ? "date" : r.nextInt(4) == 0 ? "field of view" : kinds.get(r.nextInt(kinds.size()))); }
            catch (IllegalArgumentException e) { /* it looks at another satellite */ }
        }
    }

    private static Case free(World w, Frames f, SplittableRandom r, int i, AtomicInteger endless, Count count) throws Exception {
        FreeForceParity.Craft drawn;
        // manoeuvres of these have simple laws, and frames of moving points remember dates
        do drawn = FreeForceParity.craft(w, r, i, false); while (!drawn.maneuvers().isEmpty() || drawn.trip().frame().rust().axes().ordinal() >= Axes.MOVING_L1.ordinal());
        FreeForceParity.Craft c = drawn;
        Trip t = c.trip();
        var job = t.job();
        double length = Math.clamp(job.end().durationFrom(job.start()), -5e4, 5e4);
        AbsoluteDate start = job.start(), end = start.shiftedBy(length);
        boolean back = length < 0;
        job = new RustPropagation.Job(start, job.pv(), job.mass(), job.tolerances(), end, job.area(), job.reflection(), job.dragArea(), job.dragCoefficient());
        try (RustFrameTree tree = f.tree()) {
            var in = new RustGuidance.In(tree, tree.body(f.world.ephemeris, t.frame().rust()), t.frame().orekit());
            var from = new AttitudeFramesParity(f.world, f.known, tree, r.split(), start.shiftedBy(length / 2), i % 40 >= 36);
            CartesianOrbit around = FreeForceParity.around(r, t);
            var s = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(around), t.frame());
            var others = new ArrayList<>(t.others());
            var forces = new ArrayList<ForceParity.Both>();
            Map<Integer, Provider> engines = new TreeMap<>(), impulses = new TreeMap<>();
            var elsewhere = new Drawn(from, in);
            var laid = new ForceParity.Around(around, start, length);
            long[] code = t.set().forces().getFirst().code();
            // the forces come after the attitude, which takes five numbers
            int known = (int) code[5];
            for (int n = r.nextInt(3); n > 0; n--) {
                Map<Integer, Provider> own = new TreeMap<>();
                elsewhere.engine(r, asked(r, s, start, end), forces, own, laid);
                engines.put(known + forces.size() - 1, own.values().iterator().next());
            }
            for (var force : forces) others.add(force.java());

            List<GuidanceParity.Both> laws = new ArrayList<>();
            for (int n = r.nextInt(1, 4); n > 0; n--) laws.add(from.usable().guided());
            int first = r.nextInt(laws.size()), now = first;
            boolean atOnce = r.nextInt(3) == 0;
            var slow = new AttitudeParity.Shown();
            var quick = new AttitudeParity.ShownSwitcher();
            List<RustGuidance.Change> changes = new ArrayList<>();
            if (laws.size() > 1) for (int n = r.nextInt(1, 4); n > 0; n--) {
                int next = r.nextInt(laws.size()), past = back ? next : now, future = back ? now : next;
                now = next;
                var a = asked(r, s, start, end);
                var detector = FreeEventParity.patient(EventParity.recording(a, 0, new ArrayList<>(), new boolean[1]));
                boolean up = r.nextInt(4) > 0, down = !up || r.nextBoolean();
                var way = atOnce ? null : GuidanceParity.way(r, Math.max(detector.getThreshold(), ForceParity.uniform(r, 1, 1000)), false, around, t.frame().orekit());
                if (atOnce) quick.addSwitchingCondition(laws.get(past).java(), laws.get(future).java(), detector, up, down, null);
                else slow.addSwitchingCondition(laws.get(past).java(), laws.get(future).java(), detector, up, down, way.java(), null);
                changes.add(new RustGuidance.Change(a.rust(), up, down, past, future, atOnce ? null : way.rust()));
            }
            if (atOnce) quick.resetActiveProvider(laws.get(first).java()); else slow.resetActiveProvider(laws.get(first).java());
            GuidanceParity.Limited law = GuidanceParity.limited(laws.size() == 1 ? laws.getFirst().java() : atOnce ? quick : slow);

            List<FreeEventParity.Watch> watches = new ArrayList<>();
            while (r.nextInt(5) < 3) {
                var a = asked(r, s, start, end);
                if (a.response() == Response.CONTINUE || r.nextInt(3) == 0) { watches.add(new FreeEventParity.Watch(a, null, null, 0, null)); continue; }
                Vector3D change = ManeuverParity.vector(r).scalarMultiply(Math.pow(10, 2 * r.nextDouble() - 1));
                GuidanceParity.Both own = r.nextInt(3) == 0 ? null : from.usable().guided();
                if (own != null) impulses.put((int) watches.stream().filter(x -> x.rust() != null).count(), own.rust());
                watches.add(new FreeEventParity.Watch(a, ManeuverParity.limited(change, 200), own == null ? null : own.java(), 300,
                    RustManeuvers.Maneuver.atEvents(watches.size(), change, 300, RustManeuvers.Law.SATELLITE, Control3DVectorCostType.TWO_NORM)));
            }
            Motion motion = t.motion().with(c.laws().rust(), watches.stream().map(FreeEventParity.Watch::rust).filter(Objects::nonNull).toList());
            List<Event> log = new ArrayList<>();
            boolean[] stopped = {false};
            AbsoluteDate[] last = new AbsoluteDate[1];
            List<double[]> attitudes = new ArrayList<>();
            List<AbsoluteDate> dates = FreeMotionParity.dates(r, start, length, SAMPLES);
            List<String> about = Stream.concat(Stream.of(laws.stream().map(GuidanceParity.Both::name).toList() + " from " + first + " with " + changes.size() + " changes" + (atOnce ? " at once" : "") + ", " + engines.size() + " engines"),
                watches.stream().map(x -> x.asked().kind() + " " + x.asked().response() + (x.change() == null ? "" : " with impulse"))).toList();
            var told = new FreeForceParity.Craft(t, c.laws(), c.attitude(), Stream.concat(c.kinds().stream(), about.stream()).toList(), List.of(), new AtomicBoolean());
            count.engines.addAndGet(engines.size());
            count.impulses.addAndGet(impulses.size());
            return FreeForceParity.follow(w, told, i, endless, () -> {
                try (Arena arena = Arena.ofConfined(); var models = EventParity.Models.of(w.ctx, arena, List.of(new EventParity.Satellite(EventParity.Motion.KEPLER, null, new KeplerianOrbit(around)))); var guidance = new RustGuidance(in, laws.stream().map(GuidanceParity.Both::rust).toList(), first, changes, engines, impulses, SAMPLES)) {
                    Scene scene = new Scene(w.ctx, EventParity.earth, f.world.ephemeris).with(models.fleet()).with(new RustManeuvers.Law(0, Rotation.IDENTITY));
                    long[] rest = Arrays.copyOfRange(code, 6, code.length);
                    var more = new RustForces.More(RustEvents.code(-1, guidance.code, known + forces.size(), rest, forces.stream().flatMapToLong(x -> Arrays.stream(x.rust().code())).toArray()));
                    var trip = new Trip(t.frame(), motion, others, t.system(), t.set().with(List.of(more)).with(f.world.ephemeris), new RustPropagation.Job(start, t.job().pv(), t.job().mass(), t.job().tolerances(), end, t.job().area(), t.job().reflection(), t.job().dragArea(), t.job().dragCoefficient()));
                    Propagator[] propagator = new Propagator[1];
                    Case done = FreeMotionParity.follow(trip, p -> {
                        propagator[0] = p;
                        p.setAttitudeProvider(law);
                        for (int k = 0; k < watches.size(); k++) p.addEventDetector(watches.get(k).java(k, log, stopped));
                    }, d -> last[0] = d, x -> attitudes.add(AttitudeParity.values(x.getAttitude().getOrientation())), () -> RustFreeMotion.propagateLimited(w.ctx, trip.set(), motion, trip.job(), dates, scene, watches.stream().map(x -> x.asked().rust()).toList(), FreeEventParity.ZERO_LIMIT, Partials.NONE), () -> {
                        if (stopped[0]) log.add(new Event(0, log.getLast().detector(), last[0], RustEvents.Change.STOPPED));
                        while (attitudes.size() < SAMPLES) attitudes.add(new double[10]);
                        attitudes.add(AttitudeParity.values(propagator[0].getInitialState().getAttitude().getOrientation()));
                        return ThreeBodyParity.flat(ThreeBodyParity.flat(attitudes.toArray()), FreeEventParity.flat(log, start));
                    }, x -> ThreeBodyParity.flat(ThreeBodyParity.flat(Arrays.stream(guidance.attitudes()).map(AttitudeParity::values).toArray()), FreeEventParity.flat(x.events(), start)), dates, Partials.NONE, List.of());
                    count.events.addAndGet(log.size());
                    if (stopped[0]) count.stopped.incrementAndGet();
                    var line = atOnce ? quick.laws() : slow.laws();
                    if (laws.size() > 1) for (var span = line.getFirstSpan(); span != null; span = span.next()) count.changes.incrementAndGet();
                    if (laws.size() > 1) count.changes.decrementAndGet();
                    return done;
                }
            });
        }
    }

    /** Flights on analytical models, some of them with small effects or one after the other. */
    private static void analytical(RustContext ctx, Frames frames, int n, long series) throws Exception {
        TimeScale utc = TimeScalesFactory.getUTC();
        ImpulseParity.begin(utc);
        // the laws must meet the frame of the satellite itself: a change from one TEME to another shows in the last bits
        EventParity.teme = StateChangeParity.teme = frames.known.stream().map(FrameTreeParity.Known::orekit).filter(f -> f.getName().equals("TEME")).findFirst().orElseThrow();
        var t = new EventParity.Tools(ctx, frames.world.ephemeris, List.of());
        for (StateChangeParity.Model model : StateChangeParity.Model.values()) for (int dress = 0; dress < 3; dress++) {
            // the port has no accelerations for the other models
            if (model != StateChangeParity.Model.KEPLER && model != StateChangeParity.Model.TLE) continue;
            int how = dress;
            var count = new ImpulseParity.Count();
            var made = new EffectsParity.Count();
            IntStream.range(0, Math.max(1, dress == 0 ? n / 5 : n / 20)).filter(i -> ForceParity.ONE < 0 || i == ForceParity.ONE).parallel().forEach(i -> {
                long seed = 5_000_011L * i + 1_000_000_007L * series + 100 * model.ordinal() + how;
                SplittableRandom r = Seeds.random(seed);
                try (RustFrameTree tree = frames.tree()) {
                    EffectsParity.Maker maker = (m, near) -> StateChangeParity.pair(ctx, model, r, null, utc, near, true);
                    ImpulseParity.one(t, model, r, null, utc, count, "case " + i, how == 0 ? null : (s, story) -> {
                        List<AbsoluteDate> dates = new ArrayList<>(List.of(s.start()));
                        if (how == 1 && i % 3 == 0) {
                            // the adapter begins at the start, and the satellite below it where it was left
                            AbsoluteDate there = s.start().shiftedBy(100 * (1 + i % 50));
                            s.java().propagate(there);
                            s.rust().run(new Scene(ctx, EventParity.earth, frames.world.ephemeris).with(new RustManeuvers.Law(0, Rotation.IDENTITY)), List.of(List.of()), null, List.of(there), false, 1);
                        }
                        return how == 1 ? EffectsParity.adapted(r, s, dates, story, true, made) : EffectsParity.joined(r, s, maker, dates, story, made);
                    }, start -> {
                        var laws = new AttitudeFramesParity(frames.world, frames.known, tree, Seeds.random(seed + 1), start, i % 2 == 1);
                        // satellites one after the other tell their position alone in another way, which only shows in the rotation alone
                        if (how == 2 && i % 4 < 2) laws.only = law -> law.kind().equals("without rates") && (law.rust().code()[1] == 5 || law.rust().code()[1] == 6);
                        return new ImpulseParity.Elsewhere(laws, tree);
                    });
                } catch (Exception | Error e) { synchronized (count) { if (count.first == null) e.printStackTrace(); } ImpulseParity.bad(count, "case " + i + ": " + e); }
            });
            ForceParity.failures += count.bad.sum() + made.bad;
            System.out.print(count.line(model + List.of("", " with small effects", " and others one after the other").get(dress), 0));
            if (made.bad > 0) System.out.println("FAIL " + made.first);
        }
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1000, only = args.length > 2 ? Integer.parseInt(args[2]) : -1;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        ForceParity.compare((ctx, planets, field, gravity) -> {
            GnssAttitudeParity.sun = CelestialBodyFactory.getSun();
            TimeScale tdb = TimeScalesFactory.getTDB();
            try (var world = new FrameTreeParity.World(Setup.orekitData(), new AbsoluteDate(1990, 1, 1, tdb), new AbsoluteDate(2149, 12, 1, tdb))) {
                var known = new ArrayList<>(world.earth());
                known.addAll(world.bodies());
                Frames frames = new Frames(world, known);
                if (only < FREE) {
                    var counts = Stream.generate(GuidanceParity.Count::new).limit(GuidanceParity.MODES.length + 1).toArray(GuidanceParity.Count[]::new);
                    var tools = new EventParity.Tools(ctx, world.ephemeris, List.of());
                    // laws after transitions, at once, and after transitions of one's own, then one law alone
                    IntStream.range(0, n).filter(i -> (ForceParity.ONE < 0 || i == ForceParity.ONE) && (only < 0 || (i % 5 == 4 ? 5 : i % 5) == only)).parallel().forEach(i -> {
                        GuidanceParity.number.set(i);
                        try { near(frames, tools, field, gravity, i % 5 == 4 ? i / 5 % 4 : i % 5, i % 5 == 4, 9_000_011L * i + 1_000_000_007L * series + 3, counts); }
                        catch (Exception | Error e) { synchronized (counts[0]) { if (counts[0].bad++ == 0) { counts[0].first = "case " + i + ": " + e; e.printStackTrace(); } } }
                    });
                    // laws and frames that remember what they were asked for, in any of these ways
                    var remembering = Stream.generate(() -> counts[4]).limit(counts.length).toArray(GuidanceParity.Count[]::new);
                    if (only < 0 || only == 4) IntStream.range(0, n / 5).filter(i -> ForceParity.ONE < 0 || i == ForceParity.ONE).parallel().forEach(i -> {
                        GuidanceParity.number.set(i);
                        try { near(frames, tools, field, gravity, i % 4, i % 5 == 4, 9_000_011L * i + 1_000_000_007L * series + 7, remembering); }
                        catch (Exception | Error e) { synchronized (counts[4]) { if (counts[4].bad++ == 0) { counts[4].first = "case " + i + ": " + e; e.printStackTrace(); } } }
                    });
                    for (int m = 0; m <= GuidanceParity.MODES.length; m++) {
                        GuidanceParity.Count k = counts[m];
                        ForceParity.failures += k.bad;
                        System.out.printf("%-4s %s: %,d propagations (%,d backward, %,d failed, %,d with too many steps or impulses left out) with %,d changes of the law, %,d manoeuvres and %,d events, %,d propagations differ%n%s", k.bad == 0 ? "PASS" : "FAIL",
                            m == GuidanceParity.MODES.length ? "detectors that give impulses" : m == 3 ? "one law" : m == 4 ? "laws and frames that remember" : GuidanceParity.MODES[m], k.cases, k.backward, k.failed, k.long_, k.changes, k.maneuvers, k.events, k.bad, k.bad == 0 ? "" : "  first: " + k.first + "\n");
                    }
                }
                if (only < 0 || only == FREE) try (World w = new World()) {
                    AtomicInteger endless = new AtomicInteger();
                    for (int place = 0; place < 4; place++) {
                        int at = place;
                        Count count = new Count();
                        List<Callable<Case>> cases = IntStream.range(0, n / 2).filter(i -> i % 4 == at && (ForceParity.ONE < 0 || i == ForceParity.ONE)).mapToObj(i -> (Callable<Case>) () ->
                            free(w, frames, Seeds.random(7_000_003L * i + 1_000_000_007L * series + 5), i, endless, count)).toList();
                        ThreeBodyParity.compare("without a central body, " + FreeManeuverParity.PLACES[place], FreeMotionParity.run(cases));
                        System.out.printf("     %,d propagations, %,d events, %,d stopped, %,d changes of the law, %,d engines and %,d impulses with laws of their own%n", cases.size(), count.events.get(), count.stopped.get(), count.changes.get(), count.engines.get(), count.impulses.get());
                    }
                    System.out.println(endless + " left out, whose impulses set each other off without end; " + w.slow + " left out, for which Orekit takes too many steps");
                    ForceParity.failures += BodyFramesParity.failures;
                }
                if (only < 0 || only == ANALYTICAL) analytical(ctx, frames, n, series);
            }
        });
    }
}
