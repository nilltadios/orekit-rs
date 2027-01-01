package org.orekit.rust;

import java.lang.foreign.Arena;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.atomic.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.events.Action;
import org.orekit.attitudes.AttitudeProvider;
import org.orekit.errors.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.orbits.KeplerianOrbit;
import org.orekit.propagation.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.functions.EventFunction;
import org.orekit.propagation.events.handlers.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.EventParity.Asked;
import org.orekit.rust.FreeManeuverParity.World;
import org.orekit.rust.FreeMotionParity.Trip;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.RustManeuvers.*;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares event detectors during a motion without a central body with Orekit, bit for bit: the detectors of {@link EventParity} at the places of {@link FreeManeuverParity}, with answers that go on, stop or
 * change the velocity, with their final states.
 * Arguments: number of propagations, and a number for other random cases, and only these kinds of detectors, separated by commas
 * and with hyphens for spaces. With -Dcase=7 only that one.
 */
public final class FreeEventParity {
    /** The kinds of detectors to look at, or none for all. */
    static List<String> only = List.of();

    /** A detector, and the impulse that its event gives rise to instead of a stop, or null. */
    record Watch(Asked asked, ImpulseProvider change, AttitudeProvider override, double isp, Maneuver rust) {
        EventDetector java(int k, List<Event> log, boolean[] stopped) {
            EventDetector d = patient(EventParity.recording(asked, k, log, change == null ? stopped : new boolean[1]));
            return change == null ? d : new ImpulseManeuver(d, override, change, isp, Control3DVectorCostType.TWO_NORM);
        }
    }

    static final int ZERO_LIMIT = 2000;
    /** How often a detector reached this limit in Orekit. */
    static final AtomicInteger waiting = new AtomicInteger();

    /**
     * The same detector, which fails after many values that are exactly 0. Orekit moves the start of its search for as long as they are, and never returns from a function that stays 0 (F77, F272);
     * the port refuses it after a while.
     */
    static EventDetector patient(EventDetector d) {
        // engines look for filters by their class, and have derivatives of what these are around
        if (d instanceof EventSlopeFilter<?> f) return patient(f);
        if (d instanceof EventEnablingPredicateFilter f) {
            var zeros = new Zeros();
            // its function asks this one
            return new EventEnablingPredicateFilter(f.getDetectionSettings(), f.getDetector(), f.getPredicate()) { @Override public double g(SpacecraftState s) { return zeros.count(super.g(s)); } };
        }
        EventFunction counting = counting(d.getEventFunction());
        return new DetectorModifier() {
            @Override public EventDetector getDetector() { return d; }
            @Override public EventFunction getEventFunction() { return counting; }
            @Override public EventHandler getHandler() { return handler(d); }
        };
    }

    /** The handler of a detector that another one is around: a filter wants to be told of itself. */
    static EventHandler handler(EventDetector d) {
        EventHandler h = d.getHandler();
        return new EventHandler() {
            @Override public Action eventOccurred(SpacecraftState s, EventDetector x, boolean increasing) { return h.eventOccurred(s, d, increasing); }
            @Override public SpacecraftState resetState(EventDetector x, SpacecraftState s) { return h.resetState(d, s); }
        };
    }

    private static <T extends EventDetector> EventDetector patient(EventSlopeFilter<T> f) {
        return new EventSlopeFilter<>(f.getDetectionSettings(), f.getDetector(), f.getFilterType()) {
            private final EventFunction counting = counting(super.getEventFunction());
            @Override public EventFunction getEventFunction() { return counting; }
            @Override public double g(SpacecraftState s) { return counting.value(s); }
        };
    }

    private static final class Zeros {
        private int n;

        double count(double g) {
            n = g == 0 ? n + 1 : 0;
            if (n < ZERO_LIMIT) return g;
            waiting.incrementAndGet();
            throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "a search without end");
        }
    }

    private static EventFunction counting(EventFunction inner) {
        var zeros = new Zeros();
        return new EventFunction() {
            @Override public double value(SpacecraftState s) { return zeros.count(inner.value(s)); }
            @Override public <T extends CalculusFieldElement<T>> T value(FieldSpacecraftState<T> s) { return inner.value(s); }
            @Override public boolean dependsOnTimeOnly() { return inner.dependsOnTimeOnly(); }
            @Override public boolean dependsOnMainVariablesOnly() { return inner.dependsOnMainVariablesOnly(); }
        };
    }

    /** The state somewhere on the way without any detectors, or null, also where an engine goes on and off without end. */
    static SpacecraftState somewhere(FreeForceParity.Craft c, double share) {
        var job = c.trip().job();
        try {
            NumericalPropagator p = FreeMotionParity.propagator(c.trip(), c::prepare);
            p.setInitialState(new SpacecraftState(new AbsolutePVCoordinates(c.trip().frame().orekit(), job.start(), job.pv())).withMass(job.mass()));
            int[] steps = {0};
            p.getMultiplexer().add(x -> { if (++steps[0] > 20_000) throw new FreeMotionParity.Slow(); });
            return p.propagate(job.start().shiftedBy(share * job.end().durationFrom(job.start())));
        } catch (RuntimeException e) { return null; }
    }

    /** The same detector with a limit that is met at a state, if it has one. */
    static Asked aimed(Asked a, SpacecraftState s) {
        var b = a.both();
        if (s == null || b.sign() == 0) return a;
        try {
            double g = b.java().apply(new ContinueOnEvent()).g(s), limit = b.limit() + b.sign() * g;
            return Double.isFinite(limit) ? new Asked(a.kind(), a.world(), EventParity.Both.of(limit, b.sign(), b.at()), a.response()) : a;
        } catch (RuntimeException e) { return a; }
    }

    static double[] flat(List<Event> events, AbsoluteDate start) {
        return EventParity.settle(events).stream().flatMapToDouble(e -> DoubleStream.of(e.detector(), e.change().ordinal(), e.date().durationFrom(start), e.date().getAttoSeconds())).toArray();
    }

    /** One spacecraft; two of three have no other forces and manoeuvres. */
    static Case one(World w, SplittableRandom r, int i, AtomicInteger endless, long[] count) throws Exception { return one(w, r, i, endless, count, null); }

    /** @param partials which derivatives to ask for, or null */
    static Case one(World w, SplittableRandom r, int i, AtomicInteger endless, long[] count, Function<FreeForceParity.Craft, FreePartialsParity.Wanted> partials) throws Exception {
        boolean quiet = r.nextInt(3) > 0;
        FreeForceParity.Craft drawn;
        do drawn = quiet ? plain(w, r, i) : FreeForceParity.craft(w, r, i, false); while (partials != null && !FreePartialsParity.fits(drawn));
        FreeForceParity.Craft c = drawn;
        FreePartialsParity.Wanted wanted = partials == null ? FreePartialsParity.Wanted.NOTHING : partials.apply(c);
        Trip t = c.trip();
        var job = t.job();
        double length = job.end().durationFrom(job.start());
        var s = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(FreeForceParity.around(r, t)), t.frame());
        var others = Stream.generate(() -> EventParity.satellite(r, r.nextInt(3) == 0 ? EventParity.Motion.TLE : EventParity.Motion.KEPLER, null, job.start())).limit(1).toList();
        List<String> kinds = EventParity.common().stream().filter(k -> !k.equals("position angle") && !k.equals("later or earlier") && EventParity.allowed(s, k)).toList();
        List<Watch> watches = new ArrayList<>();
        do {
            Asked a = EventParity.asked(r, s, others, job.start(), job.end(), !only.isEmpty() ? only.get(r.nextInt(only.size())) : watches.isEmpty() ? kinds.get(i / 4 % kinds.size()) : kinds.get(r.nextInt(kinds.size())));
            // far away the Earth is seen at much longer intervals
            if (Math.abs(length) > 2e5) {
                double check = Math.abs(length) / (20 + r.nextInt(200));
                var x = a.world();
                a = new Asked(a.kind(), new EventParity.World(x.r(), x.satellite(), x.others(), x.companions(), x.from(), x.to(), new org.orekit.propagation.events.EventDetectionSettings(check, x.s().getThreshold(), 100),
                    Interval.constant(check)), null, a.response());
                a = new Asked(a.kind(), a.world(), EventParity.KINDS.get(a.kind()).apply(a.world()), a.response());
            }
            if (r.nextInt(4) > 0) a = aimed(a, somewhere(c, r.nextDouble()));
            if (a.response() == Response.CONTINUE || r.nextBoolean()) { watches.add(new Watch(a, null, null, 0, null)); continue; }
            Vector3D change = ManeuverParity.vector(r).scalarMultiply(Math.pow(10, 2 * r.nextDouble() - 1));
            double isp = 200 + 200 * r.nextDouble();
            AttitudeProvider override = r.nextBoolean() ? null : FreeManeuverParity.law(w, r, c.laws());
            Maneuver m = Maneuver.atEvents(watches.size(), change, isp, Law.of(override == null ? c.attitude() : override, c.laws().orekit()), Control3DVectorCostType.TWO_NORM);
            watches.add(new Watch(a, ManeuverParity.limited(change, 200), override, isp, override == null ? m.inOwnAttitude() : m));
        } while (r.nextInt(5) < 2);

        List<Maneuver> maneuvers = Stream.concat(c.maneuvers().stream().map(FreeManeuverParity.Both::rust), watches.stream().map(Watch::rust).filter(Objects::nonNull)).toList();
        Motion motion = t.motion().with(c.laws().rust(), maneuvers);
        List<Event> log = new ArrayList<>();
        boolean[] stopped = {false};
        SpacecraftState[] last = new SpacecraftState[1];
        List<AbsoluteDate> dates = FreeMotionParity.dates(r, job.start(), length, 2);
        List<String> about = watches.stream().map(x -> x.asked.kind() + " " + x.asked.response() + (x.change == null ? "" : " with impulse")).toList();
        var told = new FreeForceParity.Craft(t, c.laws(), c.attitude(), Stream.concat(c.kinds().stream(), about.stream()).toList(), c.maneuvers(), c.unturned());
        return FreeForceParity.follow(w, told, i, endless, () -> {
            try (Arena arena = Arena.ofConfined(); var models = EventParity.Models.of(w.ctx, arena, others)) {
                Scene scene = new Scene(w.ctx, EventParity.earth, w.planets).with(models.fleet()).with(Law.of(c.attitude(), c.laws().orekit()));
                Case done = FreeMotionParity.follow(t, p -> {
                    c.prepare(p);
                    for (int k = 0; k < watches.size(); k++) p.addEventDetector(watches.get(k).java(k, log, stopped));
                    p.getMultiplexer().add(x -> last[0] = x.getCurrentState());
                }, () -> wanted.known(() -> RustFreeMotion.propagateLimited(w.ctx, t.set(), motion, job, dates, scene, watches.stream().map(x -> x.asked.rust()).toList(), ZERO_LIMIT, wanted.mode(), wanted.codes())), () -> {
                    if (stopped[0]) log.add(new Event(0, log.getLast().detector(), last[0].getDate(), Change.STOPPED));
                    return flat(log, job.start());
                }, x -> flat(x.events(), job.start()), dates, wanted.mode(), wanted.names());
                synchronized (count) { count[0]++; count[1] += log.size(); if (stopped[0]) count[2]++; if (done.orekit().length == 1) count[3]++; }
                return done;
            }
        });
    }

    /** Only the motion of {@link FreeManeuverParity} with an attitude. */
    static FreeForceParity.Craft plain(World w, SplittableRandom r, int i) {
        Trip t = FreeManeuverParity.trip(w, r, i);
        var laws = FreeManeuverParity.laws(w, r, t);
        AttitudeProvider common = FreeManeuverParity.common(w, r, t, laws);
        return new FreeForceParity.Craft(new Trip(t.frame(), t.motion().with(laws.rust(), List.of()), t.others(), t.system(), t.set(), t.job()), laws, common, List.of(), List.of(), new AtomicBoolean());
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1600;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        if (args.length > 2) only = FreeForceParity.kinds(args[2], EventParity.common());
        RustErrors.withoutUtc = true;
        ForceParity.compare((ctx, planets, field, gravity) -> {
            try (World w = new World()) {
                AtomicInteger endless = new AtomicInteger();
                for (int place = 0; place < 4; place++) {
                    long[] count = new long[4];
                    int at = place;
                    List<Callable<Case>> cases = IntStream.range(0, n).filter(i -> i % 4 == at && (ForceParity.ONE < 0 || i == ForceParity.ONE)).mapToObj(i -> (Callable<Case>) () ->
                        one(w, Seeds.random(7_000_003L * i + 1_000_000_007L * series + 2), i, endless, count)).toList();
                    ThreeBodyParity.compare("events " + FreeManeuverParity.PLACES[place], FreeMotionParity.run(cases));
                    System.out.printf("     %,d propagations, %,d events, %,d stopped, %,d fail in Orekit%n", count[0], count[1], count[2], count[3]);
                }
                System.out.println(waiting + " searches reached the consecutive zero limit in Orekit");
                System.out.println(endless + " left out, whose impulses set each other off without end; " + w.straight + " satellites got a fixed attitude, since the one drawn has no value at the start; "
                    + w.unturned + " left out, where Orekit does not find the rate of an attitude (F75); " + w.slow + " left out, for which Orekit takes too many steps, since an engine is switched very often");
            }
            ForceParity.failures += BodyFramesParity.failures;
        });
    }
}
