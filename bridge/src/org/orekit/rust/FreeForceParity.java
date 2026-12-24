package org.orekit.rust;

import org.hipparchus.geometry.euclidean.threed.Vector3D;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.atomic.*;
import java.util.stream.*;
import org.orekit.attitudes.AttitudeProvider;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.DragForce;
import org.orekit.forces.maneuvers.Maneuver;
import org.orekit.forces.maneuvers.trigger.IntervalEventTrigger;
import org.orekit.forces.radiation.SolarRadiationPressure;
import org.orekit.orbits.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.StopOnEvent;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.FreeMotionParity.Trip;
import org.orekit.rust.FreeManeuverParity.World;
import org.orekit.rust.LocalFramesParity.Pair;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustForces.*;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares the less common forces, among them engines with any trigger and varying thrust, in a motion without a central body with Orekit, bit for bit: the forces of {@link ForceParity}
 * at the places of {@link FreeManeuverParity}. Those that act near the Earth only are compared in GCRF.
 * Arguments: number of propagations, and a number for other random cases, and only these kinds of forces, separated by commas
 * and with hyphens for spaces. With -Dcase=7 only that one.
 */
public final class FreeForceParity {
    /** Those that Orekit computes in any frame. */
    static final List<String> ANYWHERE = ForceParity.KINDS.stream().filter(k -> k.startsWith("sunlight") || k.startsWith("empirical") || k.startsWith("engine")).toList();

    /** The kinds of forces to look at, or none for all. */
    static List<String> only = List.of();

    /** A spacecraft with its attitude, forces and manoeuvres. */
    record Craft(Trip trip, Pair laws, AttitudeProvider attitude, List<String> kinds, List<FreeManeuverParity.Both> maneuvers, AtomicBoolean unturned) {
        void prepare(NumericalPropagator p) {
            p.setAttitudeProvider(FreeManeuverParity.watched(attitude, unturned));
            for (var m : maneuvers) if (m.impulse() != null) p.addEventDetector(m.impulse());
        }
    }

    /** The orbit that forces and detectors are drawn for: that of the spacecraft if it is near the Earth. */
    static CartesianOrbit around(SplittableRandom r, Trip t) {
        return t.frame().rust().equals(FreeMotionParity.GCRF) && !t.others().isEmpty() ? new CartesianOrbit(t.job().pv(), ForceParity.GCRF, t.job().start(), Constants.EIGEN5C_EARTH_MU)
            : PropagationParity.orbit(r, t.job().start(), Constants.EIGEN5C_EARTH_MU);
    }

    /** An engine that burns above the XY plane of the frame of the motion. */
    static ForceParity.Both onNode(SplittableRandom r, Trip t) {
        double threshold = Math.pow(10, -8 + 6 * r.nextDouble());
        var detector = new NodeDetector(new EventDetectionSettings(300, threshold, 100), new StopOnEvent(), t.frame().orekit());
        var push = ForceParity.thrust(r);
        return new ForceParity.Both("from node to node", Force.engine(Trigger.during(new Detector(Measure.node(RustEvents.Frame.OWN), 300, threshold, 100)), push.rust(), null),
            new Maneuver(null, new IntervalEventTrigger<>(detector), push.java()));
    }

    /** When a step goes through a body only at one of the points that the integrator looks at for values inside the step, as a part of the step. */
    private static final double WITHIN = 7.0 / 9;

    /** Sunlight with a sphere around the Moon, into which the satellite dips there for a moment, too short for all other points of the step. */
    static ForceParity.Both dip(SplittableRandom r, Trip t) {
        PVCoordinates pv = t.job().pv();
        double seconds = 0.04, closest = pv.shiftedBy(WITHIN * t.job().end().durationFrom(t.job().start())).getPosition().getNorm();
        double size = closest + Math.pow(seconds * pv.getVelocity().getNorm(), 2) / (2 * closest);
        var craft = ForceParity.craft(r);
        var java = new SolarRadiationPressure(149597870000.0, 4.56e-6, CelestialBodyFactory.getSun(), ForceParity.earth, craft.java());
        java.addOccultingBody(CelestialBodyFactory.getMoon(), size);
        return new ForceParity.Both("dipping into a body", Force.light(ForceParity.REFERENCE,
            Shadow.limbs(List.of(Hiding.earth(ForceParity.RADIUS, ForceParity.FLATTENING), Hiding.sphere(RustEphemeris.Body.MOON, size))), Search.LIMBS, craft.rust()), java);
    }

    /** @param alone whether nothing else acts for a short time, which shows every bit of the force */
    static Craft craft(World w, SplittableRandom r, int i, boolean alone) { return craft(w, r, i, alone, FreeManeuverParity.trip(w, r, i)); }

    static Craft craft(World w, SplittableRandom r, int i, boolean alone, Trip t) {
        boolean earth = t.frame().rust().equals(FreeMotionParity.GCRF) && i % 4 == 0;
        List<String> possible = !only.isEmpty() ? only : earth ? ForceParity.KINDS : ANYWHERE;
        String first = possible.get(i / 4 % possible.size());
        var given = t.job();
        // a start exactly on a node that switches an engine, which looks at the motion a moment later then; Orekit never ends if the motion stays in the plane (NEW-1)
        boolean node = first.equals("engine by events") && r.nextInt(3) == 0 && given.pv().getVelocity().getZ() != 0;
        var j = !node ? given : new RustPropagation.Job(given.start(),
            new PVCoordinates(new Vector3D(given.pv().getPosition().getX(), given.pv().getPosition().getY(), 0), given.pv().getVelocity()), given.mass(), given.tolerances(), given.end(), given.area(), given.reflection(), given.dragArea(), given.dragCoefficient());
        List<ForceModel> others = new ArrayList<>(t.others());
        // the space weather of these forces would be that of the usual drag as well
        others.removeIf(f -> f instanceof DragForce);
        if (alone) others.clear();
        boolean turns = t.frame().rust().axes() == Axes.FIXED;
        List<Pull> pulls = !alone ? t.motion().pulls() : turns ? List.of(Pull.inertial(new BodyFrame(t.frame().rust().center(), Axes.ICRF))) : List.of();
        // Orekit looks for borders of shadows in short intervals, which takes minutes for longer motions
        double length = alone ? r.nextBoolean() ? 1 : -1 : Math.clamp(j.end().durationFrom(j.start()), -2e5, 2e5);
        boolean dips = alone && !turns && i % 4 == 1 && first.equals("sunlight with other bodies") && r.nextInt(3) == 0;
        PVCoordinates begin = dips ? new PVCoordinates(j.pv().getPosition().subtract(j.pv().getVelocity().scalarMultiply(WITHIN * length)), j.pv().getVelocity()) : j.pv();
        var s = t.set();
        var set = new RustPropagation.Settings(alone ? null : s.gravity(), s.ephemeris(), alone ? Set.of() : s.bodies(), false, ForceParity.rustWeather, 4, s.mu(), s.radius(), s.flattening(), s.minStep(), s.maxStep(), false, 1);
        t = new Trip(t.frame(), new Motion(t.motion().frame(), alone ? Double.NaN : t.motion().central(), alone ? null : t.motion().stop(), pulls), others, t.system(), set,
            new RustPropagation.Job(j.start(), begin, j.mass(), j.tolerances(), j.start().shiftedBy(length), alone ? 0 : j.area(), j.reflection(), 0, 0));
        Pair laws = FreeManeuverParity.laws(w, r, t);
        AttitudeProvider common = FreeManeuverParity.common(w, r, t, laws);

        var place = new ForceParity.Around(around(r, t), j.start(), length, t.frame(), laws.orekit(), q -> FreeManeuverParity.law(w, q, laws));
        List<String> kinds = new ArrayList<>(List.of(first));
        if (!alone) for (int n = r.nextInt(3); n > 0; n--) kinds.add(r.nextInt(kinds.size() + 1), possible.get(r.nextInt(possible.size())));
        Trip moved = t;
        List<ForceParity.Both> forces = IntStream.range(0, kinds.size()).mapToObj(k -> dips ? dip(r, moved) : node && kinds.get(k).equals(first) ? onNode(r, moved) : ForceParity.draw(kinds.get(k), r, place)).toList();
        for (var f : forces) others.add(f.java());
        List<FreeManeuverParity.Both> maneuvers = alone || r.nextInt(3) > 0 ? List.of() : FreeManeuverParity.draw(w, r, i, t, laws, common, 500);
        for (var m : maneuvers) if (m.burn() != null) others.add(m.burn());
        t = new Trip(t.frame(), t.motion().with(laws.rust(), maneuvers.stream().map(FreeManeuverParity.Both::rust).toList()), others, t.system(),
            set.with(List.of(More.of(Law.of(common, laws.orekit()), forces.stream().map(ForceParity.Both::rust).toList()))), t.job());
        List<String> names = IntStream.range(0, kinds.size()).mapToObj(k -> kinds.get(k) + " " + forces.get(k).name()).toList();
        return new Craft(t, laws, common, names, maneuvers, new AtomicBoolean());
    }

    /** What to do with a case that both sides cannot be asked about, or that only one refuses for a known reason. */
    static Case follow(World w, Craft c, int i, AtomicInteger endless, Callable<Case> run) throws Exception {
        try {
            Case done = run.call();
            if (c.unturned.get() && done.orekit().length == 1) { w.unturned.incrementAndGet(); return new Case("no rate", new double[1], new double[1]); }
            return new Case("case " + i + ": " + done.about() + ", " + c.attitude.getClass().getSimpleName() + " in " + c.laws.rust() + ", " + c.kinds + ", " + c.maneuvers.stream().map(FreeManeuverParity.Both::rust).toList(),
                done.orekit(), done.rust());
        } catch (IllegalStateException e) {
            if (e.getCause() instanceof FreeMotionParity.Slow) { w.slow.incrementAndGet(); return new Case("slow", new double[1], new double[1]); }
            if (!(e.getCause() instanceof ManeuverParity.Endless)) throw new IllegalStateException("case " + i + " " + c.kinds, e);
            endless.incrementAndGet();
            return new Case("endless", new double[1], new double[1]);
        }
    }

    static List<String> kinds(String asked, Collection<String> all) {
        List<String> kinds = List.of(asked.replace('-', ' ').split(","));
        if (!all.containsAll(kinds)) throw new IllegalArgumentException(asked);
        return kinds;
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        if (args.length > 2) only = kinds(args[2], ANYWHERE);
        ForceParity.compare((ctx, planets, field, gravity) -> {
            try (World w = new World()) {
                Map<String, List<Callable<Case>>> cases = new LinkedHashMap<>();
                AtomicInteger endless = new AtomicInteger();
                for (int k = 0; k < 4 * n; k++) {
                    int i = k;
                    boolean alone = k >= n;
                    if (ForceParity.ONE >= 0 && i != ForceParity.ONE) continue;
                    cases.computeIfAbsent(alone ? "one force alone" : "forces " + FreeManeuverParity.PLACES[i % 4], x -> new ArrayList<>()).add(() -> {
                        SplittableRandom r = new SplittableRandom(7_000_003L * i + 1_000_000_007L * series + 1);
                        Craft c = craft(w, r, i, alone);
                        var job = c.trip.job();
                        List<AbsoluteDate> dates = FreeMotionParity.dates(r, job.start(), job.end().durationFrom(job.start()), 4);
                        return follow(w, c, i, endless, () -> FreeMotionParity.follow(w.ctx, c.trip, c::prepare, dates, Partials.NONE));
                    });
                }
                for (var e : cases.entrySet()) ThreeBodyParity.compare(e.getKey(), FreeMotionParity.run(e.getValue()));
                System.out.println(endless + " left out, whose impulses set each other off without end; " + w.straight + " satellites got a fixed attitude, since the one drawn has no value at the start; "
                    + w.unturned + " left out, where Orekit does not find the rate of an attitude (F75); " + w.slow + " left out, for which Orekit takes too many steps, since an engine is switched very often");
            }
            ForceParity.failures += BodyFramesParity.failures;
        });
    }
}
