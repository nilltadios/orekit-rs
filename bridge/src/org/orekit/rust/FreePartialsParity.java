package org.orekit.rust;

import org.hipparchus.geometry.euclidean.threed.Vector3D;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.atomic.*;
import java.util.stream.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.maneuvers.Maneuver;
import org.orekit.propagation.SpacecraftState;
import org.orekit.rust.ForcePartialsParity.Names;
import org.orekit.rust.FreeForceParity.Craft;
import org.orekit.rust.FreeManeuverParity.World;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.utils.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.drivers.ParameterDriver;
import org.orekit.rust.FreeMotionParity.Trip;

/**
 * Compares derivatives with manoeuvres, less common forces and detectors in a motion without a central body with Orekit, bit for bit: state transition matrices with
 * columns for parameters, and those with a column for the date of the start. The spacecraft are those of {@link FreeForceParity} and {@link FreeEventParity}.
 * Arguments: number of propagations, and a number for other random cases, and what alone to compare: shooting, earth-shooting, engines-in-the-attitude-of-the-satellite, behind-the-Moon, above-a-pole,
 * or kinds of forces as for {@link FreeForceParity}, which leaves out shooting. With -Dcase=7 only that one.
 */
public final class FreePartialsParity {
    /** Which derivatives to ask for: parameters by their names in Orekit and by their numbers in Rust. */
    record Wanted(Partials mode, List<String> names, int[] codes, AtomicBoolean refused) {
        static final Wanted NOTHING = new Wanted(Partials.NONE, List.of(), new int[0], new AtomicBoolean());

        /** Notes if Rust says that it does not know these derivatives. */
        Result known(Callable<Result> run) throws Exception {
            try { return run.call(); } catch (IllegalArgumentException e) {
                if (!RustPropagation.NO_DERIVATIVES.equals(e.getMessage())) throw e;
                refused.set(true);
                throw new Lost(e.getMessage());
            }
        }
    }

    static final String ONLY_SHOOTING = "shooting", ONLY_EARTH = "earth-shooting", ONLY_ENGINES = "engines-in-the-attitude-of-the-satellite", ONLY_BEHIND = "behind-the-Moon", ONLY_POLES = "above-a-pole";

    /** All that is compared, if not empty. */
    static String only = "";

    /** With an engine in the attitude of the satellite, which changes with its state or comes from another frame, and derivatives by the epoch that Rust knows. */
    static boolean turned(Craft c) {
        return !unknown(c, Partials.EPOCH) && (!(c.attitude() instanceof org.orekit.attitudes.FrameAlignedProvider) || !c.laws().rust().equals(c.trip().frame().rust()))
            && c.maneuvers().stream().anyMatch(m -> m.burn() != null && m.rust().own() && m.rust().duration() > 1);
    }

    /** With such an engine that is strong and burns for long, since only the last digits of its thrust can differ, also where shadows of any form end, at which matrices need the acceleration on both sides. */
    static boolean lit(Craft c) {
        return !unknown(c, Partials.PARAMETERS) && (c.attitude() instanceof BodyCenterPointing || !c.laws().rust().equals(c.trip().frame().rust())) && c.kinds().stream().anyMatch(k -> k.startsWith("sunlight"))
            && c.maneuvers().stream().anyMatch(m -> m.burn() != null && m.rust().own() && m.rust().duration() > 2000 && m.rust().thrust() > 30);
    }

    static int thrust(int burn) { return -1000 - burn; }

    /** The parameters of all forces. A name that stands for different things is left out, since Orekit has one column for it. */
    static Names names(Craft c) {
        Names names = new Names();
        var motion = c.trip().motion();
        for (int k = 0; k < motion.pulls().size(); k++) {
            Pull pull = motion.pulls().get(k);
            for (ParameterDriver d : FreeMotionParity.model(c.trip(), pull).getParametersDrivers()) {
                names.add(d, new Parameter(3 + k));
                if (pull.kind() != Kind.ABSOLUTE && pull.kind() != Kind.RELATIVE) names.unlike.add(d.getName());
            }
        }
        List<ForceModel> others = c.trip().others();
        int burns = (int) c.maneuvers().stream().filter(m -> m.burn() != null).count(), usual = others.size() - burns - c.kinds().size();
        for (int k = 0; k < others.size(); k++) {
            if (k < usual + c.kinds().size()) { names.add(k - usual, others.get(k)); continue; }
            for (ParameterDriver d : ((Maneuver) others.get(k)).getPropulsionModel().getParametersDrivers()) {
                names.add(d, new Parameter(thrust(k - usual - c.kinds().size())));
                if (!d.getName().endsWith("thrust")) names.unlike.add(d.getName());
            }
        }
        if (!Double.isNaN(motion.central())) for (ParameterDriver d : new org.orekit.forces.gravity.NewtonianAttraction(motion.central()).getParametersDrivers()) names.add(d, Parameter.CENTRAL_ATTRACTION);
        return names;
    }

    /** Whether all parameters of one name have one value: Orekit gives them one as soon as it is asked for matrices (F73). */
    static boolean fits(Craft c) {
        Names names = names(c);
        return c.trip().others().stream().allMatch(names::fits);
    }

    static Wanted draw(SplittableRandom r, Craft c) {
        return r.nextInt(4) == 0 ? new Wanted(Partials.EPOCH, List.of(), new int[0], new AtomicBoolean()) : columns(r, c);
    }

    static Wanted columns(SplittableRandom r, Craft c) {
        Names names = names(c);
        List<String> chosen = names.choose(r, r.nextInt(7));
        return new Wanted(Partials.PARAMETERS, chosen, chosen.stream().mapToInt(n -> names.ids.get(n).id()).toArray(), new AtomicBoolean());
    }

    /** What Rust refuses although Orekit has derivatives: see `Free::differentiable`. */
    static boolean unknown(Craft c, Partials mode) {
        boolean same = c.laws().rust().equals(c.trip().frame().rust());
        boolean ground = !same && (toGround(c.attitude()) || c.trip().others().stream().anyMatch(f -> f instanceof Maneuver m && toGround(m.getAttitudeOverride())));
        return ground || down(c, mode);
    }

    /** Whether Orekit lost the derivatives where an engine started or stopped, and went on without. The numbers of the end come first, from the time and the acceleration on. */
    static boolean lost(double[] orekit) { return orekit.length > 11 && !Double.isNaN(orekit[4]) && Double.isNaN(orekit[11]); }

    /** Whether the rate of an attitude towards the point below is needed, which Orekit finds from five positions if the state has no acceleration. */
    static boolean down(Craft c, Partials mode) {
        return c.attitude() instanceof NadirPointing && (mode == Partials.EPOCH || c.kinds().stream().anyMatch(k -> k.startsWith("sunlight") || k.startsWith("ECOM2"))
            || c.trip().others().stream().anyMatch(f -> f instanceof Maneuver m && !ForcePartialsParity.byDates(m)));
    }

    static boolean toGround(Object law) { return law instanceof GroundPointing; }

    /** Leaves out what Rust refuses for a known reason, or since Orekit loses the derivatives. */
    static Case settle(Craft c, Wanted wanted, Case done, AtomicInteger left) {
        if (!wanted.refused.get() || done.orekit().length == 1 || !unknown(c, wanted.mode) && !lost(done.orekit())) return new Case(done.about() + ", " + wanted.mode + " " + wanted.names, done.orekit(), done.rust());
        left.incrementAndGet();
        return new Case("unknown", new double[1], new double[1]);
    }

    /** Around the Moon in a plane with the Sun, so that every revolution leads through the shadow of the Moon; mostly along the axes of ICRF.
     * Mostly farther away than the radius of the Earth: at the edge of a shadow Orekit takes the position from the Moon for one from the Earth (F233), and refuses one inside it. */
    static Trip behindMoon(World w, SplittableRandom r, int i) {
        Trip t = FreeManeuverParity.trip(w, r, 12 * i + (i % 4 == 3 ? 1 : 9));
        var j = t.job();
        double scale = r.nextInt(8) == 0 ? 1 : (7.5e6 + 1e7 * r.nextDouble()) / j.pv().getPosition().getNorm();
        Vector3D p = j.pv().getPosition().scalarMultiply(scale), sun = CelestialBodyFactory.getSun().getPosition(j.start(), t.frame().orekit());
        Vector3D along = sun.subtract(p.scalarMultiply(sun.dotProduct(p) / p.getNorm2Sq())).normalize();
        double speed = j.pv().getVelocity().getNorm() / Math.sqrt(scale), period = 2 * Math.PI * p.getNorm() / speed;
        return new Trip(t.frame(), t.motion(), t.others(), t.system(), t.set(), new RustPropagation.Job(j.start(), new PVCoordinates(p, along.scalarMultiply(speed)), j.mass(), j.tolerances(),
            j.start().shiftedBy((r.nextInt(3) == 0 ? -1 : 1) * period * (0.5 + r.nextDouble()))));
    }

    /** From a start exactly on the third axis of the frame, where axes towards the east have a direction but no derivatives. */
    static Trip abovePole(World w, SplittableRandom r, int i) {
        Trip t = FreeManeuverParity.trip(w, r, i);
        var j = t.job();
        var pv = new PVCoordinates(new Vector3D(0, 0, (r.nextBoolean() ? 1 : -1) * j.pv().getPosition().getNorm()), j.pv().getVelocity());
        return new Trip(t.frame(), t.motion(), t.others(), t.system(), t.set(), new RustPropagation.Job(j.start(), pv, j.mass(), j.tolerances(), j.end(), j.area(), j.reflection(), j.dragArea(), j.dragCoefficient()));
    }

    static Case one(World w, SplittableRandom r, int i, AtomicInteger endless, AtomicInteger left) throws Exception {
        if (i / 4 % 4 == 3 && only.isEmpty()) {
            Craft[] craft = new Craft[1];
            Wanted[] wanted = new Wanted[1];
            Case done = FreeEventParity.one(w, r, i, endless, new long[4], c -> { craft[0] = c; return wanted[0] = draw(r, c); });
            return settle(craft[0], wanted[0], done, left);
        }
        boolean alone = i / 4 % 4 == 2;
        Craft c;
        boolean engines = ONLY_ENGINES.equals(only), behind = ONLY_BEHIND.equals(only), poles = ONLY_POLES.equals(only), edges = behind || engines && i / 4 % 2 == 1;
        int k = i / 16 * 4 + i % 4;
        do {
            c = behind ? FreeForceParity.craft(w, r, 12 * (i / 4) + 9, false, behindMoon(w, r, i / 4)) : poles ? FreeForceParity.craft(w, r, k, false, abovePole(w, r, k)) : FreeForceParity.craft(w, r, k, alone && !engines);
            // another kind of force at the same place
            if (engines || poles) k += 4;
        } while (!fits(c) || poles && !(c.attitude() instanceof LofOffset && c.laws().rust().equals(c.trip().frame().rust())) || behind && unknown(c, Partials.PARAMETERS) || engines && !(edges ? lit(c) : turned(c)));
        Craft one = c;
        Wanted wanted = edges ? columns(r, c) : engines ? new Wanted(Partials.EPOCH, List.of(), new int[0], new AtomicBoolean()) : draw(r, c);
        var job = c.trip().job();
        List<AbsoluteDate> dates = FreeMotionParity.dates(r, job.start(), job.end().durationFrom(job.start()), 4);
        Case done = FreeForceParity.follow(w, c, i, endless, () -> FreeMotionParity.follow(one.trip(), one::prepare,
            () -> wanted.known(() -> RustFreeMotion.propagate(w.ctx, one.trip().set(), one.trip().motion(), job, dates, wanted.mode, wanted.codes)), () -> new double[0], x -> new double[0], dates, wanted.mode, wanted.names));
        return settle(c, wanted, done, left);
    }

    /** A correction can make an arc of days last for years, in which Orekit looks for shadows every few minutes. */
    static final class Limit implements org.orekit.propagation.sampling.OrekitStepHandler {
        private final int most;
        private int steps;
        int starts;

        Limit(int most) { this.most = most; }

        @Override public void init(org.orekit.propagation.SpacecraftState start, AbsoluteDate end) { starts++; if (Math.abs(end.durationFrom(start.getDate())) > 3e6) throw new FreeMotionParity.Slow(); }

        @Override public void handleStep(org.orekit.propagation.sampling.OrekitStepInterpolator x) { if (++steps > most) throw new FreeMotionParity.Slow(); }
    }

    /** Follows a spacecraft with Orekit, which ends if that takes too long. The port would go on for ever where impulses set each other off without end. */
    static void first(Craft c) {
        var job = c.trip().job();
        var p = FreeMotionParity.propagator(c.trip(), c::prepare);
        p.getMultiplexer().add(new Limit(20000));
        p.setInitialState(new SpacecraftState(new AbsolutePVCoordinates(c.trip().frame().orekit(), job.start(), job.pv())).withMass(job.mass()));
        try { p.propagate(job.end()); } catch (FreeMotionParity.Slow | ManeuverParity.Endless e) { throw new IllegalStateException(e); } catch (RuntimeException e) { /* the comparison shows whether the port refuses this as well */ }
        c.unturned().set(false);
    }

    /** The less common forces use space weather. Give the usual drag the same weather, in its place before those forces. */
    static Craft withDrag(World w, Craft c, RustPropagation.Job original) {
        if (original.dragArea() == 0) return c;
        Trip t = c.trip();
        var j = t.job();
        var job = new RustPropagation.Job(j.start(), j.pv(), j.mass(), j.tolerances(), j.end(), j.area(), j.reflection(), original.dragArea(), original.dragCoefficient());
        List<ForceModel> forces = new ArrayList<>(t.others());
        int burns = (int) c.maneuvers().stream().filter(m -> m.burn() != null).count();
        forces.add(forces.size() - burns - c.kinds().size(), new DragForce(w.near.msis, new IsotropicDragBuilder(job.dragArea()).addDragCoeff(job.dragCoefficient()).build()));
        return new Craft(new Trip(t.frame(), t.motion(), forces, t.system(), t.set(), job), c.laws(), c.attitude(), c.kinds(), c.maneuvers(), c.unturned());
    }

    /** Points on a trajectory with manoeuvres and forces, which are the same on each arc between them. */
    static Case shooting(World w, SplittableRandom r, int i, AtomicInteger endless, boolean earth) throws Exception {
        Craft c;
        int k = earth ? 4 * i : i;
        do {
            Trip t = FreeManeuverParity.trip(w, r, k);
            // Keep the original draws without the usual forces as a separate comparison.
            var motion = new Motion(t.motion().frame(), t.motion().central(), null, t.motion().pulls());
            t = new Trip(t.frame(), motion, earth ? t.others() : List.of(), t.system(), earth ? t.set() : FreeMotionParity.settings(w.planets, t.set().minStep(), t.set().maxStep()), t.job());
            c = FreeForceParity.craft(w, r, k, false, t);
            if (earth) c = withDrag(w, c, t.job());
            // another kind of force at the same place
            k += 4;
            // local axes where the last point is in the centre
        } while (!fits(c) || unknown(c, Partials.EPOCH) || r.nextInt(4) > 0 && c.maneuvers().isEmpty() || i % 16 == 1 && (c.maneuvers().isEmpty() || !(c.attitude() instanceof LofOffset)));
        Craft one = c;
        return FreeForceParity.follow(w, c, i, endless, () -> {
            first(one);
            return FreeMotionParity.shooting(w.ctx, r, one.trip(), p -> {
                one.prepare(p);
                // For these arcs the port computes the rate too. Compare F75 as a refusal on both sides.
                if (earth) p.setAttitudeProvider(one.attitude());
                else p.getMultiplexer().add(new Limit(5000));
            }, i % 16 == 7 ? 9 : 1 + r.nextInt(4), i, earth);
        });
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1600;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        if (args.length > 2) only = args[2];
        // or the kinds of forces to look at
        ForceParity.smallMoon = ONLY_BEHIND.equals(only);
        if (ForceParity.smallMoon) FreeForceParity.only = List.of("sunlight with other bodies", "sunlight with the Moon's ellipsoid");
        else if (!List.of("", ONLY_SHOOTING, ONLY_EARTH, ONLY_ENGINES, ONLY_POLES).contains(only)) FreeForceParity.only = FreeForceParity.kinds(only, ForceParity.KINDS);
        ForceParity.compare((ctx, planets, field, gravity) -> {
            try (World w = new World()) {
                AtomicInteger endless = new AtomicInteger();
                for (int place = List.of(ONLY_SHOOTING, ONLY_EARTH).contains(only) ? 4 : 0; place < 4; place++) {
                    if (ONLY_BEHIND.equals(only) && place != 1) continue;
                    AtomicInteger left = new AtomicInteger();
                    int at = place;
                    List<Callable<Case>> cases = IntStream.range(0, n).filter(i -> i % 4 == at && (ForceParity.ONE < 0 || i == ForceParity.ONE)).mapToObj(i -> (Callable<Case>) () ->
                        one(w, Seeds.random(7_000_003L * i + 1_000_000_007L * series + 3), i, endless, left)).toList();
                    ThreeBodyParity.compare("derivatives " + FreeManeuverParity.PLACES[place], FreeMotionParity.run(cases));
                    System.out.println("     " + left + " left out, whose derivatives the port refuses or Orekit loses");
                }
                // for some kinds of forces no arc could be drawn whose derivatives the port knows
                if (List.of("", ONLY_SHOOTING).contains(only)) ThreeBodyParity.compare("multiple shooting with manoeuvres", FreeMotionParity.run(IntStream.range(0, n / 2).filter(i -> ForceParity.ONE < 0 || i == ForceParity.ONE).mapToObj(i -> (Callable<Case>) () ->
                    shooting(w, Seeds.random(7_000_003L * i + 1_000_000_007L * series + 4), i, endless, false)).toList()));
                if (List.of("", ONLY_SHOOTING, ONLY_EARTH).contains(only)) ThreeBodyParity.compare("multiple shooting with manoeuvres and Earth forces", FreeMotionParity.run(IntStream.range(0, n / 8).filter(i -> ForceParity.ONE < 0 || i == ForceParity.ONE).mapToObj(i -> (Callable<Case>) () ->
                    shooting(w, Seeds.random(7_000_003L * i + 1_000_000_007L * series + 5), i, endless, true)).toList()));
                if (List.of("", ONLY_SHOOTING, ONLY_EARTH).contains(only)) EarthShooting.report();
                System.out.println(endless + " left out, whose impulses set each other off without end; " + w.straight + " satellites got a fixed attitude, since the one drawn has no value at the start; "
                    + w.unturned + " left out, where Orekit does not find the rate of an attitude (F75); " + w.slow + " left out, for which Orekit takes too many steps, since an engine is switched very often or a correction makes an arc very long");
            }
            ForceParity.failures += BodyFramesParity.failures;
        });
    }
}
