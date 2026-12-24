package org.orekit.rust;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.atomic.*;
import java.util.stream.*;
import org.orekit.attitudes.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.maneuvers.Maneuver;
import org.orekit.rust.ForcePartialsParity.Names;
import org.orekit.rust.FreeForceParity.Craft;
import org.orekit.rust.FreeManeuverParity.World;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.drivers.ParameterDriver;

/**
 * Compares derivatives with manoeuvres, less common forces and detectors in a motion without a central body with Orekit, bit for bit: state transition matrices with
 * columns for parameters, and those with a column for the date of the start. The spacecraft are those of {@link FreeForceParity} and {@link FreeEventParity}.
 * Arguments: number of propagations, and a number for other random cases. With -Dcase=7 only that one.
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

    /** Whether all parameters of one name have one value: Orekit gives them one as soon as it is asked for matrices (F227). */
    static boolean fits(Craft c) {
        Names names = names(c);
        return c.trip().others().stream().allMatch(names::fits);
    }

    static Wanted draw(SplittableRandom r, Craft c) {
        if (r.nextInt(4) == 0) return new Wanted(Partials.EPOCH, List.of(), new int[0], new AtomicBoolean());
        Names names = names(c);
        List<String> chosen = names.choose(r, r.nextInt(7), c.trip().others());
        return new Wanted(Partials.PARAMETERS, chosen, chosen.stream().mapToInt(n -> names.ids.get(n).id()).toArray(), new AtomicBoolean());
    }

    /** What Rust refuses although Orekit has derivatives: see `Free::differentiable`. */
    static boolean unknown(Craft c, Partials mode) {
        boolean still = c.trip().frame().rust().axes() == Axes.ICRF, same = c.laws().rust().equals(c.trip().frame().rust());
        boolean ground = !same && (toGround(c.attitude()) || c.trip().others().stream().anyMatch(f -> f instanceof Maneuver m && toGround(m.getAttitudeOverride())));
        return ground || down(c, mode) || c.kinds().stream().anyMatch(k -> k.contains("ellipsoid") || !still && (k.startsWith("sunlight with a cone") || k.startsWith("sunlight with a cylinder")))
            || c.trip().others().stream().anyMatch(f -> f instanceof Maneuver m && !ForcePartialsParity.byDates(m));
    }

    /** Whether the rate of an attitude towards the point below is needed, which Orekit finds from five positions if the state has no acceleration. */
    static boolean down(Craft c, Partials mode) {
        return c.attitude() instanceof NadirPointing && (mode == Partials.EPOCH || c.kinds().stream().anyMatch(k -> k.startsWith("sunlight") || k.startsWith("ECOM2")));
    }

    static boolean toGround(Object law) { return law instanceof GroundPointing; }

    /** Leaves out what Rust refuses for a known reason. */
    static Case settle(Craft c, Wanted wanted, Case done, AtomicInteger left) {
        if (!wanted.refused.get() || done.orekit().length == 1 || !unknown(c, wanted.mode)) return new Case(done.about() + ", " + wanted.mode + " " + wanted.names, done.orekit(), done.rust());
        left.incrementAndGet();
        return new Case("unknown", new double[1], new double[1]);
    }

    static Case one(World w, SplittableRandom r, int i, AtomicInteger endless, AtomicInteger left) throws Exception {
        if (i / 4 % 4 == 3) {
            Craft[] craft = new Craft[1];
            Wanted[] wanted = new Wanted[1];
            Case done = FreeEventParity.one(w, r, i, endless, new long[4], c -> { craft[0] = c; return wanted[0] = draw(r, c); });
            return settle(craft[0], wanted[0], done, left);
        }
        boolean alone = i / 4 % 4 == 2;
        Craft c;
        do c = FreeForceParity.craft(w, r, i / 16 * 4 + i % 4, alone); while (!fits(c));
        Craft one = c;
        Wanted wanted = draw(r, c);
        var job = c.trip().job();
        List<AbsoluteDate> dates = FreeMotionParity.dates(r, job.start(), job.end().durationFrom(job.start()), 4);
        Case done = FreeForceParity.follow(w, c, i, endless, () -> FreeMotionParity.follow(one.trip(), one::prepare,
            () -> wanted.known(() -> RustFreeMotion.propagate(w.ctx, one.trip().set(), one.trip().motion(), job, dates, wanted.mode, wanted.codes)), () -> new double[0], x -> new double[0], dates, wanted.mode, wanted.names));
        return settle(c, wanted, done, left);
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1600;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        ForceParity.compare((ctx, planets, field, gravity) -> {
            try (World w = new World()) {
                AtomicInteger endless = new AtomicInteger();
                for (int place = 0; place < 4; place++) {
                    AtomicInteger left = new AtomicInteger();
                    int at = place;
                    List<Callable<Case>> cases = IntStream.range(0, n).filter(i -> i % 4 == at && (ForceParity.ONE < 0 || i == ForceParity.ONE)).mapToObj(i -> (Callable<Case>) () ->
                        one(w, new SplittableRandom(7_000_003L * i + 1_000_000_007L * series + 3), i, endless, left)).toList();
                    ThreeBodyParity.compare("derivatives " + FreeManeuverParity.PLACES[place], FreeMotionParity.run(cases));
                    System.out.println("     " + left + " left out, whose derivatives the port refuses");
                }
                System.out.println(endless + " left out, whose impulses set each other off without end; " + w.straight + " satellites got a fixed attitude, since the one drawn has no value at the start; "
                    + w.unturned + " left out, where Orekit does not find the rate of an attitude (F75); " + w.slow + " left out, for which Orekit takes too many steps, since an engine is switched very often");
            }
            ForceParity.failures += BodyFramesParity.failures;
        });
    }
}
