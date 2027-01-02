package org.orekit.rust;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.atomic.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.FreeMotionParity.Trip;
import org.orekit.rust.LocalFramesParity.Pair;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.RustManeuvers.*;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares impulses and engines in a motion without a central body with Orekit, bit for bit: near the Earth and the Moon, around Lagrange points and anywhere in the solar system.
 * Arguments: number of propagations, and a number for other random cases. -Dcase=242 runs only that case.
 */
public final class FreeManeuverParity {
    /** What random cases are made of. */
    static final class World implements AutoCloseable {
        final PartialsParity.World near = new PartialsParity.World();
        final RustContext ctx = near.ctx;
        final List<Pair> frames = FreeMotionParity.frames();
        final AbsoluteDate from = new AbsoluteDate(1995, 1, 1, TimeScalesFactory.getTDB());
        /** Most of what Orekit has, since corrections of multiple shooting move dates by years. */
        final RustEphemeris planets = new RustEphemeris(Setup.ephemeris(near.data), EnumSet.allOf(RustEphemeris.Body.class), new AbsoluteDate(1990, 1, 1, TimeScalesFactory.getTDB()), new AbsoluteDate(2149, 1, 1, TimeScalesFactory.getTDB()));
        final NormalizedSphericalHarmonicsProvider field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, near.date);
        final RustGravity gravity = new RustGravity(field, near.date);

        /** For attitudes, whose rotation Orekit computes together with its rate through the frames between. */
        final OneAxisEllipsoid turning = new OneAxisEllipsoid(PartialsParity.RADIUS, PartialsParity.FLATTENING, new Frame(FramesFactory.getGCRF(), new ExactEarth(false, true), "exact ITRF"));

        /** How often the attitude of the satellite had no value at the start. */
        final AtomicInteger straight = new AtomicInteger();
        /** How often Orekit ends because it cannot find the rate of that attitude. */
        final AtomicInteger unturned = new AtomicInteger();
        /** How many propagations take Orekit too many steps. */
        final AtomicInteger slow = new AtomicInteger();

        World() throws Exception { }

        /** One of the frames for all bodies. */
        Pair frame(Center center, Axes axes, Center other) {
            return frames.stream().filter(p -> p.rust().center() == center && p.rust().axes() == axes && (other == null || p.rust().other() == other)).findFirst().orElseThrow();
        }

        @Override public void close() { gravity.close(); planets.close(); near.close(); }
    }

    /** A spacecraft with its attitude, whose law is given in another frame, and its manoeuvres. */
    record Craft(Trip trip, Pair laws, AttitudeProvider attitude, List<Both> maneuvers, AtomicBoolean unturned) {
        void prepare(NumericalPropagator p) {
            p.setAttitudeProvider(watched(attitude, unturned));
            for (Both m : maneuvers) if (m.impulse != null) p.addEventDetector(m.impulse);
        }
    }

    /**
     * The same attitude, which notes that Orekit fails to find its rate (F75). A propagation computes that for every state that it hands out, but the port only for impulses
     * in the attitude of the satellite itself, so that it goes on where Orekit ends.
     */
    static AttitudeProvider watched(AttitudeProvider law, AtomicBoolean unturned) {
        return new AttitudeProvider() {
            @Override public Attitude getAttitude(PVCoordinatesProvider p, AbsoluteDate date, Frame frame) {
                try { return law.getAttitude(p, date, frame); } catch (OrekitException | MathIllegalArgumentException e) {
                    if (e.getMessage().contains("is larger than the maximum (0)")) unturned.set(true);
                    throw e;
                }
            }
            @Override public Rotation getAttitudeRotation(PVCoordinatesProvider p, AbsoluteDate date, Frame frame) { return law.getAttitudeRotation(p, date, frame); }
            @Override public <T extends CalculusFieldElement<T>> FieldAttitude<T> getAttitude(FieldPVCoordinatesProvider<T> p, FieldAbsoluteDate<T> date, Frame frame) { return law.getAttitude(p, date, frame); }
            @Override public <T extends CalculusFieldElement<T>> FieldRotation<T> getAttitudeRotation(FieldPVCoordinatesProvider<T> p, FieldAbsoluteDate<T> date, Frame frame) {
                return law.getAttitudeRotation(p, date, frame);
            }
        };
    }

    /** One manoeuvre for both sides. */
    record Both(Maneuver rust, ForceModel burn, EventDetector impulse) { }

    static Pull pull(Kind kind, Center c) { return Pull.of(kind, c, BodyFramesParity.body(c).getGM()); }

    /** A place where such motions are used. */
    static Trip trip(World w, SplittableRandom r, int i) {
        return switch (i % 4) {
            case 0 -> nearEarth(w, r, i / 4);
            case 1 -> nearMoon(w, r, i / 4);
            case 2 -> nearLagrange(w, r, i / 4);
            default -> FreeMotionParity.trip(r, w.planets, w.frames, i / 4, w.from.shiftedBy((1 + 32 * r.nextDouble()) * 365.25 * 86400));
        };
    }

    static Trip nearEarth(World w, SplittableRandom r, int i) {
        AbsoluteDate start = w.near.date.shiftedBy(1e6 * r.nextDouble());
        PVCoordinates pv = PropagationParity.orbit(r, start, w.field.getMu()).getPVCoordinates();
        boolean light = i % 2 == 0, drag = i % 5 < 2, third = i % 4 == 0;
        List<Pull> pulls = new ArrayList<>(List.of(pull(i % 3 == 0 ? Kind.RELATIVE : Kind.ABSOLUTE, Center.EARTH), pull(Kind.THIRD, Center.SUN)));
        double span = (i % 3 == 0 ? -1 : 1) * 40000 * r.nextDouble();
        var job = new RustPropagation.Job(start, pv, 200 + 500 * r.nextDouble(), FreeMotionParity.tolerances(0.1, 1e-4, 0), start.shiftedBy(span), light ? 20 * r.nextDouble() : 0, 1.3, drag ? 5 * r.nextDouble() : 0, 2.2);
        List<ForceModel> others = new ArrayList<>(List.of(new HolmesFeatherstoneAttractionModel(w.near.exact.itrf, w.field)));
        if (third) others.add(new ThirdBodyAttraction(CelestialBodyFactory.getMoon()));
        if (light) others.add(new SolarRadiationPressure(CelestialBodyFactory.getSun(), w.near.earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
        if (drag) others.add(new DragForce(w.near.harris, new IsotropicDragBuilder(job.dragArea()).addDragCoeff(job.dragCoefficient()).build()));
        var set = new RustPropagation.Settings(w.gravity, w.planets, third ? Set.of(RustEphemeris.Body.MOON) : Set.of(), false, null, 4, w.field.getMu(), PartialsParity.RADIUS, PartialsParity.FLATTENING, 0.001, 1000, false, 1);
        return new Trip(w.frame(Center.EARTH, Axes.ICRF, null), new Motion(FreeMotionParity.GCRF, Double.NaN, i % 11 == 0 ? FreeMotionParity.plane(Vector3D.PLUS_K, pv, 600, 1e-6) : null, pulls), others, null, set, job);
    }

    static AbsoluteDate anyDate(World w, SplittableRandom r) { return w.from.shiftedBy((1 + 32 * r.nextDouble()) * 365.25 * 86400); }

    static Trip nearMoon(World w, SplittableRandom r, int i) {
        Pair f = w.frame(Center.MOON, i % 3 == 2 ? Axes.FIXED : i % 3 == 1 ? Axes.EQUATOR : Axes.ICRF, null);
        double far = 1.8e6 + 1e7 * Math.pow(r.nextDouble(), 2), speed = Math.sqrt(BodyFramesParity.body(Center.MOON).getGM() / far) * (0.8 + 0.5 * r.nextDouble());
        Vector3D up = ShapesParity.unit(r), along = new Rotation(up, 6 * r.nextDouble(), RotationConvention.VECTOR_OPERATOR).applyTo(up.orthogonal());
        PVCoordinates pv = new PVCoordinates(up.scalarMultiply(far), along.scalarMultiply(speed));
        List<Pull> pulls = new ArrayList<>(List.of(pull(r.nextBoolean() ? Kind.ABSOLUTE : Kind.RELATIVE, Center.MOON), pull(Kind.THIRD, Center.EARTH)));
        if (r.nextBoolean()) pulls.add(pull(Kind.THIRD, Center.SUN));
        if (i % 3 == 2) pulls.add(Pull.inertial(new BodyFrame(Center.MOON, Axes.ICRF)));
        AbsoluteDate start = anyDate(w, r);
        double span = (r.nextInt(3) == 0 ? -1 : 1) * 60000 * r.nextDouble();
        var plane = i % 7 == 0 ? FreeMotionParity.plane(ShapesParity.unit(r), pv, 600, 1e-6) : null;
        return new Trip(f, new Motion(f.rust(), Double.NaN, plane, pulls), List.of(), null, FreeMotionParity.settings(w.planets, 1e-3, 3600),
            new RustPropagation.Job(start, pv, 100 + 1000 * r.nextDouble(), FreeMotionParity.tolerances(0.1, 1e-4, 0), start.shiftedBy(span)));
    }

    /** Around L1 or L2 of the Earth and the Moon, or of the Sun and both, in the frame of that point or one that turns with the bodies. */
    static Trip nearLagrange(World w, SplittableRandom r, int i) {
        boolean lunar = i % 2 == 0;
        Center first = lunar ? Center.EARTH : Center.SUN, second = lunar ? Center.MOON : Center.EARTH_MOON;
        Axes axes = List.of(Axes.L1, Axes.L2, Axes.ROTATING).get(i / 2 % 3);
        Pair f = w.frame(first, axes, second);
        AbsoluteDate start = anyDate(w, r);
        double size = lunar ? 1e7 : 5e8;
        Vector3D at = Vector3D.ZERO;
        // the point beyond the second body
        if (axes == Axes.ROTATING) try {
            at = new Vector3D(1.01 + 0.15 * r.nextDouble(), BodyFramesParity.body(second).getPosition(start, f.orekit()));
        } catch (RuntimeException e) { throw new IllegalStateException(e); }
        PVCoordinates pv = new PVCoordinates(at.add(new Vector3D(size * r.nextDouble(), ShapesParity.unit(r))), new Vector3D(200 * r.nextDouble(), ShapesParity.unit(r)));
        List<Pull> pulls = new ArrayList<>();
        for (Center c : List.of(Center.EARTH, Center.MOON, Center.SUN)) pulls.add(pull(Kind.ABSOLUTE, c));
        if (r.nextBoolean()) pulls.add(r.nextInt(4), Pull.inertial(FreeMotionParity.ICRF));
        double span = (r.nextInt(3) == 0 ? -1 : 1) * (lunar ? 3 : 20) * 86400 * r.nextDouble();
        var plane = i % 5 == 0 ? FreeMotionParity.plane(Vector3D.PLUS_J, pv, 3600, 1e-6) : null;
        return new Trip(f, new Motion(f.rust(), Double.NaN, plane, pulls), List.of(), null, FreeMotionParity.settings(w.planets, 1e-3, 86400),
            new RustPropagation.Job(start, pv, 100 + 3000 * r.nextDouble(), FreeMotionParity.tolerances(1, 1e-3, 0), start.shiftedBy(span)));
    }

    /** A frame for attitude laws: that of the motion, GCRF, or any other one. */
    static Pair laws(World w, SplittableRandom r, Trip t) {
        Pair own = t.frame();
        return switch (r.nextInt(5)) { case 0, 1 -> own; case 2, 3 -> w.frame(Center.EARTH, Axes.ICRF, null); default -> w.frames.get(r.nextInt(w.frames.size())); };
    }

    static AttitudeProvider law(World w, SplittableRandom r, Pair laws) {
        Frame f = laws.orekit();
        Rotation q = new Rotation(new Vector3D(6 * r.nextDouble(), 3 * r.nextDouble() - 1.5), 6 * r.nextDouble(), RotationConvention.VECTOR_OPERATOR);
        int kind = r.nextInt(laws.rust().center() == Center.EARTH && laws.rust().axes() == Axes.ICRF ? 8 : 6);
        if (kind == 0) return new FrameAlignedProvider(f);
        if (kind == 1 || laws.rust().axes() == Axes.FIXED) return new FrameAlignedProvider(q, f);
        if (kind == 6) return new NadirPointing(f, w.turning);
        if (kind == 7) return new BodyCenterPointing(f, w.turning);
        LOFType type = LOFType.values()[r.nextInt(LOFType.values().length)];
        return kind == 2 ? new LofOffset(f, type) : new LofOffset(f, type, RotationOrder.values()[r.nextInt(12)], r.nextDouble() * 6 - 3, r.nextDouble() * 6 - 3, r.nextDouble() * 6 - 3);
    }

    static Both engine(AbsoluteDate from, double duration, double thrust, double isp, Vector3D direction, AttitudeProvider override, AttitudeProvider common, Pair laws, Control3DVectorCostType cost) {
        Maneuver burn = Maneuver.burn(from, duration, thrust, isp, direction, Law.of(override == null ? common : override, laws.orekit()), cost);
        return new Both(override == null ? burn.inOwnAttitude() : burn,
            new ConstantThrustManeuver(from, duration, override, new BasicConstantThrustPropulsionModel(thrust, isp, direction, cost, "engine " + from + " " + thrust)), null);
    }

    /** An impulse in the attitude of the satellite itself. */
    static Both impulse(AbsoluteDate date, Vector3D change, AttitudeProvider common, Pair laws) {
        return new Both(Maneuver.impulse(date, change, 300, Law.of(common, laws.orekit()), Control3DVectorCostType.TWO_NORM).inOwnAttitude(), null,
            new ImpulseManeuver(new DateDetector(date), null, ManeuverParity.limited(change, 5), 300, Control3DVectorCostType.TWO_NORM));
    }

    /** Up to three burns and three impulses, in the direction of the propagation. */
    static List<Both> draw(World w, SplittableRandom r, int i, Trip t, Pair laws, AttitudeProvider common, int most) {
        AbsoluteDate start = t.job().start(), last = null, impulse = null;
        double length = t.job().end().durationFrom(start), interval = Math.max(Math.abs(length) / 50, 10);
        List<Both> all = new ArrayList<>();
        int burns = i % 5 == 4 ? 0 : 1 + r.nextInt(3), impulses = i % 5 == 4 ? 1 + r.nextInt(3) : r.nextInt(3) == 0 ? 1 + r.nextInt(2) : 0;
        for (int k = 0; k < burns; k++) {
            String place = ManeuverParity.PLACES[(i + k * 5) % ManeuverParity.PLACES.length];
            AbsoluteDate[] s = ManeuverParity.span(place, r, start, length, last);
            boolean forward = s[0].isBeforeOrEqualTo(s[1]);
            AbsoluteDate from = forward ? s[0] : s[1], to = forward ? s[1] : s[0];
            last = s[1];
            impulse = s[r.nextInt(2)];
            double duration = to.durationFrom(from), thrust = r.nextInt(20) == 0 ? 0 : Math.pow(10, 4 * r.nextDouble() - 2), isp = r.nextInt(6) == 0 ? 40 : 200 + 3000 * r.nextDouble();
            if (place.equals("negative duration")) { from = to; duration = -duration; }
            Vector3D direction = ManeuverParity.vector(r);
            AttitudeProvider override = r.nextBoolean() ? null : law(w, r, laws);
            var cost = r.nextInt(3) > 0 ? Control3DVectorCostType.TWO_NORM : Control3DVectorCostType.values()[r.nextInt(4)];
            // an engine without thrust, in axes that a motion straight up or down does not have: Orekit fails all the same
            if (k == 0 && i % 2 == 0 && laws.orekit().isPseudoInertial() && !starts(new LofOffset(laws.orekit(), LOFType.TNW), t)) {
                override = new LofOffset(laws.orekit(), LOFType.TNW);
                thrust = 0;
                from = start.shiftedBy(-10);
                duration = 20;
            }
            all.add(engine(from, duration, thrust, isp, direction, override, common, laws, cost));
        }
        for (int k = 0; k < impulses; k++) {
            if (impulse == null || r.nextInt(3) == 0) impulse = switch (r.nextInt(8)) { case 0 -> start; case 1, 2 -> start.shiftedBy(length); default -> start.shiftedBy(r.nextDouble() * length); };
            Vector3D change = ManeuverParity.vector(r).scalarMultiply(Math.pow(10, 3 * r.nextDouble() - 1));
            double isp = 200 + 200 * r.nextDouble(), threshold = 1e-9;
            AttitudeProvider override = r.nextBoolean() ? null : law(w, r, laws);
            Law law = Law.of(override == null ? common : override, laws.orekit());
            var cost = r.nextInt(3) > 0 ? Control3DVectorCostType.TWO_NORM : Control3DVectorCostType.values()[r.nextInt(4)];
            Crossing crossing = Crossing.values()[r.nextInt(3)];
            EventHandler handler = switch (crossing) { case ALL -> new StopOnEvent(); case INCREASING -> new StopOnIncreasing(); case DECREASING -> new StopOnDecreasing(); };
            var settings = new EventDetectionSettings(interval, threshold, 100);
            int kind = i % 5 == 4 ? r.nextInt(3) : 0;
            if (kind > 0) change = change.scalarMultiply(0.1);
            EventDetector trigger = kind == 0 ? new DateDetector(impulse) : kind == 1 ? new NodeDetector(settings, handler, t.frame().orekit()) : new ApsideDetector(settings, handler);
            // only for AimParity; most of these need an orbit
            AimParity.Size size = AimParity.on && r.nextInt(3) == 0 ? AimParity.size(r, 7e6, AnalyticalParity.MU, change) : new AimParity.Size(ImpulseProvider.of(change), RustImpulses.Aim.of(change));
            Maneuver m = kind == 0 ? Maneuver.impulse(impulse, size.rust(), isp, law, cost) : kind == 1 ? Maneuver.atNodes(crossing, interval, threshold, size.rust(), isp, law, cost)
                : Maneuver.atApsides(crossing, interval, threshold, size.rust(), isp, law, cost);
            all.add(new Both(override == null ? m.inOwnAttitude() : m, null, new ImpulseManeuver(trigger, override, ManeuverParity.limited(size.java(), most), isp, cost)));
        }
        return all;
    }

    /** An attitude for the satellite itself, which has a value at the start. */
    static AttitudeProvider common(World w, SplittableRandom r, Trip t, Pair laws) {
        AttitudeProvider common = law(w, r, laws);
        // Orekit asks for the attitude of the satellite at the start even if nothing needs it, and refuses a motion straight up or down in local axes, or one over a pole (F43);
        // the port is not told that attitude
        if (starts(common, t)) return common;
        w.straight.incrementAndGet();
        return new FrameAlignedProvider(laws.orekit());
    }

    /** Whether a law has a value at the start. */
    static boolean starts(AttitudeProvider law, Trip t) {
        AbsoluteDate start = t.job().start();
        PVCoordinates pv = t.job().pv();
        try {
            for (Vector3D a : List.of(Vector3D.ZERO, new Vector3D(1e-3, 2e-3, 3e-3)))
                law.getAttitude(new AbsolutePVCoordinates(t.frame().orekit(), start, new PVCoordinates(pv.getPosition(), pv.getVelocity(), a)), start, t.frame().orekit());
        } catch (MathRuntimeException | org.orekit.errors.OrekitException e) { return false; }
        return true;
    }

    /** The same motion with an attitude and manoeuvres. */
    static Craft craft(World w, SplittableRandom r, int i) { return craft(w, r, i, false); }

    /** @param strong whether one engine is on all the time, or one impulse comes, and nothing else counts, which shows every bit of the attitude */
    static Craft craft(World w, SplittableRandom r, int i, boolean strong) {
        Trip t = trip(w, r, i);
        if (strong) {
            var j = t.job();
            t = new Trip(t.frame(), new Motion(t.motion().frame(), Double.NaN, null, t.motion().pulls()), t.others(), t.system(), t.set(), new RustPropagation.Job(j.start(), j.pv(), j.mass(), j.tolerances(),
                j.start().shiftedBy(r.nextBoolean() ? 1 : -1), j.area(), j.reflection(), j.dragArea(), j.dragCoefficient()));
        }
        Pair laws = laws(w, r, t);
        AttitudeProvider common = common(w, r, t, laws);
        AbsoluteDate start = t.job().start();
        // only an impulse takes the attitude together with its rate, which Orekit rounds in another way: a constant one mainly in the Moon's own axes, and one towards the ground
        boolean impulsive = strong && i % 8 < 2;
        if (impulsive && i % 8 == 0) laws = w.frame(Center.EARTH, Axes.ICRF, null);
        if (impulsive) common = i % 8 == 0 ? new NadirPointing(laws.orekit(), w.turning) : new FrameAlignedProvider(AttitudeParity.rotation(r), laws.orekit());
        List<Both> maneuvers = impulsive ? List.of(impulse(start.shiftedBy(t.job().end().durationFrom(start) / 2), new Vector3D(1e3, ShapesParity.unit(r)), common, laws)) : strong ? List.of(engine(start.shiftedBy(-10), 20, 3e3, 3000, ManeuverParity.vector(r), null, common, laws, Control3DVectorCostType.TWO_NORM)) : draw(w, r, i, t, laws, common, 500);
        List<ForceModel> others = new ArrayList<>(t.others());
        for (Both m : maneuvers) if (m.burn != null) others.add(m.burn);
        return new Craft(new Trip(t.frame(), t.motion().with(laws.rust(), maneuvers.stream().map(Both::rust).toList()), others, t.system(), t.set(), t.job()), laws, common, maneuvers, new AtomicBoolean());
    }

    static final String[] PLACES = {"near the Earth", "near the Moon", "around Lagrange points", "anywhere"};

    public static void main(String[] args) throws Throwable {
        long bad = run(args);
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " VALUES DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }

    /** How many values differ. */
    static long run(String... args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1200;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        try (World w = new World()) {
            List<List<Callable<Case>>> cases = Stream.generate(() -> (List<Callable<Case>>) new ArrayList<Callable<Case>>()).limit(5).toList();
            long[] endless = new long[2];
            for (int k = 0; k < 3 * n; k++) {
                int i = k;
                if (ForceParity.ONE >= 0 && ForceParity.ONE != i) continue;
                boolean strong = k >= n;
                cases.get(strong ? 4 : i % 4).add(() -> {
                    SplittableRandom r = Seeds.random(7_000_003L * i + 1_000_000_007L * series);
                    Craft c = craft(w, r, i, strong);
                    var job = c.trip.job();
                    List<AbsoluteDate> dates = FreeMotionParity.dates(r, job.start(), job.end().durationFrom(job.start()), 4);
                    try {
                        Case done = FreeMotionParity.follow(w.ctx, c.trip, c::prepare, dates, Partials.NONE);
                        if (c.unturned.get() && done.orekit().length == 1) { w.unturned.incrementAndGet(); return new Case("no rate", new double[1], new double[1]); }
                        return new Case("case " + i + ": " + done.about() + ", " + c.attitude.getClass().getSimpleName() + " in " + c.laws.rust() + ", " + c.maneuvers.stream().map(Both::rust).toList(), done.orekit(), done.rust());
                    } catch (IllegalStateException e) {
                        if (e.getCause() instanceof FreeMotionParity.Slow) {
                            synchronized (endless) { endless[1]++; }
                            System.out.println("     case " + i + " takes very many steps");
                            return new Case("slow", new double[1], new double[1]);
                        }
                        if (!(e.getCause() instanceof ManeuverParity.Endless)) throw e;
                        synchronized (endless) { endless[0]++; }
                        return new Case("endless", new double[1], new double[1]);
                    }
                });
            }
            for (int k = 0; k < 4; k++) ThreeBodyParity.compare("impulses and burns " + PLACES[k], FreeMotionParity.run(cases.get(k)));
            ThreeBodyParity.compare("strong engines and impulses", FreeMotionParity.run(cases.get(4)));
            System.out.println(endless[0] + " left out, whose impulses set each other off without end; " + endless[1] + " left out, for which Orekit takes more steps than -Dmost=20000; " + w.straight + " satellites got a fixed attitude, since the one drawn has no value at the start; " + w.unturned + " left out, where Orekit cannot find the rate of an attitude");
        }
        return BodyFramesParity.failures;
    }
}
