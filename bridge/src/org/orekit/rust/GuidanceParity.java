package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.attitudes.transitions.models.*;
import org.orekit.attitudes.transitions.providers.AttitudeTransitionProvider;
import org.orekit.bodies.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.trigger.IntervalEventTrigger;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.functions.SingleDateEventFunction;
import org.orekit.propagation.events.handlers.*;
import org.orekit.propagation.sampling.*;
import org.orekit.rust.RustAttitudes.Law;
import org.orekit.rust.RustEvents.Event;
import org.orekit.rust.RustEvents.Measure;
import org.orekit.rust.RustEvents.Scene;
import org.orekit.rust.RustEvents.Watched;
import org.orekit.rust.RustGuidance.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static org.orekit.rust.ForceParity.uniform;

/**
 * Compares propagations with forces of satellites whose attitude laws follow each other (AttitudesSequence, AttitudesSwitcher), or come from tables or torque-free motion, with
 * Orekit, bit for bit: the states, the attitudes at some dates and at the end, and the events of other detectors. Forces, manoeuvres and detectors are random and often need the attitude.
 * Arguments: number of propagations, a number for other random cases, and which kind of laws alone, from 0. With -Dcase=7 only that one, with Orekit's errors.
 */
public final class GuidanceParity {
    private static final Frame GCRF = FramesFactory.getGCRF();
    private static final int SAMPLES = 6;
    /** Steps after which a propagation is left out: one of some thousand is at the smallest step all the time. */
    private static final int MOST = Integer.getInteger("most", 5_000);
    /** Only one of these, if it is given. */
    private static int MODE = -1;
    static final String[] MODES = {"laws after transitions", "laws at once", "laws after transitions of one's own", "a table or a free body", "tables with gaps between them"};

    /** A law for both sides. */
    record Both(String name, Provider rust, AttitudeProvider java) { }

    /** A transition for both sides. */
    record Way(Turning rust, AttitudeTransitionModel java) { }

    record Outcome(double[][] states, double[][] attitudes, List<Event> events, String error) { }

    static final class Count { long cases, backward, failed, refused, long_, changes, events, maneuvers, bad; String first; }

    static Both of(String name, Law rust, AttitudeProvider java) { return new Both(name, Provider.of(rust), java); }

    /** A law that has an attitude at any date. */
    static Both law(SplittableRandom r, AbsoluteDate start, double length) { return law(r, start, length, GCRF); }

    /** Orekit's law for this frame, which sees the satellite there, asked for another one. */
    private static AttitudeProvider in(Frame inside, Frame frame, AttitudeProvider law) {
        if (frame == inside) return law;
        return new AttitudeProvider() {
            @Override public Attitude getAttitude(PVCoordinatesProvider p, AbsoluteDate d, Frame f) {
                PVCoordinatesProvider there = (when, to) -> {
                    var s = p.getPVCoordinates(when, inside);
                    return to == inside ? s : inside.getTransformTo(to, when).transformPVCoordinates(s);
                };
                return law.getAttitude(there, d, inside).withReferenceFrame(f);
            }
            @Override public <T extends org.hipparchus.CalculusFieldElement<T>> FieldAttitude<T> getAttitude(FieldPVCoordinatesProvider<T> p, FieldAbsoluteDate<T> d, Frame f) { return law.getAttitude(p, d, inside).withReferenceFrame(f); }
        };
    }

    /** The first two of them, which are the same in any frame. */
    static Both plain(SplittableRandom r, AbsoluteDate start, double length, Frame frame) {
        Rotation q = AttitudeParity.rotation(r);
        if (r.nextBoolean()) return of("fixed", Law.fixed(q), new FrameAlignedProvider(q, frame));
        AbsoluteDate date = start.shiftedBy(uniform(r, -0.5, 1.5) * length);
        var m = new AngularCoordinates(q, AttitudeParity.vector(r).scalarMultiply(1e-2), r.nextBoolean() ? Vector3D.ZERO : AttitudeParity.vector(r).scalarMultiply(1e-7));
        return of("constant rate", Law.fixedRate(date, m), new FixedRate(new Attitude(date, frame, m)));
    }

    /** The same relative to another inertial frame. Laws that look at the Earth do that in GCRF in any case. */
    static Both law(SplittableRandom r, AbsoluteDate start, double length, Frame frame) {
        OneAxisEllipsoid earth = ForceParity.earth;
        AbsoluteDate date = start.shiftedBy(uniform(r, -0.5, 1.5) * length);
        int target = r.nextInt(3);
        Vector3D ground = earth.transform(new GeodeticPoint(Math.asin(uniform(r, -1, 1)), uniform(r, -3, 3), uniform(r, 0, 3000)));
        var at = List.of(RustAttitudes.Target.point(ground), RustAttitudes.Target.CENTRE, RustAttitudes.Target.NADIR).get(target);
        var pointing = target == 0 ? new TargetPointing(GCRF, earth.getBodyFrame(), ground) : target == 1 ? new BodyCenterPointing(GCRF, earth) : new NadirPointing(GCRF, earth) {
            // the port has no motion of the point below a satellite without any acceleration
            @Override public org.orekit.utils.TimeStampedPVCoordinates getTargetPVViaInterpolation(org.orekit.utils.PVCoordinatesProvider satellite, AbsoluteDate at, Frame seen) {
                throw new org.orekit.errors.OrekitException(org.orekit.errors.OrekitMessages.INTERNAL_ERROR, "no acceleration");
            }
        };
        LOFType type = LOFType.values()[r.nextInt(LOFType.values().length)];
        LofOffset local = ManeuverParity.local(type, r, frame);
        switch (r.nextInt(10)) {
            case 0: { Rotation q = AttitudeParity.rotation(r); return of("fixed", Law.fixed(q), new FrameAlignedProvider(q, frame)); }
            case 1: {
                var m = new AngularCoordinates(AttitudeParity.rotation(r), AttitudeParity.vector(r).scalarMultiply(1e-2), r.nextBoolean() ? Vector3D.ZERO : AttitudeParity.vector(r).scalarMultiply(1e-7));
                return of("constant rate", Law.fixedRate(date, m), new FixedRate(new Attitude(date, frame, m)));
            }
            case 2: {
                Vector3D axis = AttitudeParity.vector(r);
                double rate = uniform(r, -0.1, 0.1);
                if (r.nextBoolean()) return new Both("spinning towards " + target, Provider.spinning(Provider.of(Law.compensated(at)), date, axis, rate), new SpinStabilized(in(GCRF, frame, new YawCompensation(GCRF, pointing)), date, axis, rate));
                return of("spinning", Law.spinning(Law.local(type, local.getOffset()), date, axis, rate), new SpinStabilized(local, date, axis, rate));
            }
            case 3: return of("towards " + target, Law.towards(at), in(GCRF, frame, pointing));
            case 4: return of("yaw compensation " + target, Law.compensated(at), in(GCRF, frame, new YawCompensation(GCRF, pointing)));
            case 5: { Vector3D phasing = r.nextBoolean() ? Vector3D.PLUS_I : new Vector3D(r.nextDouble(), r.nextDouble(), r.nextDouble()); return of("yaw steering " + target, Law.steered(at, phasing), in(GCRF, frame, new YawSteering(GCRF, pointing, ForceParity.sun, phasing))); }
            case 6: {
                Vector3D sky = AttitudeParity.vector(r), axis = AttitudeParity.vector(r), phasing = axis.orthogonal();
                boolean moon = r.nextBoolean();
                return new Both("towards a body", Provider.of(Law.celestial(sky, axis, phasing), moon ? RustEphemeris.Body.MOON : RustEphemeris.Body.SUN), new CelestialBodyPointed(frame, moon ? ForceParity.moon : ForceParity.sun, sky, axis, phasing));
            }
            case 7: {
                PredefinedTarget[] all = PredefinedTarget.values();
                int i = r.nextInt(all.length), j = (i + r.nextInt(1, all.length)) % all.length;
                Vector3D first = AttitudeParity.vector(r), second = first.orthogonal();
                return of("aligned " + all[i] + " " + all[j], Law.aligned(first, all[i], second, all[j]), in(GCRF, frame, new AlignedAndConstrained(first, all[i], second, all[j], GCRF, ForceParity.sun, earth)));
            }
            default: return of("local " + type, Law.local(type, local.getOffset()), local);
        }
    }

    /** A table of attitudes, or a torque-free body. */
    static Both given(SplittableRandom r, AbsoluteDate start, double length, boolean gaps) {
        AbsoluteDate low = length > 0 ? start : start.shiftedBy(length);
        double span = Math.abs(length);
        switch (gaps ? 1 : r.nextInt(4)) {
            case 0: {
                double fast = Math.pow(10, uniform(r, -3, -1));
                var inertia = new Inertia(new InertiaAxis(uniform(r, 1, 3), Vector3D.PLUS_I), new InertiaAxis(uniform(r, 1, 3), Vector3D.PLUS_J), new InertiaAxis(uniform(r, 1, 3), Vector3D.PLUS_K));
                var first = new AngularCoordinates(AttitudeParity.rotation(r), new Vector3D(uniform(r, -fast, fast), uniform(r, -fast, fast), uniform(r, -fast, fast)), Vector3D.ZERO);
                AbsoluteDate date = start.shiftedBy(uniform(r, -0.2, 1.2) * length);
                return new Both("no torque", Provider.torqueFree(date, first, inertia), new TorqueFree(new Attitude(date, GCRF, first), inertia));
            }
            case 1: {
                // one after the other, sometimes with a gap where there is no attitude
                TreeMap<AbsoluteDate, Provider> rust = new TreeMap<>();
                List<BoundedAttitudeProvider> java = new ArrayList<>();
                int n = r.nextInt(gaps ? 2 : 1, 5);
                StringBuilder name = new StringBuilder("joined");
                List<AbsoluteDate> starts = IntStream.range(0, n).mapToObj(i -> i == 0 && r.nextInt(3) == 0 ? low : low.shiftedBy(span * (i == 0 ? uniform(r, -0.1, 0.02) : uniform(r, i - 0.1, i + 0.1) / n))).toList();
                for (int i = 0; i < n; i++) {
                    AbsoluteDate a = starts.get(i);
                    boolean narrow = i < n - 1 && (gaps || r.nextInt(8) == 0);
                    AbsoluteDate b = narrow ? starts.get(i + 1).shiftedBy(-uniform(r, 0.1, 20)) : a.shiftedBy(span * (r.nextInt(12) == 0 ? 0.95 / n : 1.4 / n + (i == n - 1 ? 0.1 : 0)));
                    boolean table = gaps || r.nextBoolean();
                    Both one = table ? table(r, a, b, gaps) : law(r, start, length);
                    name.append(" ").append(one.name);
                    rust.put(a, one.rust);
                    java.add(table ? (BoundedAttitudeProvider) one.java : BoundedAttitudeProvider.of(one.java, TimeInterval.of(a, b)));
                }
                Collections.shuffle(java, new Random(r.nextInt()));
                return new Both(name.toString(), Provider.joined(rust), new AggregateBoundedAttitudeProvider(java));
            }
            default: {
                boolean exact = r.nextInt(6) == 0, short_ = r.nextInt(5) == 0;
                AbsoluteDate a = exact ? low : low.shiftedBy(short_ && r.nextBoolean() ? 0.1 * span : -uniform(r, 0, 500)), b = exact ? low.shiftedBy(span) : low.shiftedBy(short_ ? 0.8 * span : span + uniform(r, 0, 500));
                return table(r, a, b, false);
            }
        }
    }

    /** @param odd whether a rate may not be a number, so that some attitudes are not either */
    static Both table(SplittableRandom r, AbsoluteDate from, AbsoluteDate to, boolean odd) { return table(r, from, to, odd ? 100 : 0); }
    /** @param gaps one of how many rates is no number, or 0 if all are */
    static Both table(SplittableRandom r, AbsoluteDate from, AbsoluteDate to, int gaps) {
        int samples = r.nextInt(1, 6), n = samples + r.nextInt(1, 40);
        var filter = AngularDerivativesFilter.values()[r.nextInt(3)];
        double span = to.durationFrom(from);
        double[] at = r.doubles(n - 1).sorted().toArray();
        List<TimeStampedAngularCoordinates> rows = new ArrayList<>();
        Rotation q = AttitudeParity.rotation(r);
        for (int i = 0; i <= n; i++) {
            AbsoluteDate d = i == 0 ? from : i == n ? to : from.shiftedBy(at[i - 1] * span);
            Vector3D rate = gaps > 0 && r.nextInt(gaps) == 0 ? Vector3D.NaN : AttitudeParity.vector(r).scalarMultiply(1e-3);
            rows.add(new TimeStampedAngularCoordinates(d, q, rate, r.nextBoolean() ? Vector3D.ZERO : AttitudeParity.vector(r).scalarMultiply(1e-6)));
            q = r.nextInt(12) == 0 ? AttitudeParity.rotation(r) : new Rotation(AttitudeParity.vector(r), uniform(r, 0, 0.6), RotationConvention.FRAME_TRANSFORM).applyTo(q);
        }
        LOFType type = r.nextBoolean() ? null : LOFType.values()[r.nextInt(LOFType.values().length)];
        return new Both(type == null ? "table" : "table of offsets", Provider.table(rows, samples, filter, type), type == null ? new TabulatedProvider(GCRF, rows, samples, filter) : new TabulatedLofOffset(GCRF, type, rows, samples, filter));
    }

    /** A transition of one's own: it starts slowly, and looks at where the satellite is. */
    static final class Own extends AbstractFixedDurationTransitionModel<Own> {
        Own(double duration, PVCoordinatesProvider path) { super(duration, path); }
        static AngularCoordinates between(TimeStampedAngularCoordinates a, TimeStampedAngularCoordinates b, TimeStampedPVCoordinates s, AbsoluteDate date) {
            double t = date.durationFrom(a) / b.durationFrom(a), part = t * t * (3 - 2 * t);
            Rotation whole = b.getRotation().compose(a.getRotation().revert(), RotationConvention.VECTOR_OPERATOR);
            Rotation turn = new Rotation(whole.getAxis(RotationConvention.VECTOR_OPERATOR), part * whole.getAngle(), RotationConvention.VECTOR_OPERATOR);
            return new AngularCoordinates(turn.compose(a.getRotation(), RotationConvention.VECTOR_OPERATOR), new Vector3D(1 - part, a.getRotationRate(), part, b.getRotationRate(), 1e-12, s.getPosition()),
                new Vector3D(1e-9, s.getVelocity(), 1e-9, s.getAcceleration()));
        }
        @Override protected Own create(double duration, PVCoordinatesProvider path) { return new Own(duration, path); }
        @Override protected Attitude interpolate(Attitude a, Attitude b, PVCoordinatesProvider s, AbsoluteDate date, Frame frame) {
            return new Attitude(date, frame, between(a.getOrientation(), b.getOrientation(), s.getPVCoordinates(date, frame), date));
        }
        @Override protected <T extends CalculusFieldElement<T>> FieldAttitude<T> interpolate(FieldAttitude<T> a, FieldAttitude<T> b, FieldPVCoordinatesProvider<T> s, FieldAbsoluteDate<T> date, Frame frame) {
            throw new UnsupportedOperationException();
        }
    }

    /** One whose duration depends on the state. */
    record Varying(Lasting lasting, AngularDerivativesFilter filter, boolean own, PVCoordinatesProvider path) implements AttitudeTransitionModel {
        @Override public AttitudeTransitionProvider withBoundaries(AttitudeProvider past, AttitudeProvider future, SpacecraftState s, boolean forward) {
            double duration = lasting.duration(s.getDate(), s.getPVCoordinates(), s.getMass(), s.getAttitude().getOrientation());
            return (own ? new Own(duration, path) : new TanyginTransitionModel(duration, filter).withPVCoordinatesProvider(path)).withBoundaries(past, future, s, forward);
        }
    }

    /** The numbers of an orbit in GCRF as the way of something in another frame, where the port gets it. */
    record There(Orbit orbit, Frame frame) implements PVCoordinatesProvider {
        @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate date, Frame to) {
            TimeStampedPVCoordinates pv = orbit.getPVCoordinates(date, GCRF);
            return to == frame ? pv : frame.getTransformTo(to, date).transformPVCoordinates(pv);
        }
        @Override public Vector3D getPosition(AbsoluteDate date, Frame to) {
            Vector3D p = orbit.getPVCoordinates(date, GCRF).getPosition();
            return to == frame ? p : frame.getStaticTransformTo(to, date).transformPosition(p);
        }
    }

    static Way way(SplittableRandom r, double duration, boolean plain, CartesianOrbit orbit) { return way(r, duration, plain, orbit, GCRF); }

    /** @param frame the one of the motion */
    static Way way(SplittableRandom r, double duration, boolean plain, CartesianOrbit orbit, Frame frame) {
        var filter = AngularDerivativesFilter.values()[r.nextInt(3)];
        if (plain) return new Way(Turning.of(duration, filter), new TanyginTransitionModel(duration, filter));
        boolean own = r.nextBoolean(), varying = r.nextInt(4) == 0, fails = r.nextInt(40) == 0;
        Orbit seen = r.nextInt(3) == 0 ? null : r.nextBoolean() ? orbit : PropagationParity.orbit(r, orbit.getDate(), orbit.getMu());
        PVCoordinatesProvider path = seen == null || frame == GCRF ? seen : new There(seen, frame);
        Lasting lasting = !varying ? null : (d, s, m, a) -> {
            if (fails) throw new org.orekit.errors.OrekitException(new org.hipparchus.exception.DummyLocalizable("no duration"));
            return duration * (1 + 1e-7 * s.getPosition().getX() + 1e-5 * s.getVelocity().getY() + 0.01 * s.getAcceleration().getZ()) * (m / 500) * (1 + 0.1 * a.getRotation().getQ1() + a.getRotationRate().getX());
        };
        Turning rust = new Turning(duration, lasting, filter, own ? Own::between : null, path);
        return new Way(rust, varying ? new Varying(lasting, filter, own, path) : own ? new Own(duration, path) : new TanyginTransitionModel(duration, filter).withPVCoordinatesProvider(path));
    }

    /** A detector on both sides that does not look at other satellites; {@code date} if it finds that date. */
    static EventParity.Asked asked(SplittableRandom r, EventParity.Satellite s, AbsoluteDate from, AbsoluteDate to, AbsoluteDate date) {
        List<String> kinds = EventParity.common().stream().filter(k -> !k.equals("position angle") && !k.equals("later or earlier")).toList();
        while (true) {
            try {
                var a = EventParity.asked(r, s, List.of(), from, to, date != null ? "date" : kinds.get(r.nextInt(kinds.size())));
                if (date == null) return a;
                return new EventParity.Asked("a date", a.world(), new EventParity.Both(h -> new SingleDateDetector(new SingleDateEventFunction(date), a.world().s(), h), Measure.date(date)), a.response());
            } catch (IllegalArgumentException e) { }
        }
    }

    /** The number of the case, where that is not the one that decides about its kind. */
    static final ThreadLocal<Integer> number = new ThreadLocal<>();

    /** A law that can be left out, so that the date of a step does not cost an attitude, which some laws remember and others do not have. */
    abstract static class Limited implements AttitudeProvider {
        boolean quiet;
        AbsoluteDate end(OrekitStepInterpolator step) {
            quiet = true;
            try { return step.getCurrentState().getDate(); } finally { quiet = false; }
        }
    }

    /** The date that a step reaches. */
    static AbsoluteDate end(org.orekit.propagation.Propagator p, OrekitStepInterpolator step) { return p.getAttitudeProvider() instanceof Limited law ? law.end(step) : step.getCurrentState().getDate(); }

    /** The same law, up to a number of calls: Orekit looks for ever for the start of some filters (F77). It fails at a date that is not a number, where Orekit may not come back (F455): a first step of that length follows a first
     * slope without numbers, and the propagation fails in any case. */
    static Limited limited(AttitudeProvider law) {
        int[] calls = {0};
        return new Limited() {
            void count(AbsoluteDate d) { if (Double.isNaN(d.durationFrom(ForceParity.DATE))) throw new org.orekit.errors.OrekitException(org.hipparchus.exception.LocalizedCoreFormats.SIMPLE_MESSAGE, "a date that is not a number"); if (++calls[0] > 20 * MOST) throw new ManeuverParity.Endless(); }
            @Override public Attitude getAttitude(PVCoordinatesProvider p, AbsoluteDate d, Frame f) { if (quiet) return new Attitude(d, f, AngularCoordinates.IDENTITY); count(d); return law.getAttitude(p, d, f); }
            @Override public Rotation getAttitudeRotation(PVCoordinatesProvider p, AbsoluteDate d, Frame f) { count(d); return law.getAttitudeRotation(p, d, f); }
            @Override public <T extends CalculusFieldElement<T>> FieldAttitude<T> getAttitude(FieldPVCoordinatesProvider<T> p, FieldAbsoluteDate<T> d, Frame f) { return law.getAttitude(p, d, f); }
            // some laws find the rotation alone in another way
            @Override public <T extends CalculusFieldElement<T>> org.hipparchus.geometry.euclidean.threed.FieldRotation<T> getAttitudeRotation(FieldPVCoordinatesProvider<T> p, FieldAbsoluteDate<T> d, Frame f) { return law.getAttitudeRotation(p, d, f); }
            @Override public Stream<EventDetector> getEventDetectors() { return law.getEventDetectors(); }
        };
    }

    /** An engine that burns while a detector is positive, in the attitude of the satellite. */
    private static ForceParity.Both engine(SplittableRandom r, EventParity.Asked a) {
        var p = ForceParity.thrust(r);
        return new ForceParity.Both("while " + a.kind(), RustForces.Force.engine(RustForces.Trigger.during(a.rust()), p.rust(), null), new Maneuver(null, new IntervalEventTrigger<>(ForceParity.java(a)), p.java()));
    }

    /** One that looks at the attitude, sometimes with its rate, which only a filter gets. */
    static EventParity.Asked looking(SplittableRandom r, EventParity.Satellite s, AbsoluteDate from, AbsoluteDate to) {
        while (true) {
            try {
                var a = EventParity.asked(r, s, List.of(), from, to, r.nextInt(4) == 0 ? "field of view" : "enabled");
                if (EventParity.attitude(ForceParity.java(a))) return a;
            } catch (IllegalArgumentException e) { /* it looks at another satellite */ }
        }
    }

    static void one(EventParity.Tools t, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, int i, boolean prompted, long seed, Count[] counts) throws Exception { one(t, field, gravity, i, prompted, seed, counts, null); }

    /** @param elsewhere what makes the laws, also those of some engines and impulses, in any frame, or null */
    static void one(EventParity.Tools t, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, int i, boolean prompted, long seed, Count[] counts, Elsewhere elsewhere) throws Exception {
        SplittableRandom r = Seeds.random(seed);
        int mode = MODE < 0 ? i % MODES.length : MODE;
        double mu = EventParity.MU, length = (r.nextInt(5) < 2 ? -1 : 1) * uniform(r, 500, r.nextInt(4) == 0 ? 25000 : 8000);
        AbsoluteDate start = ForceParity.DATE.shiftedBy(uniform(r, 0, 1e6)), end = start.shiftedBy(length);
        CartesianOrbit o = PropagationParity.orbit(r, start, mu);
        boolean back = length < 0, usual = r.nextInt(8) == 0;
        OrbitParamsType set = OrbitParamsType.values()[r.nextInt(OrbitParamsType.values().length)];
        PositionAngleType angle = PositionAngleType.values()[r.nextInt(3)];
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.01 : 10).getTolerances(o, set, angle);
        var satellite = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(o));
        // dates where several things happen, also at the start and the end
        var around = new ForceParity.Around(o, start, length);
        List<AbsoluteDate> special = new ArrayList<>(around.dates(r, 3));

        // what acts on the satellite: always something that needs its attitude
        List<String> oriented = List.of("sunlight with a cone", "drag on panels", "empirical acceleration", "engine by events", "engine between events", "engine by dates", "light from the Earth");
        List<ForceParity.Both> forces = new ArrayList<>();
        for (int n = 1 + r.nextInt(2); n > 0; n--) forces.add(r.nextInt(6) == 0 ? engine(r, looking(r, satellite, start, end)) : ForceParity.draw(r.nextInt(4) > 0 ? oriented.get(r.nextInt(oriented.size())) : ForceParity.KINDS.get(r.nextInt(ForceParity.KINDS.size())), r, around));
        List<ManeuverParity.Both> maneuvers = new ArrayList<>(r.nextInt(3) == 0 ? ManeuverParity.draw(r, r.nextInt(100), start, length, null, ForceParity.earth, o.getKeplerianPeriod(), 200) : List.of());
        for (var m : maneuvers) if (m.rust().kind() <= 1) { special.add(m.rust().date()); if (m.burn() != null) special.add(m.rust().date().shiftedBy(m.rust().duration())); }

        // engines and impulses in the attitude of another law
        Map<Integer, Provider> engines = new TreeMap<>(), impulses = new TreeMap<>();
        if (elsewhere != null) {
            for (int n = r.nextInt(3); n > 0; n--) elsewhere.engine(r, r.nextBoolean() ? looking(r, satellite, start, end) : asked(r, satellite, start, end, null), forces, engines, around);
            for (int n = r.nextInt(3); n > 0; n--) elsewhere.impulse(r, r.nextBoolean() ? special.get(r.nextInt(special.size())) : start.shiftedBy(r.nextDouble() * length), maneuvers, impulses, around);
        }
        List<Both> laws = new ArrayList<>();
        List<String> about = new ArrayList<>();
        List<Change> changes = new ArrayList<>();
        AttitudeProvider java;
        int first = 0;
        boolean[] stopped = {false};
        if (mode >= 3) { laws.add(elsewhere != null ? elsewhere.law(around) : given(r, start, length, mode == 4)); java = laws.getFirst().java; }
        else {
            // rarely with a table that does not reach everywhere, or a free body
            for (int n = r.nextInt(2, 5); n > 0; n--) laws.add(elsewhere != null ? elsewhere.law(around) : r.nextInt(6) == 0 ? given(r, start, length, false) : law(r, start, length));
            first = r.nextInt(laws.size());
            var slow = new AttitudeParity.Shown();
            var quick = new AttitudeParity.ShownSwitcher();
            java = mode == 1 ? quick : slow;
            for (int n = r.nextInt(1, 5); n > 0; n--) {
                AbsoluteDate date = r.nextInt(3) > 0 ? null : r.nextBoolean() ? special.get(r.nextInt(special.size())) : special.getFirst().shiftedBy(uniform(r, -100, 100));
                var a = date == null && r.nextInt(5) == 0 ? looking(r, satellite, start, end) : asked(r, satellite, start, end, date);
                // often from the law that the switch before leads to, so that something happens
                int from = changes.isEmpty() ? first : r.nextInt(3) == 0 ? r.nextInt(laws.size()) : back ? changes.getLast().past() : changes.getLast().future();
                int other = r.nextInt(12) == 0 ? from : (from + r.nextInt(1, laws.size())) % laws.size(), past = back ? other : from, future = back ? from : other;
                boolean up = r.nextInt(4) > 0, down = !up || r.nextBoolean();
                var detector = EventParity.recording(a, 0, new ArrayList<>(), stopped);
                double shortest = detector.getThreshold(), duration = r.nextInt(12) == 0 ? shortest : r.nextInt(30) == 0 ? shortest * 0.7 : Math.max(shortest, r.nextInt(5) == 0 ? uniform(r, 0, 3000) : uniform(r, 1, 300));
                Way way = mode == 1 ? null : way(r, duration, mode == 0, o);
                if (way == null) quick.addSwitchingCondition(laws.get(past).java, laws.get(future).java, detector, up, down, null);
                else slow.addSwitchingCondition(laws.get(past).java, laws.get(future).java, detector, up, down, way.java, null);
                changes.add(new Change(a.rust(), up, down, past, future, way == null ? null : way.rust));
                about.add(past + " to " + future + " by " + a.kind() + (up ? " up" : "") + (down ? " down" : "") + (way == null ? "" : " in " + duration + " s"
                    + (way.rust.lasting() == null ? "" : ", asked") + (way.rust.blend() == null ? "" : ", own") + (way.rust.path() == null ? "" : ", from elsewhere")));
            }
            if (mode == 1) quick.resetActiveProvider(laws.get(first).java); else slow.resetActiveProvider(laws.get(first).java);
        }
        List<EventParity.Asked> asked = new ArrayList<>();
        while (r.nextInt(3) == 0) asked.add(r.nextInt(3) == 0 ? looking(r, satellite, start, end) : asked(r, satellite, start, end, r.nextBoolean() ? null : special.get(r.nextInt(special.size()))));
        Count n = counts[prompted ? MODES.length : mode];
        // impulses whenever a detector would stop the propagation, in the attitude of the laws or in another
        Map<Integer, EventDetector> prompts = new HashMap<>();
        List<RustManeuvers.Maneuver> prompting = new ArrayList<>();
        List<Event> log = new ArrayList<>();
        if (prompted) {
            for (int left = 1 + r.nextInt(2); left > 0; left--) {
                var a = r.nextInt(3) == 0 ? looking(r, satellite, start, end) : asked(r, satellite, start, end, r.nextInt(4) > 0 ? null : special.get(r.nextInt(special.size())));
                int k = asked.size();
                asked.add(new EventParity.Asked(a.kind(), a.world(), a.both(), RustEvents.Response.STOP));
                Vector3D change = ManeuverParity.vector(r).scalarMultiply(Math.pow(10, 2 * r.nextDouble() - 1));
                double isp = 200 + 200 * r.nextDouble();
                var cost = Control3DVectorCostType.values()[r.nextInt(3)];
                AttitudeProvider override = r.nextInt(4) == 0 ? new LofOffset(GCRF, LOFType.values()[r.nextInt(LOFType.values().length)]) : null;
                boolean own = override == null && elsewhere != null && r.nextBoolean();
                if (own) {
                    Both law = elsewhere.law(around);
                    override = law.java;
                    impulses.put(prompting.size() + (int) maneuvers.stream().filter(m -> m.burn() == null).count(), law.rust);
                }
                prompts.put(k, new ImpulseManeuver(EventParity.recording(asked.get(k), k, log, new boolean[1]), override, ManeuverParity.limited(change, 200), isp, cost));
                prompting.add(RustManeuvers.Maneuver.atEvents(k, change, isp, override == null || own ? RustManeuvers.Law.SATELLITE : RustManeuvers.Law.of(override), cost));
            }
        }
        List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
        if (elsewhere != null && elsewhere.failing() != null) {
            dates.set(i % SAMPLES, elsewhere.failing());
            dates.sort(Comparator.comparingDouble(d -> d.durationFrom(start) / length));
        }

        double[][] states = new double[SAMPLES + 1][], attitudes = new double[SAMPLES + 1][];
        boolean[] ended = {false};
        String error = null;
        long[] seen = {0};
        try {
            var p = PropagationParity.java(o, tol, usual ? ForceParity.earth.getBodyFrame() : null, field);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            for (var f : forces) p.addForceModel(f.java());
            for (var m : maneuvers) if (m.burn() != null) p.addForceModel(m.burn()); else p.addEventDetector(m.impulse());
            for (int k = 0; k < asked.size(); k++) p.addEventDetector(prompts.containsKey(k) ? prompts.get(k) : EventParity.recording(asked.get(k), k, log, ended));
            Limited law = limited(java);
            p.setAttitudeProvider(law);
            int[] next = {0}, steps = {0};
            p.getMultiplexer().add(interpolator -> {
                if (++steps[0] > MOST) throw new ManeuverParity.Endless();
                AbsoluteDate until = law.end(interpolator);
                for (; next[0] < SAMPLES && (back ? !dates.get(next[0]).isBefore(until) : !dates.get(next[0]).isAfter(until)); next[0]++) {
                    SpacecraftState s = interpolator.getInterpolatedState(dates.get(next[0]));
                    states[next[0]] = ManeuverParity.result(s);
                    attitudes[next[0]] = AttitudeParity.values(s.getAttitude().getOrientation());
                }
            });
            SpacecraftState last = p.propagate(end);
            if (ended[0]) log.add(new Event(0, log.getLast().detector(), last.getDate(), RustEvents.Change.STOPPED));
            states[SAMPLES] = ManeuverParity.result(last);
            attitudes[SAMPLES] = AttitudeParity.values(last.getAttitude().getOrientation());
        } catch (RuntimeException e) {
            // Hipparchus wraps it in others
            if (Stream.iterate((Throwable) e, Objects::nonNull, Throwable::getCause).anyMatch(ManeuverParity.Endless.class::isInstance)) {
                synchronized (n) { n.long_++; }
                if (EventParity.VERBOSE) System.out.println("case " + i + " is long");
                return;
            }
            if (EventParity.ONE >= 0) e.printStackTrace(System.out);
            error = String.valueOf(e.getMessage());
        }
        if (java instanceof AttitudeParity.Shown s) for (var span = s.laws().getFirstSpan(); span != null; span = span.next()) seen[0]++;
        if (java instanceof AttitudeParity.ShownSwitcher s) for (var span = s.laws().getFirstSpan(); span != null; span = span.next()) seen[0]++;
        // Orekit cannot compute the motion of the nadir for some orbits, as in EventParity
        if (elsewhere == null && error != null && error.contains("is larger than the maximum (0)")) { synchronized (n) { n.refused++; } return; }

        var settings = ForceParity.settings(t.planets(), usual ? gravity : null, mu).integrating(set, angle, false);
        var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, 0, 1.3, 0, 0);
        String wrong = null;
        try (var guidance = new RustGuidance(elsewhere == null ? null : elsewhere.in(), laws.stream().map(Both::rust).toList(), first, changes, engines, impulses, SAMPLES)) {
            Scene scene = new Scene(t.ctx(), ForceParity.earth, t.planets()).with(new RustManeuvers.Law(0, Rotation.IDENTITY));
            Watched got = RustEvents.propagate(scene, settings.with(List.of(RustForces.More.of(guidance, forces.stream().map(ForceParity.Both::rust).toList()))), List.of(job),
                List.of(Stream.concat(maneuvers.stream().map(ManeuverParity.Both::rust), prompting.stream()).toList()), asked.stream().map(EventParity.Asked::rust).toList(), dates);
            double[] last = got.result().last()[0];
            if (error != null) { if (!Double.isNaN(last[0])) wrong = ": only Orekit fails"; }
            else if (Double.isNaN(last[0])) wrong = ": only Rust fails";
            else {
                AngularCoordinates[] turned = guidance.attitudes();
                List<Event> a = EventParity.settle(log), b = EventParity.settle(got.events());
                if (!a.equals(b)) wrong = EventParity.describe(a, b);
                for (int k = SAMPLES; k >= 0; k--) {
                    // a propagation that stops may not reach a date
                    if (states[k] == null) continue;
                    double[] s = k == SAMPLES ? last : got.result().sampled()[0][k];
                    if (!same(attitudes[k], AttitudeParity.values(turned[k]))) wrong = ", attitude " + k + "\n  java=" + Arrays.toString(attitudes[k]) + "\n  rust=" + turned[k].getRotation().getQ0() + " " + Arrays.toString(AttitudeParity.values(turned[k]));
                    if (!same(states[k], s)) wrong = ", state " + k + "\n  java=" + Arrays.toString(states[k]) + "\n  rust=" + Arrays.toString(s);
                }
            }
        }
        synchronized (n) {
            n.cases++;
            if (back) n.backward++;
            if (error != null) n.failed++;
            n.changes += Math.max(0, seen[0] - 1);
            n.events += log.size();
            n.maneuvers += maneuvers.size() + prompting.size();
            if (wrong != null || EventParity.ONE >= 0) {
                String text = "case " + (number.get() == null ? i : number.get()) + ", " + set + " " + angle + " for " + length + " s, laws " + laws.stream().map(Both::name).toList() + " from " + first + " " + about + ", forces " + forces.stream().map(f -> f.name() + " " + f.java().getClass().getSimpleName()).toList()
                    + ", " + maneuvers.size() + " manoeuvres, detectors " + asked.stream().map(EventParity.Asked::kind).toList() + (prompted ? " with impulses at " + prompts.keySet() : "") + wrong + (error == null ? "" : " (" + error + ")");
                if (wrong != null && n.bad++ == 0) n.first = text;
                if (EventParity.VERBOSE || EventParity.ONE >= 0) System.out.println(text);
            }
        }
    }

    /** Makes laws in frames of a tree for one propagation. */
    interface Elsewhere {
        Both law(ForceParity.Around around);
        RustGuidance.In in();
        /** A date that is wanted, where some of these laws fail, or null. */
        default AbsoluteDate failing() { return null; }

        /** An engine that burns while a detector is positive, in the attitude of a law of its own. */
        default void engine(SplittableRandom r, EventParity.Asked a, List<ForceParity.Both> forces, Map<Integer, Provider> own, ForceParity.Around around) {
            var p = ForceParity.thrust(r);
            Both law = law(around);
            own.put(forces.size(), law.rust);
            forces.add(new ForceParity.Both("in another attitude while " + a.kind(), RustForces.Force.engine(RustForces.Trigger.during(a.rust()), p.rust(), null), new Maneuver(law.java, new IntervalEventTrigger<>(ForceParity.java(a)), p.java())));
        }

        /** An impulse at a date in the attitude of a law of its own. */
        default void impulse(SplittableRandom r, AbsoluteDate date, List<ManeuverParity.Both> all, Map<Integer, Provider> own, ForceParity.Around around) {
            Vector3D change = ManeuverParity.vector(r).scalarMultiply(Math.pow(10, 2 * r.nextDouble() - 1));
            var cost = Control3DVectorCostType.values()[r.nextInt(3)];
            Both law = law(around);
            own.put((int) all.stream().filter(m -> m.burn() == null).count(), law.rust);
            all.add(new ManeuverParity.Both(RustManeuvers.Maneuver.impulse(date, change, 300, RustManeuvers.Law.SATELLITE, cost), null, new ImpulseManeuver(new DateDetector(date), law.java, ManeuverParity.limited(change, 200), 300, cost)));
        }
    }

    /** Local axes along motions that do not define them all: straight up, also over the pole, and exactly above the equator. Orekit then ends, and so must this; the last orbit has all axes. */
    static void axes(EventParity.Tools t) throws Exception {
        AbsoluteDate start = ForceParity.DATE, end = start.shiftedBy(600);
        double[][] motions = {{8e6, 0, 0, 3000, 0, 0}, {0, 0, 8e6, 0, 0, 3000}, {8e6, 0, 0, 0, 7100, 0}, {5e6, 6e6, 1e6, -4000, 3000, 5000}};
        int failed = 0, bad = 0;
        for (double[] m : motions) for (LOFType type : LOFType.values()) {
            var o = new CartesianOrbit(new PVCoordinates(new Vector3D(m[0], m[1], m[2]), new Vector3D(m[3], m[4], m[5])), GCRF, start, EventParity.MU);
            double[][] tol = {{10, 10, 10, 1e-2, 1e-2, 1e-2, 1e-3}, new double[7]};
            double[] x = {Double.NaN}, y = {Double.NaN};
            var law = new LofOffset(GCRF, type);
            try {
                var p = PropagationParity.java(o, tol, null, null);
                p.setAttitudeProvider(law);
                SpacecraftState s = p.propagate(end);
                x = EstimationParity.join(ManeuverParity.result(s), AttitudeParity.values(s.getAttitude().getOrientation()));
            } catch (RuntimeException e) { failed++; }
            try (var guidance = new RustGuidance(Provider.of(Law.local(type, law.getOffset())), 0)) {
                Scene scene = new Scene(t.ctx(), ForceParity.earth, t.planets()).with(new RustManeuvers.Law(0, Rotation.IDENTITY));
                double[] last = RustEvents.propagate(scene, ForceParity.settings(t.planets(), null, EventParity.MU).with(List.of(RustForces.More.of(guidance, List.of()))),
                    List.of(new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, 0, 1.3, 0, 0)), List.of(List.of()), List.of(), List.of()).result().last()[0];
                if (!Double.isNaN(last[0])) y = EstimationParity.join(last, AttitudeParity.values(guidance.attitudes()[0]));
            }
            if (x.length != y.length || !same(x, y)) { if (bad++ == 0) System.out.println("  first: " + type + " " + Arrays.toString(m) + "\n  java=" + Arrays.toString(x) + "\n  rust=" + Arrays.toString(y)); }
        }
        ForceParity.failures += bad;
        System.out.printf("%-4s laws along local axes: %d motions (%d without such axes), %d differ%n", bad == 0 ? "PASS" : "FAIL", motions.length * LOFType.values().length, failed, bad);
    }

    private static boolean same(double[] a, double[] b) { return IntStream.range(0, a.length).allMatch(k -> MathParity.same(a[k], b[k])); }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 1000, only = EventParity.ONE;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        if (args.length > 2) MODE = Integer.parseInt(args[2]);
        ForceParity.compare((ctx, planets, field, gravity) -> {
            Count[] counts = Stream.generate(Count::new).limit(MODES.length + 1).toArray(Count[]::new);
            var tools = new EventParity.Tools(ctx, planets, List.of());
            // says which propagation does not end
            Map<Integer, Long> running = new java.util.concurrent.ConcurrentHashMap<>();
            Thread watch = new Thread(() -> {
                try { while (true) { Thread.sleep(20_000); running.forEach((i, t) -> { if (System.nanoTime() - t > 20e9) System.out.println("case " + i + " still runs"); }); } } catch (InterruptedException e) { }
            });
            watch.setDaemon(true);
            watch.start();
            // some more in which detectors give impulses
            IntStream.range(only < 0 ? 0 : only, only < 0 ? cases + cases / 5 : only + 1).parallel().forEach(i -> {
                running.put(i, System.nanoTime());
                try { one(tools, field, gravity, i, i >= cases, 9_000_011L * i + 1_000_000_007L * series, counts); }
                catch (Exception | Error e) { synchronized (counts[0]) { if (counts[0].bad++ == 0) { counts[0].first = "case " + i + ": " + e; e.printStackTrace(); } } }
                finally { running.remove(i); }
            });
            for (int m = 0; m <= MODES.length; m++) {
                Count n = counts[m];
                ForceParity.failures += n.bad;
                System.out.printf("%-4s %s: %,d propagations (%,d backward, %,d failed, %,d without motion of the nadir and %,d with too many steps or impulses left out) with %,d changes of the law, %,d manoeuvres and %,d events, %,d propagations differ%n%s", n.bad == 0 ? "PASS" : "FAIL", (m < MODES.length ? MODES[m] : "impulses at events"),
                    n.cases, n.backward, n.failed, n.refused, n.long_, n.changes, n.maneuvers, n.events, n.bad, n.bad == 0 ? "" : "  first: " + n.first + "\n");
            }
            if (only < 0) axes(tools);
        });
    }
}
