package org.orekit.rust;

import java.lang.foreign.Arena;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.analytical.intelsat.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares the one interface of all propagators with Orekit's, bit for bit: the same calls one after the other on both sides, as propagations from anywhere to anywhere, new initial states, other laws, positions
 * in other frames, and what the last propagation leaves. Every number of every state is compared, and which calls fail.
 * Arguments: cases of each kind, a number for other random cases, and the start of the names of the kinds; -Dcase=7 runs only that case and tells what differs.
 */
public final class PropagatorParity {
    static final double MU = AnalyticalParity.MU, RADIUS = AnalyticalParity.RADIUS;
    static final double[] C = AnalyticalParity.C;
    static final List<OrbitParamsType> SETS = List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL);
    static final List<PositionAngleType> ANGLES = List.of(PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE);
    static final int GROUND = 3;

    enum Kind { KEPLER, BROUWER_LYDDANE, ECKSTEIN_HECHLER, TLE, NAVIGATION, SBAS, GLONASS, INTELSAT }

    /** What both sides share. The frames have the same numbers there: GCRF, EME2000, TEME, ITRF. */
    record World(RustContext ctx, RustFrameTree tree, RustEphemeris planets, List<Frame> frames) {
        long[] rust(long[] orders) { return RustPropagator.run(ctx, tree, planets, GROUND, ForceParity.earth, orders); }
    }

    /** What happened on the side of Orekit. */
    static final class Log {
        final Longs all = new Longs();
        void mark(long what) { all.add(what); }
        void numbers(double... x) { for (double d : x) all.add(Double.doubleToRawLongBits(d)); }
        void vectors(Vector3D... v) { for (Vector3D x : v) numbers(x.toArray()); }
        void date(AbsoluteDate d) { all.add(d.getSeconds()); all.add(d.getAttoSeconds()); }

        private void named(TreeMap<String, double[]> values) {
            mark(values.size());
            values.forEach((name, x) -> { name.chars().forEach(this::mark); numbers(x); });
        }

        void state(SpacecraftState s) {
            date(s.getDate());
            if (s.isOrbitDefined()) {
                Orbit o = s.getOrbit();
                PositionAngleType kind = o instanceof PositionAngleBased<?> p ? p.getCachedPositionAngleType() : null;
                double[] values = new double[6], rates = new double[6];
                o.getType().mapOrbitToArray(o, kind, values, rates);
                mark(SETS.indexOf(o.getType()));
                mark(kind == null ? -1 : ANGLES.indexOf(kind));
                numbers(values); numbers(rates); numbers(o.getMu());
            } else mark(-1);
            PVCoordinates pv = s.getPVCoordinates();
            vectors(pv.getPosition(), pv.getVelocity(), pv.getAcceleration());
            numbers(RustGuidance.numbers(s.getAttitude().withReferenceFrame(s.getFrame()).getOrientation()));
            numbers(s.getMass(), s.getMassRate());
            var data = new TreeMap<String, double[]>();
            for (var e : s.getAdditionalDataValues().getData()) data.put(e.getKey(), (double[]) e.getValue());
            named(data);
            var rates = new TreeMap<String, double[]>();
            for (var e : s.getAdditionalStatesDerivatives().getData()) rates.put(e.getKey(), e.getValue());
            named(rates);
        }
    }

    /** One propagator with what is done to it, for both sides. */
    static final class Script {
        final World world;
        final SplittableRandom r;
        final List<long[]> code = new ArrayList<>();
        final List<Runnable> java = new ArrayList<>();
        final List<String> story = new ArrayList<>();
        /** Where the numbers of each order begin. */
        final List<Integer> from = new ArrayList<>();
        final Log log = new Log();
        /** Whether Orekit gave up only because it could not compute the rate of an attitude that it does not need; what comes then cannot be compared. */
        boolean stopped;
        Propagator p;
        SpacecraftState latest;
        Frame frame;

        final Kind kind;
        Script(World world, SplittableRandom r, Kind kind) { this.world = world; this.r = r; this.kind = kind; }

        void add(String what, long[] orders, Runnable run) { story.add(what); code.add(orders); java.add(run); }

        /** Orekit's exceptions are the errors of the port. */
        void attempt(int number, Runnable run) {
            int before = log.all.size();
            try { run.run(); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) {
                // what handlers saw stays
                if (number != 8) log.all.cut(before);
                log.mark(-1);
                stopped |= kind == Kind.NAVIGATION && number == 3 && e.getMessage().contains("is larger than the maximum");
                if (EventParity.ONE >= 0) { System.out.println("  Orekit: " + e.getMessage()); for (var t : e.getStackTrace()) if (t.getClassName().startsWith("org.orekit")) System.out.println("    > " + t); }
            }
        }

        void order(String what, int number, long[] orders, Runnable run) { add(what, RustEvents.code(number, orders), () -> { log.mark(1000 + number); attempt(number, run); }); }

        void went(SpacecraftState s) { log.mark(1); log.state(s); latest = s; }

        void propagate(AbsoluteDate target) { order("to " + target, 0, RustEvents.code(target), () -> went(p.propagate(target))); }
        void propagate(AbsoluteDate start, AbsoluteDate target) { order("from " + start + " to " + target, 1, RustEvents.code(start, target), () -> went(p.propagate(start, target))); }
        void initial() { order("initial state", 2, new long[0], () -> went(p.getInitialState())); }
        void position(AbsoluteDate d, int f) { order("position in " + f + " at " + d, 4, RustEvents.code(d, f), () -> log.vectors(p.getPosition(d, world.frames.get(f)))); }
        void velocity(AbsoluteDate d, int f) {
            order("velocity in " + f + " at " + d, 5, RustEvents.code(d, f), () -> { PVCoordinates pv = p.getPVCoordinates(d, world.frames.get(f)); log.vectors(pv.getPosition(), pv.getVelocity()); });
        }
        void law(GuidanceParity.Both law) { order("law " + law.name(), 6, law.rust().code(), () -> p.setAttitudeProvider(law.java())); }
        void ephemeris() {
            order("ephemeris", 7, new long[0], () -> {
                BoundedPropagator b = p.getEphemerisGenerator().getGeneratedEphemeris();
                log.date(b.getMinDate()); log.date(b.getMaxDate());
                p = b;
            });
        }
        void reset(Start s) { order("reset " + s.what, 3, s.code, () -> { SpacecraftState x = s.java.apply(latest); if (x != null) { p.resetInitialState(x); log.mark(1); } }); }

        /** Runs both sides; the first difference, or null. */
        String compare(Count n) {
            int done = 0;
            for (Runnable x : java) {
                from.add(log.all.size());
                x.run();
                if (stopped) { log.all.cut(from.getLast()); break; }
                done++;
                if (p == null) break;
            }
            long[] want = log.all.array(), got = world.rust(code.stream().limit(done).flatMapToLong(Arrays::stream).toArray());
            synchronized (n) { n.values += want.length; n.cases++; if (stopped) n.stopped++; for (long x : want) if (x == -1) n.refused++; }
            if (got == null) return "Rust does not understand the orders";
            for (int i = 0; i < Math.max(want.length, got.length); i++) {
                if (i < want.length && i < got.length && (want[i] == got[i] || Double.isNaN(Double.longBitsToDouble(want[i])) && Double.isNaN(Double.longBitsToDouble(got[i])))) continue;
                int k = 0;
                while (k + 1 < from.size() && from.get(k + 1) <= i) k++;
                if (EventParity.ONE >= 0) for (int j = from.get(k); j < Math.max(want.length, got.length) && j < from.get(k) + 45; j++) System.out.println("  " + (j - from.get(k)) + ": " + text(want, j) + " " + text(got, j));
                return story.subList(0, k + 1) + ", number " + (i - from.get(k)) + ": java=" + text(want, i) + " rust=" + text(got, i) + " (" + want.length + " and " + got.length + " numbers)";
            }
            return null;
        }
    }

    static String text(long[] all, int i) { return i >= all.length ? "nothing" : Math.abs(all[i]) < 1L << 40 ? "" + all[i] : "" + Double.longBitsToDouble(all[i]); }

    /** Another state for a propagator: made from the latest one, or new. */
    record Start(String what, long[] code, UnaryOperator<SpacecraftState> java) { }

    static final class Count { long cases, values, refused, stopped, bad; String first; }

    /** Orbits as both sides make them. */
    record Made(long[] code, Orbit orbit) { }

    /** The same orbit in other variables, made anew from the numbers: from its elements, with their rates, or from position, velocity and acceleration. */
    static Made made(SplittableRandom r, Orbit o, OrbitParamsType type, boolean pushed) {
        // Orekit has no circular elements of an orbit exactly against the turn of the Earth in the plane of the equator: what it makes is not a number, or fails
        try {
            Made m = make(r, o, type, pushed);
            if (!Double.isNaN(m.orbit.getPosition().getX())) return m;
        } catch (OrekitException | OrekitIllegalArgumentException e) { }
        return make(r, o, OrbitParamsType.CARTESIAN, true);
    }

    private static Made make(SplittableRandom r, Orbit o, OrbitParamsType type, boolean pushed) {
        int how = pushed ? r.nextInt(3) : r.nextInt(5) == 0 ? 2 : 0;
        PositionAngleType angle = o.getE() >= 1 ? PositionAngleType.MEAN : ANGLES.get(r.nextInt(3));
        double mu = o.getMu();
        Frame f = o.getFrame();
        long[] start = RustEvents.code(SETS.indexOf(type), ANGLES.indexOf(angle), mu, how);
        if (how == 2) {
            Vector3D q = o.getPosition(), a = pushed ? new Vector3D(-mu / Math.pow(q.getNorm(), 3), q).add(vector(r, 1e-4)) : Vector3D.ZERO;
            var pv = new TimeStampedPVCoordinates(o.getDate(), q, o.getVelocity(), a);
            Orbit made = switch (type) {
                case CARTESIAN -> new CartesianOrbit(pv, f, mu); case KEPLERIAN -> new KeplerianOrbit(pv, f, mu);
                case CIRCULAR -> new CircularOrbit(pv, f, mu); case EQUINOCTIAL -> new EquinoctialOrbit(pv, f, mu);
            };
            return new Made(RustEvents.code(start, q, o.getVelocity(), a), made);
        }
        double[] values = new double[6], rates = null;
        type.mapOrbitToArray(type.convertType(o), angle, values, null);
        if (how == 1) {
            rates = new double[6];
            type.mapOrbitToArray(type.convertType(o), angle, values, rates);
            for (int i = 0; i < 6; i++) rates[i] *= 1 + 1e-5 * r.nextDouble(-1, 1);
        }
        return new Made(rates == null ? RustEvents.code(start, values) : RustEvents.code(start, values, rates), type.mapArrayToOrbit(values, rates, angle, o.getDate(), mu, f));
    }

    static Vector3D vector(SplittableRandom r, double size) { return new Vector3D(r.nextDouble(-size, size), r.nextDouble(-size, size), r.nextDouble(-size, size)); }

    static OrbitParamsType type(SplittableRandom r, Orbit o) { return o.getA() < 0 || o.getE() >= 1 ? SETS.get(r.nextInt(2)) : o.getI() > 3.14 ? SETS.get(r.nextInt(3)) : SETS.get(r.nextInt(4)); }

    /** An orbit that the model of this kind takes, or nearly. */
    static Orbit orbit(SplittableRandom r, Kind kind, AbsoluteDate date, Frame frame) {
        Orbit o;
        do o = StateChangeParity.orbit(r, StateChangeParity.Model.values()[Math.min(kind.ordinal(), 2)], date); while (Double.isNaN(o.getPosition().getX()));
        return new CartesianOrbit(new TimeStampedPVCoordinates(date, o.getPosition(), o.getVelocity()), frame, o.getMu());
    }

    /** Changes of a state: mass, its rate, numbers with names, their rates, velocity. */
    static Start start(Script s, Kind kind, AbsoluteDate date) {
        SplittableRandom r = s.r;
        Frame frame = s.frame;
        int f = s.world.frames.indexOf(frame);
        boolean fresh = kind.ordinal() < 3 && r.nextBoolean();
        StringBuilder what = new StringBuilder(fresh ? "to a new state" : "to the latest one");
        UnaryOperator<SpacecraftState> java = x -> x;
        List<Object> code = new ArrayList<>(List.of(fresh));
        if (fresh) {
            Orbit o = orbit(r, kind, date, frame);
            Made m = made(r, o, type(r, o), r.nextInt(3) == 0);
            var q = new AngularCoordinates(AttitudeParity.rotation(r), vector(r, 1e-3), r.nextBoolean() ? Vector3D.ZERO : vector(r, 1e-6));
            double mass = r.nextDouble(1, 5000);
            code.addAll(List.of(date, f, m.code, RustGuidance.numbers(q), mass));
            java = x -> new SpacecraftState(m.orbit, new Attitude(date, frame, q)).withMass(mass);
        }
        int changes = r.nextInt(5);
        code.add(changes);
        for (int i = 0; i < changes; i++) {
            UnaryOperator<SpacecraftState> before = java;
            int k = r.nextInt(5);
            code.add(k);
            Function<SpacecraftState, SpacecraftState> then;
            switch (k) {
                case 0 -> { double m = r.nextDouble(1, 3000); code.add(m); then = x -> x.withMass(m); what.append(", mass"); }
                case 1 -> { double m = r.nextDouble(-1, 1); code.add(m); then = x -> x.withMassRate(m); what.append(", mass rate"); }
                case 2, 3 -> {
                    String name = List.of("a", "bc", "def").get(r.nextInt(3));
                    double[] v = r.doubles(r.nextInt(1, 4)).toArray();
                    code.add(name.chars().boxed().toList()); code.add(DoubleStream.of(v).boxed().toList());
                    then = k == 2 ? x -> x.addAdditionalData(name, v) : x -> x.addAdditionalStateDerivative(name, v);
                    what.append(k == 2 ? ", numbers " : ", rates ").append(name);
                }
                default -> {
                    Vector3D dv = vector(r, 10);
                    code.add(dv);
                    then = x -> {
                        PVCoordinates pv = x.getPVCoordinates();
                        var moved = new TimeStampedPVCoordinates(x.getDate(), pv.getPosition(), pv.getVelocity().add(dv), pv.getAcceleration());
                        Orbit o = x.getOrbit(), n = switch (o.getType()) {
                            case CARTESIAN -> new CartesianOrbit(moved, o.getFrame(), o.getMu()); case KEPLERIAN -> new KeplerianOrbit(moved, o.getFrame(), o.getMu());
                            case CIRCULAR -> new CircularOrbit(moved, o.getFrame(), o.getMu()); case EQUINOCTIAL -> new EquinoctialOrbit(moved, o.getFrame(), o.getMu());
                        };
                        return new SpacecraftState(n, x.getAttitude(), x.getMass(), x.getAdditionalDataValues(), x.getAdditionalStatesDerivatives()).withMassRate(x.getMassRate());
                    };
                    what.append(", velocity");
                }
            }
            java = x -> { SpacecraftState b = before.apply(x); return b == null ? null : then.apply(b); };
        }
        return new Start(what.toString(), RustEvents.code(code.toArray()), java);
    }

    static AbsoluteDate date(SplittableRandom r, AbsoluteDate from, double span) {
        return switch (r.nextInt(10)) { case 0 -> from; case 1 -> from.shiftedBy(r.nextDouble(-1e-9, 1e-9)); case 2 -> from.shiftedBy(r.nextDouble(-1, 1)); default -> from.shiftedBy(r.nextDouble(-span, span)); };
    }

    /** The propagator of a case, given to both sides as their first order. */
    static AbsoluteDate make(Script s, Kind kind, GNSSOrbitalElements<?> message, Arena arena, List<AutoCloseable> open, int i) {
        SplittableRandom r = s.r;
        World w = s.world;
        TimeScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * r.nextDouble(-900, 11000));
        double mass = r.nextInt(4) == 0 ? 1000 : r.nextDouble(1, 5000);
        int f = kind == Kind.TLE ? 2 : kind == Kind.NAVIGATION ? r.nextInt(2) : r.nextInt(3);
        Frame frame = s.frame = w.frames.get(f), itrf = w.frames.get(GROUND);
        TLE tle = kind == Kind.TLE ? Satellites.random(1 + r.nextInt(7), r, utc, date) : null;
        GLONASSAlmanac almanac = kind == Kind.GLONASS ? AlmanacParity.almanac(r, i + 1) : null;
        if (tle != null) date = tle.getDate();
        if (message != null) date = message.getDate();
        if (almanac != null) date = almanac.getDate();
        AbsoluteDate at = date;
        GuidanceParity.Both law = GuidanceParity.law(r, at, 1e4, frame);
        Object[] rest;
        Supplier<Propagator> java;
        switch (kind) {
            case KEPLER, BROUWER_LYDDANE, ECKSTEIN_HECHLER -> {
                Orbit o = orbit(r, kind, at, frame);
                Made m = made(r, o, type(r, o), r.nextInt(3) == 0);
                double mu = kind == Kind.KEPLER && r.nextBoolean() ? o.getMu() : MU, m2 = r.nextBoolean() ? 0 : Math.pow(10, -15 + 3 * r.nextDouble());
                rest = new Object[] {at, m.code, RADIUS, mu, C[0], C[1], C[2], C[3], C[4], m2};
                java = () -> switch (kind) {
                    case KEPLER -> new KeplerianPropagator(m.orbit, law.java(), mu, mass);
                    case BROUWER_LYDDANE -> new BrouwerLyddanePropagator(m.orbit, law.java(), mass, RADIUS, MU, C[0], C[1], C[2], C[3], m2);
                    default -> new EcksteinHechlerPropagator(m.orbit, law.java(), mass, RADIUS, MU, C[0], C[1], C[2], C[3], C[4]);
                };
            }
            case TLE -> {
                RustTles tles = new RustTles(w.ctx, List.of(tle));
                open.add(tles);
                rest = new Object[] {tles.handle.address()};
                java = () -> TLEPropagator.selectExtrapolator(tle, law.java(), mass, frame);
            }
            case NAVIGATION -> {
                rest = new Object[] {RustGnss.messages(arena, List.of(message)).address()};
                java = () -> navigation(message, frame, itrf, law.java(), mass);
            }
            case SBAS -> {
                double[] x = new double[9];
                Vector3D p = AttitudeParity.vector(r).normalize().scalarMultiply(4.2e7), v = vector(r, 100), a = r.nextInt(4) == 0 ? Vector3D.ZERO : vector(r, 1e-3);
                for (int k = 0; k < 3; k++) { x[k] = p.toArray()[k]; x[3 + k] = v.toArray()[k]; x[6 + k] = a.toArray()[k]; }
                rest = new Object[] {at, MU, x};
                java = () -> {
                    var m = new SBASNavigationMessage();
                    m.setX(x[0]); m.setY(x[1]); m.setZ(x[2]); m.setXDot(x[3]); m.setYDot(x[4]); m.setZDot(x[5]); m.setXDotDot(x[6]); m.setYDotDot(x[7]); m.setZDotDot(x[8]);
                    m.setDate(at);
                    return new SBASPropagatorBuilder(m).mu(MU).mass(mass).eci(frame).ecef(itrf).attitudeProvider(law.java()).build();
                };
            }
            case GLONASS -> {
                rest = new Object[] {RustAlmanacs.code(almanac)};
                java = () -> new GLONASSAnalyticalPropagatorBuilder(almanac).mass(mass).eci(frame).ecef(itrf).attitudeProvider(law.java()).build();
            }
            default -> {
                double[] x = new double[11];
                double[] size = {360, 0.05, 0.002, 0.05, 0.001, 0.05, 0.001, 0.1, 0.002, 0.1, 0.002};
                for (int k = 0; k < 11; k++) x[k] = AlmanacParity.some(r, size[k]);
                var e = new IntelsatElevenElements(at, x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8], x[9], x[10]);
                rest = new Object[] {at, x};
                java = () -> new IntelsatElevenElementsPropagator(e, frame, itrf, law.java(), mass);
            }
        }
        s.add(kind + " in " + frame + " with " + law.name(), RustEvents.code(kind, f, law.rust(), mass, RustEvents.code(rest)), () -> s.attempt(-1, () -> s.p = java.get()));
        return at;
    }

    @SuppressWarnings("unchecked")
    static <O extends GNSSOrbitalElements<O>> Propagator navigation(GNSSOrbitalElements<?> m, Frame inertial, Frame itrf, AttitudeProvider law, double mass) {
        return new GNSSPropagator<>((O) m, inertial, itrf, law, mass) {
            // Orekit goes on with states that are not numbers where its search for the elements fails
            @Override public Orbit propagateOrbit(AbsoluteDate date) {
                Orbit o = super.propagateOrbit(date);
                if (Double.isNaN(o.getPVCoordinates().getPosition().getX())) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "no elements for the new state");
                return o;
            }
        };
    }

    static void one(World w, Kind kind, SplittableRandom r, GNSSOrbitalElements<?> message, int i, boolean handlers, Count n) throws Exception {
        Script s = new Script(w, r, kind);
        List<AutoCloseable> open = new ArrayList<>();
        try (Arena arena = Arena.ofConfined()) {
            AbsoluteDate at = make(s, kind, message, arena, open, i), last = at;
            double span = r.nextInt(4) == 0 ? 1e6 : 2e4;
            int orders = r.nextInt(1, handlers ? 6 : 12), added[] = new int[1];
            var company = new StepHandlerParity.Company(s.log);
            for (int k = 0; k < orders; k++) switch (handlers ? 14 + r.nextInt(5) : r.nextInt(14)) {
                case 14 -> { s.reset(start(s, kind, date(r, last, span))); }
                case 15 -> { if (r.nextInt(3) == 0) s.ephemeris(); else s.initial(); }
                case 16, 17 -> { AbsoluteDate from = last; last = date(r, last, span); StepHandlerParity.with(s, company, null, from, last, span / 25, added); }
                case 18 -> { AbsoluteDate a = date(r, at, span); last = date(r, a, span); StepHandlerParity.with(s, company, a, a, last, span / 25, added); }
                case 0, 1, 2, 3 -> { last = date(r, last, span); s.propagate(last); }
                case 4, 5 -> { AbsoluteDate a = r.nextInt(30) == 0 ? AbsoluteDate.PAST_INFINITY : date(r, at, span); last = date(r, a.isInfinite() ? at : a, span); s.propagate(a, last); }
                case 6, 7 -> s.initial();
                case 8, 9 -> { s.reset(start(s, kind, date(r, last, span))); if (r.nextBoolean()) s.initial(); }
                case 10 -> s.position(last = date(r, last, span), r.nextInt(4));
                case 11 -> s.velocity(last = date(r, last, span), r.nextInt(4));
                case 12 -> s.law(GuidanceParity.law(r, last, span, s.frame));
                default -> s.ephemeris();
            }
            String differs = s.compare(n);
            if (differs != null) synchronized (n) { if (Boolean.getBoolean("all")) System.out.println("case " + i + ": " + differs); if (n.bad++ == 0) n.first = "case " + i + ": " + differs; }
        } finally { for (AutoCloseable x : open) x.close(); }
    }

    public static void main(String[] args) throws Exception { compare(args, false); }

    /** With handlers of steps or without. */
    static void compare(String[] args, boolean handlers) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 3000, only = EventParity.ONE;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        ForceParity.compare((ctx, planets, field, gravity) -> {
            Frame gcrf = FramesFactory.getGCRF(), itrf = ForceParity.earth.getBodyFrame();
            GnssParity.itrf = itrf;
            StateChangeParity.gcrf = gcrf;
            AbsoluteDate j2000 = AbsoluteDate.J2000_EPOCH;
            try (RustFrameTree tree = new RustFrameTree(ctx); RustEphemeris bodies = new RustEphemeris(Setup.ephemeris(Setup.orekitData()), EnumSet.allOf(RustEphemeris.Body.class), j2000.shiftedBy(-1100 * 86400.0), j2000.shiftedBy(18000 * 86400.0))) {
                tree.earth(ctx, RustEarthFrames.Name.EME2000.ordinal()); tree.teme(); tree.earth(ctx, RustEarthFrames.Name.ITRF.ordinal());
                World w = new World(ctx, tree, bodies, List.of(gcrf, FramesFactory.getEME2000(), EventParity.exact(FramesFactory.getTEME()), itrf));
                for (Kind kind : Kind.values()) {
                    if (args.length > 2 && !kind.name().startsWith(args[2])) continue;
                    Count n = new Count();
                    // these come from one common source of random numbers
                    List<GNSSOrbitalElements<?>> messages = kind != Kind.NAVIGATION ? null : IntStream.range(0, cases).<GNSSOrbitalElements<?>>mapToObj(i -> GnssParity.random(i % 5, i % 3 == 0)).toList();
                    IntStream.range(only < 0 ? 0 : only, only < 0 ? cases : only + 1).parallel().forEach(i -> {
                        try { one(w, kind, new SplittableRandom(1_000_003L * kind.ordinal() + i + 1_000_000_007L * series), messages == null ? null : messages.get(i), i, handlers, n); }
                        catch (Exception | Error e) { synchronized (n) { if (n.bad++ == 0) { n.first = "case " + i + ": " + e; e.printStackTrace(); } } }
                    });
                    ForceParity.failures += n.bad;
                    System.out.printf("%-4s %s: %,d propagators, %,d values (%,d calls refused by both, %,d propagators only up to a failure of Orekit), %,d propagators differ%n%s", n.bad == 0 ? "PASS" : "FAIL", kind, n.cases, n.values, n.refused, n.stopped, n.bad,
                        n.bad == 0 ? "" : "  first: " + n.first + "\n");
                }
            }
        });
    }

    /** Numbers one after the other. */
    static final class Longs {
        private long[] all = new long[1024];
        private int n;
        void add(long x) { if (n == all.length) all = Arrays.copyOf(all, 2 * n); all[n++] = x; }
        int size() { return n; }
        void cut(int size) { n = size; }
        long[] array() { return Arrays.copyOf(all, n); }
    }
}
