package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.ConcurrentSkipListMap;
import java.util.concurrent.atomic.AtomicLong;
import java.util.function.Supplier;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.*;
import org.hipparchus.ode.events.Action;
import org.hipparchus.ode.nonstiff.ClassicalRungeKuttaIntegrator;
import org.orekit.attitudes.AttitudeProvider;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.empirical.ParametricAcceleration;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.Frame;
import org.orekit.gnss.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.models.earth.atmosphere.NRLMSISE00;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.propagation.analytical.tle.generation.FixedPointTleGenerationAlgorithm;
import org.orekit.propagation.conversion.*;
import org.orekit.propagation.events.EventDetector;
import org.orekit.propagation.events.handlers.EventHandler;
import org.orekit.propagation.numerical.GLONASSNumericalPropagatorBuilder;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/**
 * Compares the builders of propagators with Orekit, bit for bit: names, order, values, references, scales, limits and selection of all parameters, before and after they are changed, copies, new orbits and dates, laws, masses and
 * impulses, and the propagators that come out with any numbers, which then do what {@link PropagatorParity} and its companions ask of propagators. Arguments: the number of cases of each kind, a number for other random cases, the
 * beginnings of the kinds or "all", and what the propagators do: CALLS, STEPS, EVENTS, DATA or MATRICES. -Dcase=7 runs only that case.
 *
 * Not compared, since Orekit's objects share what those of the port do not: a propagator after later changes of its builder, a numerical, averaged or navigation builder after changes of its copy, and what averaged forces of bodies and of
 * sunlight or drag do after another propagator of the same builder went somewhere (F430). A case ends where Orekit goes on with a position or velocity that is not a number, or with an orbit of no size, after which burns got both
 * a start and a middle to look for, and where a navigation message without a date ends with a NullPointerException.
 */
public final class PropagatorBuilderParity {
    static final String ALL = "KEPLER,BROUWER,ECKSTEIN,TLE,NAVIGATION,SBAS,GLONASS,NUMERICAL,MEAN,STORED,INTEGRATED_GLONASS";
    static final Map<String, AtomicLong> DONE = new ConcurrentSkipListMap<>();
    /** Solid tides, and these with ocean tides, for both sides. */
    record Tides(RustTides rust, NormalizedSphericalHarmonicsProvider solid, NormalizedSphericalHarmonicsProvider ocean) { }
    static List<Tides> tides;

    static void count(String what) { DONE.computeIfAbsent(what, k -> new AtomicLong()).incrementAndGet(); }

    /** One builder of Orekit and what is done to it. */
    static final class Work {
        final Script s;
        final SplittableRandom r;
        final Kind kind;
        final AbsoluteDate at;
        final List<AbstractPropagatorBuilder<?, ?, ?>> earlier = new ArrayList<>();
        AbstractPropagatorBuilder<?, ?, ?> b;
        /** Whether Orekit has refused to select what does not go together, after which its parameters are no longer joined as they were. */
        boolean over;
        /** Whether Orekit's averaged forces keep what the first propagation has decided: how many terms count for the attraction of a body, and how many points for drag and sunlight. */
        boolean once;
        /** Whether its attitudes come from a table. */
        boolean bare;
        /** Copies in Orekit share forces and their parameters, and all of a navigation satellite. */
        final boolean apart;

        Work(Script s, Kind kind, AbsoluteDate at) { this.s = s; r = s.r; this.kind = kind; this.at = at; apart = kind != Kind.NUMERICAL && kind != Kind.MEAN && kind != Kind.NAVIGATION; }

        List<ParameterDriver> drivers() {
            List<ParameterDriver> all = new ArrayList<>(b.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers());
            all.addAll(b.getPropagationParametersDrivers().getDrivers());
            return all;
        }

        /** Something whose numbers are known only when Orekit comes to it. */
        void later(String what, int number, Supplier<Map.Entry<long[], Runnable>> make) {
            int k = s.code.size();
            s.add(what, new long[0], () -> {
                var made = make.get();
                s.code.set(k, RustEvents.code(number, made.getKey()));
                s.log.mark(1000 + number);
                // the numbers of these have another meaning there
                long before = s.refused;
                s.attempt(100 + number, made.getValue());
                if (over) { s.log.mark(-1); s.p = null; }
                count("order " + number + (s.refused > before ? " refused" : " done"));
            });
        }
        void order(String what, int number, long[] code, Runnable run) { later(what, number, () -> Map.entry(code, run)); }

        void tell() {
            order("parameters", 0, new long[0], () -> {
                b.getOrbitalStateFactory().getOrbitalParametersDrivers().getDrivers().forEach(d -> Builders.driver(s.log, d));
                s.log.mark(-7);
                b.getPropagationParametersDrivers().getDrivers().forEach(d -> Builders.driver(s.log, d));
                AbsoluteDate date = b.getOrbitalStateFactory().getDate();
                s.log.mark(date == null ? 0 : 1);
                if (date != null) s.log.date(date);
                s.log.numbers(b.getOrbitalStateFactory().getMu(), b.getMass());
                s.log.numbers(b.getSelectedNormalizedParameters());
            });
            if (kind == Kind.TLE) order("two-line elements", 14, new long[0], () -> {
                TLE t = (TLE) b.getOrbitalStateFactory().createFromDrivers();
                s.log.numbers(t.getMeanMotion(), t.getE(), t.getI(), t.getPerigeeArgument(), t.getRaan(), t.getMeanAnomaly(), t.getBStar());
                s.log.mark(t.getElementNumber()); s.log.mark(t.getRevolutionNumberAtEpoch()); s.log.date(t.getDate());
            });
        }

        /** Another value, normalized value, reference, scale, selection or limit of any parameter. */
        void change(int property) {
            long own = r.nextLong();
            later("change of " + List.of("value", "normalized value", "reference", "scale", "selection", "lower limit", "upper limit").get(property), 1, () -> {
                var q = new SplittableRandom(own);
                var all = drivers();
                // those of the propagation as often as those of the orbit
                ParameterDriver any = all.get(all.size() > 6 && q.nextBoolean() ? q.nextInt(6, all.size()) : q.nextInt(6));
                // forces, their centre and copies of a builder can have different limits for the same attraction
                ParameterDriver usual = (kind == Kind.NUMERICAL || kind == Kind.MEAN) && q.nextInt(3) == 0 ? all.stream().filter(o -> o.getName().equals(NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT)).findFirst().orElse(any) : any;
                ParameterDriver d = burning && q.nextInt(4) > 0 ? all.stream().filter(o -> DATED.stream().anyMatch(o.getName()::endsWith)).skip(q.nextInt(4)).findFirst().orElse(usual) : usual;
                double near = d.getValue() + d.getScale() * q.nextDouble(-3, 3);
                double x = switch (property) {
                    case 0, 2 -> near; case 1 -> q.nextInt(burning ? 2 : 12) == 0 ? 1e4 * q.nextDouble(-1, 1) : q.nextDouble(-3, 3); case 3 -> q.nextInt(8) == 0 ? 0 : d.getScale() * q.nextDouble(-2, 2);
                    case 4 -> q.nextInt(2); default -> near;
                };
                long[] end = new long[0];
                if (property == 4 && x == 1) {
                    String all4 = "_START_STOP_MEDIAN_DURATION", whole = d.getName(), last = whole.substring(whole.lastIndexOf('_') + 1), prefix = whole.substring(0, whole.length() - last.length());
                    var others = all4.contains(last) && whole.contains("_") ? last.startsWith("ST") ? List.of("MEDIAN", "DURATION") : List.of("START", "STOP") : List.<String>of();
                    over = all.stream().anyMatch(o -> o.isSelected() && others.stream().anyMatch(e -> o.getName().equals(prefix + e)));
                    // the builder is of no use after that, and so it gets numbers that are too many
                    if (over) { end = RustEvents.code(-1, numbers(new double[99])); count("selected both"); }
                }
                if (EventParity.ONE >= 0) System.out.println("  " + d.getName() + " = " + d.getValue() + " gets " + x);
                return Map.entry(RustEvents.code(d.getName().chars().boxed().toList(), property, x, end), () -> { Builders.change(d, property, x); s.log.mark(1); });
            });
        }

        /** Numbers for the selected parameters, sometimes one too many or too few. */
        double[] numbers(SplittableRandom q) {
            double size = Math.pow(10, q.nextDouble(-3, 0.5));
            double[] x = Arrays.stream(b.getSelectedNormalizedParameters()).map(v -> v + size * q.nextDouble(-1, 1)).toArray();
            return q.nextInt(12) == 0 ? Arrays.copyOf(x, Math.max(0, x.length + (q.nextBoolean() ? 1 : -1))) : x;
        }
        static long[] numbers(double[] x) { return x == null ? RustEvents.code(0) : RustEvents.code(1, x.length, x); }
        /** Navigation messages that got no date have no frame either, and so nothing can be done with them. */
        <T> T dated(Supplier<T> run) {
            try { return run.get(); } catch (NullPointerException e) {
                if (kind != Kind.NAVIGATION || b.getOrbitalStateFactory().getDate() != null) throw e;
                count("navigation without a date");
                throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "no date");
            }
        }
        Propagator build(double[] x) {
            Propagator p = dated(() -> x == null ? b.buildPropagator() : b.buildPropagator(x));
            // the port refuses to begin with states that are not numbers
            // or with an orbit of no size, on which the velocity is infinite
            if (!kind.integrates() && kind != Kind.STORED) {
                Vector3D first = Script.numbers(p.getInitialState().getPosition());
                if (first.getNorm() == 0) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "no size");
            }
            return p;
        }

        /** A propagator that is not kept. */
        void go() {
            long own = r.nextLong();
            AbsoluteDate to = at.shiftedBy(r.nextDouble(-0.3, 0.3) * s.span);
            later("a propagator to " + to, 6, () -> {
                var q = new SplittableRandom(own);
                double[] x = q.nextBoolean() ? null : numbers(q);
                // these forces belong to all propagators of the builder, while those of the port share nothing: such a propagator only begins
                AbsoluteDate end = once ? b.getOrbitalStateFactory().getDate() : to;
                return Map.entry(RustEvents.code(numbers(x), end), () -> {
                    Propagator p = build(x);
                    if (!(p instanceof org.orekit.propagation.integration.AbstractIntegratedPropagator)) p.getMultiplexer().add(Script.watch(false));
                    SpacecraftState e = p.propagate(end);
                    Script.numbers(e.getPosition());
                    s.log.mark(1);
                    s.log.state(e);
                });
            });
        }

        void act() {
            switch (r.nextInt(17)) {
                case 0, 1, 2 -> change(r.nextInt(2));
                case 3, 4 -> change(4);
                case 5, 6 -> { change(2 + r.nextInt(5)); }
                case 7 -> {
                    int f = r.nextInt(3);
                    AbsoluteDate date = at.shiftedBy(r.nextInt(3) == 0 ? 0 : r.nextDouble(-1e4, 1e4));
                    Orbit near = PropagatorParity.orbit(r, kind == Kind.STORED || kind == Kind.NAVIGATION ? Kind.KEPLER : kind == Kind.TLE ? Kind.ECKSTEIN_HECHLER : kind, date, s.world.frames().getFirst());
                    if (kind == Kind.NAVIGATION && r.nextInt(4) > 0) near = new KeplerianOrbit(2.65e7 * r.nextDouble(0.9, 1.1), r.nextDouble(0, 0.05), r.nextDouble(0.1, 1.5), r.nextDouble(6), r.nextDouble(6), r.nextDouble(6), PositionAngleType.MEAN, s.world.frames().getFirst(), date, near.getMu());
                    Orbit there = new CartesianOrbit(near.getPVCoordinates(), s.world.frames().get(f), date, r.nextInt(3) == 0 ? near.getMu() * r.nextDouble(0.9999, 1.0001) : near.getMu());
                    Made m = PropagatorParity.made(r, there, PropagatorParity.type(r, there), r.nextInt(3) == 0);
                    if (b(DSSTPropagatorBuilder.class)) {
                        boolean mean = r.nextBoolean();
                        order("new mean elements " + mean + " " + m.orbit() + " in " + f, 3, RustEvents.code(m.code(), f, date, mean), () -> { ((DSSTPropagatorBuilder) b).resetOrbit(m.orbit(), mean ? PropagationType.MEAN : PropagationType.OSCULATING); s.log.mark(1); });
                    } else order("new orbit " + m.orbit() + " in " + f, 2, RustEvents.code(m.code(), f, date), () -> { dated(() -> { b.resetOrbit(m.orbit()); return 0; }); s.log.mark(1); });
                }
                case 8, 9 -> { order("copy", 4, new long[0], () -> { var old = b; b = (AbstractPropagatorBuilder<?, ?, ?>) b.clone(); earlier.add(old); s.log.mark(1); }); copies++; }
                case 10 -> { if (copies > 0 && apart) { copies--; order("back to the one before the copy", 5, new long[0], () -> { if (!earlier.isEmpty()) b = earlier.removeLast(); }); } else order("the same again", 13, new long[0], () -> { }); }
                case 11 -> go();
                case 12 -> { if (bare || s.derives && kind == Kind.NUMERICAL) return; var law = law(); order("law " + law.name(), 7, law.rust().code(), () -> b.setAttitudeProvider(limited(law.java()))); return; }
                case 13 -> { double mass = r.nextDouble(1, 5000); order("mass " + mass, 8, RustEvents.code(mass), () -> b.setMass(mass)); }
                case 14 -> { if (r.nextInt(3) > 0) return; order("nothing selected", 9, new long[0], () -> b.deselectDynamicParameters()); }
                case 15 -> { AbsoluteDate date = at.shiftedBy(r.nextDouble(-1e4, 1e4)); order("date " + date, 10, RustEvents.code(date), () -> b.getOrbitalStateFactory().setDate(date)); }
                default -> { if (!impulse()) return; }
            }
            tell();
        }
        private int copies;
        private boolean b(Class<?> type) { return kind == Kind.MEAN && type == DSSTPropagatorBuilder.class; }

        GuidanceParity.Both law() { return GuidanceParity.law(r, at, 1e4, s.frame); }
        AttitudeProvider limited(AttitudeProvider law) { return kind == Kind.NUMERICAL ? GuidanceParity.limited(law) : law; }

        /** A reference for drawing an impulse target before the builder has made an orbit. */
        Orbit reference() {
            return new KeplerianOrbit(7e6, 0, 0, 0, 0, 0, PositionAngleType.MEAN, s.world.frames().getFirst(), at, PropagatorParity.MU);
        }

        /** Impulses of the builder, where the port can look at the states. Navigation satellites take none in Orekit. */
        boolean impulse() {
            if (kind.integrates() || kind == Kind.STORED || s.f != 0 && s.f != 2) return false;
            if (r.nextInt(6) == 0) { order("no impulses", 12, new long[0], () -> { if (b instanceof AbstractAnalyticalPropagatorBuilder<?, ?, ?> a) a.clearImpulseManeuvers(); }); return true; }
            var seen = new EventParity.Satellite(s.f == 2 ? EventParity.Motion.TLE : EventParity.Motion.KEPLER, null, null);
            AbsoluteDate to = at.shiftedBy(r.nextDouble(-1, 1) * 2e4);
            Orbit near = AimParity.on ? reference() : null;
            ImpulseParity.Tied t;
            do t = ImpulseParity.tied(r, s.frame, 4.5, seen, List.of(), at, to, List.of("node", "apside", "date", "date", "dates", "latitude", "altitude").get(r.nextInt(7)), near); while (t.how() != 3);
            var tied = t;
            order("impulse at " + tied.kind(), 11, RustEvents.code(tied.rust()), () -> {
                int[] met = {0}, asked = {0};
                EventHandler handler = (x, d, increasing) -> {
                    if (++met[0] > 100) throw new ManeuverParity.Endless();
                    var response = tied.asked().response();
                    return response == RustEvents.Response.STOP || response == (increasing ? RustEvents.Response.STOP_ON_INCREASING : RustEvents.Response.STOP_ON_DECREASING) ? Action.STOP : Action.CONTINUE;
                };
                EventDetector d = PropagatorEventParity.moving(FreeEventParity.patient(tied.asked().both().java().apply(handler)), () -> { if (++asked[0] > 60_000) throw new ManeuverParity.Endless(); });
                ((AbstractAnalyticalPropagatorBuilder<?, ?, ?>) b).addImpulseManeuver(new ImpulseManeuver(d, tied.law() == null ? null : tied.law().java(), tied.size(), tied.isp(), tied.cost()));
            });
            return true;
        }

        /** Something is done, and then the propagator is made with which the script goes on. */
        void run() {
            tell();
            for (int k = r.nextInt(10); k > 0; k--) act();
            int k = s.code.size();
            long own = r.nextLong();
            s.add("the propagator", new long[0], () -> {
                var q = new SplittableRandom(own);
                double[] x = q.nextInt(3) == 0 ? null : numbers(q);
                s.code.set(k, RustEvents.code(-1, numbers(x)));
                s.ahead = kind.ordinal() <= Kind.TLE.ordinal();
                s.p = null;
                s.attempt(-1, () -> s.p = build(x));
                s.ends = !kind.integrates();
                count(kind + (s.p == null ? " refused" : " built"));
                // Orekit still tells handlers that a propagation begins, and the port refuses it before that
                if (s.p != null && kind.integrates() && motionless(s.p.getInitialState())) { count("velocity not a number"); s.p = null; }
            });
        }
    }

    /** Whether the velocity of a state is not a number, or cannot be found from a mean argument. */
    static boolean motionless(SpacecraftState x) { try { return x.getVelocity().isNaN(); } catch (OrekitException e) { return true; } }

    static AbsoluteDate make(Script s, Kind kind, GNSSOrbitalElements<?> message, Arena arena, List<AutoCloseable> open, int i) {
        return switch (kind) {
            case SBAS, GLONASS, INTEGRATED_GLONASS -> sent(s, kind, i);
            default -> { Work w = begin(s, kind, message, arena, open); w.run(); yield w.at; }
        };
    }

    /** The first order, which makes the builder. */
    static void first(Work w, String what, long[] code, Supplier<AbstractPropagatorBuilder<?, ?, ?>> java) {
        Script s = w.s;
        s.add(what, RustEvents.code(15, w.kind, code), () -> s.attempt(-1, () -> {
            w.b = java.get();
            // very short steps would take for ever
            w.b.setAttitudeProvider(w.limited(w.b.getAttitudeProvider()));
            // it gets its own when the builder is ready
            s.p = new KeplerianPropagator(w.reference());
            s.log.mark(1);
        }));
    }

    /** What Rust reads to make a factory. */
    static long[] factory(Made m, PositionAngleType angle, int f, AbsoluteDate at, double position) { return RustEvents.code(m.code(), PropagatorParity.ANGLES.indexOf(angle), f, at, position); }

    static IntegratorParity.Settings steps(SplittableRandom r, Kind kind) {
        var method = IntegratorParity.Method.draw(r, kind);
        double dp = r.nextBoolean() ? 0.1 : 10;
        boolean mean = kind == Kind.MEAN;
        return new IntegratorParity.Settings(method, mean ? 100 : 0.001, mean ? 5 * 86400 : 1000, r.nextInt(3), dp, dp * 1e-3, 1e-3);
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    static Work begin(Script s, Kind kind, GNSSOrbitalElements<?> message, Arena arena, List<AutoCloseable> open) {
        SplittableRandom r = s.r;
        World w = s.world;
        TimeScale utc = TimeScalesFactory.getUTC();
        PositionAngleType angle = PropagatorParity.ANGLES.get(r.nextInt(3));
        double position = Math.pow(10, r.nextDouble(-2, 3));
        s.span = 2e4;
        switch (kind) {
            case KEPLER, BROUWER_LYDDANE, ECKSTEIN_HECHLER -> {
                int f = s.f = r.nextInt(3);
                Frame frame = s.frame = w.frames().get(f);
                AbsoluteDate at = AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * r.nextDouble(-900, 11000));
                Orbit o = PropagatorParity.orbit(r, kind, at, frame);
                Made m = PropagatorParity.made(r, o, PropagatorParity.type(r, o), r.nextInt(3) == 0);
                double[] c = PropagatorParity.C;
                double radius = PropagatorParity.RADIUS, mu = PropagatorParity.MU, m2 = r.nextBoolean() ? 0 : Math.pow(10, -15 + 3 * r.nextDouble());
                Work work = new Work(s, kind, at);
                first(work, kind + " in " + frame + " of " + m.orbit() + " with " + angle + " and " + position, RustEvents.code(factory(m, angle, f, at, position), radius, mu, c[0], c[1], c[2], c[3], c[4], m2), () -> {
                    var factory = OrbitFactoryParity.factory(m.orbit(), position, angle);
                    return switch (kind) {
                        case KEPLER -> new KeplerianPropagatorBuilder(factory);
                        case BROUWER_LYDDANE -> new BrouwerLyddanePropagatorBuilder(factory, radius, mu, TideSystem(), c[0], c[1], c[2], c[3], m2);
                        default -> new EcksteinHechlerPropagatorBuilder(factory, radius, mu, TideSystem(), c[0], c[1], c[2], c[3], c[4]);
                    };
                });
                return work;
            }
            case TLE -> {
                s.f = 2;
                s.frame = w.frames().get(2);
                TLE tle = Satellites.random(1 + r.nextInt(7), r, utc, AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * r.nextDouble(-900, 11000)));
                RustTles tles = new RustTles(w.ctx(), List.of(tle));
                open.add(tles);
                Work work = new Work(s, kind, tle.getDate());
                first(work, "TLE " + tle, RustEvents.code(tles.handle.address(), 2), () -> new TLEPropagatorBuilder(DataContext.getDefault(),
                    new FixedPointTleGenerationAlgorithm(tle, FixedPointTleGenerationAlgorithm.EPSILON_DEFAULT, FixedPointTleGenerationAlgorithm.MAX_ITERATIONS_DEFAULT, FixedPointTleGenerationAlgorithm.SCALE_DEFAULT, utc, s.frame),
                    org.orekit.attitudes.FrameAlignedProvider.of(s.frame)));
                return work;
            }
            case NAVIGATION -> {
                int f = s.f = r.nextInt(2);
                s.frame = w.frames().get(f);
                boolean blank = r.nextInt(12) == 0;
                RustGnssFactory rust = new RustGnssFactory(w.ctx(), message, f == 1, blank);
                open.add(rust);
                Work work = new Work(s, kind, message.getDate());
                first(work, "navigation " + message.getClass().getSimpleName() + (blank ? " without a date" : "") + " in " + s.frame, RustEvents.code(f, rust.handle.address()),
                    () -> {
                        var factory = GnssFitParity.factory(message, s.frame, blank);
                        // without this Orekit has no derivatives and so cannot take another state, see F299
                        if (factory instanceof org.orekit.propagation.analytical.gnss.data.AbstractNavigationMessageFactory<?> f1) f1.setTransmissionTime(message.getTimeOfEphemeris());
                        return new GNSSPropagatorBuilder(factory);
                    });
                return work;
            }
            case STORED -> {
                AbsoluteDate at = ForceParity.DATE.shiftedBy(r.nextDouble(0, 1e6));
                s.frame = w.frames().getFirst();
                boolean own = s.bare = r.nextInt(4) == 0;
                StoredParity.Pair p;
                do p = StoredParity.table(r, at, PropagatorParity.SETS.get(r.nextInt(4)), own, null); while (p.rust() == null);
                open.add(p.rust());
                var pair = p;
                AbsoluteDate[] span = p.rust().span();
                s.span = span[1].durationFrom(span[0]);
                var state = p.states().getFirst();
                Work work = new Work(s, kind, span[0].shiftedBy(r.nextDouble() * s.span));
                work.bare = own;
                boolean usual = !own && r.nextBoolean();
                GuidanceParity.Both law = own || usual ? null : work.law();
                first(work, p.what(), RustEvents.code(p.rust().handle.address(), code(p.rows().getFirst()), state.getDate(), 0, !own, own ? new long[0] : usual ? RustGuidance.Provider.of(RustAttitudes.Law.fixed(org.hipparchus.geometry.euclidean.threed.Rotation.IDENTITY)).code() : law.rust().code()),
                    () -> usual ? new EphemerisPropagatorBuilder(pair.states(), pair.between()) : new EphemerisPropagatorBuilder(pair.states(), pair.between(), own ? null : law.java()));
                return work;
            }
            case MEAN -> {
                AbsoluteDate at = ForceParity.DATE.shiftedBy(r.nextDouble(0, 1e6));
                s.frame = w.frames().getFirst();
                s.span = 2 * 86400;
                String name = PropagatorParity.AVERAGED.get(r.nextInt(PropagatorParity.AVERAGED.size()));
                Orbit o = MeanElementsParity.orbit(MeanElementsParity.random(r, at));
                PropagationType given = PropagationType.values()[r.nextInt(2)], wanted = PropagationType.values()[r.nextInt(2)];
                var job = MeanElementsParity.job(r, MeanElementsParity.random(r, at), 1, new double[2][7], name);
                s.header = RustEvents.code(2, w.averaged().settings(name).elements(given, wanted).write(arena).address(), RustMeanElements.writeJobs(arena, List.of(job)).address());
                Work work = new Work(s, kind, at);
                var steps = steps(r, kind);
                if (s.derives) for (var f : w.averaged().models(name, job)) for (var d : f.getParametersDrivers()) if (RustMeanElements.parameter(d.getName()) != null)
                    s.parameters.put(d.getName(), new PropagatorMatricesParity.Known(0, RustMeanElements.parameter(d.getName())));
                Made m = PropagatorParity.made(r, o, OrbitParamsType.EQUINOCTIAL, r.nextInt(3) == 0);
                first(work, "mean elements from " + given + " to " + wanted + " with " + name + " by " + steps + " of " + m.orbit(), RustEvents.code(factory(m, angle, 0, at, position), steps.code()), () -> {
                    var b = new DSSTPropagatorBuilder(new EquinoctialOrbitFactory((EquinoctialOrbit) OrbitParamsType.EQUINOCTIAL.convertType(m.orbit()), position, angle), patient(steps.builder(), PATIENCE), wanted, given);
                    for (var model : w.averaged().models(name, job)) {
                        b.addForceModel(model);
                        work.once |= model instanceof org.orekit.propagation.semianalytical.dsst.forces.DSSTThirdBody || model instanceof org.orekit.propagation.semianalytical.dsst.forces.AbstractGaussianContribution;
                    }
                    return b;
                });
                return work;
            }
            default -> { return numerical(s, arena, angle, position); }
        }
    }

    private static org.orekit.forces.gravity.potential.TideSystem TideSystem() { return org.orekit.forces.gravity.potential.TideSystem.UNKNOWN; }

    /** An orbit as it was made. */
    static long[] code(RustInterpolation.Row row) {
        long[] start = RustEvents.code(PropagatorParity.SETS.indexOf(row.type()), PropagatorParity.ANGLES.indexOf(row.angle()), row.mu());
        if (row.fromPlace()) return RustEvents.code(start, 2, row.place().getPosition(), row.place().getVelocity(), row.place().getAcceleration());
        return row.rates() == null ? RustEvents.code(start, 0, row.values()) : RustEvents.code(start, 1, row.values(), row.rates());
    }

    /** What the names of the parameters of an engine or an empirical acceleration begin with. */
    static String prefix(ForceModel f) { return prefix(f.getParametersDrivers()); }
    static String prefix(List<ParameterDriver> all) {
        if (all.isEmpty()) return "";
        String name = all.getFirst().getName();
        for (String end : List.of("[0]", " γ", "thrust magnitude", "TX scale factor", "thrust")) if (name.endsWith(end)) return name.substring(0, name.length() - end.length());
        return "";
    }
    static List<List<Integer>> names(List<ForceModel> all) {
        return all.stream().map(f -> prefix(f).chars().boxed().toList()).toList();
    }

    /** With all kinds of forces but those that change their parameters on the way. */
    static Work numerical(Script s, Arena arena, PositionAngleType angle, double position) {
        SplittableRandom r = s.r;
        World w = s.world;
        AbsoluteDate at = ForceParity.DATE.shiftedBy(r.nextDouble(0, 1e6));
        double length = (r.nextBoolean() ? 1 : -1) * r.nextDouble(500, 8000);
        s.frame = w.frames().getFirst();
        s.span = 6000;
        var o = PropagationParity.orbit(r, at, EventParity.MU * (r.nextBoolean() ? 1 : r.nextDouble(0.99999, 1.00001)));
        var steps = steps(r, Kind.NUMERICAL);
        Frame itrf = ForceParity.earth.getBodyFrame();
        List<ForceModel> usual = new ArrayList<>(), more = new ArrayList<>(), burns = new ArrayList<>();
        List<RustForces.Force> rust = new ArrayList<>();
        boolean field = r.nextInt(3) == 0, relativity = r.nextInt(4) == 0, light = r.nextInt(4) == 0, drag = r.nextInt(4) == 0;
        var tide = r.nextInt(4) == 0 ? tides.get(r.nextInt(tides.size())) : null;
        double mu = EventParity.MU * (r.nextBoolean() ? 1 : 1 + 1e-6);
        EnumSet<RustEphemeris.Body> bodies = EnumSet.noneOf(RustEphemeris.Body.class);
        for (var b : List.of(RustEphemeris.Body.SUN, RustEphemeris.Body.MOON, RustEphemeris.Body.JUPITER)) if (r.nextInt(4) == 0) bodies.add(b);
        double area = light ? r.nextDouble(1, 30) : 0, wide = drag ? r.nextDouble(1, 30) : 0;
        var job = new RustPropagation.Job(at, o.getPVCoordinates(), 500, new double[2][7], at, area, 1.3, wide, 2.2);
        // for matrices the forces must know the law too, and each parameter has one column
        GuidanceParity.Both simple = s.derives ? PropagatorMatricesParity.law(r) : null;
        var names = new ForcePartialsParity.Names();
        for (String k : IntStream.range(0, r.nextInt(3)).mapToObj(k -> ForceParity.KINDS.get(r.nextInt(ForceParity.KINDS.size()))).filter(k -> !k.endsWith("one after the other") && !k.equals("drag that changes")).toList()) {
            var f = PropagatorParity.force(k, r, new ForceParity.Around(o, at, length));
            if (s.derives) names.add(more.size(), f.java());
            rust.add(f.rust());
            more.add(f.java());
            count("force " + k);
        }
        if (r.nextInt(4) == 0 || burning) {
            // an engine whose dates are parameters too
            AbsoluteDate date = at.shiftedBy(length * r.nextDouble(-0.1, 0.9)), other;
            double seconds = Math.abs(length) * r.nextDouble(-0.5, 0.5);
            other = date.shiftedBy(seconds);
            var push = ForceParity.thrust(r);
            rust.add(RustForces.Force.engine(seconds >= 0 ? RustForces.Trigger.dates(date, other) : RustForces.Trigger.dates(other, date), push.rust(), null));
            more.add(new org.orekit.forces.maneuvers.Maneuver(null, new org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers(prefix(push.java().getParametersDrivers()), date, seconds), push.java()));
            if (s.derives) names.add(more.size() - 1, more.getLast());
            count("force engine between dates");
        }
        // a thrust in any direction is given to the port as if it had begun so
        for (var f : more) for (var d : f.getParametersDrivers()) if (d.getName().endsWith("thrust alpha") || d.getName().endsWith("thrust declination") || d.getName().endsWith("thrust magnitude")) d.setReferenceValue(d.getValue());
        List<ManeuverParity.Both> maneuvers = r.nextInt(3) == 0 ? ManeuverParity.draw(r, r.nextInt(100), at, length, s.derives ? simple.java() : null, ForceParity.earth, o.getKeplerianPeriod(), 200) : List.of();
        for (var m : maneuvers) if (m.burn() != null) {
            if (s.derives) for (var d : ((org.orekit.forces.maneuvers.Maneuver) m.burn()).getPropulsionModel().getParametersDrivers()) names.add(d, d.getName().endsWith("thrust") ? RustPartials.Parameter.thrust(burns.size()) : RustPartials.Parameter.flow(burns.size()));
            burns.add(m.burn());
        }
        var settings = new RustPropagation.Settings(field ? w.gravity() : null, w.planets(), bodies, relativity, ForceParity.rustWeather, 4, mu, ForceParity.RADIUS, ForceParity.FLATTENING, 0.001, 1000, false, 1, tide == null ? null : tide.rust)
            .with(List.of(s.derives ? RustForces.More.of(RustManeuvers.Law.of(simple.java()), rust) : RustForces.More.of(rust)));
        MemorySegment there = arena.allocate(RustPropagation.JOB, 8);
        RustPropagation.write(arena, job, there);
        s.header = RustEvents.code(1, RustPropagation.write(arena, settings).address(), there.address(), maneuvers.size(), RustManeuvers.write(arena, List.of(maneuvers.stream().map(m -> s.derives && PropagatorParity.own(m) ? m.rust().inOwnAttitude() : m.rust()).toList())).address());
        if (field) usual.add(new HolmesFeatherstoneAttractionModel(itrf, w.field()));
        for (var b : bodies) { usual.add(new ThirdBodyAttraction(CelestialBodyFactory.getBody(b.name().charAt(0) + b.name().substring(1).toLowerCase()))); }
        if (relativity) usual.add(new Relativity(mu));
        var sun = CelestialBodyFactory.getSun();
        if (light) usual.add(new SolarRadiationPressure(sun, ForceParity.earth, new IsotropicRadiationSingleCoefficient(area, 1.3)));
        if (drag) usual.add(new DragForce(new NRLMSISE00(ForceParity.weather, sun, ForceParity.earth), new IsotropicDragBuilder(wide).addDragCoeff(2.2).build()));
        if (tide != null) { usual.add(new HolmesFeatherstoneAttractionModel(itrf, tide.solid)); if (tide.ocean != null) usual.add(new HolmesFeatherstoneAttractionModel(itrf, tide.ocean)); }
        for (var f : usual) count("force " + f.getClass().getSimpleName());
        if (s.derives) {
            names.add(new NewtonianAttraction(mu).getParametersDrivers().getFirst(), RustPartials.Parameter.CENTRAL_ATTRACTION);
            for (var f : usual) for (var d : f.getParametersDrivers()) {
                var id = ForcePartialsParity.Names.shared(d.getName());
                names.add(d, id != null ? id : RustPartials.Parameter.attraction(RustEphemeris.Body.JUPITER));
            }
            PropagatorMatricesParity.name(s, names, 0);
        }
        Made m = PropagatorParity.made(r, o, PropagatorParity.type(r, o), r.nextInt(3) == 0);
        Work work = new Work(s, Kind.NUMERICAL, at);
        String what = Stream.of(usual, more, burns).flatMap(List::stream).map(f -> f.getClass().getSimpleName() + " " + prefix(f)).toList() + " and " + maneuvers.size() + " manoeuvres by " + steps + " of " + m.orbit() + " " + angle;
        first(work, "numerical with " + what, RustEvents.code(factory(m, angle, 0, at, position), steps.code(), names(more), names(burns)), () -> {
            var b = new NumericalPropagatorBuilder(OrbitFactoryParity.factory(m.orbit(), position, angle), patient(steps.builder(), 100_000));
            for (var f : more) if (f instanceof ParametricAcceleration) f.init(new SpacecraftState(o), at);
            Stream.of(usual, more, burns).flatMap(List::stream).forEach(b::addForceModel);
            for (var one : maneuvers) if (one.impulse() instanceof ImpulseManeuver impulse) b.addImpulseManeuver(impulse);
            return b;
        });
        if (s.derives) work.order("law " + simple.name(), 7, simple.rust().code(), () -> work.b.setAttitudeProvider(work.limited(simple.java())));
        return work;
    }

    /** With the fourth argument BURNS all numerical propagation has an engine whose dates are changed most of all. */
    private static boolean burning;
    private static final List<String> DATED = List.of("_START", "_STOP", "_MEDIAN", "_DURATION");

    /** How many slopes there may be in a propagation of mean elements; -Dpatience=100000 needs more memory. */
    private static final int PATIENCE = Integer.getInteger("patience", 10_000);

    /** The same integrators, which give up after so many slopes: those that run away from their end (F459) go on until Orekit has no memory left for the terms of all steps. */
    static ODEIntegratorBuilder patient(ODEIntegratorBuilder of, int slopes) {
        return new ODEIntegratorBuilder() {
            private ODEIntegrator patient(ODEIntegrator i) { if (i instanceof AbstractIntegrator a) a.setMaxEvaluations(slopes); return i; }
            @Override public ODEIntegrator buildIntegrator(Orbit o, OrbitParamsType set, PositionAngleType angle) { return patient(of.buildIntegrator(o, set, angle)); }
            @Override public ODEIntegrator buildIntegrator(Orbit o, OrbitParamsType set) { return patient(of.buildIntegrator(o, set)); }
            @Override public ODEIntegrator buildIntegrator(AbsolutePVCoordinates pv) { return patient(of.buildIntegrator(pv)); }
        };
    }

    /** Whether the search for the semi-major axis in `GLONASSAnalyticalPropagator.computeSma` ends within 100000 rounds, for all revolutions of ten days around the almanac's date. */
    static boolean ends(GLONASSAlmanac x) {
        double e = x.getE(), open = 1 - e * e, along = 1 + e * Math.cos(x.getPa()), si = Math.sin(64.8 / 180 * Math.PI + x.getDeltaI());
        double sum = (2 - 2.5 * si * si) * open * Math.sqrt(open) / (along * along) + along * along * along / open;
        for (int w = -25; w <= 25; w++) {
            double period = 40544 + x.getDeltaT() + (2 * w + 1) * x.getDeltaTDot(), t = period, last = 0;
            for (int k = 0;; k++) {
                if (k == 100000) return false;
                double a = Math.cbrt(3.986004418e14 * t * t / (4 * Math.PI * Math.PI)), f = 6378136.0 / (a * open);
                if (Math.abs(a - last) <= 0.01 || Double.isNaN(a)) break;
                t = period / (1 - 1.5 * 1.08262575e-3 * f * f * sum);
                last = a;
            }
        }
        return true;
    }

    /**
     * Satellites whose messages give all but the settings, some of which stay as they are at first. In Orekit the usual law stays aligned with EME2000 for another frame of the states; in the port, whose laws are those of
     * the frame of the states, the builder gets that frame at once, so that Orekit is told the law that fits it.
     */
    static AbsoluteDate sent(Script s, Kind kind, int i) {
        SplittableRandom r = s.r;
        World w = s.world;
        int f = r.nextInt(3);
        boolean turned = r.nextBoolean(), heavy = r.nextBoolean(), framed = r.nextInt(3) > 0;
        s.f = framed ? f : 1;
        Frame frame = s.frame = w.frames().get(s.f), itrf = w.frames().get(PropagatorParity.GROUND);
        double mass = r.nextDouble(1, 5000);
        AbsoluteDate day = new AbsoluteDate(r.nextInt(1998, 2040), r.nextInt(1, 13), r.nextInt(1, 29), 21, 0, 0.0, TimeScalesFactory.getUTC()).shiftedBy(900 * r.nextInt(96));
        GLONASSAlmanac almanac = kind == Kind.GLONASS ? AlmanacParity.almanac(r, i + 1) : null;
        while (almanac != null && !ends(almanac)) { count("almanacs for which neither side ends (F460), drawn again"); almanac = AlmanacParity.almanac(r, i + 1); }
        AbsoluteDate at = almanac != null ? almanac.getDate() : day;
        s.span = kind == Kind.INTEGRATED_GLONASS ? 9000 : 2e4;
        GuidanceParity.Both law = GuidanceParity.law(r, at, 1e4, frame);
        long[] start = RustEvents.code(15, kind, 1, framed ? RustEvents.code(1, f) : RustEvents.code(0), turned ? RustEvents.code(1, law.rust()) : RustEvents.code(0), heavy ? RustEvents.code(1, mass) : RustEvents.code(0));
        String what = kind + " in " + s.f + " " + framed + ", " + (turned ? law.name() : "usual law") + ", mass " + heavy;
        if (kind == Kind.GLONASS) {
            GLONASSAlmanac given = almanac;
            s.add(what, RustEvents.code(start, PropagatorParity.GROUND, RustAlmanacs.code(given)), () -> s.attempt(-1, () -> {
                var b = new GLONASSAnalyticalPropagatorBuilder(given).ecef(itrf);
                if (framed) b.eci(frame);
                if (turned) b.attitudeProvider(law.java()); else if (framed) b.attitudeProvider(org.orekit.attitudes.FrameAlignedProvider.of(frame));
                if (heavy) b.mass(mass);
                s.p = b.build();
                count(kind + " built");
            }));
            return at;
        }
        double[] x = new double[9];
        Vector3D p = AttitudeParity.vector(r).normalize().scalarMultiply(kind == Kind.SBAS ? 4.2e7 : 2.55e7), v = kind == Kind.SBAS ? PropagatorParity.vector(r, 100) : p.orthogonal().scalarMultiply(3950 + r.nextDouble(-10, 10)),
            a = r.nextInt(3) == 0 ? Vector3D.ZERO : PropagatorParity.vector(r, kind == Kind.SBAS ? 1e-3 : 3e-6);
        for (int k = 0; k < 3; k++) { x[k] = p.toArray()[k]; x[3 + k] = v.toArray()[k]; x[6 + k] = a.toArray()[k]; }
        double time = 900 * r.nextInt(96);
        if (kind == Kind.SBAS) {
            boolean other = r.nextBoolean();
            double mu = PropagatorParity.MU;
            s.add(what + ", mu " + other, RustEvents.code(start, PropagatorParity.GROUND, at, time, x, other ? RustEvents.code(1, mu) : RustEvents.code(0)), () -> s.attempt(-1, () -> {
                var m = new SBASNavigationMessage();
                m.setX(x[0]); m.setY(x[1]); m.setZ(x[2]); m.setXDot(x[3]); m.setYDot(x[4]); m.setZDot(x[5]); m.setXDotDot(x[6]); m.setYDotDot(x[7]); m.setZDotDot(x[8]);
                m.setDate(at);
                var b = new SBASPropagatorBuilder(m).ecef(itrf);
                if (framed) b.eci(frame);
                if (turned) b.attitudeProvider(law.java()); else if (framed) b.attitudeProvider(org.orekit.attitudes.FrameAlignedProvider.of(frame));
                if (heavy) b.mass(mass);
                if (other) b.mu(mu);
                s.p = b.build();
                count(kind + " built");
            }));
            return at;
        }
        double step = new double[] {60, 30, 450, 77.7}[r.nextInt(4)];
        boolean accelerations = r.nextBoolean();
        s.add(what + ", accelerations " + accelerations + " " + (a.getNorm() > 0), RustEvents.code(start, w.pz90(), at, time, x, step, CelestialBodyFactory.getMoon().getGM(), CelestialBodyFactory.getSun().getGM(), accelerations), () -> s.attempt(-1, () -> {
            var m = new GLONASSFdmaNavigationMessage();
            m.setDate(at); m.setTime(time);
            m.setX(x[0]); m.setY(x[1]); m.setZ(x[2]); m.setXDot(x[3]); m.setYDot(x[4]); m.setZDot(x[5]); m.setXDotDot(x[6]); m.setYDotDot(x[7]); m.setZDotDot(x[8]);
            var b = new GLONASSNumericalPropagatorBuilder(new ClassicalRungeKuttaIntegrator(step), m, accelerations, w.glonass());
            if (framed) b.eci(frame);
            if (turned) b.attitudeProvider(law.java()); else if (framed) b.attitudeProvider(org.orekit.attitudes.FrameAlignedProvider.of(frame));
            if (heavy) b.mass(mass);
            s.p = b.build();
            count(kind + " built");
        }));
        return at;
    }

    public static void main(String[] args) throws Exception {
        String cases = args.length > 0 ? args[0] : "400", series = args.length > 1 ? args[1] : "0", kinds = args.length > 2 && !args[2].equals("all") ? args[2] : ALL;
        Focus focus = args.length > 3 && !args[3].equals("BURNS") ? Focus.valueOf(args[3]) : Focus.CALLS;
        burning = args.length > 3 && args[3].equals("BURNS");
        PropagatorParity.making = PropagatorBuilderParity::make;
        if (args.length == 0) PropagatorParity.fewer = 10;
        Setup.orekitData();
        var exact = new TidesParity.Exact(false);
        var itrf = exact.itrf;
        byte[] file = Files.readAllBytes(Setup.orekitData().resolve("fes2004_Cnm-Snm.dat"));
        double ae = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, mu = Constants.EIGEN5C_EARTH_MU;
        var solid = new RustTides.Solid(true, true);
        var ocean = new RustTides.Ocean(file, 6, 6, true);
        try (var few = new RustTides(ae, mu, solid, null); var all = new RustTides(ae, mu, solid, ocean)) {
            tides = List.of(new Tides(few, exact.solid(ae, mu, solid), null), new Tides(all, exact.solid(ae, mu, solid), exact.ocean(ae, mu, 6, 6, true, DataContext.getDefault().getGravityFields())));
            PropagatorParity.told = () -> DONE.entrySet().stream().map(e -> e.getKey() + ": " + e.getValue()).collect(Collectors.joining("; "));
            PropagatorParity.compare(new String[] {cases, series, kinds}, focus);
        }
    }
}
