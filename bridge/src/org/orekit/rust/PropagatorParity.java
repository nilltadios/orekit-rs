package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.exception.LocalizedCoreFormats;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.attitudes.*;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.empirical.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.analytical.intelsat.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.integration.*;
import org.orekit.propagation.numerical.*;
import org.orekit.propagation.sampling.*;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.DSSTTesseral;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares the one interface of all propagators with Orekit's, bit for bit: the same calls one after the other on both sides, as propagations from anywhere to anywhere, new initial states, other laws, positions
 * in other frames, and what the last propagation leaves. Every number of every state is compared, and which calls fail.
 * Arguments: cases of each kind, a number for other random cases (from 10 on mean elements begin with steps of odd lengths, from 20 on propagators that integrate keep their way more often, and events change numbers on ephemerides of the others, from 30 on numerical ones begin low in the atmosphere, from 40 on the sizes of impulses at events are found from the state, from 5000 on
 * these also have low satellites, forces of light and tables of attitudes with missing numbers more often), and the starts of the names of the kinds with commas between them; -Dcase=7 runs only that case and tells what differs.
 */
public final class PropagatorParity {
    static final double MU = AnalyticalParity.MU, RADIUS = AnalyticalParity.RADIUS;
    static final double[] C = AnalyticalParity.C;
    static final List<OrbitParamsType> SETS = List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL);
    static final List<PositionAngleType> ANGLES = List.of(PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE);
    static final int GROUND = 3;
    /** Whether mean elements begin with steps of odd lengths, after which more last steps miss their end by a rounding error. */
    static boolean odd;
    /** Whether numerical propagators begin with a perigee of 60 to 140 km and drag, which has no value further down. */
    static boolean low;
    /** Whether the way is kept most of the time and then looked at. */
    static boolean kept;
    /** Whether handlers of steps look at the way that was kept, up to the date of an event. */
    static boolean looked;
    /** Whether propagators that integrate do so by any method. */
    static boolean methods;
    /** What makes the propagator instead, if there is something. */
    static Making making;
    interface Making { AbsoluteDate make(Script s, Kind kind, GNSSOrbitalElements<?> message, Arena arena, List<AutoCloseable> open, int i); }
    /** Whether tables of attitudes have many rates that are no numbers, and satellites are often so low that light behind the Earth is no number either. */
    static boolean gaps;
    private static final List<String> LIGHT = List.of("sunlight with a cone", "sunlight with other bodies", "sunlight with the Moon's ellipsoid", "ECOM2");

    enum Kind { KEPLER, BROUWER_LYDDANE, ECKSTEIN_HECHLER, TLE, NAVIGATION, SBAS, GLONASS, INTELSAT, NUMERICAL, MEAN, STORED, ADAPTED, FREE, INTEGRATED_GLONASS;
        boolean integrates() { return this == NUMERICAL || this == MEAN || ordinal() >= FREE.ordinal(); }
        /** Whether new states for it may be any others, and not only changed ones. */
        boolean open() { return ordinal() < 3 || integrates(); }
    }

    /** What both sides share. The frames have the same numbers there: GCRF, EME2000, TEME, ITRF. */
    record World(RustContext ctx, RustFrameTree tree, RustEphemeris planets, List<Frame> frames, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, MeanElementsParity.World averaged,
            List<LocalFramesParity.Pair> anywhere, List<Integer> numbers, RustEphemeris near, DataContext glonass, int pz90) {
        long[] rust(long[] orders) { return RustPropagator.run(ctx, tree, planets, GROUND, ForceParity.earth, orders); }
    }

    /** What happened on the side of Orekit. */
    static final class Log {
        final Longs all = new Longs();
        void mark(long what) { all.add(what); }
        /** What failed, by the place where it is marked. */
        final TreeMap<Integer, String> errors = new TreeMap<>();
        /** Where an integration was to start at an infinite date, for which the port has an error of its own. Orekit ends somewhere on the way. */
        final Set<Integer> endless = new HashSet<>();
        void failed(Throwable e) {
            // states that are not numbers are refused by the port alone
            errors.put(all.size(), Script.NOT_NUMBERS.equals(e.getMessage()) ? RustErrors.line(new IllegalStateException()) : RustErrors.line(e));
            mark(-1);
        }
        void cut(int size) { all.cut(size); errors.tailMap(size, true).clear(); }
        void numbers(double... x) { for (double d : x) all.add(Double.doubleToRawLongBits(d)); }
        void vectors(Vector3D... v) { for (Vector3D x : v) numbers(x.toArray()); }
        void date(AbsoluteDate d) { all.add(d.getSeconds()); all.add(d.getAttoSeconds()); }
        /** Where handlers first heard that a propagation begins though the forces give no acceleration that is a number, which the port refuses before that; or -1. */
        int lost = -1;
        void begins(SpacecraftState s) {
            if (lost < 0 && s.getPVCoordinates().getAcceleration().isNaN() && StackWalker.getInstance().walk(x -> x.anyMatch(f -> f.getClassName().endsWith(".AbstractIntegratedPropagator")))) lost = all.size();
        }

        private void named(TreeMap<String, double[]> values) {
            mark(values.size());
            values.forEach((name, x) -> { name.chars().forEach(this::mark); numbers(x); });
        }

        /** Whether a state was seen that is too far away for its law. */
        boolean overflown;
        void state(SpacecraftState s) {
            // a way of less than a nanosecond, followed for up to a second beyond its end, leads so far that some laws overflow in Orekit, which the port calls a failure; or the orbit shrinks to nothing
            double far = s.getPosition().getNorm();
            overflown |= (far > 1e40 || far == 0) && Double.isNaN(s.getAttitude().getRotation().getQ0());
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
        /** What Rust reads before the orders: where the forces of a numerical propagation are. */
        long[] header = {0};
        /** The way of the latest propagation of a propagator that integrates, if it was wanted. */
        EphemerisGenerator way;
        final List<long[]> code = new ArrayList<>();
        final List<Runnable> java = new ArrayList<>();
        final List<String> story = new ArrayList<>();
        /** Where the numbers of each order begin. */
        final List<Integer> from = new ArrayList<>();
        final Log log = new Log();
        /** Whether Orekit gave up only because it could not compute the rate of an attitude that it does not need; what comes then cannot be compared. */
        boolean stopped;
        /** Whether numbers are computed on the way, and by how many. */
        boolean data;
        int extras;
        /** Up to here they say nothing when they begin: the port asks the parts of a joined propagator less often. */
        int quiet;
        Propagator p;
        SpacecraftState latest;
        Frame frame;

        /** By which method it integrates; the usual one if there is none. */
        IntegratorParity.Method method;
        org.hipparchus.ode.ODEIntegrator integrator(double min, double max, double[][] tolerances) { return method == null ? new org.hipparchus.ode.nonstiff.DormandPrince853Integrator(min, max, tolerances[0], tolerances[1]) : method.integrator(min, max, tolerances); }
        /** Puts the method before the numbers of the propagator. */
        long[] integrated(long[] code) { return method == null ? code : RustEvents.code(method.code(), code); }

        /** What the elements of the first state are, for mean elements. */
        PropagationType given;
        /** Whether propagations that integrate begin at the same state again and again. */
        final boolean stays;
        /** Whether detectors that belong to the propagator come before others. */
        boolean ahead;
        /** Whether propagations with detectors also begin and end where events were met before. */
        boolean returns;
        /** Whether nothing more is done after such a state. */
        boolean ends;
        /** What a motion without a central body is, and the number of the frame. */
        FreeMotionParity.Trip trip;
        int f;
        /** Whether there is no law, only attitudes of a table: what Orekit makes of its way then has none. */
        boolean bare;
        /** How far the dates go. */
        double span;
        /** The names of the numbers that are integrated beside the motion, and how many there are of each. */
        final Map<String, Integer> beside = new LinkedHashMap<>();
        /** Whether matrices are wanted, for which forces must be those with known derivatives; then the parameters of these, those of a navigation message, those that were chosen, all names under which states may
         * have such numbers, and what reads them. */
        boolean derives;
        /** Whether events may change the shape of the orbit much. */
        boolean steep;
        final Map<String, PropagatorMatricesParity.Known> parameters = new TreeMap<>();
        List<String> orbital = List.of();
        Map<String, PropagatorMatricesParity.Known> columns;
        final Map<String, Integer> matrices = new TreeMap<>();
        final List<MatricesHarvester> harvesters = new ArrayList<>();
        /** Those with short-period terms. */
        final Set<MatricesHarvester> osculating = new HashSet<>();
        /** How many matrices were read. */
        long harvested;
        final Kind kind;
        Script(World world, SplittableRandom r, Kind kind) { this.world = world; this.r = r; this.kind = kind; stays = r.nextInt(4) == 0; }

        void add(String what, long[] orders, Runnable run) { story.add(what); code.add(orders); java.add(run); }

        /** Orekit's exceptions are the errors of the port. */
        boolean stateless() {
            // what is computed cannot begin then
            try { return p instanceof AbstractIntegratedPropagator && p.getInitialState() == null; } catch (NullPointerException e) { return true; }
        }

        /** Whether the averaged gravity was asked for coefficients that it had not made ready, or an ellipsoid for its limb where there is none. */
        static boolean beyond(RuntimeException e) {
            // the virtual machine leaves these away where it has compiled a method and the same exception came several times: only numbers that are missing or too short come so often
            if (e.getStackTrace().length == 0) return true;
            String where = e.getStackTrace()[0].getClassName();
            return where.contains(".DSSTTesseral") || where.contains(".DSSTZonal") || where.endsWith(".HansenTesseralLinear") || where.endsWith(".bodies.Ellipsoid") || PropagatorEquationsParity.short_(e);
        }
        /** Whether something is integrated beside the motion, for which both sides need whole states at every point. */
        boolean laden() { return p instanceof AbstractIntegratedPropagator a && !a.getAdditionalDerivativesProviders().isEmpty(); }

        /** Calls that failed, and events that handlers heard of. */
        long refused, events;
        /** Whether a satellite could not be turned by the law of derivatives, which Orekit asks for new elements of a navigation satellite and for matrices by formula. */
        boolean unseen(RuntimeException e) {
            List<StackTraceElement> all = Stream.iterate((Throwable) e, Objects::nonNull, Throwable::getCause).flatMap(x -> Arrays.stream(x.getStackTrace())).toList();
            return !kind.integrates() && all.stream().anyMatch(x -> x.getClassName().startsWith("org.orekit.attitudes.")) && all.stream().anyMatch(x -> Set.of("buildOrbitalElements", "buildFieldStateFromFieldOrbit").contains(x.getMethodName()) || x.getClassName().endsWith(".FieldGnssPropagator"));
        }

        /** Whether the law found no attitude while the date of an event was searched for a detector that needs none, as exactly at a node where two directions are the same. */
        boolean unasked(RuntimeException e) {
            return kind.integrates() && Stream.iterate((Throwable) e, Objects::nonNull, Throwable::getCause).anyMatch(x -> {
                List<String> calls = Arrays.stream(x.getStackTrace()).map(StackTraceElement::getMethodName).toList();
                int k = calls.indexOf("convertToOrekitWithoutAdditional");
                return k > 0 && k + 1 < calls.size() && calls.get(k + 1).equals("convertToOrekitForEventFunction") && calls.stream().anyMatch(c -> c.contains("findRoot"))
                    && Arrays.stream(x.getStackTrace()).limit(k).anyMatch(c -> c.getClassName().startsWith("org.orekit.attitudes."));
            });
        }

        void attempt(int number, Runnable run) {
            int before = log.all.size();
            log.lost = -1;
            // an engine switched at an apside, where Orekit goes on for ever (F335): compared up to there
            try { run.run(); } catch (EventParity.Stalled e) { stopped = true; } catch (OrekitException | OrekitIllegalArgumentException | OrekitIllegalStateException | OrekitInternalError | MathRuntimeException | NullPointerException | ArrayIndexOutOfBoundsException e) {
                // without an initial state Orekit fails somewhere
                if ((e instanceof NullPointerException && !stateless() || e instanceof ArrayIndexOutOfBoundsException) && !beyond(e)) throw e;
                if (EventParity.ONE >= 0) e.printStackTrace(System.out);
                // methods that run away from their end (F459)
                if (e instanceof LocalizedException x && x.getSpecifier() == LocalizedCoreFormats.MAX_COUNT_EXCEEDED) throw new ManeuverParity.Endless();
                // what handlers saw stays
                if (number != 8 && number != 11 && !data) log.cut(before);
                // handlers that heard of a beginning which the port refuses stay at work in Orekit, so that others which join them hear of it too
                else if (log.lost >= 0) { log.cut(log.lost); stopped = true; }
                if (endless && kind.integrates()) log.endless.add(log.all.size());
                log.failed(e);
                refused++;
                // Orekit goes on after a state that is not a number, and the port does not
                if (ends && NOT_NUMBERS.equals(e.getMessage())) p = null;
                boolean unneeded = kind == Kind.NAVIGATION && (number == 3 || number == 11) || kind.integrates() && Stream.iterate((Throwable) e, Objects::nonNull, Throwable::getCause).flatMap(x -> Arrays.stream(x.getStackTrace())).anyMatch(x -> x.getMethodName().equals("computeDerivatives"));
                // nor does the port look for the attitude where a detector is evaluated that does not need it; where that is the end of a step it does (-Dstrict=true)
                boolean search = !Boolean.getBoolean("strict") && kind.integrates() && String.valueOf(e.getMessage()).contains("is larger than the maximum") && Arrays.stream(e.getStackTrace()).anyMatch(x -> x.getMethodName().equals("convertToOrekitForEventFunction"));
                search |= unasked(e);
                // nor for the attitude by a law of derivatives, which nobody sees
                boolean law = unseen(e);
                unneeded |= law;
                // a law with a constant rate gives a date that is off by a rounding error, which Orekit refuses after 34 years (F461); only methods that run away get so far here
                stopped |= e instanceof OrekitIllegalArgumentException x && x.getSpecifier() == OrekitMessages.ORBIT_AND_ATTITUDE_DATES_MISMATCH;
                // the same for a law that ends inside of a step that is not taken
                // a table that a propagator left behind still asks the law from before, which the port no longer knows
                stopped |= Stream.iterate((Throwable) e, Objects::nonNull, Throwable::getCause).map(x -> Arrays.stream(x.getStackTrace()).map(StackTraceElement::getClassName).toList())
                    .anyMatch(x -> x.stream().anyMatch(c -> c.startsWith("org.orekit.attitudes.")) && x.stream().anyMatch(c -> kind == Kind.STORED && c.endsWith(".Ephemeris") || c.endsWith(".IntegratedEphemeris")) && x.stream().anyMatch(c -> c.endsWith("BoundedPropagatorView")));
                stopped |= search || blown(e) || unneeded && !laden() && (law || e.getMessage().equals(PropagatorDataParity.ENOUGH) || e.getMessage().contains("is larger than the maximum") || e.getMessage().startsWith("unable to generate new data"));
                if (EventParity.ONE >= 0) { System.out.println("  Orekit: " + e.getMessage()); for (var t : e.getStackTrace()) System.out.println("    > " + t); if (e.getCause() != null) e.getCause().printStackTrace(System.out); }
            }
        }

        /** Whether a law found no attitude on a way shorter than two nanoseconds, whose polynomials grow beyond all measure outside of it: which of the laws notices that depends on how far the numbers have gone. */
        boolean blown(RuntimeException e) {
            if (!kind.integrates() || !(p instanceof BoundedPropagator b) || !(Math.abs(b.getMaxDate().durationFrom(b.getMinDate())) < 2e-9)) return false;
            return Stream.iterate((Throwable) e, Objects::nonNull, Throwable::getCause).anyMatch(x -> (String.valueOf(x.getMessage()).contains("0 is larger than the maximum") || String.valueOf(x.getMessage()).contains("cannot normalize a zero norm vector"))
                && Arrays.stream(x.getStackTrace()).anyMatch(t -> t.getClassName().startsWith("org.orekit.attitudes")));
        }

        void order(String what, int number, long[] orders, Runnable run) { add(what, RustEvents.code(number, orders), () -> { if (EventParity.ONE >= 0) System.out.println("CALL " + log.all.size() + " " + what); endless = false; log.mark(1000 + number); attempt(number, run); }); }

        /** States that are not numbers are errors of the port. */
        static final String NOT_NUMBERS = new OrekitException(OrekitMessages.INTERNAL_ERROR, "not numbers").getMessage();
        static Vector3D numbers(Vector3D p) { if (Double.isNaN(p.getX())) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "not numbers"); return p; }
        void went(SpacecraftState s) {
            numbers(s.getPosition());
            // where there is no acceleration nothing of the state is written, since the port refuses all of it
            s.getPVCoordinates();
            log.mark(1); log.state(s); latest = s;
        }

        /** A propagator that integrates forgets the way before. */
        SpacecraftState forget(Supplier<SpacecraftState> run) { way = null; if (p instanceof AbstractIntegratedPropagator a) a.clearEphemerisGenerators(); return run.get(); }
        /** Without handlers, but one that sees whether a propagation by formula begins at a state that is not numbers, which the port refuses, or never ends. */
        <T> T alone(Supplier<T> run) {
            if (p instanceof AbstractIntegratedPropagator) return run.get();
            p.getMultiplexer().add(watch(true));
            try { return run.get(); } finally { p.getMultiplexer().clear(); p.getMultiplexer().finish(null); }
        }
        static OrekitStepHandler watch(boolean first) {
            int[] steps = {0};
            AbsoluteDate[] last = {null};
            return new OrekitStepHandler() {
                @Override public void init(SpacecraftState x, AbsoluteDate t) { steps[0] = 0; last[0] = null; if (first) numbers(x.getPosition()); }
                @Override public void handleStep(OrekitStepInterpolator i) {
                    // such a way ends at the same date again and again
                    AbsoluteDate now = i.getCurrentState().getDate();
                    steps[0] = now.equals(last[0]) ? steps[0] + 1 : 0;
                    last[0] = now;
                    if (steps[0] > 1000) throw new ManeuverParity.Endless();
                }
            };
        }
        /** Whether there is a way from the initial state to a date. */
        boolean moves(AbsoluteDate target) {
            // what is computed for that state may fail, and then the propagation does too
            try { return p.getInitialState() != null && !p.getInitialState().getDate().equals(target); } catch (OrekitException | MathRuntimeException | NullPointerException e) { return !stateless(); }
        }
        /** One that keeps the way. */
        void keep(AbsoluteDate target) {
            order("keeping the way to " + target, 9, RustEvents.code(target), () -> {
                EphemerisGenerator[] g = {null};
                boolean moves = moves(target);
                SpacecraftState s;
                try { s = alone(() -> forget(() -> { if (p instanceof AbstractIntegratedPropagator) g[0] = p.getEphemerisGenerator(); return p.propagate(target); })); }
                // after a failure Orekit takes itself to be still on the way, and tells the next handler so as soon as it gets it
                catch (RuntimeException e) { p.getMultiplexer().finish(null); throw e; }
                numbers(s.getPosition());
                if (moves) way = g[0];
                went(s);
            });
        }
        void propagate(AbsoluteDate target) { order("to " + target, 0, RustEvents.code(target), () -> went(alone(() -> forget(() -> p.propagate(target))))); }
        /** Whether the propagation begins at a date without end. */
        private boolean endless;
        void propagate(AbsoluteDate start, AbsoluteDate target) {
            order("from " + start + " to " + target, 1, RustEvents.code(start, target), () -> { endless = start.isInfinite(); went(alone(() -> forget(() -> p.propagate(start, target)))); });
            // the port does not set out for a date without end, and so does not know how Orekit fails on the way and that the attitude then stays (F465), which it does not if both get their law again
            if (start.isInfinite() && kind.integrates()) law(facing != null ? facing : GuidanceParity.law(r, ForceParity.DATE, 1e4, frame));
        }
        void initial() {
            order("initial state", 2, new long[0], () -> {
                SpacecraftState s;
                // the port has none where Orekit falls over a state that there is not
                try { s = p.getInitialState(); } catch (NullPointerException e) { if (!stateless()) throw e; s = null; }
                if (s == null) log.mark(0); else went(s);
            });
        }
        void position(AbsoluteDate d, int f) { order("position in " + f + " at " + d, 4, RustEvents.code(d, f), () -> log.vectors(numbers(alone(() -> p.getPosition(d, world.frames.get(f)))))); }
        void velocity(AbsoluteDate d, int f) {
            order("velocity in " + f + " at " + d, 5, RustEvents.code(d, f), () -> { PVCoordinates pv = alone(() -> p.getPVCoordinates(d, world.frames.get(f))); log.vectors(numbers(pv.getPosition()), pv.getVelocity()); });
        }
        /** Without a central body others look at the Earth, or need the directions of an inertial frame, which Orekit does not have there. */
        GuidanceParity.Both law(AbsoluteDate at) {
            // tables are in GCRF, and end somewhere
            if (frame == world.frames.getFirst() && span > 0 && r.nextInt(8) < (gaps && kind.integrates() ? 4 : 1)) return GuidanceParity.table(r, at.shiftedBy(-span * r.nextDouble(1e-3, 1.5)), at.shiftedBy(span * r.nextDouble(1e-3, 1.5)), gaps && kind.integrates() ? 3 : 0);
            return kind == Kind.FREE ? GuidanceParity.plain(r, at, span, frame) : GuidanceParity.law(r, at, span, frame);
        }
        /** The law that a propagator that integrates has; null if it comes from a builder and still has the law of that. */
        GuidanceParity.Both facing;
        void law(GuidanceParity.Both law) {
            bare = false;
            facing = law;
            order("law " + law.name(), 6, law.rust().code(), () -> p.setAttitudeProvider(kind == Kind.NUMERICAL || kind == Kind.FREE ? GuidanceParity.limited(law.java()) : law.java())); }
        void ephemeris() {
            if (bare) law(GuidanceParity.law(r, ForceParity.DATE, 1e6, frame));
            order("ephemeris", 7, new long[0], () -> { BoundedPropagator b = left(); if (b != null) p = b; });
            stored = true;
        }
        /** What the latest propagation left; null if there is nothing. */
        private BoundedPropagator left() {
            if (p instanceof AbstractIntegratedPropagator && way == null) { log.mark(-1); return null; }
            if (p instanceof AbstractAnalyticalPropagator) numbers(p.getInitialState().getPosition());
            BoundedPropagator b = (p instanceof AbstractIntegratedPropagator ? way : p.getEphemerisGenerator()).getGeneratedEphemeris();
            log.date(b.getMinDate()); log.date(b.getMaxDate());
            return b;
        }
        /** Whether the propagator may be one that does not integrate any more. */
        boolean stored;
        /** What the propagations left that are to be joined. */
        final List<BoundedPropagator> ways = new ArrayList<>();
        /** The harmonics that mean elements had when they left these. */
        private final List<Object> pairs = new ArrayList<>();
        /** The harmonics of the Earth's gravity in use, a list that DSST fills again for each new orbit and shares with the ways that it left before, which the port does not copy (F405). */
        private Object harmonics() {
            if (!(p instanceof DSSTPropagator d)) return List.of();
            List<Object> all = new ArrayList<>();
            for (var force : d.getAllForceModels()) if (force instanceof DSSTTesseral) try {
                var own = DSSTTesseral.class.getDeclaredField("nonResOrders");
                own.setAccessible(true);
                all.add(new TreeMap<>((SortedMap<?, ?>) own.get(force)));
            } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
            return all;
        }
        /** Several propagations from wherever the satellite is, whose ways take the place of the propagator, one after the other. */
        AbsoluteDate join(AbsoluteDate at) {
            for (int n = r.nextInt(1, 4); n > 0; n--) {
                keep(at = date(r, at, span));
                order("ephemeris to join", 17, new long[0], () -> { BoundedPropagator b = left(); if (b != null) { ways.add(b); pairs.add(harmonics()); } });
                // what a propagator by formula leaves is a copy in the port, and changes with it in Orekit
                if (stored) continue;
                if (!derives && r.nextInt(3) == 0) law(law(at));
                else if (r.nextInt(3) == 0) reset(start(this, kind, at));
            }
            stored = true;
            int known = extras;
            order("joined", 18, new long[0], () -> {
                List<BoundedPropagator> all = List.copyOf(ways);
                stopped |= !pairs.stream().allMatch(harmonics()::equals);
                ways.clear();
                pairs.clear();
                if (stopped) return;
                if (all.isEmpty()) { try { new AggregateBoundedPropagator(all); } catch (OrekitException e) { log.failed(e); } return; }
                // each of them can be on such a way too
                for (var one : all) one.getMultiplexer().add(watch(false));
                p = new AggregateBoundedPropagator(all) {
                    @Override public SpacecraftState basicPropagate(AbsoluteDate date) { SpacecraftState s = super.basicPropagate(date); numbers(s.getPosition()); return s; }
                };
                quiet = known;
                log.mark(1);
            });
            return at;
        }
        /** The latest state seen in another frame, and a little later or earlier. */
        void look(int f, double dt) {
            order("look from " + f + " and " + dt + " s away", 10, RustEvents.code(f, dt), () -> {
                if (latest == null) return;
                Frame other = world.frames.get(f);
                // attitudes of the port are relative to the frame of the state and have its date; Orekit's can differ by some 1e-11 s
                SpacecraftState here = latest.withAttitude(new Attitude(latest.getDate(), latest.getFrame(), latest.getAttitude().withReferenceFrame(latest.getFrame()).getOrientation()));
                PVCoordinates pv = here.getPVCoordinates(other);
                log.vectors(pv.getPosition(), pv.getVelocity(), pv.getAcceleration());
                log.numbers(RustGuidance.numbers(here.getAttitude().withReferenceFrame(other).getOrientation()));
                SpacecraftState there;
                RuntimeException why = null;
                // rates with fewer numbers than what they change
                try { there = here.shiftedBy(dt); there.getPVCoordinates(); } catch (ArrayIndexOutOfBoundsException | OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { there = null; why = e; }
                if (there == null) log.failed(why); else { log.mark(1); log.state(there); }
            });
        }
        void reset(Start s) { order("reset " + s.what, 3, s.code, () -> { SpacecraftState x = s.java.apply(latest); if (x != null) { restart(x); log.mark(1); } }); }
        private void restart(SpacecraftState x) { if (given != null && p instanceof DSSTPropagator d) { d.setInitialState(x, given); given = null; } else p.resetInitialState(x); if (ends) numbers(place(x)); }
        /** Where the propagator begins now. What is computed for that state may fail, which nobody asked for. */
        private Vector3D place(SpacecraftState x) { try { return p.getInitialState().getPosition(); } catch (OrekitException e) { if (!PropagatorDataParity.ENOUGH.equals(e.getMessage())) throw e; return p instanceof GNSSPropagator<?> g ? g.propagateOrbit(g.getOrbitalElements().getDate()).getPosition() : x.getPosition(); } }

        /** Runs both sides; the first difference, or null. */
        String compare(Count n) {
            int done = 0;
            long before = System.nanoTime();
            for (Runnable x : java) {
                from.add(log.all.size());
                long no = refused;
                String of = p instanceof AggregateBoundedPropagator ? "joined" : p instanceof IntegratedEphemeris ? "kept" : "itself";
                x.run();
                stopped |= log.overflown;
                // which calls there are, on what, and how many of them were refused
                int number = (int) code.get(done)[0];
                String call = (number < 0 ? "builder" : CALLS[number]) + " (" + of + ")";
                synchronized (n) { long[] all = n.all.computeIfAbsent(call, k -> new long[2]); all[0]++; if (refused > no) all[1]++; }
                if (stopped) { log.cut(from.getLast()); break; }
                done++;
                if (p == null) break;
            }
            long orekit = System.nanoTime() - before;
            long[] want = log.all.array(), orders = LongStream.concat(Arrays.stream(header), code.stream().limit(done).flatMapToLong(Arrays::stream)).toArray();
            before = System.nanoTime();
            long[] got = world.rust(orders);
            long rust = System.nanoTime() - before;
            Map<Integer, String> errors = RustErrors.noted(world.ctx);
            synchronized (n) { n.calls += done; n.orekit += orekit; n.rust += rust; }
            synchronized (n) { n.values += want.length; n.cases++; if (stopped) n.stopped++; n.refused += refused; n.events += events; n.harvested += harvested; }
            if (got == null) return "Rust does not understand the orders " + story;
            for (int i = 0; i < Math.max(want.length, got.length); i++) {
                if (i < want.length && i < got.length && (want[i] == got[i] || Double.isNaN(Double.longBitsToDouble(want[i])) && Double.isNaN(Double.longBitsToDouble(got[i])))) continue;
                int k = 0;
                while (k + 1 < from.size() && from.get(k + 1) <= i) k++;
                if (EventParity.ONE >= 0) for (int j = Math.max(Integer.getInteger("before", 0) > 0 ? 0 : from.get(k), i - Integer.getInteger("before", 60)); j < Math.max(want.length, got.length) && j < i + Integer.getInteger("after", 45); j++) System.out.println("  " + (j - from.get(k)) + ": " + text(want, j) + " " + text(got, j));
                return (method == null ? "" : "by " + method + ": ") + story.subList(0, k + 1) + ", number " + (i - from.get(k)) + ": java=" + text(want, i) + " rust=" + text(got, i) + " (" + want.length + " and " + got.length + " numbers)";
            }
            for (var e : log.errors.entrySet()) {
                if (log.endless.contains(e.getKey()) && "!REFUSED".equals(errors.get(e.getKey()))) continue;
                String other = RustErrors.difference(e.getValue(), errors.get(e.getKey()));
                if (other != null) return (method == null ? "" : "by " + method + ": ") + story.subList(0, 1 + (int) from.stream().filter(k -> k > 0 && k <= e.getKey()).count()) + ": " + other;
            }
            return null;
        }
    }

    static String text(long[] all, int i) { return i >= all.length ? "nothing" : Math.abs(all[i]) < 1L << 40 ? "" + all[i] : "" + Double.longBitsToDouble(all[i]); }

    /** Another state for a propagator: made from the latest one, or new. */
    record Start(String what, long[] code, UnaryOperator<SpacecraftState> java) { }

    /** The calls by their numbers. */
    private static final String[] CALLS = {"to", "from to", "initial state", "reset", "position", "velocity", "law", "ephemeris", "steps", "keep", "look", "detectors", "compute", "no longer compute", "integrate", "matrices", "harvest", "to join", "join", "interval"};

    static final class Count { final Map<String, long[]> all = new TreeMap<>(); long harvested, long_, cases, values, events, refused, stopped, bad, calls, orekit, rust; String first; }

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
        if (kind == Kind.MEAN) return MeanElementsParity.orbit(MeanElementsParity.random(r, date));
        if (kind.integrates()) {
            CartesianOrbit o = PropagationParity.orbit(r, date, EventParity.MU);
            if (gaps && r.nextBoolean()) o = new CartesianOrbit(new PVCoordinates(o.getPosition().scalarMultiply(6.3e6 * r.nextDouble(1, 1.03) / o.getPosition().getNorm()), o.getVelocity()), o.getFrame(), date, o.getMu());
            return frame == o.getFrame() ? o : new CartesianOrbit(o.getPVCoordinates(), frame, date, o.getMu());
        }
        Orbit o;
        do o = StateChangeParity.orbit(r, StateChangeParity.Model.values()[Math.min(kind.ordinal(), 2)], date); while (Double.isNaN(o.getPosition().getX()));
        return new CartesianOrbit(new TimeStampedPVCoordinates(date, o.getPosition(), o.getVelocity()), frame, o.getMu());
    }

    /** Changes of a state: mass, its rate, numbers with names, their rates, velocity. */
    static Start start(Script s, Kind kind, AbsoluteDate date) {
        SplittableRandom r = s.r;
        return start(s, kind, date, kind.open() && r.nextBoolean());
    }

    static Start start(Script s, Kind kind, AbsoluteDate date, boolean fresh) {
        SplittableRandom r = s.r;
        Frame frame = s.frame;
        int f = s.f;
        StringBuilder what = new StringBuilder(fresh ? "to a new state" : "to the latest one");
        UnaryOperator<SpacecraftState> java = x -> x;
        List<Object> code = new ArrayList<>(List.of(fresh));
        if (fresh) {
            Orbit o = kind == Kind.FREE ? null : low && kind == Kind.NUMERICAL ? OtherFramesParity.above(6438e3 + 80e3 * r.nextDouble(), 0.7 * r.nextDouble(), r, frame, date, EventParity.MU) : orbit(r, kind, date, frame);
            Made m = kind == Kind.FREE ? null : made(r, o, type(r, o), r.nextInt(3) == 0);
            var q = new AngularCoordinates(AttitudeParity.rotation(r), vector(r, 1e-3), r.nextBoolean() ? Vector3D.ZERO : vector(r, 1e-6));
            double mass = r.nextDouble(1, 5000);
            if (kind == Kind.FREE) {
                PVCoordinates pv = s.trip.job().pv();
                var near = new PVCoordinates(pv.getPosition().scalarMultiply(1 + 0.1 * r.nextDouble()), pv.getVelocity().scalarMultiply(1 + 0.1 * r.nextDouble()), r.nextBoolean() ? Vector3D.ZERO : vector(r, 1));
                code.addAll(List.of(date, f, true, near.getPosition(), near.getVelocity(), near.getAcceleration(), RustGuidance.numbers(q), mass));
                java = x -> new SpacecraftState(new AbsolutePVCoordinates(frame, date, near), new Attitude(date, frame, q)).withMass(mass);
            } else {
                code.addAll(List.of(date, f, false, m.code, RustGuidance.numbers(q), mass));
                java = x -> new SpacecraftState(m.orbit, new Attitude(date, frame, q)).withMass(mass);
            }
        }
        int changes = r.nextInt(5);
        Map<String, Integer> sizes = new LinkedHashMap<>(s.beside);
        s.matrices.forEach((name, size) -> { if (r.nextInt(5) == 0) sizes.put(name, size); });
        List<String> beside = new ArrayList<>(sizes.keySet());
        code.add(changes + beside.size());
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
                        if (!x.isOrbitDefined()) return new SpacecraftState(new AbsolutePVCoordinates(x.getFrame(), moved), x.getAttitude(), x.getMass(), x.getAdditionalDataValues(), x.getAdditionalStatesDerivatives()).withMassRate(x.getMassRate());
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
        for (String name : beside) {
            UnaryOperator<SpacecraftState> before = java;
            // seldom too many or too few
            double[] v = r.doubles(Math.max(0, sizes.get(name) + (r.nextInt(12) == 0 ? r.nextInt(-1, 2) : 0)), -1, 1).toArray();
            code.addAll(List.of(2, name.chars().boxed().toList(), DoubleStream.of(v).boxed().toList()));
            java = x -> { SpacecraftState b = before.apply(x); return b == null ? null : b.addAdditionalData(name, v); };
            what.append(", ").append(v.length).append(" for ").append(name);
        }
        return new Start(what.toString(), RustEvents.code(code.toArray()), java);
    }

    static AbsoluteDate date(SplittableRandom r, AbsoluteDate from, double span) {
        if (span <= 0) return from;
        return switch (r.nextInt(10)) { case 0 -> from; case 1 -> from.shiftedBy(r.nextDouble(-1e-9, 1e-9)); case 2 -> from.shiftedBy(r.nextDouble(-1, 1)); default -> from.shiftedBy(r.nextDouble(-span, span)); };
    }

    /** A propagator that needs nothing more, for both sides, and a date for it. */
    record Piece<P extends Propagator>(String what, long[] code, Supplier<P> java, AbsoluteDate at, double span) {
        /** For another propagator, which cannot see whether this one ends. */
        P within() { P p = java.get(); p.getMultiplexer().add(Script.watch(true)); return p; }
    }

    /** The propagator of a case, given to both sides as their first order. */
    static AbsoluteDate make(Script s, Kind kind, GNSSOrbitalElements<?> message, Arena arena, List<AutoCloseable> open, int i) {
        if (making != null) return making.make(s, kind, message, arena, open, i);
        if (kind == Kind.NUMERICAL) return integrated(s, kind, arena);
        if (kind == Kind.MEAN) return mean(s, arena);
        if (kind == Kind.FREE) return free(s, arena, i);
        if (kind == Kind.INTEGRATED_GLONASS) return glonass(s);
        Piece<? extends Propagator> p;
        if (kind.ordinal() < Kind.NUMERICAL.ordinal()) {
            int f = kind == Kind.TLE ? 2 : kind == Kind.NAVIGATION ? s.r.nextInt(2) : s.r.nextInt(3);
            s.frame = s.world.frames.get(f);
            s.f = f;
            p = piece(s.world, s.r, kind, f, null, message, arena, open, i);
        } else {
            s.frame = s.world.frames.getFirst();
            AbsoluteDate at = ForceParity.DATE.shiftedBy(s.r.nextDouble(0, 1e6));
            p = kind == Kind.STORED ? bounded(s.world, s.r, 0, s.bare = s.r.nextInt(4) == 0, at, arena, open) : adapted(s.world, s.r, s.bare = s.r.nextInt(6) == 0, at, arena, open);
            // the rest is not used for these
            p = new Piece<>(p.what, RustEvents.code(kind, 0, GuidanceParity.law(s.r, at, 1e4, s.frame).rust(), 0.0, p.code), p.java, p.at, p.span);
        }
        s.span = p.span;
        var made = p;
        s.add(p.what, p.code, () -> s.attempt(-1, () -> s.p = made.java.get()));
        return p.at;
    }

    /** With attitudes of its own instead of a law, or with a law, since Orekit does not join these: a table, a flight with all its steps, several of these one after the other, or the way of a propagator by formula. */
    static Piece<BoundedPropagator> bounded(World w, SplittableRandom r, int depth, boolean own, AbsoluteDate at, Arena arena, List<AutoCloseable> open) {
        switch (own ? r.nextInt(depth > 1 ? 1 : 2) * 3 : depth > 1 ? r.nextInt(3) : r.nextInt(5)) {
            case 0, 1 -> {
                while (true) {
                    boolean table = own || r.nextInt(3) > 0;
                    var p = table ? StoredParity.table(r, at, SETS.get(r.nextInt(4)), own, null)
                        : StoredParity.flight(new StoredParity.World(w.ctx, ForceParity.earth, w.field, w.gravity), r, r.nextInt(12), at, SETS.get(r.nextInt(4)), new ArrayList<>());
                    if (p == null || p.rust() == null) continue;
                    open.add(p.rust());
                    AbsoluteDate[] span = p.rust().span();
                    double length = span[1].durationFrom(span[0]);
                    return new Piece<>(p.what(), RustEvents.code(0, p.rust().handle.address(), !own), p.orekit(), span[0].shiftedBy(r.nextDouble() * length), length);
                }
            }
            case 2 -> {
                Kind kind = List.of(Kind.KEPLER, Kind.ECKSTEIN_HECHLER, Kind.SBAS, Kind.INTELSAT).get(r.nextInt(4));
                var p = piece(w, r, kind, 0, at, null, arena, open, 0);
                double length = r.nextDouble(1, 2e4);
                AbsoluteDate from = date(r, at, length), to = date(r, from, length);
                return new Piece<>("way from " + from + " to " + to + " of " + p.what, RustEvents.code(2, p.code, from, to), () -> {
                    Propagator q = p.java.get();
                    q.propagate(from, to);
                    return q.getEphemerisGenerator().getGeneratedEphemeris();
                }, at, length);
            }
            default -> {
                List<Piece<BoundedPropagator>> parts = new ArrayList<>();
                AbsoluteDate next = at;
                for (int n = r.nextInt(1, 5); n > 0; n--) {
                    var p = bounded(w, r, depth + 1, own, next, arena, open);
                    parts.add(p);
                    // sometimes two parts start together
                    if (r.nextInt(5) > 0) next = next.shiftedBy(p.span * 1.2 * r.nextDouble());
                }
                AbsoluteDate middle = parts.get(r.nextInt(parts.size())).at;
                double length = Math.min(1e6, next.durationFrom(at) + 100);
                if (r.nextBoolean()) Collections.shuffle(parts, new Random(r.nextInt()));
                return new Piece<>("joined " + parts.stream().map(Piece::what).toList(), RustEvents.code(1, parts.size(), parts.stream().flatMapToLong(p -> Arrays.stream(p.code)).toArray()),
                    () -> new AggregateBoundedPropagator(parts.stream().map(Piece::within).toList()) {
                        // the port refuses a part's state that is not a number
                        @Override public SpacecraftState basicPropagate(AbsoluteDate date) { SpacecraftState s = super.basicPropagate(date); Script.numbers(s.getPosition()); return s; }
                    }, middle, length);
            }
        }
    }

    /** Any of these or a propagator by formula with changes of its orbit by J2. */
    static Piece<Propagator> adapted(World w, SplittableRandom r, boolean own, AbsoluteDate at, Arena arena, List<AutoCloseable> open) {
        boolean stored = own || r.nextBoolean();
        Kind kind = List.of(Kind.KEPLER, Kind.ECKSTEIN_HECHLER, Kind.BROUWER_LYDDANE).get(r.nextInt(3));
        Piece<? extends Propagator> p = stored ? bounded(w, r, 0, own, at, arena, open) : piece(w, r, kind, 0, at, null, arena, open, 0);
        List<RustStored.Change> changes = new ArrayList<>();
        List<Supplier<AdapterPropagator.DifferentialEffect>> effects = new ArrayList<>();
        double radius = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS;
        for (int k = r.nextInt(4); k > 0; k--) {
            AbsoluteDate date = date(r, p.at, p.span);
            Orbit without = SETS.get(r.nextInt(4)).convertType(PropagationParity.orbit(r, date, StoredParity.MU));
            var moved = new PVCoordinates(without.getPosition(), without.getVelocity().add(vector(r, Math.pow(10, 3 * r.nextDouble() - 1))));
            Orbit with = SETS.get(r.nextInt(4)).convertType(new CartesianOrbit(moved, without.getFrame(), date, StoredParity.MU));
            boolean before = r.nextBoolean();
            changes.add(new RustStored.Change(date, RustInterpolation.Row.of(without), RustInterpolation.Row.of(with), null, before, radius, StoredParity.MU, StoredParity.J2));
            effects.add(() -> new J2DifferentialEffect(without, with, before, radius, StoredParity.MU, StoredParity.J2));
        }
        return new Piece<>(changes.size() + " changes of " + p.what, RustEvents.code(stored, p.code, changes.size(), RustStored.write(arena, changes).address()), () -> {
            var a = new AdapterPropagator(p.within());
            a.addEffect(state -> { Script.numbers(state.getPosition()); return state; });
            effects.forEach(e -> a.addEffect(e.get()));
            return a;
        }, p.at, p.span);
    }

    static final List<String> AVERAGED = List.of("nothing", "zonal 2", "zonal 6", "J2 squared", "Moon", "Sun", "tesseral 4x4", "tesseral 8x8", "sunlight", "Harris-Priester drag", "NRLMSISE-00 drag", "all 4x4");

    /** Propagation of mean elements, before it has a state. */
    static AbsoluteDate mean(Script s, Arena arena) {
        SplittableRandom r = s.r;
        AbsoluteDate at = ForceParity.DATE.shiftedBy(r.nextDouble(0, 1e6));
        s.frame = s.world.frames.getFirst();
        // most of a short way is one step
        s.span = kept ? 86400 : 3 * 86400;
        String drawn = AVERAGED.get(r.nextInt(AVERAGED.size()));
        // more powers of the eccentricity than short-period terms have, so that some events ask for others than the first orbit
        s.steep = s.derives && drawn.equals("zonal 6");
        String name = s.steep ? "zonal 20" : drawn;
        var m = MeanElementsParity.random(r, at);
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : kept ? 1e4 : 10).getTolerances(MeanElementsParity.orbit(m), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
        PropagationType given = PropagationType.values()[r.nextInt(2)], wanted = PropagationType.values()[r.nextInt(2)];
        var job = MeanElementsParity.job(r, m, 1, tol, name);
        var usual = s.world.averaged.settings(name).elements(given, wanted);
        var set = odd ? usual.from(usual.minStep() * r.nextDouble(1, 2)) : usual;
        s.header = RustEvents.code(2, set.write(arena).address(), RustMeanElements.writeJobs(arena, List.of(job)).address());
        s.given = given;
        if (s.derives) for (var f : s.world.averaged.models(name, job)) for (var d : f.getParametersDrivers()) if (RustMeanElements.parameter(d.getName()) != null)
            s.parameters.put(d.getName(), new PropagatorMatricesParity.Known(0, RustMeanElements.parameter(d.getName())));
        GuidanceParity.Both law = GuidanceParity.law(r, at, s.span, s.frame);
        s.facing = law;
        s.add(Kind.MEAN + " from " + given + " to " + wanted + " with " + name + " and " + law.name(), s.integrated(RustEvents.code(Kind.MEAN, 0, law.rust(), s.stays ? 1.0 : 0.0)), () -> s.attempt(-1, () -> {
            var p = new DSSTPropagator(s.integrator(set.minStep(), set.maxStep(), tol), wanted);
            for (var f : s.world.averaged.models(name, job)) p.addForceModel(f);
            p.setMu(MeanElementsParity.MU);
            p.setAttitudeProvider(GuidanceParity.limited(law.java()));
            p.setResetAtEnd(!s.stays);
            s.p = p;
        }));
        if (r.nextInt(20) > 0) s.reset(start(s, Kind.MEAN, at, true));
        return at;
    }

    /** Without a central body, in any frame. */
    static AbsoluteDate free(Script s, Arena arena, int i) {
        SplittableRandom r = s.r;
        World w = s.world;
        AbsoluteDate at = ForceParity.DATE.shiftedBy(r.nextDouble(0, 1e6));
        var t = FreeMotionParity.trip(r, w.near, w.anywhere, r.nextInt(w.anywhere.size()), at);
        int f = w.numbers.get(w.anywhere.indexOf(t.frame()));
        s.trip = t;
        s.f = f;
        s.frame = t.frame().orekit();
        s.span = Math.abs(t.job().end().durationFrom(at));
        if (s.derives) {
            var names = new ForcePartialsParity.Names();
            for (int k = 0; k < t.motion().pulls().size(); k++) {
                var pull = t.motion().pulls().get(k);
                for (var d : FreeMotionParity.model(t, pull).getParametersDrivers()) {
                    names.add(d, new RustPartials.Parameter(3 + k));
                    if (pull.kind() != RustFreeMotion.Kind.ABSOLUTE && pull.kind() != RustFreeMotion.Kind.RELATIVE) names.unlike.add(d.getName());
                }
            }
            if (!Double.isNaN(t.motion().central())) names.add(new org.orekit.forces.gravity.NewtonianAttraction(t.motion().central()).getParametersDrivers().getFirst(), RustPartials.Parameter.CENTRAL_ATTRACTION);
            PropagatorMatricesParity.name(s, names, 1);
        }
        MemorySegment job = arena.allocate(RustPropagation.JOB, 8), motion = arena.allocate(RustFreeMotion.Motion.SIZE, 8);
        RustPropagation.write(arena, t.job(), job);
        t.motion().write(arena, motion);
        s.header = RustEvents.code(3, RustPropagation.write(arena, t.set()).address(), job.address(), 0, 0, motion.address());
        GuidanceParity.Both law = s.law(at);
        s.facing = law;
        s.add(Kind.FREE + " in " + s.frame + " with " + t.motion().pulls() + ", central " + t.motion().central() + ", plane " + t.motion().stop() + " and " + law.name(), s.integrated(RustEvents.code(Kind.FREE, f, law.rust(), s.stays ? 1.0 : 0.0)), () -> s.attempt(-1, () -> {
            var p = FreeMotionParity.propagator(t, any -> { }, s.integrator(t.set().minStep(), t.set().maxStep(), t.job().tolerances()));
            p.setAttitudeProvider(GuidanceParity.limited(law.java()));
            p.setResetAtEnd(!s.stays);
            s.p = p;
        }));
        if (r.nextInt(20) > 0) s.reset(start(s, Kind.FREE, at, true));
        return at;
    }

    /** From a message of a GLONASS satellite. */
    static AbsoluteDate glonass(Script s) {
        SplittableRandom r = s.r;
        World w = s.world;
        int f = r.nextInt(3);
        s.f = f;
        s.frame = w.frames.get(f);
        s.span = r.nextInt(4) == 0 ? 90000 : 9000;
        // some around midnight in Moscow
        AbsoluteDate at = new AbsoluteDate(r.nextInt(1998, 2040), r.nextInt(1, 13), r.nextInt(1, 29), 21, 0, 0.0, TimeScalesFactory.getUTC()).shiftedBy(r.nextBoolean() ? 900 * r.nextInt(-3, 4) : 900 * r.nextInt(96));
        var m = new GLONASSFdmaNavigationMessage();
        Vector3D p = AttitudeParity.vector(r).normalize().scalarMultiply(2.55e7), v = p.orthogonal().scalarMultiply(3950 + r.nextDouble(-10, 10)), a = r.nextBoolean() ? Vector3D.ZERO : vector(r, 3e-6);
        double time = 900 * r.nextInt(96), step = new double[] {60, 30, 450, 77.7}[r.nextInt(4)], mass = r.nextDouble(1, 5000);
        m.setDate(at); m.setTime(time);
        m.setX(p.getX()); m.setY(p.getY()); m.setZ(p.getZ()); m.setXDot(v.getX()); m.setYDot(v.getY()); m.setZDot(v.getZ()); m.setXDotDot(a.getX()); m.setYDotDot(a.getY()); m.setZDotDot(a.getZ());
        GuidanceParity.Both law = GuidanceParity.law(r, at, s.span, s.frame);
        s.facing = law;
        s.add(Kind.INTEGRATED_GLONASS + " in " + s.frame + " with steps of " + step + " s, " + (a.getNorm() > 0) + " and " + law.name(),
            RustEvents.code(Kind.INTEGRATED_GLONASS, f, law.rust(), mass, w.pz90, at, time, p, v, a, step, CelestialBodyFactory.getMoon().getGM(), CelestialBodyFactory.getSun().getGM()),
            () -> s.attempt(-1, () -> s.p = m.getPropagator(step, w.glonass, law.java(), s.frame, mass)));
        return at;
    }

    /** By formula, at a date if the model does not have its own. */
    static Piece<Propagator> piece(World w, SplittableRandom r, Kind kind, int f, AbsoluteDate when, GNSSOrbitalElements<?> message, Arena arena, List<AutoCloseable> open, int i) {
        TimeScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate date = when != null ? when : AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * r.nextDouble(-900, 11000));
        double mass = r.nextInt(4) == 0 ? 1000 : r.nextDouble(1, 5000);
        Frame frame = w.frames.get(f), itrf = w.frames.get(GROUND);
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
                rest = new Object[] {GROUND, at, MU, x};
                java = () -> {
                    var m = new SBASNavigationMessage();
                    m.setX(x[0]); m.setY(x[1]); m.setZ(x[2]); m.setXDot(x[3]); m.setYDot(x[4]); m.setZDot(x[5]); m.setXDotDot(x[6]); m.setYDotDot(x[7]); m.setZDotDot(x[8]);
                    m.setDate(at);
                    return new SBASPropagatorBuilder(m).mu(MU).mass(mass).eci(frame).ecef(itrf).attitudeProvider(law.java()).build();
                };
            }
            case GLONASS -> {
                rest = new Object[] {GROUND, RustAlmanacs.code(almanac)};
                java = () -> new GLONASSAnalyticalPropagatorBuilder(almanac).mass(mass).eci(frame).ecef(itrf).attitudeProvider(law.java()).build();
            }
            default -> {
                double[] x = new double[11];
                double[] size = {360, 0.05, 0.002, 0.05, 0.001, 0.05, 0.001, 0.1, 0.002, 0.1, 0.002};
                for (int k = 0; k < 11; k++) x[k] = AlmanacParity.some(r, size[k]);
                var e = new IntelsatElevenElements(at, x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8], x[9], x[10]);
                rest = new Object[] {GROUND, at, x};
                java = () -> new IntelsatElevenElementsPropagator(e, frame, itrf, law.java(), mass);
            }
        }
        return new Piece<>(kind + " in " + frame + " with " + law.name(), RustEvents.code(kind, f, law.rust(), mass, RustEvents.code(rest)), java, at, r.nextInt(4) == 0 ? 1e6 : 2e4);
    }

    /** A force whose detectors need no model of the magnetic field, which neither side has here. */
    static ForceParity.Both force(String kind, SplittableRandom r, ForceParity.Around w) {
        while (true) {
            long seed = r.nextLong();
            if (kind.startsWith("engine")) try { ForceParity.draw(kind, new SplittableRandom(seed), w).java().init(new SpacecraftState(w.orbit()), w.start()); }
            catch (OrekitException e) { if (e.getSpecifier() == OrekitMessages.NO_IERS_UTC_TAI_HISTORY_DATA_LOADED) continue; }
            return ForceParity.draw(kind, new SplittableRandom(seed), w);
        }
    }

    /** Whether a manoeuvre has no attitude of its own, but takes that of the satellite, which comes with its rate. */
    static boolean own(ManeuverParity.Both m) { return (m.burn() != null ? ((org.orekit.forces.maneuvers.Maneuver) m.burn()).getAttitudeOverride() : ((org.orekit.forces.maneuvers.ImpulseManeuver) m.impulse()).getAttitudeOverride()) == null; }

    /** Numerical propagation with any forces and manoeuvres, before it has a state. */
    static AbsoluteDate integrated(Script s, Kind kind, Arena arena) {
        SplittableRandom r = s.r;
        World w = s.world;
        AbsoluteDate at = ForceParity.DATE.shiftedBy(r.nextDouble(0, 1e6));
        double length = (r.nextBoolean() ? 1 : -1) * r.nextDouble(500, 8000);
        s.frame = w.frames.getFirst();
        s.span = 6000;
        CartesianOrbit o = PropagationParity.orbit(r, at, EventParity.MU);
        OrbitParamsType set = SETS.get(r.nextInt(4));
        PositionAngleType angle = ANGLES.get(r.nextInt(3));
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.01 : 10).getTolerances(o, set, angle);
        boolean usual = r.nextInt(3) == 0;
        List<ForceParity.Both> forces = new ArrayList<>();
        List<String> kinds = new ArrayList<>();
        for (int n = r.nextInt(3); n > 0; n--) kinds.add(gaps && r.nextBoolean() ? LIGHT.get(r.nextInt(LIGHT.size())) : ForceParity.KINDS.get(r.nextInt(ForceParity.KINDS.size())));
        if (low && kind == Kind.NUMERICAL) kinds.add("drag on a sphere");
        GuidanceParity.Both simple = s.derives ? PropagatorMatricesParity.law(r) : null;
        var names = new ForcePartialsParity.Names();
        if (s.derives) {
            names.add(new org.orekit.forces.gravity.NewtonianAttraction(EventParity.MU).getParametersDrivers().getFirst(), RustPartials.Parameter.CENTRAL_ATTRACTION);
            for (String k : kinds) {
                if (!ForcePartialsParity.KNOWN.contains(k)) continue;
                var one = k.startsWith("engine") ? force(k, r, new ForceParity.Around(o, at, length)) : ForceParity.draw(k, r, new ForceParity.Around(o, at, length));
                if (!names.fits(one.java())) continue;
                names.add(forces.size(), one.java());
                forces.add(one);
            }
        } else for (String k : kinds) forces.add(force(k, r, new ForceParity.Around(o, at, length)));
        List<ManeuverParity.Both> maneuvers = r.nextInt(3) == 0 ? ManeuverParity.draw(r, r.nextInt(100), at, length, s.derives ? simple.java() : null, ForceParity.earth, o.getKeplerianPeriod(), 200) : List.of();
        if (s.derives) {
            int burns = 0;
            for (var m : maneuvers) if (m.burn() != null) {
                for (var d : ((org.orekit.forces.maneuvers.Maneuver) m.burn()).getPropulsionModel().getParametersDrivers()) if (d.getName().endsWith("thrust")) names.add(d, RustPartials.Parameter.thrust(burns));
                burns++;
            }
            PropagatorMatricesParity.name(s, names, 0);
        }
        GuidanceParity.Both law = s.derives ? simple : GuidanceParity.law(r, at, length, s.frame);
        s.facing = law;
        // drag as the simple forces have it, from a generator of its own
        SplittableRandom own = new SplittableRandom(at.getSeconds());
        int any = gaps && !s.derives ? own.nextInt(6) : 2;
        // that air without weather would leave the other forces without it
        int air = any == 0 && kinds.stream().anyMatch(k -> k.startsWith("drag")) ? 2 : any;
        double front = air > 1 ? 0 : own.nextDouble(1, 6);
        var usualForces = ForceParity.settings(w.planets, usual ? w.gravity : null, EventParity.MU);
        if (air == 0) usualForces = new RustPropagation.Settings(usualForces.gravity(), usualForces.ephemeris(), Set.of(), false, null, 4, EventParity.MU, usualForces.radius(), usualForces.flattening(), 0.001, 1000, false, 1);
        var settings = usualForces.integrating(set, angle, false)
            .with(List.of(s.derives ? RustForces.More.of(RustManeuvers.Law.of(simple.java()), forces.stream().map(ForceParity.Both::rust).toList()) : RustForces.More.of(forces.stream().map(ForceParity.Both::rust).toList())));
        MemorySegment job = arena.allocate(RustPropagation.JOB, 8);
        RustPropagation.write(arena, new RustPropagation.Job(at, o.getPVCoordinates(), 500, tol, at, 0, 1.3, front, 2.2), job);
        s.header = RustEvents.code(1, RustPropagation.write(arena, settings).address(), job.address(), maneuvers.size(), RustManeuvers.write(arena, List.of(maneuvers.stream().map(m -> s.derives && own(m) ? m.rust().inOwnAttitude() : m.rust()).toList())).address());
        s.add(kind + " in " + set + " " + angle + (usual ? " with a field, " : " with ") + (air == 0 ? "Harris-Priester, " : air == 1 ? "NRLMSISE-00, " : "") + kinds + ", " + maneuvers.size() + " manoeuvres and " + law.name(),
            s.integrated(RustEvents.code(kind, 0, law.rust(), s.stays ? 1.0 : 0.0)), () -> s.attempt(-1, () -> {
                var p = new NumericalPropagator(s.integrator(0.001, 1000, tol));
                p.setMu(EventParity.MU);
                p.setOrbitParamsType(set);
                p.setPositionAngleType(angle);
                if (usual) p.addForceModel(new HolmesFeatherstoneAttractionModel(ForceParity.earth.getBodyFrame(), w.field));
                if (air < 2) p.addForceModel(new DragForce(air == 0 ? new HarrisPriester(CelestialBodyFactory.getSun(), ForceParity.earth, 4) : new NRLMSISE00(ForceParity.weather, CelestialBodyFactory.getSun(), ForceParity.earth),
                    new IsotropicDragBuilder(front).addDragCoeff(2.2).build()));
                for (var f : forces) {
                    // without a date these begin with whatever propagation comes first
                    if (f.java() instanceof ParametricAcceleration || f.java() instanceof TimeSpanParametricAcceleration) f.java().init(new SpacecraftState(o), at);
                    p.addForceModel(f.java());
                }
                for (var m : maneuvers) if (m.burn() != null) p.addForceModel(m.burn()); else p.addEventDetector(m.impulse());
                p.setAttitudeProvider(GuidanceParity.limited(law.java()));
                p.setResetAtEnd(!s.stays);
                s.p = p;
            }));
        if (r.nextInt(20) > 0) s.reset(start(s, kind, at, true));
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

    /** What each case does: anything but the rest, handlers of steps, detectors of events, numbers computed on the way with all of these, numbers integrated beside the motion with all of these, matrices with all of these, many propagations to measure the time, or intervals between checks at the states that it reaches. */
    enum Focus { CALLS, STEPS, EVENTS, DATA, EQUATIONS, MATRICES, SPEED, INTERVALS }

    static void one(World w, Kind kind, SplittableRandom r, GNSSOrbitalElements<?> message, int i, boolean returns, Focus focus, Count n) throws Exception {
        Script s = new Script(w, r, kind);
        s.returns = returns;
        if (methods) s.method = IntegratorParity.Method.draw(r, kind);
        s.derives = focus == Focus.MATRICES;
        if (message != null) s.orbital = ((GNSSPropagator<?>) navigation(message, w.frames.getFirst(), w.frames.get(GROUND), new FrameAlignedProvider(w.frames.getFirst()), 1000)).getParametersDrivers().stream().map(d -> d.getName()).toList();
        List<AutoCloseable> open = new ArrayList<>();
        try (Arena arena = Arena.ofConfined()) {
            AbsoluteDate at = make(s, kind, message, arena, open, i), last = at;
            if (s.derives && !kind.integrates()) s.span = Math.min(s.span, 3000);
            double span = s.span;
            int orders = focus == Focus.SPEED ? kind.integrates() ? 3 : 2000 : r.nextInt(1, focus == Focus.CALLS || focus == Focus.DATA || focus == Focus.EQUATIONS || focus == Focus.MATRICES ? 12 : 6), added[] = new int[1];
            s.data = focus == Focus.DATA || focus == Focus.EQUATIONS || focus == Focus.MATRICES;
            var hearing = focus == Focus.EVENTS || s.data ? new PropagatorEventParity.Hearing(s, arena, open) : null;
            var company = new StepHandlerParity.Company(s.log);
            if (focus == Focus.INTERVALS) for (int k = 0; k < orders; k++) { last = date(r, last, span); s.propagate(last); for (int m = 4; m > 0; m--) IntervalParity.ask(s, last, span); }
            else for (int k = 0; k < orders; k++) switch (kept && focus == Focus.EVENTS && !kind.integrates() && k < 5 ? new int[] {14, 0, 13, 19, 6}[k] : switch (focus) { case SPEED, INTERVALS -> 0; case CALLS -> kept && k == 0 ? 13 : r.nextInt(14); case STEPS -> 14 + r.nextInt(5); case EVENTS -> r.nextInt(3) > 0 ? 19 : List.of(0, 4, 6, 14, 15).get(r.nextInt(5)); case DATA -> k == 0 ? 20 : List.of(20, 20, 20, 21, 0, 4, 6, 6, 9, 12, 13, 13, 16, 18, 19, 19).get(r.nextInt(16));
                case MATRICES -> PropagatorMatricesParity.next(s, k);
                case EQUATIONS -> k == 0 ? 22 : List.of(22, 23, 20, 21, 0, 0, 4, 6, 8, 12, 13, 13, 16, 18, 19, 19, 26).get(r.nextInt(17)); }) {
                case 22 -> { PropagatorEquationsParity.integrate(s, last, span); s.reset(start(s, kind, last, k == 0 || r.nextBoolean())); if (r.nextInt(4) == 0) PropagatorDataParity.provide(s, last, span); }
                case 23 -> { s.keep(last = date(r, last, span)); PropagatorEquationsParity.integrate(s, last, span); s.ephemeris(); }
                case 24 -> PropagatorMatricesParity.ask(s);
                case 25 -> PropagatorMatricesParity.read(s);
                case 26 -> last = s.join(last);
                case 20 -> PropagatorDataParity.provide(s, last, span);
                case 21 -> PropagatorDataParity.withdraw(s);
                case 19 -> {
                    r.nextInt(4); AbsoluteDate from = last, to = date(r, last, span);
                    if (r.nextInt(3) > 0) hearing.with(null, last, last = to); else hearing.with(from, from, last = to);
                }
                case 14 -> { s.reset(start(s, kind, date(r, last, span))); }
                case 15 -> { if (r.nextInt(3) == 0) s.ephemeris(); else s.initial(); }
                case 16, 17 -> { AbsoluteDate from = last; last = date(r, last, span); StepHandlerParity.with(s, company, null, from, last, span / 25, added); }
                case 18 -> { AbsoluteDate a = date(r, at, span); last = date(r, a, span); StepHandlerParity.with(s, company, a, a, last, span / 25, added); }
                case 0, 1, 2, 3 -> { last = date(r, last, span); s.propagate(last); }
                case 4, 5 -> { // Orekit goes on for ever from there in steps of the same length, or settles what the averaged forces do on the way until something fails
                    AbsoluteDate a = r.nextInt(30) == 0 && kind != Kind.INTEGRATED_GLONASS && kind != Kind.MEAN ? AbsoluteDate.PAST_INFINITY : date(r, at, span); last = date(r, a.isInfinite() ? at : a, span); s.propagate(a, last); }
                case 6, 7 -> { s.initial(); if (r.nextBoolean()) s.look(r.nextInt(4), r.nextInt(8) == 0 ? 0 : r.nextDouble(-600, 600)); }
                case 8, 9 -> { s.reset(start(s, kind, date(r, last, span))); if (r.nextBoolean()) s.initial(); }
                case 10 -> s.position(last = date(r, last, span), r.nextInt(4));
                case 11 -> s.velocity(last = date(r, last, span), r.nextInt(4));
                case 12 -> s.law(s.law(last));
                default -> {
                    AbsoluteDate from = last;
                    if (kind.integrates()) s.keep(last = date(r, last, span));
                    s.ephemeris();
                    for (int times = kept && kind.integrates() ? 3 : 0; times > 0; times--) s.propagate(last.shiftedBy(from.durationFrom(last) * r.nextDouble()));
                }
            }
            if (focus == Focus.EVENTS && kind.integrates()) hearing.recall();
            if (focus == Focus.DATA && kind.ordinal() <= Kind.TLE.ordinal() && (s.f == 0 || s.f == 2) && i % 50 == 49) hearing.before(last);
            if (focus == Focus.CALLS && (kind == Kind.KEPLER || kind == Kind.NUMERICAL || kind == Kind.MEAN || kind == Kind.BROUWER_LYDDANE || kind == Kind.ECKSTEIN_HECHLER) && s.f == 0 && i % 50 == 49) overPole(s, last);
            String differs;
            if (EventParity.VERBOSE) System.out.println("case " + i + ": " + s.story);
            try { differs = s.compare(n); } catch (ManeuverParity.Endless e) { synchronized (n) { n.long_++; } if (EventParity.VERBOSE) System.out.println("case " + i + " is long: " + s.story); return; }
            if (differs != null) synchronized (n) { if (Boolean.getBoolean("all")) System.out.println("case " + i + ": " + differs); if (n.bad++ == 0) n.first = "case " + i + ": " + differs; }
        } finally { for (AutoCloseable x : open) x.close(); }
    }

    /** Exactly above a pole Orekit finds no axes that point to the East with their rates for a satellite that moves on, but others. */
    private static void overPole(Script s, AbsoluteDate at) {
        Made m = made(s.r, new CartesianOrbit(new PVCoordinates(new Vector3D(0, 0, 8e6), new Vector3D(7100, 0, 0)), s.frame, at, EventParity.MU), OrbitParamsType.CARTESIAN, true);
        var q = AngularCoordinates.IDENTITY;
        for (LOFType type : List.of(LOFType.ENU, LOFType.LVLH, LOFType.NED)) {
            s.reset(new Start("to above a pole", RustEvents.code(true, at, s.f, false, m.code, RustGuidance.numbers(q), 1000.0, 0), x -> new SpacecraftState(m.orbit, new Attitude(at, s.frame, q)).withMass(1000)));
            var law = new LofOffset(s.frame, type);
            s.law(new GuidanceParity.Both(type.name(), RustGuidance.Provider.of(RustAttitudes.Law.local(type, law.getOffset())), law));
            s.propagate(at);
            s.propagate(at.shiftedBy(600));
        }
    }

    public static void main(String[] args) throws Exception { compare(args, Focus.CALLS); }

    /** Another comparison that takes the place of this one but needs the same world. */
    static java.util.function.Consumer<World> instead;

    /** What else to print at the end, before the verdict. */
    static Supplier<String> told;

    /** Only one of so many cases for propagators that integrate many forces. */
    static int fewer = 1;

    static void compare(String[] args, Focus focus) throws Exception {
        int given = args.length > 0 ? Integer.parseInt(args[0]) : 3000, only = EventParity.ONE;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        odd = series >= 10;
        low = series >= 30 && series < 40;
        kept = series >= 20 && series < 40;
        looked = series >= 30 && series < 40;
        AimParity.on = series >= 40 && series < 5000;
        gaps = series >= 5000;
        ForceParity.compare((ctx, few, field, gravity) -> {
            Frame gcrf = FramesFactory.getGCRF(), itrf = ForceParity.earth.getBodyFrame();
            GnssParity.itrf = itrf;
            StateChangeParity.gcrf = gcrf;
            AbsoluteDate j2000 = AbsoluteDate.J2000_EPOCH;
            try (RustFrameTree tree = new RustFrameTree(ctx); RustContext versions = RustEarthFrames.context(Setup.orekitData(), IERSConventions.IERS_2010, false); RustEphemeris bodies = new RustEphemeris(Setup.ephemeris(Setup.orekitData()), EnumSet.allOf(RustEphemeris.Body.class), j2000.shiftedBy(-1100 * 86400.0), j2000.shiftedBy(18000 * 86400.0));
                 // long enough for many legs, one after the other
                 RustEphemeris planets = new RustEphemeris(Setup.ephemeris(Setup.orekitData()), EnumSet.allOf(RustEphemeris.Body.class), ForceParity.DATE.shiftedBy(-1000 * 86400.0), ForceParity.DATE.shiftedBy(1000 * 86400.0))) {
                tree.earth(ctx, RustEarthFrames.Name.EME2000.ordinal()); tree.teme(); tree.earth(ctx, RustEarthFrames.Name.ITRF.ordinal());
                List<Frame> frames = new ArrayList<>(List.of(gcrf, FramesFactory.getEME2000(), EventParity.exact(FramesFactory.getTEME()), itrf));
                Frame ground = FrameTreeParity.World.exact(FramesFactory.getPZ9011(IERSConventions.IERS_2010, true),
                    new EarthFramesParity.Exact(IERSConventions.IERS_2010, false, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true)), new HashMap<>());
                int pz90 = tree.earth(versions, RustEarthFrames.Name.PZ90_11.ordinal());
                frames.add(ground);
                // the frames of bodies are known with the ephemeris of a shorter time
                List<LocalFramesParity.Pair> anywhere = EventParity.FRAMES.get();
                List<Integer> numbers = new ArrayList<>();
                for (var one : anywhere) {
                    int number = tree.body(planets, one.rust());
                    if (number == frames.size()) frames.add(one.orekit());
                    numbers.add(number);
                }
                World w = new World(ctx, tree, bodies, frames, field, gravity, MeanElementsParity.World.of(ForceParity.DATE, ForceParity.earth, bodies, ForceParity.rustWeather),
                    anywhere, numbers, planets, GnssParity.glonassContext(ground), pz90);
                // these tables of Hipparchus break if several threads fill them, see F93
                for (int v = 0; v <= 40; v++) for (int k = 0; k <= 40; k++) PolynomialsUtils.createJacobiPolynomial(1, v, k);
                if (instead != null) { instead.accept(w); return; }
                for (Kind kind : Kind.values()) {
                    if (focus == Focus.EQUATIONS && !kind.integrates()) continue;
                    if (args.length > 2 && Arrays.stream(args[2].split(",")).noneMatch(kind.name()::startsWith)) continue;
                    Count n = new Count();
                    int cases = kind == Kind.NUMERICAL || kind == Kind.MEAN ? Math.max(1, given / fewer) : given;
                    // these come from one common source of random numbers
                    List<GNSSOrbitalElements<?>> messages = kind != Kind.NAVIGATION ? null : IntStream.range(0, cases).<GNSSOrbitalElements<?>>mapToObj(i -> GnssParity.random(i % 5, i % 3 == 0)).toList();
                    // -Dfrom=2000 begins with that case, for long series in parts
                    IntStream all = IntStream.range(only < 0 ? Math.min(cases, Integer.getInteger("from", 0)) : only, only < 0 ? cases : only + 1);
                    (focus == Focus.SPEED ? all.sequential() : all.parallel()).forEach(i -> {
                        // the first half is for the JVM to finish compiling
                        if (focus == Focus.SPEED && i == cases / 2) n.calls = n.orekit = n.rust = 0;
                        try { one(w, kind, new SplittableRandom(1_000_003L * kind.ordinal() + i + 1_000_000_007L * series), messages == null ? null : messages.get(i), i, series > 0 && series % 2 == 0, focus, n); }
                        catch (Exception | Error e) { synchronized (n) { if (n.bad++ == 0) { n.first = "case " + i + ": " + e; e.printStackTrace(); } } }
                    });
                    ForceParity.failures += n.bad;
                    if (focus == Focus.SPEED) System.out.printf("%s: %.2f us for a call in Orekit, %.2f us in Rust, with all numbers of the state copied out in both%n", kind, 1e-3 * n.orekit / n.calls, 1e-3 * n.rust / n.calls);
                    System.out.printf("%-4s %s: %,d propagators, %,d values%s (%,d calls refused by both, %,d propagators only up to a failure of Orekit, %,d that take too long left out%s), %,d propagators differ%n%s", n.bad == 0 ? "PASS" : "FAIL", kind, n.cases, n.values, n.events > 0 ? String.format(", %,d events", n.events) : "", n.refused, n.stopped, n.long_, n.harvested > 0 ? String.format(", %,d matrices read", n.harvested) : "", n.bad,
                        n.bad == 0 ? "" : "  first: " + n.first + "\n");
                    if (focus == Focus.EQUATIONS || focus == Focus.MATRICES) System.out.println("INFO calls, and those refused by both: " + n.all.entrySet().stream().map(c -> c.getKey() + " " + c.getValue()[0] + "/" + c.getValue()[1]).collect(java.util.stream.Collectors.joining(", ")));
                }
                System.out.println("     " + RustErrors.compared());
                if (told != null) System.out.println("     " + told.get());
            }
        });
    }

    /** Numbers one after the other. */
    static final class Longs {
        private long[] all = new long[1024];
        private int n;
        void add(long x) { if (n == 3_000_000) throw new ManeuverParity.Endless(); if (n == all.length) all = Arrays.copyOf(all, 2 * n); all[n++] = x; }
        int size() { return n; }
        void cut(int size) { n = size; }
        long[] array() { return Arrays.copyOf(all, n); }
    }
}
