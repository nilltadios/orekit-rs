package org.orekit.rust;

import org.orekit.gnss.*;
import org.orekit.data.DataContext;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.*;
import org.hipparchus.analysis.polynomials.PolynomialFunction;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.ode.FieldODEIntegrator;
import org.hipparchus.ode.events.Action;
import org.hipparchus.ode.nonstiff.*;
import org.hipparchus.util.MathArrays;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.forces.gravity.J2OnlyPerturbation;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.*;
import org.orekit.forces.maneuvers.trigger.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.FieldGnssPropagator;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.analytical.intelsat.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.*;
import org.orekit.propagation.integration.*;
import org.orekit.propagation.numerical.*;
import org.orekit.propagation.sampling.*;
import org.orekit.propagation.semianalytical.dsst.FieldDSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FieldSpacecraftCases.Given;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares propagators with derivatives with Orekit bit for bit: two-body motion and states that are known, with attitude laws, provided data, handlers of steps, detectors of events with all
 * answers to them, new initial states, and what is asked of a propagator afterwards as its ephemeris. Each case is a list of things to do; all that anyone sees on the way is compared, up to where
 * Orekit throws an exception.
 */
public class FieldPropagatorParity {
    private static final MethodHandle FOLLOW = Native.bind("orekit_rs_field_propagator", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS));
    private static final String[] NAMES = FieldSpacecraftCases.NAMES;
    private static final LOFType[] AXES = {LOFType.TNW, LOFType.QSW, LOFType.LVLH, LOFType.LVLH_CCSDS, LOFType.VVLH, LOFType.VNC, LOFType.EQW, LOFType.NTW, LOFType.ENU, LOFType.NED, LOFType.TNW_INERTIAL,
        LOFType.QSW_INERTIAL, LOFType.LVLH_INERTIAL, LOFType.LVLH_CCSDS_INERTIAL, LOFType.VVLH_INERTIAL, LOFType.VNC_INERTIAL};

    private final EnvironmentCheck c;
    private final SplittableRandom r;
    private final FieldSpacecraftCases cases;
    private final int kinds;
    private Pair teme;
    private List<Pair> turning;
    private RustEphemeris ephemeris;
    /** For the dates in errors. */
    private RustContext context;
    private Pair sun, moon;
    /** Harmonics, whose attraction is a little different from that of the orbits, and how fast the Earth turns. */
    private UnnormalizedSphericalHarmonicsProvider harmonics;
    private static final double RATE = Constants.WGS84_EARTH_ANGULAR_VELOCITY;

    /** All for two-body motion and known states, or else 4 for integration, 5 for the models of zonal terms, 7 for two-line elements, 8 for those of Intelsat, 9 for navigation satellites, 10 for mean elements that are integrated. */
    FieldPropagatorParity(int seed, int kinds) { c = new EnvironmentCheck(seed); r = c.random; cases = new FieldSpacecraftCases(c); this.kinds = kinds; }

    /** An attitude law: along a frame, or along the path with angles. */
    private record Law(int axes, double[] angles, Pair frame) {
        AttitudeProvider orekit() { return axes < 0 ? new FrameAlignedProvider(frame.orekit()) : new LofOffset(frame.orekit(), AXES[axes], RotationOrder.XYZ, angles[0], angles[1], angles[2]); }
        double[] offset() { return axes < 0 ? new double[4] : FieldSpacecraftCases.quaternion(((LofOffset) orekit()).getOffset()); }
    }

    /** What is provided, under which name, a number or the name it waits for, and a number with derivatives. */
    private record Data(int what, int name, int number, double[] c) { }

    /** The function with its number, the accuracy, the event that has an answer, the answer, and the state or name for that. */
    private record Watch(int what, double[] c, double[] threshold, double interval, int most, int number, int answer, int which) { }

    /** Something to do. */
    private record Task(int what, int handlers, int watched, Pair frame, int which, AbsoluteDate date, double[] shift, AbsoluteDate start, double[] startShift, double[] seconds) { }

    /**
     * A force that only the test knows, which acts between two dates or always, or one of Orekit: what it is in the lowest four bits, then two for the cost, one for another attitude, one for a burn
     * that ends at its date, the frame, and one without thrust.
     */
    private record Shove(int what, double[] c, AbsoluteDate from, AbsoluteDate to, Frame frame) {
        boolean on(int bit) { return (what >> bit & 1) != 0; }
    }

    /** Numbers that are integrated along: their name, how many, the name they wait for, and whether they change the motion. */
    private record More(int name, int count, int waits, boolean pushes, double[] c) { }

    /** How to integrate: order 8 or 4, variables or -1, their angle, whether the attraction is given (1) and whether the center does not attract (2). */
    private record Numeric(int method, int set, int angle, int attraction, boolean goesOn, int firstForces, double[] steps, double[] absolute, double[] relative, List<Shove> forces, List<More> equations) {
        static final Numeric NONE = new Numeric(0, 0, 0, 0, false, 0, new double[5], new double[7], new double[7], List.of(), List.of());
    }

    private record Case(int model, int points, Pair frame, double threshold, AbsoluteDate from, List<Given> states, double[] mu, double[] mass, List<Law> laws, List<Data> data, List<Watch> watches, List<Task> tasks, Numeric numeric) { }

    /** Orekit would go on for ever. */
    private static final class Endless extends RuntimeException { }

    /** So often no detector is asked in one propagation, unless Orekit looks for the same events for ever. */
    private static final int MOST = 100_000;

    /** What happens to one case in Orekit. */
    private final class Run<T extends CalculusFieldElement<T>> {
        final FieldKind<T> kind;
        final List<Pair> frames;
        final Case a;
        final Results<T> log;
        /** A step up to the end that no event has followed yet. */
        boolean ended;
        /** How often detectors were asked in this propagation. */
        int asked;
        /** While handlers of a failed propagation are taken away: Orekit then tells them of the end, some without any state. */
        boolean hushed;
        /** Why the latest thing did not work, and why others did not, by where that is in the log. */
        Throwable why;
        final RustErrors.Reasons reasons = new RustErrors.Reasons();

        /** At this place something is missing; without an exception of Orekit there is no reason to compare. */
        void missing() {
            if (why != null) reasons.add(log.all.size(), why);
            why = null;
        }

        Run(FieldKind<T> kind, List<Pair> frames, Case a) { this.kind = kind; this.frames = frames; this.a = a; this.log = new Results<>(kind); }

        void date(FieldAbsoluteDate<T> at) { if (!hushed) log.put(at.durationFrom(a.from)); }

        @SuppressWarnings("unchecked")
        void note(double code, FieldSpacecraftState<T> s) {
            if (hushed) return;
            log.put(code);
            date(s.getDate());
            FieldPVCoordinates<T> pv = s.getPVCoordinates();
            log.vector(pv.getPosition()); log.vector(pv.getVelocity());
            log.rotation(s.getAttitude().getRotation());
            log.vector(s.getAttitude().getSpin());
            log.put(s.getMass()); log.put(s.getMassRate());
            for (String name : NAMES) {
                Object thing = s.hasAdditionalData(name) ? s.getAdditionalData(name) : null;
                if (thing == null) log.put(-1.0);
                else if (thing instanceof Integer n) log.put(n);
                else if (thing instanceof Long) log.put(-3.0);
                else if (((T[]) thing).length == 0) log.put(-2.0);
                else log.put(((T[]) thing)[0]);
            }
        }

        /** Whether it works; the exceptions are those of Orekit and Hipparchus. */
        boolean works(Runnable run) {
            why = null;
            try { run.run(); return true; }
            catch (OrekitException | OrekitIllegalArgumentException | OrekitIllegalStateException | OrekitInternalError | MathRuntimeException | ArrayIndexOutOfBoundsException | NoSuchElementException | ClassCastException e) { why = e; return false; }
        }

        void whole(Supplier<FieldSpacecraftState<T>> make) {
            var state = new Object() { FieldSpacecraftState<T> s; };
            boolean good = works(() -> state.s = make.get());
            if (!good) missing();
            // Orekit's interpolation puts the names in the order of a HashMap
            cases.describe(log, frames, a.from, a.model != 2 && a.model != 3, () -> { if (!good) throw new NoSuchElementException(); return state.s; });
        }

        final class Seer implements FieldOrekitStepHandler<T>, FieldOrekitFixedStepHandler<T> {
            final double code;
            final boolean middle;
            int last;
            Seer(double code, boolean middle, int last) { this.code = code; this.middle = middle; this.last = last; }
            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t) { note(code, s); date(t); }
            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t, T step) { note(code, s); date(t); log.put(step); }
            @Override public void handleStep(FieldOrekitStepInterpolator<T> step) {
                if (--last == 0) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "no more");
                log.put(step.isForward() ? 1 : 2);
                note(code + 1, step.getPreviousState());
                note(code + 2, step.getCurrentState());
                if (middle) {
                    FieldAbsoluteDate<T> from = step.getPreviousState().getDate();
                    note(code + 3, step.getInterpolatedState(from.shiftedBy(step.getCurrentState().getDate().durationFrom(from).multiply(0.3))));
                }
            }
            @Override public void handleStep(FieldSpacecraftState<T> s) { note(code + 1, s); }
            @Override public void finish(FieldSpacecraftState<T> s) { note(code + 4, s); }
        }

        /** Handlers of which another one comes or goes at each of its first calls. */
        final class Company implements FieldOrekitStepHandler<T> {
            final FieldStepHandlerMultiplexer<T> all = new FieldStepHandlerMultiplexer<>();
            final Seer first = new Seer(140, false, 0), even = new Seer(150, false, 0);
            final T seconds;
            int calls;
            Company(T seconds) { this.seconds = seconds; all.add((FieldOrekitStepHandler<T>) first); }
            void called() {
                switch (++calls) {
                    case 1 -> all.add(seconds, even);
                    case 2 -> all.add((FieldOrekitStepHandler<T>) new Seer(160, true, 0));
                    case 3 -> all.remove((FieldOrekitStepHandler<T>) first);
                    case 4 -> all.remove((FieldOrekitFixedStepHandler<T>) even);
                    case 5 -> all.add((FieldOrekitStepHandler<T>) new Seer(170, false, 0));
                    case 6 -> all.clear();
                    case 7 -> all.add((FieldOrekitStepHandler<T>) new Seer(180, false, 0));
                    default -> { }
                }
            }
            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t) { all.init(s, t); called(); }
            @Override public void handleStep(FieldOrekitStepInterpolator<T> step) { all.handleStep(step); called(); }
            @Override public void finish(FieldSpacecraftState<T> s) { all.finish(s); if (!hushed) log.put(all.getHandlers().size()); }
        }

        final class Detector extends FieldAbstractDetector<Detector, T> {
            final int what;
            final T c;
            Detector(int what, T c, FieldEventDetectionSettings<T> how, FieldEventHandler<T> handler) { super(how, handler); this.what = what; this.c = c; }
            @Override protected Detector create(FieldEventDetectionSettings<T> how, FieldEventHandler<T> handler) { return new Detector(what, c, how, handler); }
            @Override public T g(FieldSpacecraftState<T> s) {
                if (++asked > MOST) throw new Endless();
                T t = s.getDate().durationFrom(a.from);
                FieldPVCoordinates<T> pv = s.getPVCoordinates();
                return switch (what) {
                    case 0 -> t.subtract(c);
                    case 1 -> pv.getPosition().getZ();
                    case 2 -> FieldVector3D.dotProduct(pv.getPosition(), pv.getVelocity());
                    case 3 -> t.subtract(c).multiply(t.subtract(c));
                    case 4 -> t.multiply(6.283185307179586).divide(c).sin();
                    case 5 -> { if (t.getReal() > c.getReal()) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "too late"); yield pv.getPosition().getX(); }
                    default -> s.getMass().subtract(c);
                };
            }
        }

        final class Watcher implements FieldEventHandler<T> {
            final int number;
            final Watch w;
            final T amount;
            int seen, begun, over;
            Watcher(int number, Watch w) { this.number = number; this.w = w; this.amount = kind.read(w.c, 0); }
            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t, FieldEventDetector<T> d) { if (w.answer == 9 && ++begun % 2 == 0) return; note(100 + number, s); date(t); }
            @Override public Action eventOccurred(FieldSpacecraftState<T> s, FieldEventDetector<T> d, boolean increasing) {
                ended = false;
                note((increasing ? 110 : 120) + number, s);
                log.put(((Detector) d).isForward() ? 1 : 2);
                if (++seen != w.number) return Action.CONTINUE;
                return switch (w.answer) {
                    case 0 -> Action.CONTINUE;
                    case 1 -> Action.STOP;
                    case 2 -> Action.RESET_DERIVATIVES;
                    case 8 -> throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "enough");
                    case 10 -> Action.RESET_EVENTS;
                    default -> Action.RESET_STATE;
                };
            }
            @Override public FieldSpacecraftState<T> resetState(FieldEventDetector<T> d, FieldSpacecraftState<T> s) {
                switch (w.answer) {
                    case 3: return s.withMass(s.getMass().subtract(amount));
                    case 4:
                        TimeStampedFieldPVCoordinates<T> pv = s.getOrbit().getPVCoordinates();
                        FieldVector3D<T> v = pv.getVelocity().scalarMultiply(amount.multiply(1e-5).add(1));
                        int set = List.of(FieldOrbitCases.SETS).indexOf(s.getOrbit().getType());
                        return new FieldSpacecraftState<>(FieldOrbitCases.through(set, new TimeStampedFieldPVCoordinates<>(pv.getDate(), pv.getPosition(), v, pv.getAcceleration()), s.getOrbit().getMu(), s.getFrame()), s.getAttitude()).withMass(s.getMass());
                    case 5: return s.addAdditionalData(NAMES[w.which % 3], amount);
                    case 6: return s.shiftedBy(amount);
                    default: FieldSpacecraftState<T> other = states.get(w.which % states.size()); if (other == null) throw new NoSuchElementException(); return other;
                }
            }
            /** Orekit tells the handler of an impulse twice, as it does at the start. */
            @Override public void finish(FieldSpacecraftState<T> s, FieldEventDetector<T> d) { if (w.answer == 9 && ++over % 2 == 0) return; note(130 + number, s); }
        }

        FieldAdditionalDataProvider<?, T> provider(Data d) {
            T c = kind.read(d.c, 0);
            if (d.what == 3) return new FieldAbstractStateModifier<>() { @Override public FieldSpacecraftState<T> change(FieldSpacecraftState<T> s) { return s.withMass(s.getMass().add(c)); } };
            return new FieldAdditionalDataProvider<Object, T>() {
                @Override public String getName() { return NAMES[d.name]; }
                @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t) { note(50 + d.what, s); date(t); }
                @Override public boolean yields(FieldSpacecraftState<T> s) { return d.what == 1 && !s.hasAdditionalData(NAMES[d.number]) || d.what == 5; }
                @SuppressWarnings("unchecked")
                private T[] array(T... numbers) { return numbers; }
                @SuppressWarnings("unchecked")
                @Override public Object getAdditionalData(FieldSpacecraftState<T> s) {
                    T t = s.getDate().durationFrom(a.from);
                    return switch (d.what) {
                        case 0 -> array(s.getMass().multiply(2).add(c), t);
                        case 1 -> s.getAdditionalData(NAMES[d.number]) instanceof CalculusFieldElement<?>[] n && n.length > 0 ? array(((T) n[0]).add(c)) : array(c);
                        case 2 -> d.number;
                        default -> { if (t.getReal() > c.getReal()) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "too late"); yield array(t); }
                    };
                }
            };
        }

        ForceModel force(Shove f) {
            int what = f.what & 15;
            if (what < 7) return new Pushing(f);
            if (what == 7) return new J2OnlyPerturbation(3.986004415e14, 6378136.3, 1.0826e-3, f.frame);
            double v = f.on(16) ? 0 : f.c[0], isp = 200 + 10 * v;
            Vector3D direction = new Vector3D(1, -0.3, 0.2 * v);
            Control3DVectorCostType cost = Control3DVectorCostType.values()[f.what >> 4 & 3];
            PropulsionModel engine = switch (what) {
                case 8, 12 -> new BasicConstantThrustPropulsionModel(v, isp, direction, cost, "");
                case 9 -> {
                    var scaled = new ScaledConstantThrustPropulsionModel(v, isp, direction, "");
                    double[] factors = {1, 0.5, -0.25};
                    for (int i = 0; i < 3; i++) scaled.getParametersDrivers().get(i).setValue(factors[i]);
                    yield scaled;
                }
                case 10 -> {
                    var turned = new SphericalConstantThrustPropulsionModel(isp, v, new Vector3D(0.7, -0.4), "");
                    turned.getParametersDrivers().get(1).setValue(0.7);
                    turned.getParametersDrivers().get(2).setValue(-0.4);
                    yield turned;
                }
                default -> {
                    AbsoluteDate middle = f.from.shiftedBy(0.5 * f.to.durationFrom(f.from));
                    TimeSpanMap<ThrustVectorProvider> spans = new TimeSpanMap<>(null);
                    spans.addValidBetween(new PolynomialThrustSegment(f.from, new PolynomialFunction(v), new PolynomialFunction(v, 1e-3), new PolynomialFunction(0.1 * v, -1e-4, 1e-8)), f.from, middle);
                    spans.addValidBetween(new PolynomialThrustSegment(middle, new PolynomialFunction(-v, 1e-4), new PolynomialFunction(0), new PolynomialFunction(v, 0, 1e-9)), middle, f.to);
                    yield new ProfileThrustPropulsionModel(spans, isp, cost, "");
                }
            };
            if (what == 12) {
                // from a node to an apside or the other way round, now and then only the events that increase, or later ones
                var how = new EventDetectionSettings(400, 1e-7, 100);
                EventDetector node = new NodeDetector(how, new ContinueOnEvent(), f.frame), apside = new ApsideDetector(how, new ContinueOnEvent()), from = f.on(17) ? apside : node, to = f.on(17) ? node : apside;
                if (f.on(18)) from = new EventSlopeFilter<>(from, FilterType.TRIGGER_ONLY_INCREASING_EVENTS);
                if (f.on(19)) to = new EventShifter(to, true, 30, -20);
                EventDetector start = from, stop = to;
                // with derivatives Orekit forgets to begin with these detectors, so that filters among them have an exception (F491)
                var trigger = new StartStopEventsTrigger<>(from, to) {
                    @Override public <S extends CalculusFieldElement<S>> void init(FieldSpacecraftState<S> initial, FieldAbsoluteDate<S> target) {
                        for (EventDetector d : List.of(start, stop)) d.init(initial.toSpacecraftState(), target.toAbsoluteDate());
                        super.init(initial, target);
                    }
                };
                return new Maneuver(f.on(6) ? a.laws.get(1).orekit() : null, trigger, engine);
            }
            return new Maneuver(f.on(6) ? a.laws.get(1).orekit() : null,
                f.on(7) ? new DateBasedManeuverTriggers("", f.to, f.from.durationFrom(f.to)) : new DateBasedManeuverTriggers("", f.from, f.to.durationFrom(f.from)), engine);
        }

        /** The detector as it is, or for an impulse. */
        FieldEventDetector<T> kicking(Watch w, Detector d) {
            if (w.answer != 9) return d;
            T c = kind.read(w.c, 0);
            return new FieldImpulseManeuver<>(d, w.which >= 3 ? a.laws.get(1).orekit() : null, FieldImpulseProvider.of(new FieldVector3D<>(c.multiply(1e-3), c.multiply(-2e-3), c.multiply(3e-3))),
                c.multiply(c).add(200), Control3DVectorCostType.values()[w.which % 4]);
        }

        /** A force of the test. */
        final class Pushing implements ForceModel {
            final Shove f;
            final T c;
            Pushing(Shove f) { this.f = f; this.c = kind.read(f.c, 0); }
            @Override public boolean dependsOnAttitudeRate() { return f.what == 4; }
            @Override public Vector3D acceleration(SpacecraftState s, double[] parameters) { throw new IllegalStateException(); }
            @Override public <S extends CalculusFieldElement<S>> FieldVector3D<S> acceleration(FieldSpacecraftState<S> s, S[] parameters) { throw new IllegalStateException(); }
            @Override public <S extends CalculusFieldElement<S>> void init(FieldSpacecraftState<S> s, FieldAbsoluteDate<S> t) { }
            private FieldVector3D<T> ahead(FieldSpacecraftState<T> s) { return s.getAttitude().getRotation().applyInverseTo(new FieldVector3D<>(kind.field, Vector3D.PLUS_I)).scalarMultiply(c.divide(s.getMass())); }
            @SuppressWarnings("unchecked")
            @Override public <S extends CalculusFieldElement<S>> void addContribution(FieldSpacecraftState<S> given, FieldTimeDerivativesEquations<S> to) {
                FieldSpacecraftState<T> s = (FieldSpacecraftState<T>) given;
                FieldTimeDerivativesEquations<T> adder = (FieldTimeDerivativesEquations<T>) to;
                T zero = kind.field.getZero();
                switch (f.what) {
                    case 0 -> { adder.addNonKeplerianAcceleration(new FieldVector3D<>(c.multiply(1e-6), c.multiply(-2e-6), c.multiply(3e-6))); adder.addMassDerivative(c.multiply(c).multiply(-1e-7)); }
                    case 1 -> adder.addNonKeplerianAcceleration(ahead(s));
                    case 2 -> adder.addNonKeplerianAcceleration(s.getPVCoordinates().getVelocity().scalarMultiply(c.multiply(-1e-9)));
                    case 3 -> {
                        if (s.getDate().durationFrom(f.from).getReal() < 0 || s.getDate().durationFrom(f.to).getReal() >= 0) return;
                        adder.addNonKeplerianAcceleration(ahead(s)); adder.addMassDerivative(c.multiply(c).multiply(-1e-6));
                    }
                    case 4 -> adder.addNonKeplerianAcceleration(FieldVector3D.crossProduct(s.getAttitude().getSpin(), s.getPVCoordinates().getPosition()).scalarMultiply(c.multiply(1e-9)));
                    case 5 -> {
                        if (s.getDate().durationFrom(a.from).getReal() > c.getReal() * 1000) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "too late");
                        adder.addNonKeplerianAcceleration(FieldVector3D.getZero(kind.field));
                    }
                    default -> { adder.addNonKeplerianAcceleration(FieldVector3D.getZero(kind.field)); adder.addMassDerivative(c); }
                }
            }
            @SuppressWarnings("unchecked")
            @Override public <S extends CalculusFieldElement<S>> Stream<FieldEventDetector<S>> getFieldEventDetectors(Field<S> field) {
                if (f.what != 3) return Stream.empty();
                return Stream.of(f.from, f.to).map(d -> (FieldEventDetector<S>) (FieldEventDetector<?>) new Date(d, new FieldEventDetectionSettings<>(1000.0, kind.field.getZero().newInstance(1e-6), 100), new FieldResetDerivativesOnEvent<>()));
            }
        }

        final class Date extends FieldAbstractDetector<Date, T> {
            final AbsoluteDate date;
            Date(AbsoluteDate date, FieldEventDetectionSettings<T> how, FieldEventHandler<T> handler) { super(how, handler); this.date = date; }
            @Override protected Date create(FieldEventDetectionSettings<T> how, FieldEventHandler<T> handler) { return new Date(date, how, handler); }
            @Override public T g(FieldSpacecraftState<T> s) { return s.getDate().durationFrom(date); }
        }

        FieldAdditionalDerivativesProvider<T> more(More m) {
            T c = kind.read(m.c, 0);
            return new FieldAdditionalDerivativesProvider<>() {
                @Override public String getName() { return NAMES[m.name]; }
                @Override public int getDimension() { return m.count; }
                @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t) { note(70, s); date(t); }
                @Override public boolean yields(FieldSpacecraftState<T> s) { return m.waits == 4 || m.waits < 3 && !s.hasAdditionalStateDerivative(NAMES[m.waits]); }
                @Override public FieldCombinedDerivatives<T> combinedDerivatives(FieldSpacecraftState<T> s) {
                    T[] y = s.getAdditionalState(NAMES[m.name]), own = MathArrays.buildArray(kind.field, m.count), main = MathArrays.buildArray(kind.field, 7);
                    for (int k = 0; k < m.count; k++) own[k] = y[k].multiply(-1e-4).add(c).add(s.getMassRate().multiply(k));
                    Arrays.fill(main, c.multiply(1e-15));
                    return new FieldCombinedDerivatives<>(own, m.pushes ? main : null);
                }
            };
        }

        /** Whether Orekit has put null where numbers are missing (finding F423). */
        private static <S extends CalculusFieldElement<S>> boolean holey(FieldSpacecraftState<S> s) {
            return s.getAdditionalDataValues().getData().stream().anyMatch(e -> e.getValue() instanceof Object[] numbers && Arrays.asList(numbers).contains(null));
        }

        /** Without numbers the integrator of order 8 never ends, since nothing is ever too large. */
        private void check(T[] y) { for (int i = 0; i < 7; i++) if (Double.isNaN(y[i].getReal())) throw new Endless(); }

        FieldEphemerisGenerator<T> generator;

        /** One of the forces on mean elements: what it is in the lowest eight bits, then its frame. */
        private DSSTForceModel mean(Shove f, double mu) {
            return switch (f.what & 255) {
                case 0 -> new DSSTZonal(f.frame, harmonics);
                case 1 -> new DSSTZonal(harmonics);
                case 2 -> new DSSTTesseral(f.frame, RATE, harmonics);
                case 3 -> new DSSTJ2SquaredClosedForm(new ZeisModel(), harmonics);
                case 4 -> new DSSTThirdBody(CelestialBodyFactory.getSun(), mu);
                default -> new DSSTThirdBody(CelestialBodyFactory.getMoon(), mu);
            };
        }

        private FieldAbstractIntegratedPropagator<T> integrated(FieldSpacecraftState<T> first) {
            Numeric n = a.numeric;
            FieldODEIntegrator<T> how;
            if (n.method == 8) {
                var eighth = new DormandPrince853FieldIntegrator<T>(kind.field, n.steps[0], n.steps[1], n.absolute, n.relative) { @Override public T[] computeDerivatives(T t, T[] y) { check(y); return super.computeDerivatives(t, y); }
                    @Override protected double estimateError(T[][] slopes, T[] before, T[] after, T h) { double e = super.estimateError(slopes, before, after, h); if (Double.isNaN(e)) throw new Endless(); return e; } };
                if (n.steps[2] > 0) eighth.setInitialStepSize(n.steps[2]);
                how = eighth;
            } else how = new ClassicalRungeKuttaFieldIntegrator<>(kind.field, kind.field.getZero().newInstance(n.steps[3]));
            how.setMaxEvaluations((int) n.steps[4]);
            if (a.model == 10) {
                FieldDSSTPropagator<T> p = new FieldDSSTPropagator<>(how, n.angle == 1 ? PropagationType.OSCULATING : PropagationType.MEAN, a.laws.getFirst().orekit());
                double mu = first.getOrbit().getMu().getReal();
                n.forces.forEach(f -> p.addForceModel(mean(f, mu)));
                p.setInitialState(first, n.set == 1 ? PropagationType.OSCULATING : PropagationType.MEAN);
                if ((n.attraction & 1) != 0) p.setMu(kind.read(a.mu, 0));
                p.setResetAtEnd(n.goesOn);
                generator = p.getEphemerisGenerator();
                return p;
            }
            FieldNumericalPropagator<T> p = new FieldNumericalPropagator<>(how, a.laws.getFirst().orekit());
            p.setOrbitParamsType(n.set < 0 ? null : FieldOrbitCases.SETS[n.set]);
            p.setPositionAngleType(FieldOrbitCases.ANGLES[n.angle]);
            // the constructor has put in an attraction that would stay there
            if ((n.attraction & 2) != 0) { p.setIgnoreCentralAttraction(true); p.removeForceModels(); }
            p.setInitialState(first);
            if ((n.attraction & 1) != 0) p.setMu(kind.read(a.mu, 0));
            p.setResetAtEnd(n.goesOn);
            generator = p.getEphemerisGenerator();
            n.forces.subList(0, n.firstForces).forEach(f -> p.addForceModel(force(f)));
            return p;
        }

        List<FieldSpacecraftState<T>> states;

        FieldAbstractPropagator<T> make() {
            FieldSpacecraftState<T> first = states.getFirst();
            if (first == null) throw new NoSuchElementException();
            if (a.model == 4 || a.model == 10) return integrated(first);
            if (a.model < 2) {
                FieldOrbit<T> orbit = first.getOrbit();
                return a.model == 0 ? new FieldKeplerianPropagator<>(orbit) : new FieldKeplerianPropagator<>(orbit, a.laws.getFirst().orekit(), kind.read(a.mu, 0), kind.read(a.mass, 0));
            }
            if (a.model == 9) {
                // the orbit made below only for the message must not fail before that of the state
                first.getOrbit();
                List<T> c = new ArrayList<>();
                a.data.forEach(d -> c.add(kind.read(d.c, 0)));
                a.watches.forEach(w -> { c.add(kind.read(w.c, 0)); c.add(kind.read(w.threshold, 0)); });
                BiFunction<Integer, Double, T> small = (k, size) -> c.get(k % c.size()).multiply(a.numeric.relative[k % 7] * size);
                Frame fixed = frames.stream().filter(f -> f.rust() == a.points).findFirst().orElseThrow().orekit();
                TimeScales t = DataContext.getDefault().getTimeScales();
                GNSSDate toe = new GNSSDate(first.getDate().toAbsoluteDate(), RustGnss.SYSTEMS.get(a.numeric.set), t);
                T[] more = MathArrays.buildArray(kind.field, NonKeplerianDriversFactory.SIZE);
                double[] sizes = {1e-5, 1e-13, 1e-17, 1e-13, 1e-13, 1e-6, 1e-6, 1e-2, 1e-2, 1e-6, 1e-6};
                for (int k = 0; k < sizes.length; k++) more[k + 1] = small.apply(k, sizes[k]);
                KeplerianOrbit any = new KeplerianOrbit(2.6e7, 0.01, 1, 0, 0, 0, PositionAngleType.MEAN, a.frame.orekit(), toe.getDate(), 3.986005e14);
                return switch (a.numeric.set) {
                    case 0 -> navigation(new GPSAlmanac(t, 1, toe, any, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, "", 0, 0, 0, 0), first, more, fixed);
                    case 1 -> navigation(new GalileoAlmanac(t, 1, toe, any, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, 0, 0, 0, 0), first, more, fixed);
                    case 2 -> navigation(new BeidouAlmanac(t, 1, toe, any, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, 0), first, more, fixed);
                    case 3 -> navigation(new QZSSAlmanac(t, 1, toe, any, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, "", 0), first, more, fixed);
                    default -> navigation(new NavICAlmanac(t, 1, toe, any, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe), first, more, fixed);
                };
            }
            if (a.model == 8) {
                List<T> c = new ArrayList<>();
                a.data.forEach(d -> c.add(kind.read(d.c, 0)));
                a.watches.forEach(w -> { c.add(kind.read(w.c, 0)); c.add(kind.read(w.threshold, 0)); });
                IntFunction<T> small = k -> c.get(k % c.size()).multiply(a.numeric.relative[k % 7]);
                Frame fixed = frames.stream().filter(f -> f.rust() == a.points).findFirst().orElseThrow().orekit();
                return new FieldIntelsatElevenElementsPropagator<>(new FieldIntelsatElevenElements<>(first.getDate(), small.apply(0).multiply(100.0), small.apply(1), small.apply(2).multiply(0.01), small.apply(3), small.apply(4).multiply(0.1),
                    small.apply(5), small.apply(6).multiply(0.1), small.apply(7), small.apply(8).multiply(0.1), small.apply(9), small.apply(10).multiply(0.1)), a.frame.orekit(), fixed, a.laws.getFirst().orekit(), kind.read(a.mass, 0));
            }
            if (a.model == 7) {
                FieldKeplerianOrbit<T> k = (FieldKeplerianOrbit<T>) OrbitParamsType.KEPLERIAN.convertType(first.getOrbit());
                T none = kind.field.getZero();
                FieldTLE<T> tle = new FieldTLE<>(1, 'U', 2000, 1, "A", 0, 1, k.getDate(), k.getKeplerianMeanMotion(), none, none, k.getE(), k.getI(), k.getPeriapsisArgument(), k.getRightAscensionOfAscendingNode(), k.getMeanAnomaly(), 1,
                    kind.read(a.mu, 0), TimeScalesFactory.getUTC());
                return FieldTLEPropagator.selectExtrapolator(tle, a.laws.getFirst().orekit(), kind.read(a.mass, 0), a.frame.orekit());
            }
            if (a.model > 4) {
                Numeric n = a.numeric;
                double[] f = n.absolute;
                PropagationType type = n.set == 1 ? PropagationType.MEAN : PropagationType.OSCULATING;
                T mu = kind.read(a.mu, 0), mass = kind.read(a.mass, 0);
                AttitudeProvider law = a.laws.getFirst().orekit();
                return a.model == 5 ? new FieldEcksteinHechlerPropagator<>(first.getOrbit(), law, mass, f[0], mu, f[2], f[3], f[4], f[5], f[6], type)
                    : new FieldBrouwerLyddanePropagator<>(first.getOrbit(), law, mass, f[0], mu, f[2], f[3], f[4], f[5], type, n.steps[0]);
            }
            // the last state is for events
            List<FieldSpacecraftState<T>> known = states.subList(0, states.size() - 1);
            if (known.contains(null)) throw new NoSuchElementException();
            FieldSpacecraftStateInterpolator<T> how = new FieldSpacecraftStateInterpolator<>(a.points, a.threshold, a.frame.orekit(), a.frame.orekit());
            return a.model == 2 ? new FieldEphemeris<>(known, how) : new FieldEphemeris<>(known, how, a.laws.getFirst().orekit());
        }

        /** A navigation satellite, from the elements of the first state or from that itself. */
        private <O extends GNSSOrbitalElements<O>> FieldAbstractPropagator<T> navigation(O base, FieldSpacecraftState<T> first, T[] more, Frame fixed) {
            FieldKeplerianOrbit<T> k = (FieldKeplerianOrbit<T>) OrbitParamsType.KEPLERIAN.convertType(first.getOrbit());
            FieldGnssOrbitalElements<T, O> elements = base.toField(k, more, x -> kind.field.getZero().newInstance(x));
            AttitudeProvider law = a.laws.getFirst().orekit();
            return a.numeric.angle == 1 ? new FieldGnssPropagator<>(first, elements, fixed, law, kind.read(a.mass, 0)) : new FieldGnssPropagator<>(elements, a.frame.orekit(), fixed, law, kind.read(a.mass, 0));
        }

        double[] row() {
            states = a.states.stream().map(g -> FieldSpacecraftCases.read(kind, new Numbers<>(kind, g.x()), g)).toList();
            var held = new Object() { FieldAbstractPropagator<T> p; };
            if (!works(() -> held.p = ordered(make()))) { missing(); log.put(-1); return kind.row(log.all); }
            boolean part = false;
            for (Task t : a.tasks) {
                FieldAbstractPropagator<T> p = held.p;
                FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, t.date, kind.read(t.shift, 0)), start = FieldCoordinateCases.at(kind, t.start, kind.read(t.startShift, 0));
                if (t.what >= 10 && part) { log.put(1000 + t.what); continue; }
                log.put(1000 + t.what);
                boolean good = true;
                switch (t.what) {
                    case 0, 1 -> {
                        FieldPropagationStepRecorder<T> recorder = new FieldPropagationStepRecorder<>();
                        p.clearEventsDetectors();
                        // what a former failure has left there must not speak now
                        FieldStepHandlerMultiplexer<T> steps = p.getMultiplexer();
                        hushed = true;
                        steps.clear();
                        steps.finish(null);
                        hushed = false;
                        ended = false;
                        asked = 0;
                        if (!(p instanceof FieldAbstractIntegratedPropagator<T>)) steps.add(new FieldOrekitStepHandler<>() {
                            @Override public void handleStep(FieldOrekitStepInterpolator<T> step) { if (ended) throw new Endless(); ended = true; }
                            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> end) { ended = false; }
                        });
                        if ((t.handlers & 1) != 0) steps.add(new Seer(10, false, 0));
                        if ((t.handlers & 2) != 0) steps.add(kind.read(t.seconds, 0), new Seer(20, false, 0));
                        if ((t.handlers & 4) != 0) steps.add(new Seer(30, true, 0));
                        if ((t.handlers & 8) != 0) steps.add(new Seer(40, false, 3));
                        if ((t.handlers & 16) != 0) steps.add(recorder);
                        if ((t.handlers & 32) != 0) steps.add(new Company(kind.read(t.seconds, 0)));
                        int k = 0;
                        for (int d = 0; d < a.watches.size(); d++) if ((t.watched >> d & 1) != 0) {
                            Watch w = a.watches.get(d);
                            p.addEventDetector(kicking(w, new Detector(w.what, kind.read(w.c, 0), new FieldEventDetectionSettings<>(w.interval, kind.read(w.threshold, 0), w.most), new Watcher(k++, w))));
                        }
                        var end = new Object() { FieldSpacecraftState<T> s; boolean endless; };
                        boolean arrived = works(() -> { try { end.s = t.what == 0 ? p.propagate(date) : p.propagate(start, date); } catch (Endless e) { end.endless = true; } });
                        // the search for the date of an event puts it into an exception of its own
                        end.endless |= asked > MOST;
                        Throwable stopped = why;
                        if ((t.handlers & 16) != 0) recorder.copyStates().forEach(s -> note(60, s));
                        int here = log.all.size();
                        Throwable reason = arrived || end.endless ? null : stopped;
                        whole(() -> { if (reason instanceof RuntimeException e) throw e; if (reason instanceof Error e) throw e; if (!arrived || end.endless) throw new NoSuchElementException(); return end.s; });
                        if (end.endless) { reasons.forget(here); log.put(-7); return kind.row(log.all); }
                    }
                    case 2 -> whole(p::getInitialState);
                    case 3 -> whole(() -> p.updateAdditionalData(((FieldAbstractAnalyticalPropagator<T>) p).basicPropagate(date)));
                    case 4 -> { quiet(p); var got = new Object() { FieldVector3D<T> x; boolean endless; }; good = works(() -> { try { got.x = position(p, date, t.frame.orekit()); } catch (Endless e) { got.endless = true; } }) && !got.endless; if (good) log.vector(got.x); }
                    case 5 -> { quiet(p); var got = new Object() { TimeStampedFieldPVCoordinates<T> x; boolean endless; }; good = works(() -> { try { got.x = p.getPVCoordinates(date, t.frame.orekit()); } catch (Endless e) { got.endless = true; } }) && !got.endless; if (good) { date(got.x.getDate()); log.place(got.x); } }
                    case 6 -> good = works(() -> p.addAdditionalDataProvider(provider(a.data.get(t.which))));
                    case 7 -> p.removeAdditionalDataProvider(t.which == 3 ? "" : NAMES[t.which]);
                    case 8 -> p.setAttitudeProvider(a.laws.get(t.which).orekit());
                    case 9 -> { FieldSpacecraftState<T> s = states.get(t.which); good = s != null && works(() -> p.resetInitialState(s)); }
                    case 11 -> good = works(() -> ((FieldAbstractIntegratedPropagator<T>) p).addAdditionalDerivativesProvider(more(a.numeric.equations.get(t.which))));
                    case 12 -> ((FieldNumericalPropagator<T>) p).addForceModel(force(a.numeric.forces.get(t.which)));
                    case 13 -> { T mu = kind.read(a.mu, 0); if (p instanceof FieldDSSTPropagator<T> mean) mean.setMu(mu); else ((FieldNumericalPropagator<T>) p).setMu(mu); }
                    default -> {
                        var got = new Object() { FieldBoundedPropagator<T> x; };
                        // without any step Orekit has a NullPointerException
                        good = works(() -> { try { got.x = (a.model == 4 || a.model == 10 ? generator : p.getEphemerisGenerator()).getGeneratedEphemeris(); } catch (NullPointerException e) { throw new NoSuchElementException(); } if ((a.model == 4 || a.model == 10) && holey(got.x.getInitialState())) throw new NoSuchElementException(); });
                        if (good) { date(got.x.getMinDate()); date(got.x.getMaxDate()); held.p = ordered((FieldAbstractPropagator<T>) got.x); part = true; }
                    }
                }
                if (!good) { missing(); log.put(-1); }
                log.put(held.p.getFrame() == t.frame.orekit() ? 1 : 0);
                date(startOf(held.p));
                log.put(held.p.getAdditionalDataProviders().size());
            }
            return kind.row(log.all);
        }

        /** Without an orbit Orekit gives the coordinates in the wrong frame (F233). */
        private FieldVector3D<T> position(FieldAbstractPropagator<T> p, FieldAbsoluteDate<T> date, Frame frame) {
            FieldVector3D<T> x = p.getPosition(date, frame);
            if (p.getInitialState().isOrbitDefined()) return x;
            if (p instanceof FieldAbstractIntegratedPropagator<T>) {
                // what is told in this second propagation is not of the one asked for
                hushed = true;
                try { return new FieldSpacecraftCases.Place<>(p.propagate(date).getAbsPVA()).getPosition(frame); } finally { hushed = false; }
            }
            // a formula gives an orbit, whatever the initial state is that it refused
            FieldSpacecraftState<T> there = ((FieldAbstractAnalyticalPropagator<T>) p).basicPropagate(date);
            return there.isOrbitDefined() ? x : new FieldSpacecraftCases.Place<>(there.getAbsPVA()).getPosition(frame);
        }

        /** Nobody hears of what is asked for only a place, but it must end. */
        private void quiet(FieldAbstractPropagator<T> p) {
            p.clearEventsDetectors();
            hushed = true;
            p.getMultiplexer().clear();
            p.getMultiplexer().finish(null);
            hushed = false;
            ended = false;
            if (!(p instanceof FieldAbstractIntegratedPropagator<T>)) p.getMultiplexer().add(step -> { if (ended) throw new Endless(); ended = true; });
        }
    }

    /** Orekit puts data that nothing computes into states in the order of a HashMap, which nobody defines. With this map it is that of the initial state, as in the port. */
    private static <T extends CalculusFieldElement<T>> FieldAbstractPropagator<T> ordered(FieldAbstractPropagator<T> p) {
        try {
            var field = FieldAbstractPropagator.class.getDeclaredField("unmanagedStates");
            field.setAccessible(true);
            field.set(p, new LinkedHashMap<>((Map<?, ?>) field.get(p)));
            return p;
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** Where the next propagation starts, which only heirs of the class may ask for. */
    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> FieldAbsoluteDate<T> startOf(FieldAbstractPropagator<T> p) {
        try {
            var field = FieldAbstractPropagator.class.getDeclaredField("startDate");
            field.setAccessible(true);
            return (FieldAbsoluteDate<T>) field.get(p);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** What Rust gives, up to the number of values that Orekit has, and then how many there are. */
    private double[] rust(FieldKind<?> kind, RustFrameTree tree, Case a, int room) {
        try (Arena arena = Arena.ofConfined()) {
            int size = kind.size, s = a.states.size();
            List<double[]> x = new ArrayList<>();
            a.states.forEach(g -> x.add(g.x()));
            x.add(a.mu); x.add(a.mass);
            a.data.forEach(d -> x.add(d.c));
            a.watches.forEach(w -> { x.add(w.c); x.add(w.threshold); });
            a.tasks.forEach(t -> { x.add(t.shift); x.add(t.startShift); x.add(t.seconds); });
            Numeric n = a.numeric;
            n.forces.forEach(f -> x.add(f.c));
            n.equations.forEach(m -> x.add(m.c));
            MemorySegment stateDates = arena.allocate(JAVA_LONG, 4L * s), choices = arena.allocate(JAVA_INT, (long) s * FieldSpacecraftCases.CHOICES), taskDates = arena.allocate(JAVA_LONG, 4L * a.tasks.size() + 1);
            for (int i = 0; i < s; i++) {
                FieldCoordinateCases.write(stateDates, 4L * i, a.states.get(i).date());
                FieldCoordinateCases.write(stateDates, 4L * i + 2, a.states.get(i).turned());
                FieldSpacecraftCases.write(choices, i, a.states.get(i));
            }
            for (int i = 0; i < a.tasks.size(); i++) {
                FieldCoordinateCases.write(taskDates, 4L * i, a.tasks.get(i).date);
                FieldCoordinateCases.write(taskDates, 4L * i + 2, a.tasks.get(i).start);
            }
            MemorySegment from = arena.allocate(JAVA_LONG, 2), at = arena.allocate(368, 8), spans = arena.allocate(JAVA_LONG, 4L * n.forces.size() + 1);
            FieldCoordinateCases.write(from, 0, a.from);
            int[] numbers = {a.model, a.points, a.frame.rust(), s, a.laws.size(), a.data.size(), a.watches.size(), a.tasks.size()};
            MemorySegment.copy(numbers, 0, at, JAVA_INT, 0, 8);
            at.set(JAVA_DOUBLE, 32, a.threshold);
            MemorySegment.copy(from, 0, at, 40, 16);
            MemorySegment[] arrays = {
                arena.allocateFrom(JAVA_DOUBLE, x.stream().flatMapToDouble(Arrays::stream).toArray()), stateDates, choices,
                ints(arena, a.laws.stream().flatMapToInt(l -> IntStream.of(l.axes < 0 ? 0 : 1, Math.max(l.axes, 0), l.frame.rust()))), arena.allocateFrom(JAVA_DOUBLE, a.laws.stream().flatMapToDouble(l -> Arrays.stream(l.offset())).toArray()),
                ints(arena, a.data.stream().flatMapToInt(d -> IntStream.of(d.what, d.name, d.number))), ints(arena, a.watches.stream().flatMapToInt(w -> IntStream.of(w.what, w.most, w.number, w.answer, w.which))),
                arena.allocateFrom(JAVA_DOUBLE, a.watches.stream().mapToDouble(w -> w.interval).toArray()),
                ints(arena, a.tasks.stream().flatMapToInt(t -> IntStream.of(t.what, t.handlers, t.watched, t.frame.rust(), t.which))), taskDates};
            for (int i = 0; i < arrays.length; i++) at.set(ADDRESS, 56 + 8L * i, arrays[i]);
            MemorySegment.copy(new int[] {n.method, n.set, n.angle, n.attraction, n.goesOn ? 1 : 0, n.forces.size(), n.equations.size(), n.firstForces}, 0, at, JAVA_INT, 136, 8);
            double[] limits = Stream.of(n.steps, n.absolute, n.relative).flatMapToDouble(Arrays::stream).toArray();
            MemorySegment.copy(limits, 0, at, JAVA_DOUBLE, 168, limits.length);
            for (int i = 0; i < n.forces.size(); i++) { FieldCoordinateCases.write(spans, 4L * i, n.forces.get(i).from); FieldCoordinateCases.write(spans, 4L * i + 2, n.forces.get(i).to); }
            at.set(ADDRESS, 320, ints(arena, n.forces.stream().mapToInt(f -> f.what)));
            at.set(ADDRESS, 328, spans);
            at.set(ADDRESS, 336, ints(arena, n.equations.stream().flatMapToInt(m -> IntStream.of(m.name, m.count, m.waits, m.pushes ? 1 : 0))));
            if (a.model == 10) {
                at.set(ADDRESS, 344, RustMeanElements.write(arena, harmonics, a.from));
                at.set(JAVA_DOUBLE, 352, RATE);
                at.set(JAVA_INT, 360, sun.rust());
                at.set(JAVA_INT, 364, moon.rust());
            }
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) room * size + 1);
            long count = (long) FOLLOW.invokeExact(tree.handle, ephemeris.handle, kind.code, at, (long) room, out);
            out.setAtIndex(JAVA_DOUBLE, (long) room * size, count);
            return out.toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private static MemorySegment ints(Arena arena, IntStream x) { return arena.allocateFrom(JAVA_INT, x.toArray()); }

    private Pair any(List<Pair> frames) { return frames.get(r.nextInt(frames.size())); }

    private double[] number(FieldKind<?> kind, double value) { double[] x = new double[kind.size]; cases.put(x, kind.size, 0, value); return x; }

    private Law law(List<Pair> frames, List<Pair> inertial) {
        return r.nextBoolean() ? new Law(-1, null, any(frames)) : new Law(r.nextInt(AXES.length), r.nextInt(3) == 0 ? new double[3] : new double[] {c.uniform(-3, 3), c.uniform(-3, 3), c.uniform(-3, 3)}, any(inertial));
    }

    private Given state(FieldKind<?> kind, int way, int set, Orbit orbit, Pair in, int[] lengths, double[] shift) {
        AbsoluteDate at = orbit.getDate();
        TimeStampedAngularCoordinates turn = new TimeStampedAngularCoordinates(at, cases.rotation(), FrameTreeParity.vector(r, 1e-3), Vector3D.ZERO);
        Given g = cases.given(kind, way, set, r.nextInt(3), orbit, turn, c.uniform(100, 3000), r.nextInt(3) == 0 ? c.uniform(-1, 0) : 0, in, in, lengths, shift, at);
        // the attitude has the date of the path
        System.arraycopy(shift, 0, g.x(), (FieldSpacecraftCases.TURN + 10) * kind.size, kind.size);
        return g;
    }

    /** What the date of a state is shifted by: mostly nothing, since Orekit's two-body motion never arrives if that has derivatives. */
    private double[] own(FieldKind<?> kind) { return r.nextInt(12) == 0 ? cases.shift(kind) : new double[kind.size]; }

    /** Settings with accuracies from millimetres to kilometres, a few forces and equations. */
    private Numeric numeric(FieldKind<?> kind, List<Pair> frames, Orbit orbit, boolean free, int[] lengths, AbsoluteDate from, double end, double period) {
        double accuracy = Math.pow(10, c.uniform(-2, 3)), speed = accuracy / orbit.getPosition().getNorm();
        boolean open = orbit.getE() >= 1;
        int set = (r.nextInt(30) == 0) != free ? -1 : open ? 0 : r.nextInt(4);
        double[] absolute = new double[7], relative = new double[7];
        for (int i = 0; i < 6; i++) {
            absolute[i] = set <= 0 ? i < 3 ? accuracy : speed * orbit.getVelocity().getNorm() : i == 0 ? accuracy : speed;
            relative[i] = r.nextInt(3) == 0 ? 1e-9 : 0;
        }
        absolute[6] = 1e-3;
        boolean eighth = r.nextInt(3) > 0;
        // now and then no step is small enough
        double least = r.nextInt(10) == 0 ? period / 8 : 1e-3, most = period / (r.nextInt(3) == 0 ? c.uniform(4, 30) : 1);
        List<Shove> forces = IntStream.range(0, 4).mapToObj(i -> {
            int what = r.nextInt(36);
            what = what < 3 ? 0 : what < 6 ? 1 : what < 8 ? 2 : what < 12 ? 3 : what < 14 ? 4 : what < 15 ? 5 : what < 16 ? 6 : what < 20 ? 7 : what < 25 ? 8 : what < 26 ? 9 : what < 28 ? 10 : what < 30 ? 11 : set < 0 ? 8 : 12;
            // for a state without an orbit Orekit does not take the frame of nodes
            Pair frame = any(frames);
            if (what > 6) what |= r.nextInt(4) << 4 | r.nextInt(4) << 6 | frame.rust() << 8 | (r.nextInt(8) == 0 ? 1 : 0) << 16 | (what == 12 ? (r.nextBoolean() ? 1 : 0) << 17 | (r.nextInt(4) == 0 ? 1 : 0) << 18 | (r.nextInt(4) == 0 ? 1 : 0) << 19 : 0);
            double start = c.uniform(-0.2, 0.9) * end;
            return new Shove(what, number(kind, switch (what) { case 5 -> end * c.uniform(0, 3) / 1000; case 6 -> r.nextInt(3) == 0 ? 1e-9 : -1e-5; default -> c.uniform(0.1, 20); }), from.shiftedBy(start), from.shiftedBy(start + c.uniform(0.01, 0.5) * end), frame.orekit());
        }).toList();
        List<More> equations = IntStream.range(0, 3).mapToObj(i -> {
            int name = r.nextInt(3), count = lengths[name] > 0 && lengths[name] < 4 && r.nextInt(12) > 0 ? lengths[name] : 1, waits = r.nextInt(12);
            return new More(name, count, waits < 6 ? waits / 2 : waits == 11 ? 4 : 3, r.nextInt(3) == 0, number(kind, c.uniform(-3, 3)));
        }).toList();
        return new Numeric(eighth ? 8 : 4, set, r.nextInt(3), r.nextInt(4) == 0 ? r.nextInt(4) : 0, r.nextInt(5) > 0, r.nextInt(3), new double[] {least, most, r.nextInt(4) == 0 ? c.uniform(0.5, 1.1) * most : 0, period / c.uniform(15, 60), r.nextInt(10) == 0 ? r.nextInt(1, 500) : 8000},
            absolute, relative, forces, equations);
    }

    /** Whether the elements that are given and told are osculating, a few forces, and steps for mean elements. */
    private Numeric averaged(Numeric n, List<Pair> frames, AbsoluteDate from, double period) {
        List<Shove> forces = IntStream.range(0, r.nextInt(4)).mapToObj(i -> {
            int what = r.nextInt(6);
            Pair frame = what == 2 || r.nextInt(3) > 0 ? any(turning) : any(frames);
            return new Shove(what | frame.rust() << 8, n.forces.get(i).c, from, from, frame.orekit());
        }).toList();
        double speed = n.steps[1] / period * 1e-8;
        double[] absolute = {speed * 1e7, speed, speed, speed, speed, speed, 1e-3};
        return new Numeric(n.method, r.nextInt(2), r.nextInt(3) == 0 ? 0 : 1, n.attraction & 1, n.goesOn, 0, n.steps, absolute, n.relative, forces, n.equations);
    }

    /** Mean elements for each part of SGP4 and SDP4: perigees around all limits of the atmosphere, nearly circular orbits, those of half a day and a day, and orbits near the equator. */
    private Orbit catalogued(Orbit orbit) {
        int what = r.nextInt(10);
        double mu = orbit.getMu(), e = switch (what) { case 0 -> c.uniform(0, 1.5e-4); case 5, 6, 7 -> c.uniform(0.5, 0.76); case 8 -> c.uniform(0, 0.3); default -> c.uniform(0, 0.2); };
        double turns = switch (what) { case 5, 6, 7 -> c.uniform(1.894, 2.117); case 8 -> c.uniform(0.81, 1.19); case 9 -> c.uniform(0.3, 6); default -> 0; };
        double a = turns > 0 ? Math.cbrt(mu * Math.pow(86400 / (2 * Math.PI * turns), 2)) : (6378135 + 1000 * (what < 4 ? c.uniform(80, 240) : c.uniform(220, 1500))) / (1 - e);
        double i = switch (r.nextInt(8)) { case 0 -> c.uniform(0, 0.05); case 1 -> c.uniform(0.05, 0.25); case 2 -> c.uniform(2.9, 3.14); default -> c.uniform(0.2, 2.9); };
        return new KeplerianOrbit(a, e, i, c.uniform(-3, 3), c.uniform(-3, 3), c.uniform(-3, 3), PositionAngleType.MEAN, orbit.getFrame(), orbit.getDate(), mu);
    }

    /** The field of the Earth, at times another one, with drag or without, for osculating or mean elements. */
    private Numeric zonal(double end) {
        double[] field = {Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, Constants.EIGEN5C_EARTH_MU, Constants.EIGEN5C_EARTH_C20, Constants.EIGEN5C_EARTH_C30, Constants.EIGEN5C_EARTH_C40, Constants.EIGEN5C_EARTH_C50, Constants.EIGEN5C_EARTH_C60};
        if (r.nextInt(4) == 0) for (int i = 2; i < 7; i++) field[i] *= c.uniform(-2, 2);
        // the drag changes the orbit by as much as it can or a little
        double m2 = r.nextInt(3) == 0 ? 0 : r.nextInt(12) == 0 ? c.uniform(-1, 1) / end : c.uniform(-1e-9, 1e-9) / end;
        return new Numeric(0, r.nextInt(5) == 0 ? 1 : 0, 0, 0, false, 0, new double[] {m2, 0, 0, 0, 0}, field, new double[7], List.of(), List.of());
    }

    private Case one(FieldKind<?> kind, List<Pair> frames, List<Pair> inertial, AbsoluteDate from) {
        boolean averaged = kinds == 10, integrated = kinds == 4 || averaged, zonal = kinds == 5, lines = kinds == 7;
        int model = averaged ? 10 : integrated ? 4 : zonal ? 5 + r.nextInt(2) : lines ? 7 : kinds >= 8 ? kinds : r.nextInt(8);
        if (kinds == 0) model = model < 2 ? 0 : model < 6 ? 1 : model - 4;
        boolean known = model == 2 || model == 3;
        Orbit orbit = FrameTreeParity.orbit(r, FramesFactory.getGCRF(), from);
        // mostly orbits that the model allows
        if (zonal && r.nextInt(12) > 0) orbit = new KeplerianOrbit(c.uniform(6.8e6, 2e7), r.nextInt(8) == 0 ? 0 : model == 5 ? c.uniform(0, 0.09) : c.uniform(0, 0.6), r.nextInt(10) == 0 ? c.uniform(0, 0.01) : c.uniform(0.05, 3.1), c.uniform(0, 6), c.uniform(0, 6), c.uniform(-3, 3), PositionAngleType.TRUE, orbit.getFrame(), from, orbit.getMu());
        if (lines && r.nextInt(12) > 0) orbit = catalogued(orbit);
        if (averaged && r.nextInt(12) > 0) orbit = new KeplerianOrbit(c.uniform(6.9e6, r.nextInt(3) == 0 ? 4.5e7 : 9e6), r.nextInt(8) == 0 ? 0 : c.uniform(0, r.nextInt(5) == 0 ? 0.7 : 0.05), c.uniform(0.05, 3.0), c.uniform(0, 6), c.uniform(0, 6), c.uniform(-3, 3), PositionAngleType.TRUE, orbit.getFrame(), from, orbit.getMu());
        boolean open = orbit.getE() >= 1;
        // elements of other kinds cannot go on
        if (open) orbit = new CartesianOrbit(orbit);
        double period = open ? 6000 : Math.min(orbit.getKeplerianPeriod(), 90000);
        // mean elements change slowly
        if (averaged) period = Math.min(period * c.uniform(1, 15), 200000);
        Pair in = r.nextInt(30) == 0 ? any(frames) : any(inertial);
        int[] lengths = cases.lengths(true);
        int way = model > 1 && r.nextInt(6) == 0 ? 3 : r.nextInt(3), set = r.nextInt(open ? 2 : 4);
        List<Given> states = new ArrayList<>();
        double end = c.uniform(0.2, 2) * period;
        if (known) {
            int m = r.nextInt(1, 7);
            double[] shift = own(kind);
            for (int i = 0; i < m; i++) states.add(state(kind, way, set, later(orbit, end * i / Math.max(1, m - 1)), in, lengths, r.nextInt(10) == 0 ? own(kind) : shift));
            if (r.nextInt(8) == 0) Collections.swap(states, r.nextInt(m), r.nextInt(m));
            if (r.nextInt(20) == 0) states.set(r.nextInt(m), state(kind, 3 - way, set, orbit, in, r.nextBoolean() ? lengths : cases.lengths(true), new double[kind.size]));
        } else states.add(state(kind, r.nextInt(40) == 0 ? 3 : way, set, orbit, in, lengths, own(kind)));
        // for new beginnings and for events
        Orbit other = later(orbit, c.uniform(0, 1) * end);
        states.add(state(kind, r.nextInt(20) == 0 ? 3 : r.nextInt(3), r.nextInt(open ? 2 : 4), other, r.nextInt(8) == 0 ? any(inertial) : in, r.nextInt(3) == 0 ? cases.lengths(true) : lengths, own(kind)));
        int points = kinds >= 8 ? any(turning).rust() : known ? r.nextInt(1, Math.max(2, states.size() - 1) + (r.nextInt(12) == 0 ? 1 : 0)) : 2;

        List<Law> laws = IntStream.range(0, 3).mapToObj(i -> law(frames, inertial)).toList();
        List<Data> data = new ArrayList<>();
        for (int i = 0; i < 4; i++) {
            int what = r.nextInt(12);
            what = what < 4 ? 0 : what < 7 ? 1 : what < 8 ? 2 : what < 10 ? 3 : what < 11 ? 4 : 5;
            data.add(new Data(what, r.nextInt(3), r.nextInt(3), number(kind, what == 4 ? c.uniform(0, 3) * end : c.uniform(-30, 30))));
        }
        List<Watch> watches = new ArrayList<>();
        for (int i = 0; i < 3; i++) {
            int what = r.nextInt(16);
            what = what < 4 ? 0 : what < 6 ? 1 : what < 9 ? 2 : what < 11 ? 3 : what < 13 ? 4 : what < 14 ? 5 : 6;
            double at = r.nextInt(5) == 0 ? r.nextInt(3) * end / 2 : c.uniform(-0.1, 1.2) * end;
            double v = switch (what) { case 4 -> end / c.uniform(0.3, 4); case 6 -> c.uniform(100, 3000); default -> at; };
            double[] value = number(kind, v == 0 ? 1 : v);
            int answer = r.nextInt(12);
            // now and then two at the same date
            if (i > 0 && what == 0 && watches.getFirst().what == 0 && r.nextBoolean()) value = watches.getFirst().c;
            watches.add(new Watch(what, value, number(kind, Math.pow(10, c.uniform(-9, 0))), end / c.uniform(1.5, 12), r.nextInt(10) == 0 ? 3 : 100, r.nextInt(1, 3), answer > 10 ? 0 : answer, r.nextInt(6)));
        }
        Numeric plain = integrated ? numeric(kind, frames, orbit, way == 3, lengths, from, end, period) : null;
        Numeric numeric = averaged ? averaged(plain, frames, from, period) : integrated ? plain : zonal ? zonal(end) : kinds >= 8 ? new Numeric(0, kinds == 9 ? r.nextInt(5) : 0, kinds == 9 ? r.nextInt(2) : 0, 0, false, 0, new double[5], new double[7], IntStream.range(0, 7).mapToDouble(i -> c.uniform(-0.1, 0.1)).toArray(), List.of(), List.of()) : Numeric.NONE;
        List<Task> tasks = new ArrayList<>();
        int n = r.nextInt(3, 8);
        for (int i = 0; i < n; i++) {
            int[] often = {0, 0, 0, 0, 1, 1, 2, 3, 4, 5, 6, 6, 6, 7, 8, 9, 10};
            if (integrated) often = new int[] {0, 0, 0, 0, 1, 1, 2, 4, 5, 6, 6, 7, 8, 9, 10, 10, 11, 11, 11, 12, 12, 13, 3};
            if (averaged) often = new int[] {0, 0, 0, 0, 0, 1, 1, 2, 4, 5, 6, 7, 8, 9, 10, 10, 11, 13};
            int what = often[r.nextInt(often.length)];
            double at = r.nextInt(8) == 0 ? r.nextInt(3) * end / 2 : c.uniform(known ? -0.02 : -0.5, known ? 1.02 : 1.5) * end, start = c.uniform(known ? 0 : -0.5, 1) * end;
            double[] shift = cases.shift(kind);
            if (r.nextInt(3) != 0) shift = new double[kind.size];
            tasks.add(new Task(what, r.nextInt(4) == 0 ? 0 : r.nextInt(64) & (r.nextInt(5) == 0 ? 63 : 55), r.nextInt(3) == 0 ? 0 : r.nextInt(8), r.nextInt(3) == 0 ? in : any(frames),
                switch (what) { case 6, 7, 12 -> r.nextInt(4); case 8, 11 -> r.nextInt(3); case 9 -> r.nextInt(2) == 0 ? 0 : states.size() - 1; default -> r.nextInt(2); },
                from.shiftedBy(at), shift, from.shiftedBy(start), r.nextInt(4) == 0 ? own(kind) : new double[kind.size], number(kind, end / c.uniform(1.5, 9) * (r.nextInt(5) == 0 ? -1 : 1))));
        }
        return new Case(model, points, lines ? teme : r.nextInt(6) == 0 ? any(inertial) : in, r.nextBoolean() ? 1e-3 : 0.02 * end, from, states, lines ? number(kind, r.nextInt(5) == 0 ? 0 : Math.pow(10, c.uniform(-7, -2)) * (r.nextInt(5) == 0 ? -1 : 1)) : number(kind, orbit.getMu() * (r.nextInt(3) == 0 ? c.uniform(0.99, 1.01) : 1)), number(kind, c.uniform(50, 2000)), laws, data, watches, tasks, numeric);
    }

    private void all(FieldKind<?> kind, RustFrameTree tree, List<Pair> frames, List<Pair> inertial, List<AbsoluteDate> dates, int n) {
        List<Case> all = new ArrayList<>();
        for (int i = 0; i < n; i++) all.add(one(kind, frames, inertial, dates.get(r.nextInt(dates.size()))));
        List<Run<?>> runs = new ArrayList<>();
        for (Case one : all) runs.add(new Run<>(kind, frames, one));
        double[][] want = IntStream.range(0, n).parallel().mapToObj(i -> runs.get(i).row()).toArray(double[][]::new);
        long refused = Arrays.stream(want).filter(w -> w.length == kind.size).count(), endless = Arrays.stream(want).filter(w -> w[w.length - kind.size] == -7).count();
        // one row for each case, all in a line
        int[] otherReasons = {0};
        double[][] got = IntStream.range(0, n).mapToObj(i -> {
            double[] row = rust(kind, tree, all.get(i), want[i].length / kind.size);
            otherReasons[0] += runs.get(i).reasons.compare(kind.name + ", case " + i + ", place", context);
            return row;
        }).toArray(double[][]::new);
        for (int i = 0; i < n; i++) { int k = want[i].length; want[i] = Arrays.copyOf(want[i], k + 1); want[i][k] = k / kind.size; }
        String detail = "";
        for (int i = 0; i < n && detail.isEmpty(); i++) if (!Arrays.equals(want[i], got[i])) detail = where(kind, all.get(i), i, want[i], got[i]);
        // which others are wrong, with the forces on mean elements and the kinds of these at the start and at the end
        if (kinds == 10) detail += IntStream.range(0, n).filter(i -> !Arrays.equals(want[i], got[i])).mapToObj(i -> { Numeric m = all.get(i).numeric; return i + ":" + m.set + m.angle + m.forces.stream().map(f -> f.what & 255).toList(); }).toList();
        double[] line = Arrays.stream(want).flatMapToDouble(Arrays::stream).toArray(), ours = Arrays.stream(got).flatMapToDouble(Arrays::stream).toArray();
        System.out.println(kind.name + ": " + RustErrors.compared());
        c.compare(kind.name + ", reasons of refused cases", 1, c.rows(1, i -> new double[] {otherReasons[0]}), i -> new double[1]);
        c.compare(kind.name + ", " + n + " cases (" + refused + " refused, " + endless + " without end)" + detail, 1, c.rows(1, i -> ours), i -> line);
    }

    /** Further on the way, without other forces where they would make it one that the elements cannot hold. */
    static Orbit later(Orbit orbit, double dt) {
        try { Orbit there = orbit.shiftedBy(dt); if (there.getE() >= 1 == orbit.getE() >= 1) return there; } catch (OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) { }
        PVCoordinates pv = orbit.getPVCoordinates();
        return new CartesianOrbit(new PVCoordinates(pv.getPosition(), pv.getVelocity()), orbit.getFrame(), orbit.getDate(), orbit.getMu()).shiftedBy(dt);
    }

    /** The values around one. */
    static String near(double[] x, int j, int size) {
        return IntStream.range(j / size - 8, j / size + 5).filter(k -> k >= 0 && k * size < x.length).mapToObj(k -> String.valueOf(x[k * size])).toList().toString();
    }

    private static String where(FieldKind<?> kind, Case a, int i, double[] want, double[] got) {
        int j = Arrays.mismatch(want, got), task = 0;
        for (int k = 0; k <= Math.min(j, want.length - 1); k += kind.size) if (want[k] >= 1000 && want[k] <= 1013) task++;
        return " [case " + i + ", model " + a.model + ", value " + j / kind.size + "." + j % kind.size + " of " + want.length / kind.size + " and " + (long) got[got.length - 1] + ", task " + task + " of " + a.tasks.stream().map(t -> t.what + "/" + t.handlers + "/" + t.watched).toList()
            + ", near " + near(want, j, kind.size) + " and " + near(got, j, kind.size) + ", " + (a.model == 4 || a.model == 10 ? "order " + a.numeric.method + ", set " + a.numeric.set + "/" + a.numeric.angle + ", attraction " + a.numeric.attraction + ", forces " + a.numeric.forces.stream().map(f -> f.what).toList() + ", first " + a.numeric.firstForces + ", " : "") + "detectors " + a.watches.stream().map(w -> w.what + ">" + w.answer).toList() + ", data " + a.data.stream().map(d -> d.what + "." + d.name).toList() + "]";
    }

    public static void main(String[] args) throws Throwable { run(args.length > 0 ? Integer.parseInt(args[0]) : 150, new FieldPropagatorParity(110, 0)); }

    static void run(int n, FieldPropagatorParity p) throws Throwable {
        Path data = Setup.orekitData();
        List<AbsoluteDate> dates = EarthFramesParity.dates(300, 5, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        if (p.kinds == 10) {
            // the ephemeris is only for some weeks
            dates = IntStream.range(0, 100).mapToObj(i -> start.shiftedBy(86400 * p.c.uniform(12, 28))).toList();
            var field = GravityFieldFactory.getConstantUnnormalizedProvider(4, 4, start);
            var harmonics = field.onDate(start);
            double[][] c = new double[5][5], s = new double[5][5];
            for (int i = 0; i < 5; i++) for (int m = 0; m <= i; m++) { c[i][m] = harmonics.getUnnormalizedCnm(i, m); s[i][m] = harmonics.getUnnormalizedSnm(i, m); }
            p.harmonics = GravityFieldFactory.getUnnormalizedProvider(field.getAe(), field.getMu() * (1 - 3e-7), field.getTideSystem(), c, s);
        }
        // events that shift the state again and again can take a satellite with mean elements far from where it started, and Orekit knows the Sun and the Moon there too
        double span = p.kinds == 10 ? 10 * Constants.JULIAN_YEAR : 0;
        try (World world = new World(data, start.shiftedBy(-span), start.shiftedBy(span + 86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            List<Known> known = world.earth();
            List<Pair> frames = new ArrayList<>(List.of(known.getFirst().in(tree), known.getLast().in(tree)));
            for (int i = 1; i < known.size(); i += 5) { Pair f = known.get(i).in(tree); if (frames.stream().noneMatch(g -> g.rust() == f.rust() || g.orekit() == f.orekit())) frames.add(f); }
            p.teme = known.getLast().in(tree);
            p.turning = List.copyOf(frames);
            p.ephemeris = world.ephemeris;
            p.context = world.context(IERSConventions.IERS_2010, false);
            p.sun = new Pair(null, tree.body(world.ephemeris, new BodyFrame(Center.SOLAR_SYSTEM_BARYCENTER, Axes.ICRF)));
            p.moon = new Pair(null, tree.body(world.ephemeris, new BodyFrame(Center.EARTH, Axes.ICRF)));
            for (int i = 0; i < 5; i++) frames.add(FrameTreeParity.hang(p.r, tree, p.any(frames), dates.get(p.r.nextInt(dates.size())), "frame " + i));
            List<Pair> inertial = frames.stream().filter(f -> f.orekit().isPseudoInertial()).toList();
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.all(kind, tree, frames, inertial, dates, n);
        }
        p.c.finish();
    }
}
