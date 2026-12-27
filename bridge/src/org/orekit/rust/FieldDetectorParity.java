package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.ode.events.Action;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.models.earth.EarthStandardAtmosphereRefraction;
import org.orekit.models.AtmosphericRefractionModel;
import org.orekit.orbits.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.propagation.analytical.FieldKeplerianPropagator;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.functions.*;
import org.orekit.propagation.events.handlers.*;
import org.orekit.propagation.events.intervals.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FieldSpacecraftCases.Given;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares detectors with derivatives with Orekit bit for bit: every kind that has a field version, each made into others by filters, shifts, opposites and combinations of several. First the
 * values themselves with all their derivatives and the longest intervals between checks, at states in and out of order as a search asks for them; then what handlers and a logger hear of events
 * during a propagation by two-body motion, forward and backward, with all answers to them.
 */
public final class FieldDetectorParity {
    private static final MethodHandle WATCH = Native.bind("orekit_rs_field_detectors", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS));
    private static final double SUN = 6.957e8, EARTH = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLAT = Constants.WGS84_EARTH_FLATTENING;
    /** How many kinds of measures there are, and those that need no more than a station or a body fixed in a frame. */
    private static final int KINDS = 26;

    private final EnvironmentCheck c = new EnvironmentCheck(111);
    private final SplittableRandom r = c.random;
    private final FieldSpacecraftCases cases = new FieldSpacecraftCases(c);
    private World world;
    private RustFrameTree tree;
    private List<Pair> frames, inertial, stations;
    private Pair itrf, sun, moon;

    /** One step of building detectors, see the Rust side. The numbers with derivatives are three of its own and the accuracy. */
    record Node(int what, Pair frame, int[] who, int[] check, double[] f, double[] g, AbsoluteDate[] dates, double[][] x) { }

    /** Several detectors and the states at which they are asked, or from the first of which they are watched. */
    record Case(List<Given> states, List<Node> nodes, int detectors, int restart, boolean forward, boolean logged, AbsoluteDate from, AbsoluteDate target, List<int[]> plans, List<double[]> amounts, double[] shift) { }

    /** What Orekit does with a case. */
    private final class Run<T extends CalculusFieldElement<T>> {
        final FieldKind<T> kind;
        final Case a;
        final Results<T> log;
        final List<FieldSpacecraftState<T>> states;
        final FieldEventsLogger<T> logger = new FieldEventsLogger<>();
        /** Those whose handler is told, by number. */
        final Map<FieldEventDetector<T>, Integer> numbers = new IdentityHashMap<>();

        Run(FieldKind<T> kind, Case a) {
            this.kind = kind; this.a = a; this.log = new Results<>(kind);
            this.states = a.states.stream().map(g -> FieldSpacecraftCases.read(kind, new Numbers<>(kind, g.x()), g)).toList();
        }

        void date(FieldAbsoluteDate<T> at) { log.put(at.durationFrom(a.from)); }

        /** As the Rust side does it for propagators. */
        @SuppressWarnings("unchecked")
        void note(double code, FieldSpacecraftState<T> s) {
            log.put(code);
            date(s.getDate());
            FieldPVCoordinates<T> pv = s.getPVCoordinates();
            log.vector(pv.getPosition()); log.vector(pv.getVelocity());
            log.rotation(s.getAttitude().getRotation());
            log.vector(s.getAttitude().getSpin());
            log.put(s.getMass()); log.put(s.getMassRate());
            for (String name : FieldSpacecraftCases.NAMES) {
                Object thing = s.hasAdditionalData(name) ? s.getAdditionalData(name) : null;
                if (thing == null) log.put(-1.0);
                else if (thing instanceof Integer n) log.put(n);
                else if (thing instanceof Long) log.put(-3.0);
                else if (((T[]) thing).length == 0) log.put(-2.0);
                else log.put(((T[]) thing)[0]);
            }
        }

        final class Watcher implements FieldEventHandler<T> {
            final int number;
            final T amount;
            int seen;
            /** A logger tells its handler twice of the start and of the end. */
            boolean begun, ended;
            Watcher(int number) { this.number = number; this.amount = kind.read(a.amounts.get(number), 0); }
            @Override public void init(FieldSpacecraftState<T> s, FieldAbsoluteDate<T> t, FieldEventDetector<T> d) { if (begun) return; begun = true; note(100 + number, s); date(t); }
            @Override public Action eventOccurred(FieldSpacecraftState<T> s, FieldEventDetector<T> d, boolean increasing) {
                arrived = false;
                note((increasing ? 110 : 120) + number, s);
                log.put(a.forward ? 1 : 2);
                int[] plan = a.plans.get(number);
                if (++seen != plan[2]) return Action.CONTINUE;
                return switch (plan[3]) {
                    case 0 -> Action.CONTINUE;
                    case 1 -> Action.STOP;
                    case 2 -> Action.RESET_DERIVATIVES;
                    case 8 -> throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "enough");
                    default -> Action.RESET_STATE;
                };
            }
            @Override public FieldSpacecraftState<T> resetState(FieldEventDetector<T> d, FieldSpacecraftState<T> s) {
                return switch (a.plans.get(number)[3]) {
                    case 3 -> s.withMass(s.getMass().subtract(amount));
                    case 4 -> {
                        TimeStampedFieldPVCoordinates<T> pv = s.getOrbit().getPVCoordinates();
                        FieldVector3D<T> v = pv.getVelocity().scalarMultiply(amount.multiply(1e-5).add(1));
                        int set = List.of(FieldOrbitCases.SETS).indexOf(s.getOrbit().getType());
                        yield new FieldSpacecraftState<>(FieldOrbitCases.through(set, new TimeStampedFieldPVCoordinates<>(pv.getDate(), pv.getPosition(), v, pv.getAcceleration()), s.getOrbit().getMu(), s.getFrame()), s.getAttitude()).withMass(s.getMass());
                    }
                    default -> s.shiftedBy(amount);
                };
            }
            @Override public void finish(FieldSpacecraftState<T> s, FieldEventDetector<T> d) { if (ended) return; ended = true; note(130 + number, s); }
        }

        T number(Node n, int k) { return kind.read(n.x[k], 0); }

        ExtendedPositionProvider who(int k) { return k == 0 ? BodyFramesParity.body(Center.SUN) : k == 1 ? BodyFramesParity.body(Center.MOON) : place(k - 10); }
        private ExtendedPositionProvider place(int rust) { return new FrameAdapter(byNumber(rust)); }
        /** The same, or the other satellite. */
        FieldPVCoordinatesProvider<T> field(int k) { return k == 2 ? states.getLast().isOrbitDefined() ? states.getLast().getOrbit() : states.getLast().getAbsPVA() : who(k).toFieldPVCoordinatesProvider(kind.field); }

        FieldAdaptableInterval<T> interval(Node n) {
            double[] g = n.g;
            return switch (n.check[0]) {
                case 0 -> FieldAdaptableInterval.of(g[0]);
                case 1 -> new FieldPeriodBasedAdaptableInterval<>(g[1], g[0]);
                case 2 -> DateDetectionAdaptableIntervalFactory.getDatesDetectionFieldInterval(fixed(n.dates[0]), fixed(n.dates[1]), fixed(n.dates[0].shiftedBy(g[2])));
                case 3 -> FieldAdaptableInterval.of(ApsideDetectionAdaptableIntervalFactory.getApsideDetectionAdaptableInterval());
                case 4 -> FieldAdaptableInterval.of(ApsideDetectionAdaptableIntervalFactory.getPeriapsisDetectionAdaptableInterval());
                case 5 -> FieldAdaptableInterval.of(ApsideDetectionAdaptableIntervalFactory.getApoapsisDetectionAdaptableInterval());
                default -> FieldAdaptableInterval.of(ElevationDetectionAdaptableIntervalFactory.getAdaptableInterval((TopocentricFrame) n.frame.orekit(), g[0], g[1], g[2]));
            };
        }
        FieldAbsoluteDate<T> fixed(AbsoluteDate date) { return new FieldAbsoluteDate<>(kind.field, date); }

        FieldAbstractDetector<?, T> leaf(Node n) {
            double[] f = n.f;
            T c = n.x.length > 0 ? number(n, 0) : null;
            Frame frame = n.frame.orekit();
            OneAxisEllipsoid body = f[6] > 0 ? new OneAxisEllipsoid(f[6], f[7], frame) : null;
            TopocentricFrame station = frame instanceof TopocentricFrame t ? t : null;
            AtmosphericRefractionModel air = f[8] > 0 ? new EarthStandardAtmosphereRefraction(f[8], f[9]) : null;
            var field = kind.field;
            var usual = new FieldEventDetectionSettings<>(field, EventDetectionSettings.getDefaultEventDetectionSettings());
            var on = new FieldContinueOnEvent<T>();
            return switch (n.what) {
                case 0 -> new FieldApsideDetector<>(usual, on);
                case 1 -> new FieldNodeDetector<>(field, frame);
                case 2 -> new FieldPlaneCrossingDetector<>(usual, on, new PlaneCrossingFunction(new Vector3D(f[0], f[1], f[2]), frame));
                case 3 -> new FieldAltitudeDetector<>(c, body);
                case 4 -> new FieldLatitudeCrossingDetector<>(field, body, f[0]);
                case 5 -> new Plain(usual, on, new LongitudeValueCrossingFunction(body, f[0]));
                case 6 -> new FieldLongitudeCrossingDetector<>(field, body, f[0]);
                case 7 -> new FieldLatitudeRangeCrossingDetector<>(field, body, f[0], f[1]);
                case 8 -> new FieldLongitudeRangeCrossingDetector<>(field, body, f[0], f[1]);
                case 9 -> new FieldLatitudeExtremumDetector<>(field, body);
                case 10 -> new FieldLongitudeExtremumDetector<>(field, body);
                case 11 -> new FieldSingleDateDetector<>(field, n.dates[0]);
                case 12 -> new FieldTimeIntervalDetector<>(field, TimeInterval.of(n.dates[0], n.dates[1]));
                case 13 -> new FieldElevationDetector<>(field, station).withConstantElevation(f[0]).withRefraction(air);
                case 14 -> new FieldElevationDetector<>(field, station).withElevationMask(new ElevationMask(new double[][] {{f[0], f[1]}, {f[2], f[3]}, {f[4], f[5]}, {f[6], f[7]}})).withRefraction(air);
                case 15 -> new FieldElevationExtremumDetector<>(field, station);
                case 16 -> new FieldGroundAtNightDetector<>(station, who(n.who[0]), c, air);
                case 17 -> {
                    var d = new FieldEclipseDetector<>(field, who(n.who[0]), f[0], body).withMargin(c);
                    yield n.who[1] == 1 ? d.withUmbra() : d.withPenumbra();
                }
                case 18 -> new FieldCylindricalShadowEclipseDetector<>(who(n.who[0]), c, usual, on);
                case 19 -> new FieldBetaAngleDetector<>(field, c, field(n.who[0]), frame);
                case 20 -> new FieldAngularSeparationDetector<>(who(n.who[0]), who(n.who[1]), c);
                case 21 -> new FieldExtremumAngularSeparationDetector<>(usual, on, who(n.who[0]), who(n.who[1]));
                case 22 -> new FieldRelativeDistanceDetector<>(field(n.who[0]), c);
                case 23 -> new FieldExtremumApproachDetector<>(field, field(n.who[0]));
                default -> {
                    var d = new FieldParameterDrivenDateIntervalDetector<>(field, "span", n.dates[0], n.dates[1]);
                    d.getStartDriver().setValue(f[0]);
                    d.getStopDriver().setValue(f[1]);
                    yield d;
                }
            };
        }

        /** Made at once, since the functions that change one add its dates anew, from the earliest on. */
        @SuppressWarnings("unchecked")
        private FieldDateDetector<T> dates(Node n, FieldEventHandler<T> handler) {
            FieldTimeStamped<T>[] given = new FieldTimeStamped[3];
            for (int k = 0; k < 3; k++) { FieldAbsoluteDate<T> at = fixed(a.from).shiftedBy(number(n, k)); given[k] = at; }
            return new FieldDateDetector<>(settings(n), handler, 0.0, given) { };
        }

        /** A detector of Orekit's functions that have none. */
        private final class Plain extends FieldAbstractDetector<Plain, T> {
            final EventFunction f;
            Plain(FieldEventDetectionSettings<T> how, FieldEventHandler<T> handler, EventFunction f) { super(f, how, handler); this.f = f; }
            @Override protected Plain create(FieldEventDetectionSettings<T> how, FieldEventHandler<T> handler) { return new Plain(how, handler, f); }
            @Override public T g(FieldSpacecraftState<T> s) { return f.value(s); }
        }

        private FieldEventDetectionSettings<T> settings(Node n) { return new FieldEventDetectionSettings<>(interval(n), number(n, 3), n.check[1]); }

        /** Detectors by the list of steps from its end. */
        private int next;
        private FieldEventDetector<T> build(FieldEventHandler<T> handler) {
            Node n = a.nodes.get(next--);
            if (n.what < 30) return logged(n.what == 24 ? dates(n, handler) : leaf(n).withDetectionSettings(settings(n)).withHandler(handler), handler);
            FieldEventHandler<T> none = new FieldContinueOnEvent<>();
            switch (n.what) {
                case 30: return logged(new FieldNegateDetector<>(build(none)).withHandler(handler), handler);
                case 31: case 32:
                    LinkedList<FieldEventDetector<T>> parts = new LinkedList<>();
                    for (int k = 0; k < n.who[0]; k++) parts.addFirst(build(none));
                    return logged((n.what == 31 ? FieldBooleanDetector.andCombine(parts) : FieldBooleanDetector.orCombine(parts)).withHandler(handler), handler);
                case 33: return new FieldEventShifter<>(build(handler), n.who[0] == 1, number(n, 0), number(n, 1));
                case 34: return new FieldEventSlopeFilter<>(build(handler), n.who[0] == 1 ? FilterType.TRIGGER_ONLY_INCREASING_EVENTS : FilterType.TRIGGER_ONLY_DECREASING_EVENTS);
                default:
                    T limit = number(n, 0);
                    return new FieldEventEnablingPredicateFilter<>(build(handler), (s, d, g) -> switch (n.who[0]) {
                        case 0 -> Math.abs(g.getReal()) < n.f[0];
                        case 1 -> s.getPosition().getZ().getReal() > 0;
                        default -> s.getDate().durationFrom(a.from).getReal() < limit.getReal();
                    });
            }
        }

        private FieldEventDetector<T> logged(FieldEventDetector<T> d, FieldEventHandler<T> handler) {
            if (!a.logged || !(handler instanceof Run<?>.Watcher w)) return d;
            numbers.put(d, w.number);
            return logger.monitorDetector(d);
        }

        /** A step up to the end that no event has followed yet. */
        boolean arrived;

        List<FieldEventDetector<T>> detectors() {
            next = a.nodes.size() - 1;
            LinkedList<FieldEventDetector<T>> all = new LinkedList<>();
            for (int k = a.detectors - 1; k >= 0; k--) all.addFirst(build(new Watcher(k)));
            return all;
        }

        double[] values() {
            if (states.getLast() == null) return kind.row(List.of(kind.field.getZero().newInstance(-5)));
            FieldSpacecraftState<T> first = states.stream().filter(Objects::nonNull).findFirst().orElseThrow();
            for (FieldEventDetector<T> d : detectors()) {
                FieldAbsoluteDate<T> target = first.getDate().shiftedBy(a.forward ? 1.0 : -1.0);
                List<T> before = List.copyOf(log.all);
                d.init(first, target);
                log.all.clear(); log.all.addAll(before);
                boolean forward = a.forward;
                for (int k = 0; k < states.size() - 1; k++) {
                    FieldSpacecraftState<T> s = states.get(k);
                    // now and then it is turned round again and again
                    boolean turned = a.restart > 100 && k > 0 && k % (a.restart - 100) == 0;
                    if (turned) forward = !forward;
                    if (s == null) { log.put(-6); continue; }
                    if (k == a.restart || turned) d.reset(s, s.getDate().shiftedBy(forward ? 1.0 : -1.0));
                    var got = new Object() { T g = kind.field.getZero().newInstance(Double.NaN); double longest = Double.NaN; };
                    FieldSpacecraftCases.works(() -> got.g = d.g(s));
                    boolean towards = forward;
                    FieldSpacecraftCases.works(() -> got.longest = d.getMaxCheckInterval().currentInterval(s, towards));
                    log.put(got.g);
                    log.put(got.longest);
                }
                log.put(d.getThreshold());
                log.put(d.getMaxIterationCount());
            }
            return kind.row(log.all);
        }

        double[] events() {
            if (states.getLast() == null) return kind.row(List.of(kind.field.getZero().newInstance(-5)));
            FieldSpacecraftState<T> first = states.getFirst();
            if (first == null || !first.isOrbitDefined()) return kind.row(List.of(kind.field.getZero().newInstance(-6)));
            var made = new Object() { FieldKeplerianPropagator<T> p; FieldSpacecraftState<T> end; boolean endless; };
            if (!FieldSpacecraftCases.works(() -> made.p = new FieldKeplerianPropagator<>(first.getOrbit()))) return kind.row(List.of(kind.field.getZero().newInstance(-7)));
            detectors().forEach(made.p::addEventDetector);
            // a second step to the end without an event between them means that Orekit would go on for ever (NEW-4)
            var endless = new RuntimeException();
            made.p.getMultiplexer().add(step -> { if (arrived) throw endless; arrived = true; });
            boolean good = FieldSpacecraftCases.works(() -> {
                try { made.end = made.p.propagate(FieldCoordinateCases.at(kind, a.target, kind.read(a.shift, 0))); }
                catch (RuntimeException e) { if (e != endless) throw e; made.endless = true; }
            });
            for (var e : logger.getLoggedEvents()) {
                note(200 + numbers.get(e.getEventDetector()), e.getState());
                log.put(e.isIncreasing() ? 1 : 0);
                switch (e.getAction()) { case CONTINUE -> log.put(0); case STOP -> log.put(1); case RESET_DERIVATIVES -> log.put(2); default -> note(3, e.getResetState()); }
            }
            if (made.endless) { log.put(-8); return kind.row(log.all); }
            cases.describe(log, frames, a.from, true, () -> { if (!good) throw new NoSuchElementException(); return made.end; });
            return kind.row(log.all);
        }
    }

    private Frame byNumber(int rust) { return frames.stream().filter(p -> p.rust() == rust).findFirst().orElseThrow().orekit(); }

    /** What Rust gives, up to the number of values that Orekit has, and then how many there are. */
    private double[] rust(FieldKind<?> kind, Case a, boolean propagate, int room) {
        try (Arena arena = Arena.ofConfined()) {
            int s = a.states.size(), n = a.nodes.size();
            List<double[]> x = new ArrayList<>();
            a.states.forEach(g -> x.add(g.x()));
            a.nodes.forEach(m -> { for (int k = 0; k < 4; k++) x.add(m.x.length > k ? m.x[k] : new double[kind.size]); });
            x.addAll(a.amounts);
            x.add(a.shift);
            MemorySegment dates = arena.allocate(JAVA_LONG, 4L * s), choices = arena.allocate(JAVA_INT, (long) s * FieldSpacecraftCases.CHOICES), nodes = arena.allocate(168L * n, 8), at = arena.allocate(104, 8);
            for (int i = 0; i < s; i++) {
                FieldCoordinateCases.write(dates, 4L * i, a.states.get(i).date());
                FieldCoordinateCases.write(dates, 4L * i + 2, a.states.get(i).turned());
                FieldSpacecraftCases.write(choices, i, a.states.get(i));
            }
            for (int i = 0; i < n; i++) {
                Node m = a.nodes.get(i);
                MemorySegment to = nodes.asSlice(168L * i, 168);
                MemorySegment.copy(new int[] {m.what, m.frame.rust(), m.who[0], m.who[1], m.check[0], m.check[1]}, 0, to, JAVA_INT, 0, 6);
                MemorySegment.copy(m.f, 0, to, JAVA_DOUBLE, 24, 10);
                MemorySegment.copy(m.g, 0, to, JAVA_DOUBLE, 104, 4);
                for (int k = 0; k < 2; k++) FieldCoordinateCases.write(to, 17 + 2 * k, m.dates[k]);
            }
            MemorySegment.copy(new int[] {s, n, a.detectors, sun.rust(), moon.rust(), a.restart, a.forward ? 1 : 0, a.logged ? 1 : 0}, 0, at, JAVA_INT, 0, 8);
            FieldCoordinateCases.write(at, 4, a.from);
            FieldCoordinateCases.write(at, 6, a.target);
            MemorySegment[] arrays = {arena.allocateFrom(JAVA_DOUBLE, x.stream().flatMapToDouble(Arrays::stream).toArray()), dates, choices, nodes,
                arena.allocateFrom(JAVA_INT, a.plans.stream().flatMapToInt(Arrays::stream).toArray())};
            for (int i = 0; i < arrays.length; i++) at.set(ADDRESS, 64 + 8L * i, arrays[i]);
            MemorySegment out = arena.allocate(JAVA_DOUBLE, room + 1L);
            long count = (long) WATCH.invokeExact(tree.handle, world.ephemeris.handle, kind.code, propagate ? 1 : 0, at, (long) room, out);
            out.setAtIndex(JAVA_DOUBLE, room, count);
            return out.toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private Pair any(List<Pair> some) { return some.get(r.nextInt(some.size())); }

    private double[] number(FieldKind<?> kind, double value) { double[] x = new double[kind.size]; cases.put(x, kind.size, 0, value); return x; }

    /** The Sun, the Moon, or the origin of a station, or if there may be one of another satellite. */
    private int someone(boolean satellite) { int k = r.nextInt(satellite ? 4 : 3); return k < 2 ? k : k == 3 ? 2 : 10 + any(stations).rust(); }

    /** A measure with values around zero for a satellite about the Earth. */
    private Node leaf(FieldKind<?> kind, int what, AbsoluteDate from, double end, PVCoordinates typical) {
        double[] f = new double[10], g = new double[4], b = {0, 0, 0};
        int[] who = new int[2];
        Pair frame = switch (what) { case 13, 14, 15, 16 -> any(stations); case 1, 2 -> any(frames); case 19 -> any(inertial); default -> r.nextInt(4) == 0 ? any(frames) : itrf; };
        if (what >= 3 && what <= 10 || what == 17) { f[6] = r.nextInt(6) == 0 ? 1.7374e6 : EARTH; f[7] = r.nextInt(6) == 0 ? 0 : r.nextInt(6) == 0 ? -0.02 : FLAT; }
        if (what == 13 || what == 14 || what == 16) if (r.nextBoolean()) { f[8] = c.uniform(8e4, 1.1e5); f[9] = c.uniform(250, 310); }
        double height = typical.getPosition().getNorm();
        AbsoluteDate[] dates = {from.shiftedBy(c.uniform(-0.1, 0.6) * end), from.shiftedBy(c.uniform(0.6, 1.1) * end)};
        switch (what) {
            case 2 -> { Vector3D v = new Vector3D(c.uniform(0.1, 9), new Vector3D(c.uniform(-3, 3), c.uniform(-1.5, 1.5))); f[0] = v.getX(); f[1] = v.getY(); f[2] = v.getZ(); }
            case 3 -> b[0] = (height - EARTH) * c.uniform(0.9, 1.1);
            case 4 -> f[0] = c.uniform(-1.2, 1.2);
            case 5, 6 -> f[0] = c.uniform(-3.2, 3.2);
            case 7 -> { f[0] = c.uniform(-1, 1); f[1] = c.uniform(-1, 1); }
            case 8 -> { f[0] = c.uniform(-3.1, 3.1); f[1] = c.uniform(-3.1, 3.1); }
            case 13 -> f[0] = c.uniform(-0.5, 0.5);
            case 14 -> { for (int k = 0; k < 4; k++) { f[2 * k] = 0.2 + 1.5 * k + c.uniform(0, 1); f[2 * k + 1] = c.uniform(-0.4, 0.4); } }
            case 16 -> { who[0] = r.nextInt(2); b[0] = c.uniform(-0.3, 0.1); }
            case 17 -> { who[0] = r.nextInt(3) == 0 ? 1 : 0; who[1] = r.nextInt(2); f[0] = who[0] == 0 ? SUN : 1.7374e6; b[0] = r.nextInt(3) == 0 ? 0 : c.uniform(-0.05, 0.05); if (r.nextInt(5) == 0) f[0] = 1e12; /* a light around the satellite */ }
            case 18 -> { who[0] = r.nextInt(2); b[0] = EARTH * c.uniform(0.9, 1.1); }
            case 19 -> { who[0] = someone(true); b[0] = c.uniform(-1, 1); }
            case 20 -> { who[0] = someone(false); who[1] = 10 + any(stations).rust(); if (who[0] == who[1]) who[0] = 0; b[0] = c.uniform(0, 2); }
            case 21 -> { who[0] = r.nextInt(2); who[1] = r.nextInt(3) == 0 ? 1 - who[0] : 10 + any(stations).rust(); }
            case 22 -> { who[0] = r.nextInt(3) == 0 ? 10 + any(stations).rust() : 2; b[0] = height * c.uniform(0.2, 1.9); }
            case 23 -> who[0] = someone(true);
            case 24 -> { b[0] = c.uniform(0.2, 0.8) * end; b[1] = b[0] + c.uniform(0.01, 0.3) * end; b[2] = r.nextBoolean() ? b[1] + c.uniform(0.01, 0.3) * end : b[0] - c.uniform(0.01, 0.3) * end;
                // the first state just in the middle of two dates, of which the one given later is the earlier one: both are as far, but have other derivatives
                if (r.nextInt(3) == 0) { b[0] = c.uniform(0.01, 0.3) * Math.abs(end); b[1] = b[0] + c.uniform(0.01, 0.3) * Math.abs(end); b[2] = -b[0]; } }
            case 25 -> { f[0] = c.uniform(-0.1, 0.1) * end; f[1] = c.uniform(-0.1, 0.1) * end; }
            default -> { }
        }
        int rule = r.nextInt(10);
        rule = rule < 4 ? 0 : rule < 9 ? rule - 3 : 6;
        if (rule == 6 && !(frame.orekit() instanceof TopocentricFrame)) rule = 0;
        double fine = Math.abs(end) / c.uniform(4, 30);
        switch (rule) {
            case 0 -> g[0] = fine;
            case 1 -> { g[0] = r.nextInt(3) == 0 ? fine : 1e6; g[1] = c.uniform(0.03, 0.3); }
            case 2 -> { g[2] = c.uniform(-0.4, 0.4) * end; }
            case 6 -> { g[0] = -0.1; g[1] = c.uniform(0, 0.4); g[2] = fine; }
            default -> { }
        }
        return new Node(what, frame, who, new int[] {rule, r.nextInt(12) == 0 ? 4 : 100}, f, g, dates, new double[][] {number(kind, b[0]), number(kind, b[1]), number(kind, b[2]), number(kind, Math.pow(10, c.uniform(-9, -1)))});
    }

    private void step(List<Node> nodes, FieldKind<?> kind, int what, int first, double[] f, double... c) {
        double[][] x = new double[4][kind.size];
        for (int k = 0; k < c.length; k++) x[k] = number(kind, c[k]);
        nodes.add(new Node(what, itrf, new int[] {first, 0}, new int[2], Arrays.copyOf(f, 10), new double[4], new AbsoluteDate[] {AbsoluteDate.J2000_EPOCH, AbsoluteDate.J2000_EPOCH}, x));
    }

    /** A measure as it is, or changed up to three times. */
    private void detector(List<Node> nodes, FieldKind<?> kind, int what, AbsoluteDate from, double end, PVCoordinates typical) {
        nodes.add(leaf(kind, what, from, end, typical));
        for (int i = r.nextInt(4); i > 0; i--) {
            double[] none = new double[0];
            int how = r.nextInt(9);
            switch (how) {
                case 0 -> step(nodes, kind, 30, 0, none);
                case 1, 2 -> {
                    int more = r.nextInt(1, 3);
                    for (int k = 0; k < more; k++) nodes.add(leaf(kind, r.nextInt(KINDS), from, end, typical));
                    step(nodes, kind, 30 + how, more + 1, none);
                }
                case 3, 4 -> step(nodes, kind, 33, how - 3, none, c.uniform(-0.1, 0.1) * end, c.uniform(-0.1, 0.1) * end);
                case 5, 6 -> step(nodes, kind, 34, how - 5, none);
                default -> step(nodes, kind, 35, r.nextInt(3), new double[] {Math.pow(10, c.uniform(-2, 6))}, c.uniform(0, 1) * end);
            }
        }
    }

    private Given state(FieldKind<?> kind, int way, int set, Orbit orbit, Pair in, double[] shift) {
        AbsoluteDate at = orbit.getDate();
        TimeStampedAngularCoordinates turn = new TimeStampedAngularCoordinates(at, cases.rotation(), FrameTreeParity.vector(r, 1e-3), Vector3D.ZERO);
        Given g = cases.given(kind, way, set, r.nextInt(3), orbit, turn, c.uniform(100, 3000), 0, in, in, new int[] {-1, -1, -1, -1, -1, -1}, shift, at);
        System.arraycopy(shift, 0, g.x(), (FieldSpacecraftCases.TURN + 10) * kind.size, kind.size);
        return g;
    }

    private Case one(FieldKind<?> kind, int i, boolean propagate, AbsoluteDate from) {
        Orbit orbit;
        do { orbit = FrameTreeParity.orbit(r, FramesFactory.getGCRF(), from); } while (propagate && orbit.getE() >= 1);
        boolean open = orbit.getE() >= 1, forward = r.nextInt(3) > 0;
        if (open) orbit = new CartesianOrbit(orbit);
        double end = (open ? 6000 : Math.min(orbit.getKeplerianPeriod(), 90000)) * c.uniform(0.5, 2) * (forward ? 1 : -1);
        List<Given> states = new ArrayList<>();
        // a filter that has jumped over two dates is asked just at the first of them
        boolean just = !propagate && i % KINDS == 24 && r.nextBoolean();
        int set = r.nextInt(open ? 2 : 4);
        Pair in = any(inertial);
        if (propagate) states.add(state(kind, r.nextInt(3), set, orbit, in, new double[kind.size]));
        else {
            // onward as steps do, now and then back as a search does
            double at = 0;
            int way = r.nextInt(4);
            for (int k = 0; k < 12; k++) {
                boolean first = just && k < 3;
                states.add(state(kind, way, set, FieldPropagatorParity.later(orbit, first ? new double[] {0, 0.6, 0.2}[k] * end : at), way == 3 ? any(frames) : in, first ? new double[kind.size] : cases.shift(kind)));
                at += (r.nextInt(4) == 0 ? -1 : 1) * c.uniform(0, 0.25) * end;
            }
        }
        // the other satellite
        Orbit near = FieldPropagatorParity.later(orbit, c.uniform(-0.2, 0.2) * end);
        states.add(state(kind, 2, 0, new CartesianOrbit(near), any(inertial), new double[kind.size]));
        List<Node> nodes = new ArrayList<>();
        int n = propagate ? r.nextInt(1, 4) : 1;
        for (int k = 0; k < n; k++) {
            if (just) {
                Node two = leaf(kind, 24, from, end, orbit.getPVCoordinates());
                for (int j = 0; j < 3; j++) two.x[j] = number(kind, new double[] {0.2, 0.4, 2}[j] * end);
                nodes.add(two);
                if (r.nextBoolean()) step(nodes, kind, 30, 0, new double[0]);
                step(nodes, kind, 34, r.nextInt(2), new double[0]);
            } else detector(nodes, kind, k == 0 ? i % KINDS : r.nextInt(KINDS), from, end, orbit.getPVCoordinates());
            if (propagate && r.nextInt(3) == 0) step(nodes, kind, 35, r.nextInt(3), new double[] {Math.pow(10, c.uniform(-2, 6))}, c.uniform(0, 1) * end);
        }
        List<int[]> plans = new ArrayList<>();
        List<double[]> amounts = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            int[] answers = {0, 0, 0, 0, 1, 2, 3, 4, 6, 8};
            int answer = answers[r.nextInt(answers.length)];
            plans.add(new int[] {0, 0, r.nextInt(1, 4), answer, 0});
            // some states lie behind the target, from where filters look back
            amounts.add(number(kind, answer == 6 ? c.uniform(0, r.nextInt(2) == 0 ? 1.2 : 0.05) * end : c.uniform(1, 40)));
        }
        return new Case(states, nodes, n, propagate || r.nextInt(3) > 0 ? r.nextInt(12) : 102 + r.nextInt(3), forward, r.nextBoolean(), from, from.shiftedBy(end), plans, amounts, r.nextInt(3) == 0 ? cases.shift(kind) : new double[kind.size]);
    }

    private void all(FieldKind<?> kind, boolean propagate, List<AbsoluteDate> dates, int n) {
        List<Case> all = new ArrayList<>();
        for (int i = 0; i < n; i++) all.add(one(kind, i, propagate, dates.get(r.nextInt(dates.size()))));
        double[][] want = IntStream.range(0, n).parallel().mapToObj(i -> { var run = new Run<>(kind, all.get(i)); return propagate ? run.events() : run.values(); }).toArray(double[][]::new);
        long refused = Arrays.stream(want).filter(w -> Double.isNaN(w[w.length - kind.size])).count(), endless = Arrays.stream(want).filter(w -> w[w.length - kind.size] == -8).count();
        double[][] got = IntStream.range(0, n).mapToObj(i -> rust(kind, all.get(i), propagate, want[i].length)).toArray(double[][]::new);
        long events = 0;
        for (double[] w : want) for (int k = 0; k < w.length; k += kind.size) if (w[k] >= 110 && w[k] < 129 && w[k] == (int) w[k]) events++;
        for (int i = 0; i < n; i++) { int k = want[i].length; want[i] = Arrays.copyOf(want[i], k + 1); want[i][k] = k; }
        StringBuilder detail = new StringBuilder();
        Set<Integer> wrong = new TreeSet<>();
        for (int i = 0; i < n; i++) if (!Arrays.equals(want[i], got[i])) {
            if (detail.isEmpty()) detail.append(where(kind, all.get(i), i, want[i], got[i]));
            wrong.add(i);
            if (System.getenv("SHOW") != null && all.get(i).nodes.size() < 2 + (propagate ? 1 : 0)) {
                StringBuilder b = new StringBuilder("SHOW " + kind.name + " " + where(kind, all.get(i), i, want[i], got[i]) + " f " + Arrays.toString(all.get(i).nodes.getFirst().f) + "\n");
                for (int k = 0; k < want[i].length; k++) if (k < got[i].length && Double.doubleToLongBits(want[i][k]) != Double.doubleToLongBits(got[i][k])) b.append(k / kind.size + "." + k % kind.size + ": " + want[i][k] + " / " + got[i][k] + "; ");
                System.out.println(b.substring(0, Math.min(b.length(), 900)));
            }
        }
        if (!wrong.isEmpty()) detail.append(" wrong ").append(wrong.stream().map(i -> i + ":" + all.get(i).nodes.stream().map(Node::what).toList()).limit(30).toList());
        double[] line = Arrays.stream(want).flatMapToDouble(Arrays::stream).toArray(), ours = Arrays.stream(got).flatMapToDouble(Arrays::stream).toArray();
        c.compare((propagate ? "events, " : "values, ") + kind.name + ", " + n + " cases (" + (propagate ? events + " events, " : "") + refused + " with an exception" + (propagate ? ", " + endless + " without end" : "") + ")" + detail, 1, c.rows(1, i -> ours), i -> line);
    }

    private static String where(FieldKind<?> kind, Case a, int i, double[] want, double[] got) {
        int j = Arrays.mismatch(want, got);
        return " [case " + i + ", value " + j / kind.size + "." + j % kind.size + " of " + want.length / kind.size + " and " + (long) got[got.length - 1] / kind.size + ", near " + FieldPropagatorParity.near(want, j, kind.size) + " and "
            + FieldPropagatorParity.near(got, j, kind.size) + ", steps " + a.nodes.stream().map(m -> m.what + "/" + Arrays.toString(m.who) + "/" + m.check[0]).toList() + ", answers " + a.plans.stream().map(p -> p[2] + ">" + p[3]).toList()
            + (a.forward ? "" : ", backward") + ", restart " + a.restart + "]";
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 208;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("values", "events");
        FieldDetectorParity p = new FieldDetectorParity();
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        List<AbsoluteDate> dates = IntStream.range(0, 40).mapToObj(i -> start.shiftedBy(p.c.uniform(2, 28) * 86400)).toList();
        try (World world = new World(Setup.orekitData(), start, start.shiftedBy(30 * 86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            p.world = world;
            p.tree = tree;
            Pair gcrf = new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF);
            p.itrf = world.earth().stream().filter(k -> k.orekit().getName().contains("ITRF")).findFirst().orElseThrow().in(tree);
            p.frames = new ArrayList<>(List.of(gcrf, p.itrf, world.earth().getLast().in(tree)));
            for (int i = 0; i < 3; i++) p.frames.add(FrameTreeParity.hang(p.r, tree, p.any(p.frames), dates.get(p.r.nextInt(dates.size())), "frame " + i));
            p.inertial = p.frames.stream().filter(f -> f.orekit().isPseudoInertial()).toList();
            p.stations = new ArrayList<>();
            for (int i = 0; i < 5; i++) {
                GeodeticPoint point = new GeodeticPoint(p.c.uniform(-1.5, 1.5), p.c.uniform(-3, 3), p.c.uniform(-100, 5000));
                OneAxisEllipsoid shape = new OneAxisEllipsoid(EARTH, FLAT, p.itrf.orekit());
                p.stations.add(new Pair(new TopocentricFrame(shape, point, "station " + i), tree.station(p.itrf.rust(), EARTH, FLAT, point, "station " + i)));
            }
            p.frames.addAll(p.stations);
            BodyFrame above = new BodyFrame(Center.SOLAR_SYSTEM_BARYCENTER, Axes.ICRF);
            p.sun = new Pair(null, tree.body(world.ephemeris, above));
            p.moon = new Pair(null, tree.body(world.ephemeris, new BodyFrame(Center.EARTH, Axes.ICRF)));
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) for (String part : parts) p.all(kind, part.equals("events"), dates, n);
        }
        p.c.finish();
    }
}
