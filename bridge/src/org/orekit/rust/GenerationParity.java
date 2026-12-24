package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.errors.*;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.generation.*;
import org.orekit.estimation.measurements.gnss.AmbiguityCache;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.handlers.ContinueOnEvent;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustGeneration.*;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares simulated measurements with those of Orekit's Generator, bit for bit: one to three satellites, any kinds of measurements, alone or multiplexed, at steady dates or in bursts, always or between events. */
public final class GenerationParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double WAVELENGTH = 0.19, FREQUENCY = 1.5e9;

    /** Stops selectors that never end (F210 in docs/UPSTREAM-FINDINGS.md). */
    /** Orekit fails where the port does not. */
    static final class Unexpected extends Exception { Unexpected(Exception e) { super(e); } }

    static final class Endless extends RuntimeException { Endless() { super("endless"); } }

    /** A time scale that can be asked only so often. */
    static TimeScale limited(TimeScale t) {
        int[] left = {20000};
        return new TimeScale() {
            @Override public TimeOffset offsetFromTAI(AbsoluteDate d) { if (left[0]-- < 0) throw new Endless(); return t.offsetFromTAI(d); }
            @Override public <T extends org.hipparchus.CalculusFieldElement<T>> T offsetFromTAI(FieldAbsoluteDate<T> d) { return t.offsetFromTAI(d); }
            @Override public TimeOffset offsetToTAI(DateComponents d, TimeComponents x) { return t.offsetToTAI(d, x); }
            @Override public boolean insideLeap(AbsoluteDate d) { return t.insideLeap(d); }
            @Override public int minuteDuration(AbsoluteDate d) { return t.minuteDuration(d); }
            @Override public TimeOffset getLeap(AbsoluteDate d) { return t.getLeap(d); }
            @Override public String getName() { return t.getName(); }
        };
    }

    record Made(MeasurementBuilder<?> java, Part rust) { }
    record Row(int plan, AbsoluteDate date, double[] values) {
        boolean same(Row other) { return date.equals(other.date) && Arrays.equals(values, other.values); }
    }
    record Result(String wrong, int rows, String error) { }

    /** What the cases have in common; UT1 and the like by their numbers. */
    record Tools(RustContext ctx, RustEphemeris planets, RustGravity gravity, NormalizedSphericalHarmonicsProvider field, TimeScale[] scales) { }

    /** The builder for a measurement of the same kind as {@code m}, with its modifiers. */
    @SuppressWarnings({"unchecked", "rawtypes"})
    static MeasurementBuilder<?> builder(MeasurementBuilder<?> b, ObservedMeasurement<?> m) {
        for (EstimationModifier<?> x : m.getModifiers()) ((MeasurementBuilder) b).addModifier(x);
        return b;
    }

    /** A constellation with its stations. */
    static final class World {
        final SplittableRandom r;
        final List<ObservableSatellite> satellites = new ArrayList<>();
        final List<GroundStation> stations = new ArrayList<>();
        final List<List<Moving>> moves = new ArrayList<>();
        /** How the Earth is turned for each station. */
        final List<EarthShift> shifts = new ArrayList<>();
        final List<RustMeasurements.Clock> clocks = new ArrayList<>(), ground = new ArrayList<>();
        final AmbiguityCache ambiguities = new AmbiguityCache();
        final boolean real;
        /** Whether each station has an Earth of its own. Then there are no measurements of several parts, for which Orekit gives that of one station to all (F282 in docs/UPSTREAM-FINDINGS.md). */
        boolean apart;
        /** One for all, as measurements with the same ends and wavelength share it. */
        final double ambiguity;
        final AbsoluteDate from;
        final double length;
        ObserverSatellite known;
        CartesianOrbit knownOrbit;
        RustMeasurements.Clock knownClock;

        World(SplittableRandom r, boolean real, AbsoluteDate from, double length) { this.r = r; this.real = real; ambiguity = FastMath.rint(1e4 * r.nextDouble()); this.from = from; this.length = length; }

        RustMeasurements.Clock clock(MeasurementParticipant x) { return real ? MeasurementParity.clock(r, x, from.shiftedBy(length * r.nextDouble()), 0, new ArrayList<>()) : null; }

        Details details(RustMeasurements.Clock second, RustMeasurements.Clock third, List<Vector3D> offsets, List<List<Moving>> moves, List<EarthShift> shifts, ObservedMeasurement<?> m, int satellite) {
            List<CorrectionParity.Sort> sorts = new ArrayList<>();
            for (var s : CorrectionParity.Sort.values()) if (s != CorrectionParity.Sort.ABERRATION && r.nextInt(8) == 0) sorts.add(s);
            // a propagator points the axes of the satellite along those of GCRF
            var own = new Antenna(new Vector3D(r.nextDouble(), r.nextDouble(), r.nextDouble()), null, Rotation.IDENTITY);
            var other = m.getSatellites().size() > 1 ? new Antenna(own.center().negate(), null, Rotation.IDENTITY) : CorrectionParity.antenna(r, r.nextInt(6));
            List<Effect> effects = sorts.isEmpty() ? null : CorrectionParity.correct(r, m, sorts, EventParity.earth, own, other, CorrectionParity.known(r));
            return new Details(Arrays.asList(clocks.get(satellite), second, third), offsets, effects == null ? List.of() : effects, moves.stream().map(Moving::rust).toList(), shifts);
        }

        Made position(int s) {
            boolean velocity = r.nextBoolean();
            return new Made(velocity ? new PVBuilder(1, 1e-3, 1, satellites.get(s)) : new PositionBuilder(1, 1, satellites.get(s)), Part.position(s, velocity));
        }

        Made between(int a, int b) {
            Link kind = Link.values()[r.nextInt(3)];
            boolean two = kind == Link.RANGE && r.nextBoolean();
            ObservableSatellite local = satellites.get(a), remote = satellites.get(b);
            ObservedMeasurement<?> m = switch (kind) {
                case RANGE -> new InterSatellitesRange(local, remote, two, from, 0, 1, 1);
                case RANGE_RATE -> new org.orekit.estimation.measurements.gnss.InterSatellitesOneWayRangeRate(local, remote, from, 0, 1, 1);
                case PHASE -> new org.orekit.estimation.measurements.gnss.InterSatellitesPhase(local, remote, from, 0, WAVELENGTH, 1, 1, ambiguities);
            };
            MeasurementParity.setAmbiguity(m, ambiguity);
            Details d = details(clocks.get(b), null, List.of(), List.of(), List.of(), m, a);
            var none = new TimeStampedPVCoordinates(from, PVCoordinates.ZERO);
            return new Made(builder(switch (kind) {
                case RANGE -> new InterSatellitesRangeBuilder(local, remote, two, 1, 1);
                case RANGE_RATE -> new InterSatellitesOneWayRangeRateBuilder(local, remote, 1, 1);
                case PHASE -> new InterSatellitesPhaseBuilder(local, remote, WAVELENGTH, 1, 1, ambiguities);
            }, m), Part.between(a, b, new Between(kind, two ? Way.TWO : Way.ONE, from, List.of(none, none), WAVELENGTH, ambiguity, d)));
        }

        MeasurementBuilder<?> received(Link kind, org.orekit.estimation.measurements.Observer sender, ObservableSatellite s) {
            return switch (kind) {
                case RANGE -> new OneWayGNSSRangeBuilder(s, sender, 1, 1);
                case RANGE_RATE -> new OneWayGNSSRangeRateBuilder(s, sender, 1, 1);
                case PHASE -> new OneWayGNSSPhaseBuilder(s, sender, WAVELENGTH, 1, 1, ambiguities);
            };
        }

        Made known(int s) {
            Link kind = Link.values()[r.nextInt(3)];
            var m = MeasurementParity.received(kind, known, satellites.get(s), from, 0, 1, 1, WAVELENGTH, ambiguities);
            MeasurementParity.setAmbiguity(m, ambiguity);
            Details d = details(knownClock, null, List.of(), List.of(), List.of(), m, s);
            var state = MeasurementParity.given(1, knownOrbit);
            return new Made(builder(received(kind, known, satellites.get(s)), m), Part.known(s, new Between(kind, Way.KNOWN, from, List.of(state, state), WAVELENGTH, ambiguity, d)));
        }

        Made station(int s) {
            Kind kind = Kind.values()[r.nextInt(Kind.values().length)];
            boolean twoWay = kind.ordinal() < 2 && r.nextBoolean(), pair = kind.ordinal() > 3 && kind.ordinal() < 9;
            int a = r.nextInt(stations.size()), b = (a + 1) % stations.size();
            GroundStation station = stations.get(a), second = stations.get(b);
            ObservableSatellite satellite = satellites.get(s);
            Frame axes = r.nextBoolean() ? GCRF : FramesFactory.getEME2000();
            double[] zero = {0, 0}, one = {1, 1};
            var m = MeasurementParity.measured(kind, twoWay, station, second, satellite, from, zero, one, one, axes, FREQUENCY, WAVELENGTH, ambiguities);
            MeasurementParity.setAmbiguity(m, ambiguity);
            MeasurementBuilder<?> java = switch (kind) {
                case RANGE -> new RangeBuilder(station, twoWay, 1, 1, satellite);
                case RANGE_RATE -> new RangeRateBuilder(station, twoWay, 1, 1, satellite);
                case AZIMUTH_ELEVATION -> new AngularAzElBuilder(station, one, one, satellite);
                case RA_DEC -> new AngularRaDecBuilder(station, axes, one, one, satellite);
                case TURN_AROUND_RANGE -> new TurnAroundRangeBuilder(station, second, 1, 1, satellite);
                case BISTATIC_RANGE -> new BistaticRangeBuilder(second, station, 1, 1, satellite);
                case BISTATIC_RANGE_RATE -> new BistaticRangeRateBuilder(second, station, 1, 1, satellite);
                case ARRIVAL_TIME -> new TDOABuilder(station, second, 1, 1, satellite);
                case ARRIVAL_FREQUENCY -> new FDOABuilder(station, second, FREQUENCY, 1, 1, satellite);
                case PHASE -> new org.orekit.estimation.measurements.gnss.PhaseBuilder(station, WAVELENGTH, 1, 1, satellite, ambiguities);
                default -> received(Link.values()[kind.ordinal() - Kind.ONE_WAY_RANGE.ordinal()], station, satellite);
            };
            Details d = details(ground.get(a), pair ? ground.get(b) : null, Stream.of(station, second).map(MeasurementParity::offset).toList(), pair ? Arrays.asList(moves.get(a), moves.get(b)) : Collections.singletonList(moves.get(a)),
                pair ? Arrays.asList(shifts.get(a), shifts.get(b)) : Collections.singletonList(shifts.get(a)), m, s);
            return new Made(builder(java, m), Part.station(s, new Measurement(kind, twoWay, from, from, PVCoordinates.ZERO, station.getBaseFrame().getPoint(), 0, GCRF.getStaticTransformTo(axes, from).getRotation(),
                pair ? second.getBaseFrame().getPoint() : null, pair ? new double[] {FREQUENCY} : new double[] {WAVELENGTH, ambiguity}, d)));
        }

        /** Several parts mostly see one satellite, as Orekit confuses those of parts that see different ones. */
        List<Made> parts() {
            int s = r.nextInt(satellites.size()), n = r.nextInt(3) > 0 ? 1 : 2 + r.nextInt(2);
            boolean mixed = r.nextInt(6) == 0;
            if (apart) n = 1;
            List<Made> all = new ArrayList<>();
            for (int k = 0; k < n; k++) {
                int own = mixed ? r.nextInt(satellites.size()) : s;
                all.add(switch (r.nextInt(8)) {
                    case 0 -> position(own);
                    case 1 -> known(own);
                    case 2, 3 -> satellites.size() > 1 && (n == 1 || mixed || own == 0) ? between(own, (own + 1) % satellites.size()) : station(own);
                    default -> station(own);
                });
            }
            return all;
        }
    }

    static String describe(Part p) {
        Details d = p.station() != null ? p.station().details() : p.link() != null ? p.link().details() : null;
        String what = p.station() != null ? p.station().kind() + (p.station().twoWay() ? " two-way" : "") : p.link() != null ? "from satellite " + p.link().kind() + " " + p.link().way() : p.velocity() ? "position and velocity" : "position";
        return p.satellite() + ": " + what + (d == null ? "" : (d.clocks().getFirst() == null ? "" : ", clocks") + d.effects().stream().map(e -> ", effect " + e.kind()).collect(Collectors.joining()));
    }

    static Rhythm rhythm(SplittableRandom r, double length) {
        int align = r.nextBoolean() ? -1 : r.nextInt(9);
        double step = r.nextInt(3) == 0 ? FastMath.abs(length) * (0.02 + 0.2 * r.nextDouble()) : List.of(10., 30., 60., 7.5, 100.).get(r.nextInt(5)) * (length > 5000 ? 5 : 2);
        if (r.nextBoolean()) return new Rhythm(0, step, 0, align);
        int size = 1 + r.nextInt(5);
        return new Rhythm(size, step, step * (size + 1 + r.nextInt(6)), align);
    }

    static DatesSelector java(Rhythm x, TimeScale[] scales) {
        TimeScale align = x.align() < 0 ? null : limited(scales[x.align()]);
        return x.period() == 0 ? new FixedStepSelector(x.step(), align) : new BurstSelector(x.size(), x.step(), x.period(), align);
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    static void add(Generator g, int k, MeasurementBuilder<?> builder, DatesSelector dates, NumericalPropagatorAndDetector event, Map<Object, Integer> plans) {
        java.util.function.Predicate<Object> note = e -> { synchronized (plans) { plans.put(e, k); } return true; };
        g.addScheduler(event == null ? new ContinuousScheduler(builder, dates, note)
            : new EventBasedScheduler(builder, dates, note, event.p, event.detector, event.positive ? SignSemantic.FEASIBLE_MEASUREMENT_WHEN_POSITIVE : SignSemantic.FEASIBLE_MEASUREMENT_WHEN_NEGATIVE));
    }

    record NumericalPropagatorAndDetector(Propagator p, org.orekit.propagation.events.EventDetector detector, boolean positive) { }

    /** Cases for what is too rare for others: an azimuth just beyond half a turn from that before, a date rounded once more, and a satellite taken back by years to a date without tides. */
    static final List<Integer> RARE = List.of(4249, 4539, 4979);

    static Result one(Tools t, int i, long seed, AbsoluteDate epoch) throws Exception {
        var r = new SplittableRandom(seed);
        double mu = EventParity.MU;
        AbsoluteDate from = epoch.shiftedBy(r.nextInt(3) == 0 ? 600 * r.nextDouble() : FastMath.rint(600 * r.nextDouble()));
        double length = (r.nextBoolean() ? 1 : -1) * (r.nextInt(3) == 0 ? 20000 * r.nextDouble() : 3000 * r.nextDouble());
        AbsoluteDate to = from.shiftedBy(length);
        boolean forces = i % 8 == 7;
        ForceModel[] more = forces ? PropagationParity.extra(mu) : new ForceModel[0];
        var w = new World(r, r.nextBoolean(), from, length);
        boolean turned = i % 4 == 3;
        w.apart = turned && i % 3 == 0;
        var generator = new Generator();
        List<CartesianOrbit> orbits = new ArrayList<>();
        List<RustPropagation.Job> jobs = new ArrayList<>();
        List<Propagator> propagators = new ArrayList<>();
        int n = 1 + r.nextInt(3);
        for (int k = 0; k < n; k++) {
            CartesianOrbit o = PropagationParity.orbit(r, from, mu);
            // half of the later ones fly near the first
            if (k > 0 && r.nextBoolean()) o = new CartesianOrbit(orbits.getFirst().shiftedBy(200 * r.nextDouble()).getPVCoordinates(), GCRF, from, mu);
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.01 : 10).getTolerances(o, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
            var p = PropagationParity.java(o, tol, forces ? EventParity.itrf : null, t.field, more);
            p.setAttitudeProvider(new org.orekit.attitudes.FrameAlignedProvider(GCRF));
            orbits.add(o);
            propagators.add(p);
            jobs.add(new RustPropagation.Job(from, o.getPVCoordinates(), 500, tol, to));
            w.satellites.add(generator.addPropagator(p, "sat" + k));
            w.clocks.add(w.clock(w.satellites.get(k)));
        }
        for (int k = 0; k < 2; k++) {
            var below = EventParity.earth.transform(orbits.get(r.nextInt(n)).shiftedBy(length * r.nextDouble()).getPosition(), GCRF, from);
            var point = new GeodeticPoint(FastMath.max(-1.5, FastMath.min(1.5, below.getLatitude() + 0.3 * r.nextDouble())), below.getLongitude() + 0.3 * r.nextDouble(), 3000 * r.nextDouble());
            w.moves.add(Moving.some(r, point, from));
            w.stations.add(Moving.station(EventParity.earth, point, "station" + k, w.moves.get(k)));
            w.ground.add(w.clock(w.stations.get(k)));
            // these have random numbers of their own
            w.shifts.add(turned ? Moving.shift(new SplittableRandom(below.hashCode()), w.stations.get(k), from, 0, new ArrayList<>(), new HashSet<>()) : null);
        }
        if (turned && !w.apart && w.shifts.getFirst() != null && w.shifts.getLast() != null) {
            var all = w.stations.getFirst().getParametersDrivers();
            for (int k = 6; k < 12; k++) {
                w.stations.getLast().getParametersDrivers().get(k).setReferenceDate(all.get(k).getReferenceDate());
                w.stations.getLast().getParametersDrivers().get(k).setValue(all.get(k).getValue());
            }
            w.shifts.set(1, w.shifts.getFirst());
        }
        w.knownOrbit = new CartesianOrbit(new KeplerianOrbit(26.56e6, 0.01, 0.96, 1, 6 * r.nextDouble(), 6 * r.nextDouble(), PositionAngleType.MEAN, GCRF, from.shiftedBy(100 * r.nextDouble()), mu));
        w.known = new ObserverSatellite("known", w.knownOrbit);
        w.knownClock = w.clock(w.known);

        var companion = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(orbits.getFirst()));
        var others = List.of(EventParity.satellite(r, EventParity.Motion.KEPLER, companion, EventParity.epoch));
        List<String> kinds = EventParity.KINDS.keySet().stream().filter(k -> !k.equals("position angle") && !k.equals("later or earlier")).toList();
        Map<Object, Integer> numbers = new IdentityHashMap<>();
        List<Plan> plans = new ArrayList<>();
        int count = 1 + r.nextInt(4);
        List<String> names = new ArrayList<>();
        for (int k = 0; k < count; k++) {
            List<Made> parts = w.parts();
            var rhythm = rhythm(r, FastMath.abs(length));
            // with a detector on another satellite, what Orekit makes of one alone depends on which thread is faster (F211)
            List<Integer> seen = parts.stream().flatMap(p -> Stream.of(p.rust.satellite(), p.rust.other())).filter(s -> s >= 0).distinct().toList();
            int watched = seen.size() == 1 ? seen.getFirst() : r.nextInt(n);
            boolean positive = r.nextBoolean();
            EventParity.Asked asked = null;
            NumericalPropagatorAndDetector event = null;
            if (r.nextInt(3) == 0) {
                var some = EventParity.asked(r, companion, others, from, to, r.nextBoolean() ? "elevation" : kinds.get(r.nextInt(kinds.size())));
                asked = new EventParity.Asked(some.kind(), some.world(), some.both(), RustEvents.Response.CONTINUE);
                event = new NumericalPropagatorAndDetector(propagators.get(watched), asked.both().java().apply(new ContinueOnEvent()), positive);
            }
            plans.add(new Plan(rhythm, parts.stream().map(Made::rust).toList(), asked == null ? null : asked.rust(), watched, positive));
            names.add(parts.stream().map(x -> describe(x.rust)).toList() + " " + (asked == null ? "always" : asked.kind()) + ", " + rhythm);
            add(generator, k, parts.size() == 1 ? parts.getFirst().java : new MultiplexedMeasurementBuilder(parts.stream().<MeasurementBuilder<?>>map(Made::java).toList()), java(rhythm, t.scales), event, numbers);
        }

        List<Row> want = null;
        String error = null;
        Exception thrown = null;
        var gathered = new GatheringSubscriber();
        generator.addSubscriber(gathered);
        try {
            generator.generate(from, to);
            want = gathered.getGeneratedMeasurements().stream().map(e -> new Row(numbers.get(e), e.getDate(), e.getEstimatedValue())).toList();
        } catch (OrekitException | OrekitIllegalArgumentException | OrekitInternalError | org.hipparchus.exception.MathRuntimeException | NullPointerException | Endless e) { thrown = e; error = String.valueOf(e.getMessage()).contains("endless") ? "endless" : String.valueOf(e.getMessage()); }

        var settings = new RustPropagation.Settings(forces ? t.gravity : null, t.planets, forces ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), forces, null, 4, mu,
            EventParity.earth.getEquatorialRadius(), EventParity.earth.getFlattening(), 0.001, 1000, false, 1);
        List<Generated> got = null;
        String failed = null;
        try (var arena = java.lang.foreign.Arena.ofConfined(); var models = EventParity.Models.of(t.ctx, arena, others)) {
            got = RustGeneration.generate(new RustEvents.Scene(t.ctx, EventParity.earth, t.planets).with(models.fleet()), settings, jobs, w.clocks, plans);
        } catch (Failed e) { failed = e.getMessage(); }
        String where = "case " + i + ", " + n + " satellites" + (length > 0 ? ", forward: " : ", backward: ") + names;
        if (want == null && got != null) throw new Unexpected(thrown);
        // where Orekit fails for another reason before it gets to the endless dates, the port refuses these
        if (want == null || got == null) return new Result((want == null) == (got == null) && (!"endless".equals(error) || "no measurements: -5".equals(failed)) ? null : where + ": java " + error + ", rust " + failed, 0, error);
        for (int k = 0; k < FastMath.min(want.size(), got.size()); k++) {
            Row a = want.get(k);
            Generated b = got.get(k);
            // the order of equal measurements is random in Orekit
            boolean twin = k > 0 && a.same(want.get(k - 1)) || k + 1 < want.size() && a.same(want.get(k + 1));
            if (a.plan != b.plan() && !twin || !a.date.equals(b.date()) || !Arrays.equals(a.values, b.values()))
                return new Result(where + "\n  number " + k + " of " + want.size() + " and " + got.size() + "\n  java " + a.plan + " " + a.date + " " + Arrays.toString(a.values) + "\n  rust " + b.plan() + " " + b.date() + " " + Arrays.toString(b.values()), want.size(), null);
        }
        return new Result(want.size() == got.size() ? null : where + ": java has " + want.size() + ", rust " + got.size(), want.size(), null);
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 400, only = args.length > 1 ? Integer.parseInt(args[1]) : -1;
        Path data = Setup.orekitData();
        EventParity.frames();
        var ts = TimeScalesFactory.getTimeScales();
        TimeScale[] scales = {ts.getTAI(), ts.getTT(), ts.getTDB(), ts.getTCG(), ts.getTCB(), ts.getGPS(), ts.getBDT(), ts.getUTC(), new ExactEarth(false).ut1};
        long bad = 0;
        // the second one is shortly before a leap second
        for (AbsoluteDate epoch : List.of(new AbsoluteDate(2023, 3, 17, 4, 11, 7, ts.getUTC()), new AbsoluteDate(2016, 12, 31, 23, 45, 0, ts.getUTC()))) {
            EventParity.epoch = epoch;
            var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, epoch);
            try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(field, epoch); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data),
                Set.of(RustEphemeris.Body.SUN, RustEphemeris.Body.MOON, RustEphemeris.Body.VENUS), epoch.shiftedBy(-5 * 86400), epoch.shiftedBy(5 * 86400))) {
                Moving.open(data, EventParity.earth, epoch.shiftedBy(-5 * 86400), epoch.shiftedBy(5 * 86400));
                var t = new Tools(ctx, planets, gravity, field, scales);
                List<Result> all = (only < 0 ? IntStream.concat(IntStream.range(0, cases), RARE.stream().mapToInt(i -> i).filter(i -> i >= cases)) : IntStream.of(only)).parallel().mapToObj(i -> {
                    try {
                        try { return one(t, i, 9_000_011L * i + epoch.hashCode(), epoch); }
                        catch (Unexpected e) { e.getCause().printStackTrace(); return one(t, i, 9_000_011L * i + epoch.hashCode(), epoch); }
                    } catch (Exception | Error e) { e.printStackTrace(); return new Result("case " + i + ": " + e, 0, null); }
                }).toList();
                long rows = all.stream().mapToLong(Result::rows).sum(), wrong = all.stream().filter(x -> x.wrong != null).count();
                Map<String, Long> why = all.stream().filter(x -> x.error != null).collect(Collectors.groupingBy(x -> x.error.replaceAll("[-0-9.,E]+", "#"), TreeMap::new, Collectors.counting()));
                bad += wrong;
                System.out.printf("%-4s from %s: %,d cases, %,d measurements, %,d cases differ; Orekit throws %s%n", wrong == 0 ? "PASS" : "FAIL", epoch, all.size(), rows, wrong, why);
                all.stream().filter(x -> x.wrong != null).limit(5).forEach(x -> System.out.println("  " + x.wrong));
            }
        }
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " CASES WHOSE VALUES DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }
}
