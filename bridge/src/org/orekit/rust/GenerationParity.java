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

    record Turning(int number, WindUpParity.Two two, org.orekit.estimation.measurements.gnss.AbstractWindUp<?> java) { }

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
        /** Random numbers for noise, aberration and antennas that turn the phase, which every fifth case has, or null; other cases stay as they are. */
        SplittableRandom extra;
        RustEphemeris planets;
        final List<Long> seeds = new ArrayList<>();
        final List<org.hipparchus.random.RandomGenerator> sources = new ArrayList<>();
        /** What turns the phase, by its ends if there is one satellite only, and with a number for Rust. */
        final Map<String, Turning> turning = new HashMap<>();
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
            effects = new ArrayList<>(effects == null ? List.of() : effects);
            if (extra != null) more(m, effects);
            return new Details(Arrays.asList(clocks.get(satellite), second, third), offsets, effects, moves.stream().map(Moving::rust).toList(), shifts);
        }

        /** Aberration and wind-up, where Orekit has them. */
        void more(ObservedMeasurement<?> m, List<Effect> effects) {
            if (m instanceof AngularRaDec) {
                CorrectionParity.add(m, new org.orekit.estimation.measurements.modifiers.AberrationModifier());
                effects.add(Effect.aberration(planets));
            }
            String ends = switch (m) {
                case org.orekit.estimation.measurements.gnss.Phase x -> x.getObserver().getName();
                case org.orekit.estimation.measurements.gnss.OneWayGNSSPhase x when !(x.getObserver() instanceof GroundStation) -> x.getObserver().getName();
                case org.orekit.estimation.measurements.gnss.InterSatellitesPhase x -> "between";
                default -> null;
            };
            if (ends == null) return;
            // who comes first of several satellites depends on threads
            if (satellites.size() > 1) ends += " " + turning.size();
            Turning t = turning.computeIfAbsent(ends, k -> {
                var aligned = new Antenna(Vector3D.ZERO, null, Rotation.IDENTITY);
                var two = new WindUpParity.Two(MeasurementParity.dipole(extra), MeasurementParity.dipole(extra), aligned, m.getSatellites().size() > 1 ? aligned : CorrectionParity.antenna(extra, extra.nextInt(6)));
                return new Turning(turning.size(), two, two.java(m));
            });
            CorrectionParity.add(m, t.java);
            CorrectionParity.add(m, new CorrectionParity.Asking<>());
            effects.add(t.two.rust(t.number, m instanceof org.orekit.estimation.measurements.gnss.Phase));
        }

        /** With noise of its own or, with a single satellite, from one of two generators for all. */
        @SuppressWarnings({"unchecked", "rawtypes"})
        Made noisy(Made m) {
            if (extra == null || extra.nextInt(4) == 0) return m;
            var station = m.rust.station();
            int n = station != null ? station.kind() == Kind.AZIMUTH_ELEVATION || station.kind() == Kind.RA_DEC ? 2 : 1 : m.rust.link() != null ? 1 : m.rust.velocity() ? 6 : 3;
            double[][] covariance = RandomParity.covariance(extra, 3 * extra.nextInt(2) + 1, n);
            double[] mean = extra.doubles(n, -0.01, 0.01).toArray();
            int source = satellites.size() > 1 || sources.size() < 2 ? sources.size() : extra.nextInt(2);
            if (source == sources.size()) {
                seeds.add(extra.nextLong());
                sources.add(new org.hipparchus.random.Well19937a(seeds.getLast()));
            }
            var errors = new org.hipparchus.random.CorrelatedRandomVectorGenerator(mean, org.hipparchus.linear.MatrixUtils.createRealMatrix(covariance), 1e-15, new org.hipparchus.random.GaussianRandomGenerator(sources.get(source)));
            ((MeasurementBuilder) m.java).addModifier(new org.orekit.estimation.measurements.modifiers.MeasurementNoise(errors));
            return new Made(m.java, m.rust.with(new Noise(source, mean, covariance, 1e-15)));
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
            all.replaceAll(this::noisy);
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

    /** Cases for what is too rare for others: a filter of events that tells its handler another direction than its own, an azimuth just beyond half a turn from that before, a satellite taken back by years to a date without tides, and events exactly at the end of a propagation or of a step, after which Orekit takes a step without length. */
    static final List<Integer> RARE = List.of(622, 628, 2179, 4249, 4979, 9912);

    static Result one(Tools t, int i, long seed, AbsoluteDate epoch) throws Exception {
        var r = Seeds.random(seed);
        double mu = EventParity.MU;
        AbsoluteDate from = epoch.shiftedBy(r.nextInt(3) == 0 ? 600 * r.nextDouble() : FastMath.rint(600 * r.nextDouble()));
        double length = (r.nextBoolean() ? 1 : -1) * (r.nextInt(3) == 0 ? 20000 * r.nextDouble() : 3000 * r.nextDouble());
        AbsoluteDate to = from.shiftedBy(length);
        boolean forces = i % 8 == 7;
        ForceModel[] more = forces ? PropagationParity.extra(mu) : new ForceModel[0];
        var w = new World(r, r.nextBoolean(), from, length);
        if (i % 5 == 0) w.extra = Seeds.random(~seed);
        w.planets = t.planets;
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
            w.shifts.add(turned ? Moving.shift(Seeds.random(below.hashCode()), w.stations.get(k), from, 0, new ArrayList<>(), new HashSet<>()) : null);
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
        List<String> kinds = EventParity.KINDS.keySet().stream().filter(k -> !List.of("position angle", "later or earlier", EventParity.ENABLED_TURN).contains(k)).toList();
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

        return compare(t, "case " + i + ", " + n + " satellites" + (length > 0 ? ", forward: " : ", backward: ") + names, generator, jobs, w.clocks, plans, w.seeds.stream().mapToLong(x -> x).toArray(), numbers, from, to, forces, others);
    }

    /**
     * Orekit forms the date of a bistatic measurement again from its seconds. That changes the state that such a part of a measurement leaves, and so sometimes the last bit of the range that
     * is then measured again: in 1 of 28,000 random cases. This is one of them in exact numbers.
     */
    static Result rounded(Tools t) throws Exception {
        AbsoluteDate from = MeasurementParity.at(732298601, 0), to = MeasurementParity.at(732280023, 676653804672241664L);
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(0x1.9ea3427684d69p22, 0x1.97f924ad50933p19, -0x1.47b993c697493p18), new Vector3D(0x1.c2940aae6b597p9, -0x1.7bc9d0a7d17d7p12, 0x1.19d195c722c13p12)), GCRF, from, EventParity.MU);
        double p = 0x1.47ae147ae147bp-7, v = 0x1.75be620d0e111p-17, m = 0x1.0c6f7a0b5ed8dp-20, x = 0x1.911d985452a55p-30;
        double[][] tol = {{p, p, p, v, v, v, m}, {x, x, x, x, x, x, x}};
        var propagator = PropagationParity.java(orbit, tol, null, t.field);
        propagator.setAttitudeProvider(new org.orekit.attitudes.FrameAlignedProvider(GCRF));
        var generator = new Generator();
        ObservableSatellite satellite = generator.addPropagator(propagator, "sat");
        GeodeticPoint[] points = {new GeodeticPoint(0x1.cc6c3d0b1db48p-2, -0x1.5d1e3289e7bb3p-1, 0x1.655f61e5bfdc9p11), new GeodeticPoint(-0x1.e36f38885e5f4p-2, 0x1.3a47d52724c27p1, 0x1.19ee274b06cb5p11)};
        var receiver = Moving.station(EventParity.earth, points[0], "receiver", null);
        var emitter = Moving.station(EventParity.earth, points[1], "emitter", null);
        var clock = MeasurementParity.set(satellite, MeasurementParity.at(732286426, 365680140578092532L), -0x1.d67f2ee62ec6cp-9, -0x1.533cefb73e985p-23, -0x1.1aa0c7537fd82p-39);
        var received = MeasurementParity.set(receiver, MeasurementParity.at(732282024, 298354284644119632L), -0x1.e72982d392c2ep-10, -0x1.838de7e1e1b82p-22, -0x1.bb93622784ccfp-37, 0x1.332c8193fb44fp6, 0x1.08f513c8da7cbp6, 0x1.9fbb1f5e468a1p5);
        var emitted = MeasurementParity.set(emitter, MeasurementParity.at(732293209, 913544762579135728L), 0x1.dc15c9a902ee9p-9, -0x1.bbae423f4bc8cp-23, 0x1.93a2d57cace1cp-39, 0x1.c3bf674682367p4, -0x1.4da77a62e6746p4, -0x1.5e48905b85a9p4);
        Vector3D there = MeasurementParity.offset(receiver), here = MeasurementParity.offset(emitter);
        var range = new RangeBuilder(emitter, false, 1, 1, satellite);
        range.addModifier(new org.orekit.estimation.measurements.modifiers.ShapiroRangeModifier(EventParity.MU));
        List<Part> parts = List.of(
            part(Kind.RANGE, from, points[1], null, new Details(Arrays.asList(clock, emitted, null), List.of(here, there), List.of(Effect.shapiro(EventParity.MU)), Collections.singletonList(null))),
            part(Kind.ONE_WAY_RANGE_RATE, from, points[0], null, new Details(Arrays.asList(clock, received, null), List.of(there, here), List.of(), Collections.singletonList(null))),
            part(Kind.BISTATIC_RANGE_RATE, from, points[0], points[1], new Details(Arrays.asList(clock, received, emitted), List.of(there, here), List.of(), Arrays.asList(null, null))));
        var rhythm = new Rhythm(0, 50, 0, 0);
        Map<Object, Integer> numbers = new IdentityHashMap<>();
        add(generator, 0, new MultiplexedMeasurementBuilder(List.of(range, new OneWayGNSSRangeRateBuilder(satellite, receiver, 1, 1), new BistaticRangeRateBuilder(emitter, receiver, 1, 1, satellite))), java(rhythm, t.scales), null, numbers);
        // no detector looks at this one
        var other = EventParity.satellite(Seeds.random(1), EventParity.Motion.KEPLER, new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(orbit)), EventParity.epoch);
        return compare(t, "a rounded date", generator, List.of(new RustPropagation.Job(from, orbit.getPVCoordinates(), 500, tol, to)), List.of(clock), List.of(new Plan(rhythm, parts, null, 0, true)), new long[0], numbers, from, to, false, List.of(other));
    }

    /** A usual delay by a thin layer, and one of thousands of years for waves of 1 Hz, which takes the satellite back to a date at which the tides of the station have no Sun and no Moon. */
    static Result takenBack(Tools t) throws Exception {
        Result usual = delayed(t, 1e9), far = delayed(t, 1);
        if (usual.wrong != null || far.wrong != null) return usual.wrong != null ? usual : far;
        return usual.rows > 0 && far.error != null ? usual : new Result("a satellite taken back: " + usual + ", " + far, 0, null);
    }

    private static Result delayed(Tools t, double frequency) throws Exception {
        AbsoluteDate from = EventParity.epoch, to = from.shiftedBy(100);
        var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 1e5, 2e6), new Vector3D(-1000, 7000, 1500)), GCRF, from, EventParity.MU);
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(10).getTolerances(orbit, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
        var propagator = PropagationParity.java(orbit, tol, null, t.field);
        propagator.setAttitudeProvider(new org.orekit.attitudes.FrameAlignedProvider(GCRF));
        var generator = new Generator();
        ObservableSatellite satellite = generator.addPropagator(propagator, "sat");
        GeodeticPoint below = EventParity.earth.transform(orbit.getPosition(), GCRF, from), point = new GeodeticPoint(below.getLatitude() + 0.05, below.getLongitude(), 100);
        Moving tides = Moving.tides(false);
        GroundStation station = Moving.station(EventParity.earth, point, "station", List.of(tides));
        var perfect = MeasurementParity.set(satellite, from, 0, 0, 0);
        var clock = MeasurementParity.set(station, from, 0, 0, 0, 0, 0, 0);
        double content = 100, height = 4e5;
        var builder = new AngularAzElBuilder(station, new double[] {1, 1}, new double[] {1, 1}, satellite);
        builder.addModifier(new org.orekit.estimation.measurements.modifiers.AngularIonosphericDelayModifier(new org.orekit.models.earth.ionosphere.EstimatedIonosphericModel(EventParity.earth,
            new org.orekit.models.earth.ionosphere.SingleLayerModelMappingFunction(height), content), frequency));
        List<Part> parts = List.of(part(Kind.AZIMUTH_ELEVATION, from, point, null, new Details(Arrays.asList(perfect, clock, null), List.of(MeasurementParity.offset(station)),
            List.of(Effect.ionosphere(new RustDelayPartials.Layer(content, height), frequency)), List.of(Moving.rust(List.of(tides))))));
        var rhythm = new Rhythm(0, 50, 0, -1);
        Map<Object, Integer> numbers = new IdentityHashMap<>();
        add(generator, 0, builder, java(rhythm, t.scales), null, numbers);
        var other = EventParity.satellite(Seeds.random(1), EventParity.Motion.KEPLER, new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(orbit)), EventParity.epoch);
        return compare(t, "a satellite taken back by the delay at " + frequency + " Hz", generator, List.of(new RustPropagation.Job(from, orbit.getPVCoordinates(), 500, tol, to)), List.of(perfect), List.of(new Plan(rhythm, parts, null, 0, true)), new long[0], numbers, from, to, false, List.of(other));
    }

    private static Part part(Kind kind, AbsoluteDate date, GeodeticPoint station, GeodeticPoint second, Details d) {
        return Part.station(0, new Measurement(kind, false, date, date, PVCoordinates.ZERO, station, 0, Rotation.IDENTITY, second, second != null ? new double[] {FREQUENCY} : new double[] {WAVELENGTH, 0}, d));
    }

    private static Result compare(Tools t, String where, Generator generator, List<RustPropagation.Job> jobs, List<RustMeasurements.Clock> clocks, List<Plan> plans, long[] seeds, Map<Object, Integer> numbers, AbsoluteDate from, AbsoluteDate to, boolean forces,
        List<EventParity.Satellite> others) throws Exception {
        List<Row> want = null;
        String error = null;
        Exception thrown = null;
        var gathered = new GatheringSubscriber();
        generator.addSubscriber(gathered);
        try {
            generator.generate(from, to);
            want = gathered.getGeneratedMeasurements().stream().map(e -> new Row(numbers.get(e), e.getDate(), e.getEstimatedValue())).toList();
        } catch (OrekitException | OrekitIllegalArgumentException | OrekitInternalError | org.hipparchus.exception.MathRuntimeException | NullPointerException | Endless e) { thrown = e; error = String.valueOf(e.getMessage()).contains("endless") ? "endless" : String.valueOf(e.getMessage()); }

        var settings = new RustPropagation.Settings(forces ? t.gravity : null, t.planets, forces ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), forces, null, 4, EventParity.MU,
            EventParity.earth.getEquatorialRadius(), EventParity.earth.getFlattening(), 0.001, 1000, false, 1);
        List<Generated> got = null;
        String failed = null;
        RustErrors.Error why = null;
        try (var arena = java.lang.foreign.Arena.ofConfined(); var models = EventParity.Models.of(t.ctx, arena, others)) {
            got = RustGeneration.generate(new RustEvents.Scene(t.ctx, EventParity.earth, t.planets).with(models.fleet()).with(magnetic), settings, jobs, clocks, plans, seeds);
        } catch (Failed e) { failed = e.getMessage(); why = e.reason == -1 ? RustErrors.last(t.ctx, "x") : null; }
        if (want == null && got != null) throw new Unexpected(thrown);
        // where Orekit fails for another reason before it gets to the endless dates, the port refuses these
        if (want == null && got == null) {
            boolean never = why != null && why.name().equals("ENDLESS");
            String difference = why == null ? "rust " + failed : never || "endless".equals(error) ? never ? null : "java " + error + ", rust " + why : RustErrors.difference(RustErrors.of(thrown), thrown, why, false);
            return new Result(difference == null ? null : where + ": " + difference, 0, error);
        }
        if (want == null || got == null) return new Result(where + ": java " + error + ", rust " + failed + " " + why, 0, error);
        for (int k = 0; k < FastMath.min(want.size(), got.size()); k++) {
            Row a = want.get(k);
            Generated b = got.get(k);
            // the order of equal measurements is random in Orekit
            boolean twin = k > 0 && a.same(want.get(k - 1)) || k + 1 < want.size() && a.same(want.get(k + 1));
            if (a.plan != b.plan() && !twin || !a.date.equals(b.date()) || !Arrays.equals(a.values, b.values()))
                return new Result(where + "\n  number " + k + " of " + want.size() + " and " + got.size() + "\n  java " + a.plan + " " + a.date + " " + Arrays.toString(a.values) + "\n  rust " + b.plan() + " " + b.date() + " " + Arrays.toString(b.values()), want.size(), null);
        }
        return new Result(want.size() == got.size() ? null : where + ": java has " + want.size() + ", rust " + got.size() + "; from " + from + " to " + to + "\n    last in Orekit " + want.stream().skip(FastMath.max(0, want.size() - 3)).map(x -> x.plan + " " + x.date).toList() + "\n    last in Rust " + got.stream().skip(FastMath.max(0, got.size() - 3)).map(x -> x.plan() + " " + x.date()).toList(), want.size(), null);
    }

    /** Models of the magnetic field for detectors. */
    private static List<RustMagneticField.Models> magnetic;

    /** One of the cases in exact numbers, which have negative ones, or a random one. */
    static Result numbered(Tools t, int i, AbsoluteDate epoch) throws Exception { return i == -2 ? takenBack(t) : i == -1 ? rounded(t) : one(t, i, 9_000_011L * i + epoch.hashCode(), epoch); }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 400, only = args.length > 1 ? Integer.parseInt(args[1]) : -1;
        Path data = Setup.orekitData();
        EventParity.frames();
        magnetic = EventParity.magnetic();
        var ts = TimeScalesFactory.getTimeScales();
        TimeScale[] scales = {ts.getTAI(), ts.getTT(), ts.getTDB(), ts.getTCG(), ts.getTCB(), ts.getGPS(), ts.getBDT(), ts.getUTC(), new ExactEarth(false).ut1};
        long bad = 0;
        // the second one is shortly before a leap second
        for (AbsoluteDate epoch : List.of(new AbsoluteDate(2023, 3, 17, 4, 11, 7, ts.getUTC()), new AbsoluteDate(2016, 12, 31, 23, 45, 0, ts.getUTC()))) {
            EventParity.epoch = epoch;
            var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, epoch);
            try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(field, epoch); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data),
                java.util.EnumSet.allOf(RustEphemeris.Body.class), epoch.shiftedBy(-5 * 86400), epoch.shiftedBy(5 * 86400))) {
                Moving.open(data, EventParity.earth, epoch.shiftedBy(-5 * 86400), epoch.shiftedBy(5 * 86400));
                var t = new Tools(ctx, planets, gravity, field, scales);
                List<Result> all = (only < 0 ? IntStream.concat(IntStream.range(-2, cases), RARE.stream().mapToInt(i -> i).filter(i -> i >= cases)) : IntStream.of(only)).parallel().mapToObj(i -> {
                    try {
                        try { return numbered(t, i, epoch); }
                        catch (Unexpected e) { e.getCause().printStackTrace(); return numbered(t, i, epoch); }
                    } catch (Exception | Error e) { e.printStackTrace(); return new Result("case " + i + ": " + e, 0, null); }
                }).toList();
                long rows = all.stream().mapToLong(Result::rows).sum(), wrong = all.stream().filter(x -> x.wrong != null).count();
                Map<String, Long> why = all.stream().filter(x -> x.error != null).collect(Collectors.groupingBy(x -> x.error.replaceAll("[-0-9.,E]+", "#"), TreeMap::new, Collectors.counting()));
                bad += wrong;
                System.out.printf("%-4s from %s: %,d cases, %,d measurements, %,d cases differ; Orekit throws %s%n", wrong == 0 ? "PASS" : "FAIL", epoch, all.size(), rows, wrong, why);
                all.stream().filter(x -> x.wrong != null).limit(12).forEach(x -> System.out.println("  " + x.wrong));
            }
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " CASES WHOSE VALUES DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }
}
