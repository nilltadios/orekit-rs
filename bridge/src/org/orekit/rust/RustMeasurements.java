package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.frames.LOFType;
import org.orekit.rust.RustDisplacement.Move;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Measurements from stations and between satellites: the counterpart of {@code estimateWithoutDerivatives} and {@code estimate} for Range, RangeRate, AngularAzEl, AngularRaDec, TurnAroundRange,
 * BistaticRange, BistaticRangeRate, TDOA, FDOA, Phase, OneWayGNSSRange, OneWayGNSSRangeRate, OneWayGNSSPhase, InterSatellitesRange,
 * InterSatellitesOneWayRangeRate and InterSatellitesPhase, and of wind-up.
 */
public final class RustMeasurements {
    private static final MethodHandle MEASURE = Native.bind("orekit_rs_measure",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FILTER = Native.bind("orekit_rs_filter_measurements",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, JAVA_DOUBLE, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle LINKS = Native.bind("orekit_rs_measure_links",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle WIND_UP = Native.bind("orekit_rs_wind_up", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle SHIFT = Native.bind("orekit_rs_shift_earth", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    static final int SIZE = 632;
    private static final int LINK_SIZE = 312, TURN_SIZE = 296, EFFECT_SIZE = 272, SPAN_SIZE = 32 + RustDelayModels.SIZE;
    /** How many numbers besides the state a measurement may depend on, and one between satellites. */
    static final int PARAMETERS = 28, LINK_PARAMETERS = 7;

    private RustMeasurements() { }

    /** The order matches the Rust side. */
    public enum Kind { RANGE, RANGE_RATE, AZIMUTH_ELEVATION, RA_DEC, TURN_AROUND_RANGE, BISTATIC_RANGE, BISTATIC_RANGE_RATE, ARRIVAL_TIME, ARRIVAL_FREQUENCY, PHASE,
        ONE_WAY_RANGE, ONE_WAY_RANGE_RATE, ONE_WAY_PHASE }

    /** The order matches the Rust side. */
    public enum Link { RANGE, RANGE_RATE, PHASE }

    /** How the signal gets to the first satellite: from the other one, from the first one by the other one, or from another one on a known orbit. */
    public enum Way { ONE, TWO, KNOWN }

    /** The counterpart of {@code PolynomialClockModel}: a clock that is ahead by {@code offset + drift t + acceleration t²} (s), {@code t} seconds after the reference. */
    public record Clock(AbsoluteDate reference, double offset, double drift, double acceleration) { }

    /** An angle that is {@code offset} (rad) at a date and grows with {@code rate} (rad/s): an offset driver of {@code EstimatedEarthFrameProvider} with its reference date, and the drift driver that belongs to it. */
    public record Drift(AbsoluteDate since, double offset, double rate) { }

    /** How the Earth is turned besides its known orientation, as in {@code EstimatedEarthFrameProvider}: the prime meridian, then the pole. Without a date it throws what Orekit does. */
    public record EarthShift(Drift meridian, Drift poleX, Drift poleY) {
        static final int SIZE = 96;

        public EarthShift {
            check(meridian, "prime-meridian-offset");
            check(poleX, "polar-offset-X");
            check(poleY, "polar-offset-Y");
        }
        private static void check(Drift d, String name) { if (d.since == null) throw new OrekitException(OrekitMessages.NO_REFERENCE_DATE_FOR_PARAMETER, name); }

        void write(Arena arena, MemorySegment o) {
            MemorySegment dates = RustTles.epochs(arena, List.of(meridian.since, poleX.since, poleY.since));
            int at = 0;
            for (Drift d : List.of(meridian, poleX, poleY)) {
                MemorySegment.copy(dates, 16L * at, o, 32L * at, 16);
                MemorySegment.copy(new double[] {d.offset, d.rate}, 0, o, JAVA_DOUBLE, 32L * at++ + 16, 2);
            }
        }
    }

    /** What {@code EstimatedEarthFrameProvider} gives at a date: the change from the known frame of the Earth, that from GCRF, and UT1-TAI. */
    public record Shifted(AngularCoordinates turn, Rotation fromGcrf, org.orekit.time.TimeOffset ut1) { }

    /** Each of some shifts of the Earth at a date of its own. */
    public static List<Shifted> shifted(RustContext c, List<AbsoluteDate> dates, List<EarthShift> shifts) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate((long) EarthShift.SIZE * n, 8), turns = arena.allocate(88L * n, 8), ut1 = arena.allocate(16L * n, 8);
            for (int i = 0; i < n; i++) shifts.get(i).write(arena, in.asSlice((long) EarthShift.SIZE * i, EarthShift.SIZE));
            SHIFT.invokeExact(c.handle, (long) n, RustTles.epochs(arena, dates), in, turns, ut1);
            return IntStream.range(0, n).mapToObj(i -> {
                double[] x = turns.asSlice(88L * i, 88).toArray(JAVA_DOUBLE);
                return new Shifted(new AngularCoordinates(new Rotation(x[0], x[1], x[2], x[3], false), new Vector3D(x[4], x[5], x[6])), new Rotation(x[7], x[8], x[9], x[10], false), new org.orekit.time.TimeOffset(ut1.get(JAVA_LONG, 16L * i), ut1.get(JAVA_LONG, 16L * i + 8)));
            }).toList();
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** An antenna with its mean phase center (m) in the axes that {@code offset} leads to from the local ones, as for {@code LofOffset}, or from GCRF if these are null. A station has none, but east, north and up. */
    public record Antenna(Vector3D center, LOFType axes, Rotation offset, Variation variation) {
        /** With a phase center that is the same in all directions. */
        public Antenna(Vector3D center, LOFType axes, Rotation offset) { this(center, axes, offset, null); }
    }

    /**
     * Variations of a phase center (m) by the angle from the z axis, as in {@code OneDVariation} if there is one row, or also by azimuth as in {@code TwoDVariation}.
     * @param azimuthStep not used for one row
     */
    public record Variation(double start, double step, double azimuthStep, double[][] values) {
        private static final int SIZE = 48;

        private static MemorySegment write(Arena arena, List<Variation> all) {
            MemorySegment data = arena.allocate((long) SIZE * all.size(), 8);
            for (int i = 0; i < all.size(); i++) {
                Variation v = all.get(i);
                if (v == null) continue;
                MemorySegment o = data.asSlice((long) SIZE * i, SIZE);
                MemorySegment.copy(new double[] {v.start, v.step, v.azimuthStep}, 0, o, JAVA_DOUBLE, 0, 3);
                MemorySegment.copy(new long[] {v.values[0].length, v.values.length}, 0, o, JAVA_LONG, 24, 2);
                o.set(ADDRESS, 40, arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(v.values).flatMapToDouble(Arrays::stream).toArray()));
            }
            return data;
        }
    }

    /** The two dipoles of an antenna, in axes as for {@link Antenna}. */
    public record Dipoles(Vector3D first, Vector3D second, LOFType axes, Rotation offset) {
        /** Those that Orekit has at all stations. */
        public static final Dipoles STATION = new Dipoles(Vector3D.PLUS_I, Vector3D.PLUS_J, null, Rotation.IDENTITY);
    }

    /**
     * A modifier; the numbers are explained in src/ffi/measurements.rs. What Orekit has no modifier for does not change.
     * @param model for an ionosphere, which of the numbers to be found is the content of the layer, or -1; for wind-up, which angle it remembers
     */
    public record Effect(int kind, int model, LOFType[] axes, double[] given, RustDelayModels.Troposphere troposphere, RustDelayPartials.Source ionosphere, List<ZenithDelay> zenith, List<Variation> variations, RustEphemeris planets) {
        private Effect(int kind, int model, LOFType[] axes, double[] given, RustDelayModels.Troposphere troposphere, RustDelayPartials.Source ionosphere, List<ZenithDelay> zenith) { this(kind, model, axes, given, troposphere, ionosphere, zenith, List.of(), null); }
        private static Effect of(int kind, double... given) { return new Effect(kind, 0, new LOFType[2], given, null, null, List.of()); }

        public static Effect troposphere(RustDelayModels.Troposphere model) { return new Effect(0, 0, new LOFType[2], new double[0], model, null, List.of()); }
        /** The weather is altitude, pressure, temperature and pressure of water vapour (SI units), and the wavelength matters for Marini-Murray and Mendes-Pavlis. */
        public static Effect troposphere(RustTroposphere.Model model, double micrometres, double[] weather) {
            return troposphere(new RustDelayModels.Troposphere(new RustDelayModels.Whole(model, micrometres, new RustDelayModels.Constant(weather))));
        }
        /** By a delay at zenith as in {@code EstimatedModel}, or by several, in the order of time, as in {@code TimeSpanEstimatedModel}. */
        public static Effect troposphere(List<ZenithDelay> zenith) { return new Effect(9, 0, new LOFType[2], new double[0], null, null, zenith); }
        /** AngularRadioRefractionModifier with EarthStandardAtmosphereRefraction. */
        public static Effect refraction(double pressure, double temperature) { return of(1, pressure, temperature); }
        /** The delay of signals of some frequency (Hz). Maps must stay open while the effect is used. */
        public static Effect ionosphere(RustDelayPartials.Source source, double frequency) { return ionosphere(source, frequency, -1); }
        /** The same with a layer whose content is number {@code found} of those to be found (see {@link RustEstimation.Model}), as in {@code EstimatedIonosphericModel}. */
        public static Effect ionosphere(RustDelayPartials.Source source, double frequency, int found) { return new Effect(2, found, new LOFType[2], new double[] {frequency}, null, source, List.of()); }
        /** ParallacticRefractionModifier. */
        public static Effect parallacticRefraction(double height, double index) { return of(3, height, index); }
        /** AberrationModifier, given the velocity of the barycenter of the solar system at the date of the measurement in its frame. */
        public static Effect aberration(Vector3D barycenter) { return of(4, barycenter.toArray()); }
        /** The same with that velocity from the ephemeris at the date of each measurement. */
        public static Effect aberration(RustEphemeris planets) { return new Effect(4, 0, new LOFType[2], new double[0], null, null, List.of(), List.of(), planets); }
        /** RelativisticClock...Modifier; the attraction matters for rates only. */
        public static Effect clockRelativity(double mu) { return of(5, mu); }
        /** RelativisticJ2Clock...Modifier. */
        public static Effect clockFlattening(double mu, double c20, double radius) { return of(6, mu, c20, radius); }
        /** Shapiro...Modifier. */
        public static Effect shapiro(double mu) { return of(7, mu); }
        /** PhaseCenters...Modifier and OnBoardAntenna...Modifier: the antenna of the (first) satellite, and that of the station or of the other satellite. */
        public static Effect antennas(Antenna own, Antenna other) {
            double[] given = Stream.of(own, other).flatMapToDouble(a -> DoubleStream.concat(DoubleStream.of(a.center.toArray()),
                DoubleStream.of(a.offset.getQ0(), a.offset.getQ1(), a.offset.getQ2(), a.offset.getQ3()))).toArray();
            return new Effect(8, 0, new LOFType[] {own.axes, other.axes}, given, null, null, List.of(), Arrays.asList(own.variation, other.variation), null);
        }
        /**
         * WindUp, OneWayGNSSWindUp and InterSatellitesWindUp: the dipoles of the (first) satellite, and those of the station or of the other satellite. All effects of a call with the same {@code pair}, which is any number, are for these
         * antennas and remember the angle together, like one object of Orekit; it starts at zero with each call.
         */
        public static Effect windUp(int pair, Dipoles own, Dipoles other) {
            double[] given = Stream.of(own, other).flatMapToDouble(d -> DoubleStream.concat(Stream.of(d.first, d.second).flatMapToDouble(v -> DoubleStream.of(v.toArray())),
                DoubleStream.of(d.offset.getQ0(), d.offset.getQ1(), d.offset.getQ2(), d.offset.getQ3()))).toArray();
            return new Effect(10, pair, new LOFType[] {own.axes, other.axes}, given, null, null, List.of());
        }
    }

    /**
     * A whole delay at zenith (m) that is brought to the line of sight.
     * @param since from when on it counts; the first one of several also counts before, and may have null here
     * @param model tells the hydrostatic part of it, and the factors that bring both parts to the line of sight
     * @param found which of the numbers to be found the delay is (see {@link RustEstimation.Model}), or -1
     */
    public record ZenithDelay(AbsoluteDate since, double delay, RustDelayModels.Troposphere model, int found) {
        /** A known one. */
        public ZenithDelay(AbsoluteDate since, double delay, RustDelayModels.Troposphere model) { this(since, delay, model, -1); }

        private void write(Arena arena, MemorySegment o) {
            MemorySegment.copy(RustTles.epochs(arena, List.of(since == null ? AbsoluteDate.J2000_EPOCH : since)), 0, o, 0, 16);
            o.set(JAVA_DOUBLE, 16, delay);
            o.set(JAVA_LONG, 24, found);
            RustDelayModels.write(model, o.asSlice(32));
        }
    }

    static final int EFFECTS_SIZE = 32;

    /** All effects of some items and what moves their stations, for the Rust side; those of each one are given by the number of the first and how many there are. */
    static MemorySegment effects(Arena arena, List<Details> items) {
        List<Effect> all = items.stream().filter(d -> d != null).flatMap(d -> d.effects.stream()).toList();
        MemorySegment data = arena.allocate((long) EFFECT_SIZE * Math.max(all.size(), 1), 8), list = arena.allocate(EFFECTS_SIZE, 8);
        for (int i = 0; i < all.size(); i++) {
            Effect e = all.get(i);
            MemorySegment o = data.asSlice((long) EFFECT_SIZE * i, EFFECT_SIZE);
            o.set(JAVA_INT, 0, e.kind);
            o.set(JAVA_INT, 4, e.model);
            for (int k = 0; k < 2; k++) MemorySegment.copy(e.axes[k] == null ? new int[] {-1, 0} : RustAttitudes.axes(e.axes[k]), 0, o, JAVA_INT, 8 + 8 * k, 2);
            MemorySegment.copy(e.given, 0, o, JAVA_DOUBLE, 24, e.given.length);
            if (e.troposphere != null) { MemorySegment t = arena.allocate(RustDelayModels.SIZE, 8); RustDelayModels.write(e.troposphere, t); o.set(ADDRESS, 184, t); }
            if (e.ionosphere != null) RustDelayPartials.write(arena, e.ionosphere, o.asSlice(192, RustDelayPartials.SOURCE_SIZE));
            MemorySegment spans = arena.allocate((long) SPAN_SIZE * Math.max(e.zenith.size(), 1), 8);
            for (int k = 0; k < e.zenith.size(); k++) e.zenith.get(k).write(arena, spans.asSlice((long) SPAN_SIZE * k, SPAN_SIZE));
            o.set(ADDRESS, 240, spans);
            o.set(JAVA_LONG, 248, e.zenith.size());
            if (!e.variations.isEmpty()) o.set(ADDRESS, 256, Variation.write(arena, e.variations));
            if (e.planets != null) o.set(ADDRESS, 264, e.planets.handle);
        }
        list.set(JAVA_LONG, 0, all.size());
        list.set(ADDRESS, 8, data);
        List<Move> moves = items.stream().filter(d -> d != null).flatMap(d -> d.moves.stream()).filter(m -> m != null).flatMap(List::stream).toList();
        MemorySegment moving = arena.allocate((long) Move.SIZE * Math.max(moves.size(), 1), 8);
        for (int i = 0; i < moves.size(); i++) moves.get(i).write(arena, moving.asSlice((long) Move.SIZE * i, Move.SIZE));
        list.set(JAVA_LONG, 16, moves.size());
        list.set(ADDRESS, 24, moving);
        return list;
    }

    /**
     * What a measurement with real clocks and stations needs besides. Clocks may be null for perfect ones, offsets for none.
     * @param clocks of the satellite, the station and the second station; between satellites, of the first and the other one
     * @param offsets of both stations to the east, to the north and up (m); null between satellites
     * @param effects modifiers, in their order
     * @param moves what moves each station, as for an {@code EarthBasedStation}, whose places Orekit rounds in another way than those of a {@code GroundStation}, for which it is null; empty if both are such ones
     * @param shifts how the Earth is turned for each station that has moves, null if it is not; empty if it is for none
     * @param chosen number of each parameter for which derivatives are wanted: 0 to 2 for the clock of the satellite, 3 to 5 for that of the station and 6 to 8 for its offset, 9 to 14 for the same of the second
     *     station, 15 for the ambiguity, 16 to 21 for the shift of the Earth of the station (offset and drift of the prime meridian, of the pole in x, in y), 22 to 27 for the same of the second station, which Orekit
     *     takes for the same ones because of their names; between satellites 0 to 5 for the clocks and 6 for the ambiguity
     * @param named those from {@link RustNamed#participant} that take the place of clocks, offsets and shifts; empty for none
     */
    public record Details(List<Clock> clocks, List<Vector3D> offsets, List<Effect> effects, List<List<Move>> moves, List<EarthShift> shifts, List<MemorySegment> named, int... chosen) {
        /** With numbers alone. */
        public Details(List<Clock> clocks, List<Vector3D> offsets, List<Effect> effects, List<List<Move>> moves, List<EarthShift> shifts, int... chosen) { this(clocks, offsets, effects, moves, shifts, List.of(), chosen); }
        /** On an Earth whose orientation is known. */
        public Details(List<Clock> clocks, List<Vector3D> offsets, List<Effect> effects, List<List<Move>> moves, int... chosen) { this(clocks, offsets, effects, moves, List.of(), chosen); }
        /** With stations that nothing moves. */
        public Details(List<Clock> clocks, List<Vector3D> offsets, List<Effect> effects, int... chosen) { this(clocks, offsets, effects, List.of(), chosen); }
        long bits() { return Arrays.stream(chosen).mapToLong(i -> 1L << i).sum(); }
        /** Clocks from byte {@code at} on. */
        void write(Arena arena, MemorySegment o, long at) {
            for (int i = 0; i < clocks.size(); i++) if (clocks.get(i) != null) {
                Clock c = clocks.get(i);
                MemorySegment.copy(RustTles.epochs(arena, List.of(c.reference)), 0, o, at + 40 * i, 16);
                MemorySegment.copy(new double[] {c.offset, c.drift, c.acceleration}, 0, o, JAVA_DOUBLE, at + 40 * i + 16, 3);
            }
        }
    }

    /**
     * A measurement of a satellite whose state in GCRF is known at {@code stateDate}.
     * If its acceleration is not zero, what it has more than the central attraction goes on until the signal.
     * @param date when the signal arrives at the station
     * @param near the first angle is given within half a turn of this one (rad)
     * @param axes rotation from GCRF to the frame of right ascension and declination
     * @param second the second station of a turn-around range, the emitter of a bistatic one, or the second receiver, else null
     * @param signal the frequency of the satellite (Hz) for the difference of the frequencies at arrival, wavelength (m) and ambiguity for a phase, else null
     * @param details null for perfect clocks and stations in place
     */
    public record Measurement(Kind kind, boolean twoWay, AbsoluteDate date, AbsoluteDate stateDate, PVCoordinates state, GeodeticPoint station, double near, Rotation axes, GeodeticPoint second, double[] signal,
        Details details) {
        /** With one station. */
        public Measurement(Kind kind, boolean twoWay, AbsoluteDate date, AbsoluteDate stateDate, PVCoordinates state, GeodeticPoint station, double near, Rotation axes) {
            this(kind, twoWay, date, stateDate, state, station, near, axes, null, null, null);
        }
    }

    /** What the first of two satellites with states in GCRF measures; {@code date} is when the signal arrives there. The details are null for perfect clocks. */
    public record Between(Link kind, Way way, AbsoluteDate date, List<TimeStampedPVCoordinates> states, double wavelength, double ambiguity, Details details) { }

    /** Two ends of a signal, and the dipoles of the emitter and the receiver, in GCRF. If the receiver is a {@code station}, its dipoles are east and north there at {@code date}; see {@link Details} for {@code moves} and {@code shift}, which may be null. */
    public record Turn(Vector3D[] ends, Vector3D[] emitter, Vector3D[] receiver, GeodeticPoint station, AbsoluteDate date, List<Move> moves, EarthShift shift) { }

    /** Two values for each measurement, the second one zero for ranges and their rates. */
    public static double[][] values(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all) { return run(c, earth, mu, all, false, 0); }

    /**
     * The same two values, each followed by its derivatives with respect to the position and velocity of the satellite and to the 28 parameters of {@link Details}, which are zero for those not chosen.
     * They are rounded differently, as in Orekit.
     */
    public static double[][] valuesWithDerivatives(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all) { return run(c, earth, mu, all, true, 0); }

    /** For each measurement, its derivatives with respect to the first {@code count} numbers to be found of the delays that correct it. Angles have none, as in Orekit. */
    public static double[][] derivativesByNumber(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, int count) { return run(c, earth, mu, all, true, count); }

    /** The same between satellites. */
    public static double[][] linkDerivativesByNumber(RustContext c, OneAxisEllipsoid earth, double mu, List<Between> all, int count) { return links(c, earth, mu, all, true, count); }

    /** Whether {@code ElevationFilter} keeps each measurement: 1 or 0. It looks at the satellite at the date of its state. */
    public static int[] above(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, double elevation) { return filter(c, earth, mu, all, elevation, null, null); }

    /**
     * Whether {@code ResidualFilter} keeps each measurement: 1 or 0, or -1 if there is no orbit.
     * @param observed two values for each, the second one zero for ranges and their rates
     * @param limits how much they may differ from the expected ones
     */
    public static int[] close(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, double[][] observed, double[][] limits) { return filter(c, earth, mu, all, 0, observed, limits); }

    private static int[] filter(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, double elevation, double[][] observed, double[][] limits) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment keep = arena.allocate(JAVA_INT, all.size());
            if ((int) FILTER.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), mu, (long) all.size(), write(arena, all), effects(arena, all.stream().map(Measurement::details).toList()), elevation, pairs(arena, observed), pairs(arena, limits), keep) != 0)
                throw new IllegalArgumentException("unknown measurement");
            return keep.toArray(JAVA_INT);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static MemorySegment pairs(Arena arena, double[][] values) {
        return values == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(values).flatMapToDouble(v -> Arrays.stream(v, 0, 2)).toArray());
    }

    static MemorySegment write(Arena arena, List<Measurement> all) {
        int n = all.size();
        MemorySegment in = arena.allocate((long) SIZE * n, 8);
        int effects = 0, moves = 0;
        MemorySegment dates = RustTles.epochs(arena, all.stream().map(Measurement::date).toList()), states = RustTles.epochs(arena, all.stream().map(Measurement::stateDate).toList());
        for (int i = 0; i < n; i++) {
            Measurement m = all.get(i);
            MemorySegment o = in.asSlice((long) SIZE * i, SIZE);
            o.set(JAVA_INT, 0, m.kind.ordinal());
            o.set(JAVA_INT, 4, m.twoWay ? 1 : 0);
            MemorySegment.copy(dates, 16L * i, o, 8, 16);
            MemorySegment.copy(states, 16L * i, o, 24, 16);
            Vector3D p = m.state.getPosition(), v = m.state.getVelocity(), a = m.state.getAcceleration();
            Rotation q = m.axes;
            double[] values = {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ(), a.getX(), a.getY(), a.getZ(), m.station.getLatitude(), m.station.getLongitude(), m.station.getAltitude(),
                m.near, q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), 0, 0, 0, 0, 0};
            if (m.signal != null) System.arraycopy(m.signal, 0, values, 20, m.signal.length);
            if (m.second != null) System.arraycopy(new double[] {m.second.getLatitude(), m.second.getLongitude(), m.second.getAltitude()}, 0, values, 17, 3);
            MemorySegment.copy(values, 0, o, JAVA_DOUBLE, 40, values.length);
            Details d = m.details;
            int[] moved = {0, -1, 0, -1};
            if (d != null) for (int k = 0; k < d.moves.size(); k++) if (d.moves.get(k) != null) {
                moved[2 * k] = moves;
                moves += moved[2 * k + 1] = d.moves.get(k).size();
            }
            MemorySegment.copy(moved, 0, o, JAVA_INT, 400, 4);
            if (d != null) for (int k = 0; k < d.shifts.size(); k++) if (d.shifts.get(k) != null) d.shifts.get(k).write(arena, o.asSlice(416 + (long) EarthShift.SIZE * k, EarthShift.SIZE));
            if (d == null) continue;
            d.write(arena, o, 216);
            for (int k = 0; k < d.named.size(); k++) o.set(ADDRESS, 608 + 8 * k, d.named.get(k));
            for (int k = 0; k < d.offsets.size(); k++) if (d.offsets.get(k) != null) MemorySegment.copy(d.offsets.get(k).toArray(), 0, o, JAVA_DOUBLE, 336 + 24 * k, 3);
            o.set(JAVA_LONG, 384, d.bits());
            o.set(JAVA_INT, 392, effects);
            o.set(JAVA_INT, 396, d.effects.size());
            effects += d.effects.size();
        }
        return in;
    }

    private static double[][] run(RustContext c, OneAxisEllipsoid earth, double mu, List<Measurement> all, boolean derivatives, int count) {
        int n = all.size(), size = derivatives ? 16 * (7 + PARAMETERS) : 16;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = write(arena, all), out = arena.allocate((long) size * n, 8), numbers = arena.allocate(8L * count * n + 8, 8);
            MemorySegment plain = derivatives ? MemorySegment.NULL : out, partials = derivatives ? out : MemorySegment.NULL, effects = effects(arena, all.stream().map(Measurement::details).toList());
            if ((int) MEASURE.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), mu, (long) n, in, effects, plain, partials, (long) count, numbers) != 0) throw new IllegalArgumentException("unknown measurement or effect");
            return count > 0 ? rows(numbers, n, 8 * count) : rows(out, n, size);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static double[][] rows(MemorySegment out, int n, int size) {
        double[][] result = new double[n][];
        for (int i = 0; i < n; i++) result[i] = out.asSlice((long) size * i, size).toArray(JAVA_DOUBLE);
        return result;
    }

    /** One value for each measurement between satellites, or with {@code derivatives} each value followed by its derivatives with respect to position and velocity of the first satellite, then of the second, then to the 7 parameters of {@link Details}. */
    public static double[][] links(RustContext c, OneAxisEllipsoid earth, double mu, List<Between> all, boolean derivatives) { return links(c, earth, mu, all, derivatives, 0); }

    private static double[][] links(RustContext c, OneAxisEllipsoid earth, double mu, List<Between> all, boolean derivatives, int count) {
        int n = all.size(), size = derivatives ? 8 * (13 + LINK_PARAMETERS) : 8;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate((long) LINK_SIZE * n, 8), out = arena.allocate((long) size * n, 8), numbers = arena.allocate(8L * count * n + 8, 8);
            MemorySegment dates = RustTles.epochs(arena, all.stream().flatMap(m -> Stream.of(m.date, m.states.get(0).getDate(), m.states.get(1).getDate())).toList());
            int effects = 0;
            for (int i = 0; i < n; i++) {
                Between m = all.get(i);
                MemorySegment o = in.asSlice((long) LINK_SIZE * i, LINK_SIZE);
                o.set(JAVA_INT, 0, m.kind.ordinal());
                o.set(JAVA_INT, 4, m.way.ordinal());
                MemorySegment.copy(dates, 48L * i, o, 8, 48);
                double[] states = m.states.stream().flatMap(s -> Stream.of(s.getPosition(), s.getVelocity(), s.getAcceleration())).flatMapToDouble(v -> DoubleStream.of(v.toArray())).toArray();
                MemorySegment.copy(states, 0, o, JAVA_DOUBLE, 56, states.length);
                o.set(JAVA_DOUBLE, 200, m.wavelength);
                o.set(JAVA_DOUBLE, 208, m.ambiguity);
                if (m.details == null) continue;
                m.details.write(arena, o, 216);
                o.set(JAVA_LONG, 296, m.details.bits());
                o.set(JAVA_INT, 304, effects);
                o.set(JAVA_INT, 308, m.details.effects.size());
                effects += m.details.effects.size();
            }
            MemorySegment plain = derivatives ? MemorySegment.NULL : out, partials = derivatives ? out : MemorySegment.NULL;
            if ((int) LINKS.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), mu, (long) n, in, effects(arena, all.stream().map(Between::details).toList()), plain, partials, (long) count, numbers) != 0)
                throw new IllegalArgumentException("unknown measurement or effect");
            return count > 0 ? rows(numbers, n, 8 * count) : rows(out, n, size);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** How far the phase is turned by the antennas (rad) for signals between the same ones, each angle being the nearest to the one before. */
    public static double[] windUp(RustContext c, OneAxisEllipsoid earth, List<Turn> all) {
        int n = all.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate((long) TURN_SIZE * n, 8), out = arena.allocate(8L * n, 8);
            MemorySegment dates = RustTles.epochs(arena, all.stream().map(Turn::date).toList());
            int moves = 0;
            for (int i = 0; i < n; i++) {
                Turn t = all.get(i);
                MemorySegment o = in.asSlice((long) TURN_SIZE * i, TURN_SIZE);
                double[] vectors = Stream.of(t.ends, t.emitter, t.receiver).flatMap(Arrays::stream).flatMapToDouble(v -> DoubleStream.of(v.toArray())).toArray();
                MemorySegment.copy(vectors, 0, o, JAVA_DOUBLE, 0, 18);
                o.set(JAVA_LONG, 144, t.station == null ? 0 : 1);
                MemorySegment.copy(dates, 16L * i, o, 152, 16);
                if (t.station != null) MemorySegment.copy(new double[] {t.station.getLatitude(), t.station.getLongitude(), t.station.getAltitude()}, 0, o, JAVA_DOUBLE, 168, 3);
                o.set(JAVA_INT, 192, moves);
                o.set(JAVA_INT, 196, t.moves == null ? -1 : t.moves.size());
                if (t.shift != null) t.shift.write(arena, o.asSlice(200, EarthShift.SIZE));
                if (t.moves != null) moves += t.moves.size();
            }
            var shared = all.stream().map(t -> new Details(List.of(), List.of(), List.of(), Collections.singletonList(t.moves))).toList();
            if ((int) WIND_UP.invokeExact(c.handle, earth.getEquatorialRadius(), earth.getFlattening(), (long) n, in, effects(arena, shared), out) != 0) throw new IllegalArgumentException("unknown move");
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
