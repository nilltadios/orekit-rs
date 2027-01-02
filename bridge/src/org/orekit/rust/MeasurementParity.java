package org.orekit.rust;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.IntStream;

import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.attitudes.*;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.frames.*;
import org.orekit.gnss.SatelliteSystem;
import org.orekit.orbits.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/**
 * Compares measurements and their derivatives with Orekit, bit for bit. Run it with 60000 cases (some minutes) after a change to the
 * derivatives: how often their iterations repeat shows in a few values out of a million only.
 */
public final class MeasurementParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = Constants.EIGEN5C_EARTH_MU;

    /** Runs jobs on all cores and prints what they print one after the other; the sum of what they give. */
    static long inOrder(List<ToLongFunction<PrintStream>> jobs) {
        record Done(long failures, String text) { }
        long[] failures = new long[1];
        jobs.parallelStream().map(job -> {
            var text = new ByteArrayOutputStream();
            return new Done(job.applyAsLong(new PrintStream(text, true)), text.toString());
        }).forEachOrdered(done -> {
            System.out.print(done.text);
            failures[0] += done.failures;
        });
        return failures[0];
    }

    static long compare(PrintStream out, String name, int width, int each, double[][] got, IntFunction<double[]> orekit) {
        long bad = 0, none = 0;
        for (int i = 0; i < got.length; i++) {
            double[] expected;
            try { expected = orekit.apply(i); } catch (RuntimeException e) { expected = null; none++; }
            // where Orekit throws, no value may be a number; what does not depend on it may be
            for (int j = 0; j < width * each; j += expected == null ? each : 1) {
                double x = expected == null ? Double.NaN : expected[j], y = got[i][j];
                if (!MathParity.same(x, y) && bad++ < 3) out.printf("  %s %d, value %d: Orekit %s, Rust %s%n", name, i, j, x, y);
            }
        }
        out.printf("%-4s %s: %,d values, %,d differ (Orekit throws for %d of %,d)%n", bad == 0 ? "PASS" : "FAIL", name, (long) width * each * got.length, bad, none, got.length);
        return bad;
    }

    /** What {@code ElevationFilter} and {@code ResidualFilter} keep, also right at the limits. */
    @SuppressWarnings({"unchecked", "rawtypes"})
    static long filters(PrintStream out, String name, RustContext ctx, OneAxisEllipsoid earth, List<Case> cases, SplittableRandom r) {
        int n = cases.size();
        List<Measurement> all = cases.stream().map(Case::rust).toList();
        double[][] values = RustMeasurements.values(ctx, earth, MU, all), observed = new double[n][2], limits = new double[n][2];
        double threshold = r.nextDouble() * 5, elevation = r.nextDouble() - 0.5;
        double[] own = new double[n];
        int[] wantAbove = new int[n], wantClose = new int[n];
        List<Measurement> changed = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            Measurement m = all.get(i);
            ObservedMeasurement<?> same = cases.get(i).java;
            int width = same.getDimension();
            double[] sigma = {0.1 + r.nextDouble(), 0.1 + r.nextDouble()};
            for (int j = 0; j < width; j++) observed[i][j] = values[i][j] + (r.nextInt(8) == 0 ? 0 : r.nextInt(5) == 0 ? threshold * sigma[j] : (r.nextDouble() - 0.5) * 3 * threshold * sigma[j]);
            boolean scaling = r.nextBoolean();
            for (int j = 0; j < 2; j++) limits[i][j] = scaling ? threshold * sigma[j] : threshold;
            List<List<Moving>> moves = cases.get(i).moves;
            var station = Moving.station(earth, m.station(), "station", moves.getFirst());
            for (ParameterDriver d : station.getParametersDrivers()) d.setReferenceDate(m.stateDate());
            ObservableSatellite satellite = new ObservableSatellite(0);
            for (ParameterDriver d : satellite.getParametersDrivers()) d.setReferenceDate(m.stateDate());
            var second = m.second() == null ? null : Moving.station(earth, m.second(), "second", moves.getLast());
            if (second != null) for (ParameterDriver d : second.getParametersDrivers()) d.setReferenceDate(m.stateDate());
            Frame reference = same instanceof AngularRaDec a ? a.getReferenceFrame() : null;
            double[] signal = m.signal();
            ObservedMeasurement o = measured(m.kind(), m.twoWay(), station, second, satellite, m.date(), observed[i], sigma, new double[] {1, 1}, reference, signal[0], signal[0], new AmbiguityCache());
            if (second == null) setAmbiguity(o, signal[1]);
            // angles are given near the observed one
            changed.add(new Measurement(m.kind(), m.twoWay(), m.date(), m.stateDate(), m.state(), m.station(), width == 1 ? m.near() : observed[i][0], m.axes(), m.second(), signal, m.details()));
            try { new org.orekit.estimation.measurements.filtering.ResidualFilter(threshold, scaling).filter(o, cases.get(i).state); wantClose[i] = o.isEnabled() ? 1 : 0; } catch (RuntimeException e) { wantClose[i] = -1; }
            o.setEnabled(true);
            // every eighth is right at the limit
            own[i] = i % 8 == 0 ? earthElevation(station, cases.get(i).state) : elevation;
            new org.orekit.estimation.measurements.filtering.ElevationFilter(station, own[i]).filter(o, cases.get(i).state);
            wantAbove[i] = o.isEnabled() ? 1 : 0;
        }
        int[] close = RustMeasurements.close(ctx, earth, MU, changed, observed, limits), above = RustMeasurements.above(ctx, earth, MU, changed, elevation);
        long bad = 0, kept = 0, high = 0;
        for (int i = 0; i < n; i++) {
            if (own[i] != elevation) above[i] = RustMeasurements.above(ctx, earth, MU, List.of(changed.get(i)), own[i])[0];
            if (close[i] != wantClose[i]) bad++;
            if (above[i] != wantAbove[i]) bad++;
            kept += close[i] == 1 ? 1 : 0;
            high += above[i];
        }
        out.printf("%-4s %s, filters: %,d of %,d near the expected values, %,d above the elevation, %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, kept, n, high, bad);
        return bad;
    }

    static double earthElevation(GroundStation station, SpacecraftState s) { return s.getPosition(station.getBaseFrame()).getDelta(); }

    /** An orbit for number {@code i} of a test, with or without other forces. */
    static CartesianOrbit orbit(SplittableRandom r, int i, AbsoluteDate date) {
        CartesianOrbit orbit = new CartesianOrbit(PropagationParity.orbit(r, date, MU));
        PVCoordinates state = new PVCoordinates(orbit.getPosition(), orbit.getPVCoordinates().getVelocity());
        // every tenth orbit is hyperbolic, and every tenth date is that of the state
        if (i % 10 == 3) state = new PVCoordinates(state.getPosition(), state.getVelocity().scalarMultiply(1.5));
        // half of the satellites have other forces, from much stronger than real ones to weaker than Orekit takes notice of
        if (i % 2 == 1) {
            Vector3D p = state.getPosition(), other = new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5).scalarMultiply(Math.pow(10, -9 * r.nextDouble()));
            state = new PVCoordinates(p, state.getVelocity(), new Vector3D(-MU / (p.getNorm2Sq() * p.getNorm()), p, 1, other));
        }
        return new CartesianOrbit(state, GCRF, date, MU);
    }

    /** The same without the acceleration if there are no other forces. */
    static TimeStampedPVCoordinates given(int i, CartesianOrbit o) {
        var s = o.getPVCoordinates();
        return i % 2 == 1 ? s : new TimeStampedPVCoordinates(s.getDate(), s.getPosition(), s.getVelocity());
    }

    static SpacecraftState[] both(List<CartesianOrbit> orbits) { return orbits.stream().map(SpacecraftState::new).toArray(SpacecraftState[]::new); }

    static void setAmbiguity(ObservedMeasurement<?> m, double ambiguity) {
        for (ParameterDriver d : m.getParametersDrivers()) if (d instanceof AmbiguityDriver) d.setValue(ambiguity);
    }

    /** A clock that is up to some ms ahead, sets its drivers and those of the offsets of a station, and chooses some of them. The first parameter has number {@code first}. */
    static Clock clock(SplittableRandom r, MeasurementParticipant x, AbsoluteDate date, int first, List<Integer> chosen) {
        double[] terms = {(r.nextDouble() - 0.5) * 1e-2, (r.nextDouble() - 0.5) * 1e-6, (r.nextDouble() - 0.5) * 1e-10};
        AbsoluteDate reference = date.shiftedBy(1000 * r.nextDouble());
        List<ParameterDriver> all = x.getParametersDrivers();
        // stations that move also have six for the frame of the Earth
        for (ParameterDriver d : all) d.setReferenceDate(reference);
        for (int k = 0; k < Math.min(all.size(), 6); k++) {
            all.get(k).setValue(k < 3 ? terms[k] : 200 * (r.nextDouble() - 0.5));
            all.get(k).setSelected(false);
            if (r.nextBoolean()) { all.get(k).setSelected(true); chosen.add(first + k); }
        }
        return new Clock(reference, all.get(0).getValue(), all.get(1).getValue(), all.get(2).getValue());
    }

    static Vector3D offset(GroundStation s) { return new Vector3D(s.getEastOffsetDriver().getValue(), s.getNorthOffsetDriver().getValue(), s.getZenithOffsetDriver().getValue()); }

    static Details details(List<Clock> clocks, List<Vector3D> offsets, List<List<Moving>> moves, List<EarthShift> shifts, List<Integer> chosen) {
        return new Details(clocks, offsets, List.of(), moves.stream().map(Moving::rust).toList(), shifts, chosen.stream().mapToInt(i -> i).toArray());
    }

    /** Derivatives of value {@code j} with respect to parameters, of which some may be chosen; those of each participant have consecutive numbers from the given ones on. */
    static void parameters(EstimatedMeasurement<?> e, int j, Map<MeasurementParticipant, Integer> first, int ambiguity, double[] row, int at) {
        first.forEach((x, k) -> {
            var all = x.getParametersDrivers();
            for (int i = 0; i < all.size(); i++) if (all.get(i).isSelected()) row[at + number(k, i)] = e.getParameterDerivatives(all.get(i))[j];
        });
        for (ParameterDriver d : e.getObservedMeasurement().getParametersDrivers()) if (d instanceof AmbiguityDriver && d.isSelected()) row[at + ambiguity] = e.getParameterDerivatives(d)[j];
    }

    /** Of driver {@code i} of a participant whose first one has number {@code first}: those of the shift of the Earth come after all others. */
    static int number(int first, int i) { return i < 6 ? first + i : (first == 3 ? 16 : 22) + i - 6; }

    static boolean choose(ObservedMeasurement<?> m) {
        for (ParameterDriver d : m.getParametersDrivers()) if (d instanceof AmbiguityDriver) d.setSelected(true);
        return m.getParametersDrivers().stream().anyMatch(AmbiguityDriver.class::isInstance);
    }

    static Rotation rotation(SplittableRandom r) { return new Rotation(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, true); }

    static Vector3D[] turned(Dipole d, Rotation r) { return new Vector3D[] {r.applyInverseTo(d.getPrimary()), r.applyInverseTo(d.getSecondary())}; }

    static Dipole dipole(SplittableRandom r) { return new Dipole(rotation(r).applyTo(Vector3D.PLUS_I), rotation(r).applyTo(Vector3D.PLUS_J)); }

    /** The antennas of the receiver and the emitter turn at random, or (from type 3 on) a little each time and then many times around. */
    static long windUp(PrintStream out, RustContext ctx, OneAxisEllipsoid earth, int n, AbsoluteDate start, int type, boolean turned) {
        boolean steady = type > 2;
        SplittableRandom r = Seeds.random(turned ? 100 + type : type);
        ObservableSatellite local = new ObservableSatellite(0), remote = new ObservableSatellite(1);
        var known = new ObserverSatellite("known", orbit(r, 1, start));
        var point = new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble());
        var moves = turned ? List.<Moving>of() : Moving.some(r, point, start);
        var station = Moving.station(earth, point, "station", moves);
        for (MeasurementParticipant x : List.of(local, remote, known, station)) for (ParameterDriver d : x.getParametersDrivers()) d.setReferenceDate(start);
        var shift = turned ? Moving.shift(r, station, start, 16, new ArrayList<>(), new HashSet<>()) : null;
        for (ParameterDriver d : station.getParametersDrivers()) d.setSelected(false);
        Dipole emitter = dipole(r), receiver = dipole(r);
        Rotation sent = rotation(r);
        CartesianOrbit first = orbit(r, 1, start), second = orbit(r, 0, start);
        var spin = new Vector3D(0.3, -0.5, 0.8);
        List<Turn> turns = new ArrayList<>();
        double[][] expected = new double[n][];
        var fromSatellite = new WindUpFactory().getWindUp(SatelliteSystem.GPS, 1, emitter, "x");
        var oneWay = new OneWayGNSSWindUpFactory().getWindUp(SatelliteSystem.GPS, 1, emitter, "x", receiver, new FrameAlignedProvider(sent, GCRF));
        var between = new InterSatellitesWindUpFactory().getWindUp(SatelliteSystem.GPS, 1, emitter, SatelliteSystem.GPS, 2, receiver);
        for (int i = 0; i < n; i++) {
            if (!steady) { first = orbit(r, i, start.shiftedBy(1e7 * r.nextDouble())); second = orbit(r, i, first.getDate()); }
            Rotation[] q = new Rotation[2];
            for (int k = 0; k < 2; k++) q[k] = steady ? new Rotation(spin, (k == 0 ? 0.3 : -0.2) * i, RotationConvention.FRAME_TRANSFORM) : rotation(r);
            SpacecraftState[] states = new SpacecraftState[type % 3 == 2 ? 2 : 1];
            for (int k = 0; k < states.length; k++) {
                var o = k == 0 ? first : second;
                states[k] = new SpacecraftState(o, new Attitude(GCRF, new TimeStampedAngularCoordinates(o.getDate(), q[k], Vector3D.ZERO, Vector3D.ZERO)));
            }
            AbsoluteDate date = first.getDate();
            TimeStampedPVCoordinates[] ends;
            switch (type % 3) {
                case 0 -> {
                    var m = new Phase(station, date, 0, 0.19, 1, 1, local, new AmbiguityCache());
                    m.addModifier(fromSatellite);
                    ends = m.estimate(0, 0, states).getParticipants();
                    expected[i] = new double[] {fromSatellite.getAngularWindUp()};
                }
                case 1 -> {
                    var m = new OneWayGNSSPhase(known, date, 0, 0.19, 1, 1, local, new AmbiguityCache());
                    m.addModifier(oneWay);
                    ends = m.estimate(0, 0, states).getParticipants();
                    expected[i] = new double[] {oneWay.getAngularWindUp()};
                }
                default -> {
                    var m = new InterSatellitesPhase(local, remote, date, 0, 0.19, 1, 1, new AmbiguityCache());
                    m.addModifier(between);
                    ends = m.estimate(0, 0, states).getParticipants();
                    expected[i] = new double[] {between.getAngularWindUp()};
                }
            }
            turns.add(new Turn(new Vector3D[] {ends[0].getPosition(), ends[1].getPosition()}, turned(emitter, type % 3 == 0 ? q[0] : type % 3 == 1 ? sent : q[1]), turned(receiver, q[0]),
                type % 3 == 0 ? point : null, ends[1].getDate(), Moving.rust(moves), shift));
        }
        double[] got = RustMeasurements.windUp(ctx, earth, turns);
        double most = Arrays.stream(got).map(Math::abs).max().orElse(0) / (2 * Math.PI);
        return compare(out, "WIND-UP " + List.of("at a station", "from a satellite on a known orbit", "between satellites").get(type % 3) + (turned ? ", turned Earth" : "") + ", up to %.1f turns".formatted(most), 1, 1,
            Arrays.stream(got).mapToObj(x -> new double[] {x}).toArray(double[][]::new), i -> expected[i]);
    }

    /** A measurement in Java and in Rust, the states for it, and the number of the first parameter of each participant. */
    record Pair(ObservedMeasurement<?> java, Between rust, SpacecraftState[] states, Map<MeasurementParticipant, Integer> numbers) { }

    /** What a satellite measures of a signal from a station or from a satellite on a known orbit. */
    static ObservedMeasurement<?> received(Link kind, org.orekit.estimation.measurements.Observer sender, ObservableSatellite satellite, AbsoluteDate date, double value, double sigma, double weight, double wavelength, AmbiguityCache ambiguities) {
        return switch (kind) {
            case RANGE -> new OneWayGNSSRange(sender, date, value, sigma, weight, satellite);
            case RANGE_RATE -> new OneWayGNSSRangeRate(sender, date, value, sigma, weight, satellite);
            case PHASE -> new OneWayGNSSPhase(sender, date, value, wavelength, sigma, weight, satellite, ambiguities);
        };
    }

    /** Number {@code i} between two satellites, with real clocks or without. */
    static Pair link(SplittableRandom r, int i, AbsoluteDate start, Link kind, Way way, boolean real) {
        AbsoluteDate date = start.shiftedBy(1e7 * r.nextDouble());
        double apart = Math.pow(10, 3 * r.nextDouble());
        List<CartesianOrbit> two = List.of(orbit(r, i, i % 10 == 7 ? date : date.shiftedBy(apart * (r.nextDouble() - 0.5))), orbit(r, i / 2, i % 10 == 7 ? date : date.shiftedBy(apart * (r.nextDouble() - 0.5))));
        ObservableSatellite local = new ObservableSatellite(0), remote = new ObservableSatellite(1);
        var known = new ObserverSatellite("known", two.get(1));
        MeasurementParticipant other = way == Way.KNOWN ? known : remote;
        List<Integer> chosen = new ArrayList<>();
        List<Clock> clocks = null;
        if (real) clocks = List.of(clock(r, local, date, 0, chosen), clock(r, other, date, 3, chosen));
        else for (var s : List.of(local, other)) for (ParameterDriver d : s.getParametersDrivers()) d.setReferenceDate(start);
        double wavelength = 0.1 + 0.2 * r.nextDouble(), ambiguity = Math.rint(1e6 * (r.nextDouble() - 0.5));
        ObservedMeasurement<?> m = way == Way.KNOWN ? received(kind, known, local, date, 0, 1, 1, wavelength, new AmbiguityCache()) : switch (kind) {
            case RANGE -> new InterSatellitesRange(local, remote, way == Way.TWO, date, 0, 1, 1);
            case RANGE_RATE -> new InterSatellitesOneWayRangeRate(local, remote, date, 0, 1, 1);
            case PHASE -> new InterSatellitesPhase(local, remote, date, 0, wavelength, 1, 1, new AmbiguityCache());
        };
        setAmbiguity(m, ambiguity);
        if (real && r.nextBoolean() && choose(m)) chosen.add(6);
        var rust = new Between(kind, way, date, List.of(given(i, two.get(0)), given(i / 2, two.get(1))), wavelength, ambiguity, real ? details(clocks, null, List.of(), List.of(), chosen) : null);
        return new Pair(m, rust, both(way == Way.KNOWN ? two.subList(0, 1) : two), real ? Map.of(local, 0, other, 3) : Map.of());
    }

    static long compareLinks(PrintStream out, String name, RustContext ctx, OneAxisEllipsoid earth, List<Pair> all) { return compareLinks(out, name, ctx, earth, MU, all); }

    /** With the attraction {@code mu} of the central body, or 0 if there is none. */
    static long compareLinks(PrintStream out, String name, RustContext ctx, OneAxisEllipsoid earth, double mu, List<Pair> all) {
        List<Between> rust = all.stream().map(Pair::rust).toList();
        long failures = compare(out, name, 1, 1, RustMeasurements.links(ctx, earth, mu, rust, false), i -> all.get(i).java.estimateWithoutDerivatives(0, 0, all.get(i).states).getEstimatedValue());
        return failures + compare(out, name + ", with derivatives", 1, 20, RustMeasurements.links(ctx, earth, mu, rust, true), i -> {
            Pair m = all.get(i);
            EstimatedMeasurement<?> e = m.java.estimate(0, 0, m.states);
            double[] row = new double[20];
            row[0] = e.getEstimatedValue()[0];
            for (int k = 0; k < m.states.length; k++) System.arraycopy(e.getStateDerivatives(k)[0], 0, row, 1 + 6 * k, 6);
            parameters(e, 0, m.numbers, 6, row, 13);
            return row;
        });
    }

    static String name(Link kind, Way way) { return "BETWEEN SATELLITES " + kind + (way == Way.TWO ? ", two-way" : way == Way.KNOWN ? " on a known orbit" : ""); }

    /** The same for a measurement from the ground, with what moves the stations. */
    record Case(ObservedMeasurement<?> java, Measurement rust, SpacecraftState state, Map<MeasurementParticipant, Integer> numbers, List<List<Moving>> moves) { }

    /** What is measured with one or two stations; {@code signal} is the frequency (Hz) for {@link Kind#ARRIVAL_FREQUENCY}. */
    static ObservedMeasurement<?> measured(Kind kind, boolean twoWay, GroundStation station, GroundStation second, ObservableSatellite satellite, AbsoluteDate date, double[] value, double[] sigma, double[] weight,
        Frame reference, double signal, double wavelength, AmbiguityCache ambiguities) {
        double v = value[0], s = sigma[0], w = weight[0];
        return switch (kind) {
            case RANGE -> new Range(station, twoWay, date, v, s, w, satellite);
            case RANGE_RATE -> new RangeRate(station, date, v, s, w, twoWay, satellite);
            case AZIMUTH_ELEVATION -> new AngularAzEl(station, date, value, sigma, weight, satellite);
            case RA_DEC -> new AngularRaDec(station, reference, date, value, sigma, weight, satellite);
            case TURN_AROUND_RANGE -> new TurnAroundRange(station, second, date, v, s, w, satellite);
            case BISTATIC_RANGE -> new BistaticRange(second, station, date, v, s, w, satellite);
            case BISTATIC_RANGE_RATE -> new BistaticRangeRate(second, station, date, v, s, w, satellite);
            case ARRIVAL_TIME -> new TDOA(station, second, date, v, s, w, satellite);
            case ARRIVAL_FREQUENCY -> new FDOA(station, second, signal, date, v, s, w, satellite);
            case PHASE -> new Phase(station, date, v, wavelength, s, w, satellite, ambiguities);
            default -> received(Link.values()[kind.ordinal() - Kind.ONE_WAY_RANGE.ordinal()], station, satellite, date, v, s, w, wavelength, ambiguities);
        };
    }

    /** The same on an Earth whose orientation is known. */
    static Case ground(SplittableRandom r, int i, AbsoluteDate start, OneAxisEllipsoid earth, Kind kind, boolean twoWay, boolean real, boolean above) { return ground(r, i, start, earth, kind, twoWay, real, above, false, false); }

    /**
     * Number {@code i} from the ground, with real clocks and stations away from their places or without. The satellite is mostly {@code above} the station, or anywhere.
     * @param turned with the Earth turned besides its known orientation, for each station in its own way
     * @param edges now and then at the ends of what is known of it
     */
    static Case ground(SplittableRandom r, int i, AbsoluteDate start, OneAxisEllipsoid earth, Kind kind, boolean twoWay, boolean real, boolean above, boolean turned, boolean edges) {
        boolean edge = edges && i % 8 == 1;
        if (edge) start = Moving.edge(r).shiftedBy(-1e7 * r.split().nextDouble());
        CartesianOrbit orbit = orbit(r, i, start.shiftedBy(1e7 * r.nextDouble()));
        PVCoordinates state = given(i, orbit);
        AbsoluteDate date = i % 10 == 7 ? orbit.getDate() : orbit.getDate().shiftedBy((r.nextDouble() - 0.5) * Math.pow(10, 1 + 4 * r.nextDouble()));
        var point = new GeodeticPoint(i % 50 == 0 ? Math.PI / 2 : Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble());
        if (above && i % 5 != 0) {
            var below = earth.transform(orbit.shiftedBy(date.durationFrom(orbit.getDate())).getPosition(), GCRF, date);
            point = new GeodeticPoint(Math.clamp(below.getLatitude() + 0.6 * (r.nextDouble() - 0.5), -1.5, 1.5), below.getLongitude() + 0.6 * (r.nextDouble() - 0.5), point.getAltitude());
        }
        boolean pair = kind.ordinal() > 3 && kind.ordinal() < 9;
        var moved = Moving.some(r, point, date);
        if (turned && moved == null && (!pair || i % 4 != 0)) moved = List.of();
        if (edge) moved = Moving.withoutTides(moved);
        var station = Moving.station(earth, point, "station", moved);
        var satellite = new ObservableSatellite(0);
        // the second station is up to some 100 km away or anywhere
        double far = i % 3 == 0 ? 3 : 0.05;
        var other = pair ? new GeodeticPoint(Math.clamp(point.getLatitude() + far * (r.nextDouble() - 0.5), -1.5, 1.5), point.getLongitude() + far * (r.nextDouble() - 0.5), 4000 * r.nextDouble()) : null;
        List<List<Moving>> moves = pair ? Arrays.asList(moved, edge ? Moving.withoutTides(Moving.some(r, other, date)) : Moving.some(r, other, date)) : Collections.singletonList(moved);
        var second = pair ? Moving.station(earth, other, "second", moves.getLast()) : null;
        Map<MeasurementParticipant, Integer> parts = new LinkedHashMap<>(Map.of(satellite, 0, station, 3));
        if (pair) parts.put(second, 9);
        List<Integer> chosen = new ArrayList<>();
        List<Clock> clocks = new ArrayList<>();
        List<Vector3D> offsets = new ArrayList<>();
        List<EarthShift> shifts = new ArrayList<>();
        Set<String> taken = new HashSet<>();
        for (var x : pair ? List.of(satellite, station, second) : List.of(satellite, station)) {
            if (real) clocks.add(clock(r, x, date, parts.get(x), chosen)); else for (ParameterDriver d : x.getParametersDrivers()) d.setReferenceDate(orbit.getDate());
            if (x instanceof GroundStation s) {
                offsets.add(offset(s));
                // Orekit fails if both stations look for the same one, except for this kind (F278 in docs/UPSTREAM-FINDINGS.md)
                if (kind == Kind.TURN_AROUND_RANGE) taken.clear();
                if (turned) shifts.add(Moving.shift(r, s, date, s == station ? 16 : 22, chosen, taken));
            }
        }
        double near = 20 * r.nextDouble() - 10, frequency = pair ? 1e9 * r.nextDouble() : 0, wavelength = 0.1 + 0.2 * r.nextDouble(), ambiguity = Math.rint(1e6 * (r.nextDouble() - 0.5));
        double[] observed = {near, 0}, one = {1, 1};
        Frame reference = r.nextBoolean() ? GCRF : FramesFactory.getEME2000();
        ObservedMeasurement<?> m = measured(kind, twoWay, station, second, satellite, date, observed, one, one, reference, frequency, wavelength, new AmbiguityCache());
        setAmbiguity(m, ambiguity);
        if (real && r.nextBoolean() && choose(m)) chosen.add(15);
        var rust = new Measurement(kind, twoWay, date, orbit.getDate(), state, point, near, GCRF.getStaticTransformTo(reference, date).getRotation(), other,
            pair ? new double[] {frequency} : new double[] {wavelength, ambiguity}, real || moves.stream().anyMatch(Objects::nonNull) ? details(clocks, real ? offsets : List.of(), moves, shifts, chosen) : null);
        return new Case(m, rust, new SpacecraftState(orbit), real ? parts : Map.of(), moves);
    }

    static AbsoluteDate at(long seconds, long attoseconds) { return new AbsoluteDate(new TimeOffset(seconds, attoseconds)); }

    /** Sets the drivers of a clock and those of an offset. */
    static Clock set(MeasurementParticipant x, AbsoluteDate reference, double... values) {
        for (int k = 0; k < values.length; k++) {
            x.getParametersDrivers().get(k).setReferenceDate(reference);
            x.getParametersDrivers().get(k).setValue(values[k]);
        }
        return new Clock(reference, values[0], values[1], values[2]);
    }

    /**
     * Orekit forms the date of a bistatic measurement again from its seconds, which only 1 of 100,000 random cases shows. This is one of them in exact numbers, as
     * {@code Math.pow}, from which {@link #ground} draws, does not give the same bits on all processors.
     */
    static Case rounded(OneAxisEllipsoid earth) {
        var orbit = new CartesianOrbit(new TimeStampedPVCoordinates(at(766387600, 971093980129808188L), new Vector3D(0x1.3f69cf4f96b85p22, 0x1.04c7c72f2b2fp23, 0x1.389ff8a86cfccp20),
            new Vector3D(0x1.233b8c0e0328cp10, -0x1.36b7adc5aa035p8, 0x1.73326aa26b86ap12), new Vector3D(-0x1.0301e6d8d082bp1, -0x1.a6ed41b71bc46p1, -0x1.fb01b63fe7d2fp-2)), GCRF, MU);
        AbsoluteDate date = at(766387848, 213110492335175644L);
        GeodeticPoint point = new GeodeticPoint(-0x1.b00b6476928ffp-2, -0x1.11e0e79d9d3cap0, 0x1.8e00293722578p11), other = new GeodeticPoint(0x1.0d376b2cd64d2p-1, 0x1.645f4c6ebfp-11, 0x1.8a4314c7c072bp11);
        var satellite = new ObservableSatellite(0);
        List<List<Moving>> moves = Arrays.asList(List.of(Moving.tides(false), Moving.tides(true), Moving.tides(true)), null);
        GroundStation station = Moving.station(earth, point, "station", moves.getFirst()), second = Moving.station(earth, other, "second", null);
        List<Clock> clocks = List.of(set(satellite, at(766388317, 841060675837383068L), -0x1.1f2387ef0024ep-8, -0x1.627b3051f192p-22, -0x1.aee053164e7d9p-35),
            set(station, at(766387951, 162860447073228436L), -0x1.13b0c25bd58f8p-8, -0x1.231b2c6b91a19p-23, 0x1.22c769eab67d3p-35, 0x1.075222c3229dcp6, -0x1.61e9d800d534ap6, 0x1.a5b05d3d49c91p5),
            set(second, at(766388199, 104709739501487308L), 0x1.ba144d35e971p-9, 0x1.cd2de99b0945fp-25, -0x1.43583b0386cacp-38, -0x1.18a12c7e99645p6, -0x1.60362e64816bdp6, -0x1.7cce2834aa347p6));
        AbsoluteDate[] since = {at(766354834, 801921801433849180L), at(766389334, 304027795586165436L), at(766366329, 319354861927052972L)};
        double[] turned = {0x1.679a9bb3182c1p-10, 0, 0x1.875ff800c777ap-17, 0, 0, 0x1.1412eb051d896p-26};
        for (int k = 0; k < 6; k++) {
            ParameterDriver d = station.getParametersDrivers().get(6 + k);
            d.setReferenceDate(since[k / 2]);
            d.setValue(turned[k]);
        }
        List<Integer> chosen = List.of(3, 4, 6, 7, 8, 9, 13, 17, 19, 20, 21);
        Map<MeasurementParticipant, Integer> parts = Map.of(satellite, 0, station, 3, second, 9);
        parts.forEach((x, first) -> { for (int k = 0; k < x.getParametersDrivers().size(); k++) x.getParametersDrivers().get(k).setSelected(chosen.contains(number(first, k))); });
        double frequency = 6.181004693104973e8;
        double[] zero = {0, 0}, one = {1, 1};
        var m = measured(Kind.BISTATIC_RANGE_RATE, false, station, second, satellite, date, zero, one, one, GCRF, frequency, 1, new AmbiguityCache());
        var rust = new Measurement(Kind.BISTATIC_RANGE_RATE, false, date, orbit.getDate(), orbit.getPVCoordinates(), point, 0, Rotation.IDENTITY, other, new double[] {frequency},
            details(clocks, List.of(offset(station), offset(second)), moves, Arrays.asList(Moving.rust(station), null), chosen));
        return new Case(m, rust, new SpacecraftState(orbit), parts, moves);
    }


    static long compareGround(PrintStream out, String name, RustContext ctx, OneAxisEllipsoid earth, List<Case> all) { return compareGround(out, name, ctx, earth, MU, all); }

    /** With the attraction {@code mu} of the central body, or 0 if there is none. */
    static long compareGround(PrintStream out, String name, RustContext ctx, OneAxisEllipsoid earth, double mu, List<Case> all) {
        List<Measurement> rust = all.stream().map(Case::rust).toList();
        Kind kind = rust.get(0).kind();
        int width = kind == Kind.AZIMUTH_ELEVATION || kind == Kind.RA_DEC ? 2 : 1;
        long failures = compare(out, name, width, 1, RustMeasurements.values(ctx, earth, mu, rust), i -> all.get(i).java.estimateWithoutDerivatives(0, 0, new SpacecraftState[] {all.get(i).state}).getEstimatedValue());
        return failures + compare(out, name + ", with derivatives", width, EACH, RustMeasurements.valuesWithDerivatives(ctx, earth, mu, rust), i -> {
            Case m = all.get(i);
            EstimatedMeasurement<?> e = m.java.estimate(0, 0, new SpacecraftState[] {m.state});
            double[] row = new double[EACH * width];
            for (int j = 0; j < width; j++) {
                row[EACH * j] = e.getEstimatedValue()[j];
                System.arraycopy(e.getStateDerivatives(0)[j], 0, row, EACH * j + 1, 6);
                parameters(e, j, m.numbers, 15, row, EACH * j + 7);
            }
            return row;
        });
    }

    /** A satellite without a central body, which keeps its acceleration, with the attitude of {@code s}. */
    static SpacecraftState free(AbsoluteDate date, PVCoordinates state, SpacecraftState s) { return new SpacecraftState(new AbsolutePVCoordinates(GCRF, new TimeStampedPVCoordinates(date, state)), s.getAttitude()); }

    static Case free(Case c) { return c == null ? null : new Case(c.java, c.rust, free(c.rust.stateDate(), c.rust.state(), c.state), c.numbers, c.moves); }

    /** The same, but the satellite passes the very origin of the frame without an acceleration. */
    static Case atOrigin(Case c) {
        Measurement m = c.rust;
        PVCoordinates state = new PVCoordinates(Vector3D.ZERO, m.state().getVelocity());
        return new Case(c.java, new Measurement(m.kind(), m.twoWay(), m.date(), m.stateDate(), state, m.station(), m.near(), m.axes(), m.second(), m.signal(), m.details()), free(m.stateDate(), state, c.state), c.numbers, c.moves);
    }

    static Pair free(Pair p) { return p == null ? null : new Pair(p.java, p.rust, IntStream.range(0, p.states.length).mapToObj(k -> free(p.rust.states().get(k).getDate(), p.rust.states().get(k), p.states[k])).toArray(SpacecraftState[]::new), p.numbers); }

    /** The value and its derivatives with respect to the state and the parameters. */
    private static final int EACH = 7 + RustMeasurements.PARAMETERS;

    /** The turned Earth itself, with rates and without them, UT1 there, and what is thrown without a date. */
    static long shiftedEarth(PrintStream out, RustContext ctx, OneAxisEllipsoid earth, int n, AbsoluteDate start) {
        SplittableRandom r = Seeds.random(3000);
        List<AbsoluteDate> dates = new ArrayList<>();
        List<EarthBasedStation> stations = new ArrayList<>();
        List<EarthShift> shifts = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            AbsoluteDate date = i % 4 == 0 ? Moving.edge(r) : start.shiftedBy(1e9 * (r.nextDouble() - 0.8));
            var station = (EarthBasedStation) Moving.station(earth, new GeodeticPoint(0, 0, 0), "station", List.of());
            shifts.add(Moving.shift(r, station, i % 5 == 0 ? date : date.shiftedBy(1e5 * (r.nextDouble() - 0.5)), 16, new ArrayList<>(), new HashSet<>()));
            dates.add(date);
            stations.add(station);
        }
        var got = RustMeasurements.shifted(ctx, dates, shifts);
        long bad = compare(out, "TURNED EARTH", 17, 1, got.stream().map(s -> {
            Rotation q = s.turn().getRotation();
            return numbers(q, s.turn().getRotationRate(), q, s.fromGcrf(), s.ut1());
        }).toArray(double[][]::new), i -> {
            EarthBasedStation s = stations.get(i);
            // a new frame for each case, so nothing is kept from others
            var t = earth.getBodyFrame().getTransformTo(s.getEstimatedEarthFrame(), dates.get(i));
            return numbers(t.getRotation(), t.getRotationRate(), earth.getBodyFrame().getStaticTransformTo(s.getEstimatedEarthFrame(), dates.get(i)).getRotation(), GCRF.getStaticTransformTo(s.getEstimatedEarthFrame(), dates.get(i)).getRotation(), s.getEstimatedUT1().offsetFromTAI(dates.get(i)));
        });
        int same = 0;
        for (int k = 0; k < 3; k++) {
            var station = (EarthBasedStation) Moving.station(earth, new GeodeticPoint(0, 0, 0), "station", List.of());
            for (int j = 0; j < 12; j++) if (j != 6 + 2 * k) station.getParametersDrivers().get(j).setReferenceDate(start);
            String java = null, rust = null;
            try { station.getPVCoordinatesProvider().getPosition(start, GCRF); } catch (OrekitException e) { java = e.getMessage(); }
            try { Moving.rust(station); } catch (OrekitException e) { rust = e.getMessage(); }
            if (java != null && java.equals(rust)) same++; else out.printf("  without date %d: Orekit %s, Rust %s%n", k, java, rust);
        }
        out.printf("%-4s TURNED EARTH without a date: %d of 3 messages are the same%n", same == 3 ? "PASS" : "FAIL", same);
        return bad + 3 - same;
    }

    private static double[] numbers(Rotation q, Vector3D rate, Rotation still, Rotation fromGcrf, org.orekit.time.TimeOffset ut1) {
        return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), rate.getX(), rate.getY(), rate.getZ(), still.getQ0(), still.getQ1(), still.getQ2(), still.getQ3(), fromGcrf.getQ0(), fromGcrf.getQ1(), fromGcrf.getQ2(), fromGcrf.getQ3(), ut1.getSeconds(), ut1.toDouble()};
    }

    static String name(Kind kind, boolean twoWay) { return kind + (twoWay ? ", two-way" : ""); }

    static OneAxisEllipsoid earth() throws Exception { return new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF")); }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 3_000;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        OneAxisEllipsoid earth = earth();
        long failures;
        try (RustContext ctx = new RustContext(data)) {
            Moving.open(data, earth, start.shiftedBy(-86400), start.shiftedBy(120 * 86400));
            List<ToLongFunction<PrintStream>> jobs = new ArrayList<>();
            for (boolean real : new boolean[] {false, true}) for (Kind kind : Kind.values()) for (int way = 0; way < (kind.ordinal() < 2 ? 2 : 1); way++) {
                boolean twoWay = way == 1;
                SplittableRandom r = Seeds.random(10 * kind.ordinal() + way + (real ? 1000 : 0));
                jobs.add(out -> {
                    List<Case> all = new ArrayList<>();
                    for (int i = 0; i < n; i++) all.add(ground(r, i, start, earth, kind, twoWay, real, false));
                    return compareGround(out, name(kind, twoWay) + (real ? ", real clocks and offsets" : ""), ctx, earth, MU, all);
                });
                if (!real) jobs.add(out -> {
                    SplittableRandom q = Seeds.random(2000 + 10 * kind.ordinal() + (twoWay ? 1 : 0));
                    List<Case> all = new ArrayList<>();
                    for (int i = 0; i < n / 2; i++) all.add(ground(q, i, start, earth, kind, twoWay, false, true));
                    return filters(out, name(kind, twoWay), ctx, earth, all, q);
                });
            }
            for (int k = 0; k < 6; k++) {
                int type = k;
                jobs.add(out -> windUp(out, ctx, earth, n / 4, start, type, false));
            }
            jobs.add(out -> windUp(out, ctx, earth, n / 4, start, 0, true));
            jobs.add(out -> shiftedEarth(out, ctx, earth, n, start));
            for (Kind kind : Kind.values()) for (int way = 0; way < (kind.ordinal() < 2 ? 2 : 1); way++) {
                boolean twoWay = way == 1;
                SplittableRandom r = Seeds.random(4000 + 10 * kind.ordinal() + way);
                jobs.add(out -> {
                    List<Case> all = new ArrayList<>();
                    for (int i = 0; i < n; i++) all.add(ground(r, i, start, earth, kind, twoWay, true, false, true, true));
                    return compareGround(out, name(kind, twoWay) + ", turned Earth", ctx, earth, MU, all);
                });
            }
            for (boolean real : new boolean[] {false, true}) for (Kind kind : Kind.values()) for (int way = 0; way < (kind.ordinal() < 2 ? 2 : 1); way++) {
                boolean twoWay = way == 1;
                SplittableRandom r = Seeds.random(5000 + 10 * kind.ordinal() + way + (real ? 100 : 0));
                jobs.add(out -> {
                    List<Case> all = new ArrayList<>();
                    for (int i = 0; i < n / 3; i++) {
                        Case c = ground(r, i, start, earth, kind, twoWay, real, false);
                        all.add(i % 50 == 20 ? atOrigin(c) : free(c));
                    }
                    return compareGround(out, name(kind, twoWay) + ", no central body" + (real ? ", real clocks and offsets" : ""), ctx, earth, 0, all);
                });
            }
            for (Link kind : Link.values()) for (Way way : Way.values()) if (way != Way.KNOWN && (kind == Link.RANGE || way != Way.TWO)) {
                SplittableRandom r = Seeds.random(6000 + 10 * kind.ordinal() + way.ordinal());
                jobs.add(out -> {
                    List<Pair> all = new ArrayList<>();
                    for (int i = 0; i < n / 3; i++) all.add(free(link(r, i, start, kind, way, i % 4 > 1)));
                    return compareLinks(out, name(kind, way) + ", no central body", ctx, earth, 0, all);
                });
            }
            // the three of 42,000 measurements whose derivatives show how Orekit turns a velocity of zero, in every series of random numbers
            for (Kind kind : List.of(Kind.RANGE_RATE, Kind.BISTATIC_RANGE_RATE, Kind.ARRIVAL_FREQUENCY)) jobs.add(out -> {
                boolean twoWay = kind == Kind.RANGE_RATE;
                SplittableRandom r = new SplittableRandom(0xBA5DC6D68D205191L + 4000 + 10 * kind.ordinal() + (twoWay ? 1 : 0));
                Case last = null;
                for (int i = 0; i <= (twoWay ? 2841 : kind == Kind.BISTATIC_RANGE_RATE ? 2670 : 2321); i++) last = ground(r, i, start, earth, kind, twoWay, true, false, true, true);
                return compareGround(out, name(kind, twoWay) + ", turned Earth, zeros", ctx, earth, MU, List.of(last));
            });
            // and the one of 112,000 that shows that a frame has no derivatives at a date that has none
            jobs.add(out -> {
                SplittableRandom r = new SplittableRandom(1_004_003 + 10 * Kind.AZIMUTH_ELEVATION.ordinal());
                Case last = null;
                for (int i = 0; i <= 153; i++) last = ground(r, i, start, earth, Kind.AZIMUTH_ELEVATION, false, true, false, true, true);
                return compareGround(out, name(Kind.AZIMUTH_ELEVATION, false) + ", turned Earth, zeros", ctx, earth, MU, List.of(last));
            });
            jobs.add(out -> compareGround(out, name(Kind.BISTATIC_RANGE_RATE, false) + ", a rounded date", ctx, earth, MU, List.of(rounded(earth))));
            for (boolean real : new boolean[] {false, true}) for (Link kind : Link.values()) for (Way way : Way.values()) if (kind == Link.RANGE || way != Way.TWO) {
                SplittableRandom r = Seeds.random(1000 + 10 * kind.ordinal() + way.ordinal() + (real ? 100 : 0));
                jobs.add(out -> {
                    List<Pair> all = new ArrayList<>();
                    for (int i = 0; i < n; i++) all.add(link(r, i, start, kind, way, real));
                    return compareLinks(out, name(kind, way) + (real ? ", real clocks" : ""), ctx, earth, MU, all);
                });
            }
            failures = inOrder(jobs);
            Moving.close();
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
