package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.IntFunction;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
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

    static long compare(String name, int width, int each, double[][] got, IntFunction<double[]> orekit) {
        long bad = 0, none = 0;
        for (int i = 0; i < got.length; i++) {
            double[] expected;
            try { expected = orekit.apply(i); } catch (RuntimeException e) { expected = null; none++; }
            for (int j = 0; j < width * each; j++) {
                double x = expected == null ? Double.NaN : expected[j], y = got[i][j];
                if (x != y && !(Double.isNaN(x) && Double.isNaN(y)) && bad++ < 3) System.out.printf("  %s %d, value %d: Orekit %s, Rust %s%n", name, i, j, x, y);
            }
        }
        System.out.printf("%-4s %s: %,d values, %,d differ (Orekit throws for %d of %,d)%n", bad == 0 ? "PASS" : "FAIL", name, (long) width * each * got.length, bad, none, got.length);
        return bad;
    }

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
        for (int k = 0; k < all.size(); k++) {
            all.get(k).setReferenceDate(reference);
            all.get(k).setValue(k < 3 ? terms[k] : 200 * (r.nextDouble() - 0.5));
            all.get(k).setSelected(false);
            if (r.nextBoolean()) { all.get(k).setSelected(true); chosen.add(first + k); }
        }
        return new Clock(reference, all.get(0).getValue(), all.get(1).getValue(), all.get(2).getValue());
    }

    static Vector3D offset(GroundStation s) { return new Vector3D(s.getEastOffsetDriver().getValue(), s.getNorthOffsetDriver().getValue(), s.getZenithOffsetDriver().getValue()); }

    static Details details(List<Clock> clocks, List<Vector3D> offsets, List<Integer> chosen) { return new Details(clocks, offsets, chosen.stream().mapToInt(i -> i).toArray()); }

    /** Derivatives of value {@code j} with respect to parameters, of which some may be chosen; those of each participant have consecutive numbers from the given ones on. */
    static void parameters(EstimatedMeasurement<?> e, int j, Map<MeasurementParticipant, Integer> first, int ambiguity, double[] row, int at) {
        first.forEach((x, k) -> {
            for (ParameterDriver d : x.getParametersDrivers()) { if (d.isSelected()) row[at + k] = e.getParameterDerivatives(d)[j]; k++; }
        });
        for (ParameterDriver d : e.getObservedMeasurement().getParametersDrivers()) if (d instanceof AmbiguityDriver && d.isSelected()) row[at + ambiguity] = e.getParameterDerivatives(d)[j];
    }

    static boolean choose(ObservedMeasurement<?> m) {
        for (ParameterDriver d : m.getParametersDrivers()) if (d instanceof AmbiguityDriver) d.setSelected(true);
        return m.getParametersDrivers().stream().anyMatch(AmbiguityDriver.class::isInstance);
    }

    static Rotation rotation(SplittableRandom r) { return new Rotation(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, true); }

    static Vector3D[] turned(Dipole d, Rotation r) { return new Vector3D[] {r.applyInverseTo(d.getPrimary()), r.applyInverseTo(d.getSecondary())}; }

    static Dipole dipole(SplittableRandom r) { return new Dipole(rotation(r).applyTo(Vector3D.PLUS_I), rotation(r).applyTo(Vector3D.PLUS_J)); }

    /** The antennas of the receiver and the emitter turn at random, or a little each time and then many times around. */
    static long windUp(RustContext ctx, OneAxisEllipsoid earth, int n, AbsoluteDate start) {
        long failures = 0;
        for (int type = 0; type < 6; type++) {
            boolean steady = type > 2;
            SplittableRandom r = new SplittableRandom(type);
            ObservableSatellite local = new ObservableSatellite(0), remote = new ObservableSatellite(1);
            var known = new ObserverSatellite("known", orbit(r, 1, start));
            var point = new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble());
            var station = new GroundStation(new TopocentricFrame(earth, point, "station"));
            for (MeasurementParticipant x : List.of(local, remote, known, station)) for (ParameterDriver d : x.getParametersDrivers()) d.setReferenceDate(start);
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
                    type % 3 == 0 ? point : null, ends[1].getDate()));
            }
            double[] got = RustMeasurements.windUp(ctx, earth, turns);
            double most = Arrays.stream(got).map(Math::abs).max().orElse(0) / (2 * Math.PI);
            failures += compare("WIND-UP " + List.of("at a station", "from a satellite on a known orbit", "between satellites").get(type % 3) + ", up to %.1f turns".formatted(most), 1, 1,
                Arrays.stream(got).mapToObj(x -> new double[] {x}).toArray(double[][]::new), i -> expected[i]);
        }
        return failures;
    }

    /** Measurements between two satellites. */
    static long links(int n, AbsoluteDate start) {
        long failures = 0;
        for (boolean real : new boolean[] {false, true}) for (Link kind : Link.values()) for (Way way : Way.values()) if (kind == Link.RANGE || way != Way.TWO) {
            SplittableRandom r = new SplittableRandom(1000 + 10 * kind.ordinal() + way.ordinal() + (real ? 100 : 0));
            List<Map<MeasurementParticipant, Integer>> numbers = new ArrayList<>();
            List<Between> all = new ArrayList<>();
            List<ObservedMeasurement<?>> same = new ArrayList<>();
            SpacecraftState[][] states = new SpacecraftState[n][];
            for (int i = 0; i < n; i++) {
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
                numbers.add(real ? Map.of(local, 0, other, 3) : Map.of());
                double wavelength = 0.1 + 0.2 * r.nextDouble(), ambiguity = Math.rint(1e6 * (r.nextDouble() - 0.5));
                states[i] = both(way == Way.KNOWN ? two.subList(0, 1) : two);
                ObservedMeasurement<?> m = switch (kind) {
                    case RANGE -> way == Way.KNOWN ? new OneWayGNSSRange(known, date, 0, 1, 1, local) : new InterSatellitesRange(local, remote, way == Way.TWO, date, 0, 1, 1);
                    case RANGE_RATE -> way == Way.KNOWN ? new OneWayGNSSRangeRate(known, date, 0, 1, 1, local) : new InterSatellitesOneWayRangeRate(local, remote, date, 0, 1, 1);
                    case PHASE -> way == Way.KNOWN ? new OneWayGNSSPhase(known, date, 0, wavelength, 1, 1, local, new AmbiguityCache())
                        : new InterSatellitesPhase(local, remote, date, 0, wavelength, 1, 1, new AmbiguityCache());
                };
                setAmbiguity(m, ambiguity);
                if (real && r.nextBoolean() && choose(m)) chosen.add(6);
                all.add(new Between(kind, way, date, List.of(given(i, two.get(0)), given(i / 2, two.get(1))), wavelength, ambiguity, real ? details(clocks, null, chosen) : null));
                same.add(m);
            }
            String name = "BETWEEN SATELLITES " + kind + (way == Way.TWO ? ", two-way" : way == Way.KNOWN ? " on a known orbit" : "") + (real ? ", real clocks" : "");
            failures += compare(name, 1, 1, RustMeasurements.links(MU, all, false), i -> same.get(i).estimateWithoutDerivatives(0, 0, states[i]).getEstimatedValue());
            failures += compare(name + ", with derivatives", 1, 20, RustMeasurements.links(MU, all, true), i -> {
                EstimatedMeasurement<?> e = same.get(i).estimate(0, 0, states[i]);
                double[] row = new double[20];
                row[0] = e.getEstimatedValue()[0];
                for (int k = 0; k < states[i].length; k++) System.arraycopy(e.getStateDerivatives(k)[0], 0, row, 1 + 6 * k, 6);
                parameters(e, 0, numbers.get(i), 6, row, 13);
                return row;
            });
        }
        return failures;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 3_000;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        long failures = 0;
        try (RustContext ctx = new RustContext(data)) {
            for (boolean real : new boolean[] {false, true}) for (Kind kind : Kind.values()) for (int way = 0; way < (kind.ordinal() < 2 ? 2 : 1); way++) {
                SplittableRandom r = new SplittableRandom(10 * kind.ordinal() + way + (real ? 1000 : 0));
                List<Map<MeasurementParticipant, Integer>> numbers = new ArrayList<>();
                List<Measurement> all = new ArrayList<>();
                List<ObservedMeasurement<?>> same = new ArrayList<>();
                List<SpacecraftState> states = new ArrayList<>();
                for (int i = 0; i < n; i++) {
                    CartesianOrbit orbit = orbit(r, i, start.shiftedBy(1e7 * r.nextDouble()));
                    PVCoordinates state = given(i, orbit);
                    AbsoluteDate date = i % 10 == 7 ? orbit.getDate() : orbit.getDate().shiftedBy((r.nextDouble() - 0.5) * Math.pow(10, 1 + 4 * r.nextDouble()));
                    var point = new GeodeticPoint(i % 50 == 0 ? Math.PI / 2 : Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble());
                    var station = new GroundStation(new TopocentricFrame(earth, point, "station"));
                    var satellite = new ObservableSatellite(0);
                    boolean pair = kind.ordinal() > 3 && kind.ordinal() < 9;
                    // the second station is up to some 100 km away or anywhere
                    double far = i % 3 == 0 ? 3 : 0.05;
                    var other = pair ? new GeodeticPoint(Math.clamp(point.getLatitude() + far * (r.nextDouble() - 0.5), -1.5, 1.5), point.getLongitude() + far * (r.nextDouble() - 0.5), 4000 * r.nextDouble()) : null;
                    var second = pair ? new GroundStation(new TopocentricFrame(earth, other, "second")) : null;
                    Map<MeasurementParticipant, Integer> parts = new LinkedHashMap<>(Map.of(satellite, 0, station, 3));
                    if (pair) parts.put(second, 9);
                    List<Integer> chosen = new ArrayList<>();
                    List<Clock> clocks = new ArrayList<>();
                    List<Vector3D> offsets = new ArrayList<>();
                    for (var x : pair ? List.of(satellite, station, second) : List.of(satellite, station)) {
                        if (real) clocks.add(clock(r, x, date, parts.get(x), chosen)); else for (ParameterDriver d : x.getParametersDrivers()) d.setReferenceDate(orbit.getDate());
                        if (x instanceof GroundStation s) offsets.add(offset(s));
                    }
                    numbers.add(real ? parts : Map.of());
                    double near = 20 * r.nextDouble() - 10, frequency = pair ? 1e9 * r.nextDouble() : 0, wavelength = 0.1 + 0.2 * r.nextDouble(), ambiguity = Math.rint(1e6 * (r.nextDouble() - 0.5));
                    double[] observed = {near, 0}, one = {1, 1};
                    Frame reference = r.nextBoolean() ? GCRF : FramesFactory.getEME2000();
                    boolean twoWay = way == 1;
                    same.add(switch (kind) {
                        case RANGE -> new Range(station, twoWay, date, 0, 1, 1, satellite);
                        case RANGE_RATE -> new RangeRate(station, date, 0, 1, 1, twoWay, satellite);
                        case AZIMUTH_ELEVATION -> new AngularAzEl(station, date, observed, one, one, satellite);
                        case RA_DEC -> new AngularRaDec(station, reference, date, observed, one, one, satellite);
                        case TURN_AROUND_RANGE -> new TurnAroundRange(station, second, date, 0, 1, 1, satellite);
                        case BISTATIC_RANGE -> new BistaticRange(second, station, date, 0, 1, 1, satellite);
                        case BISTATIC_RANGE_RATE -> new BistaticRangeRate(second, station, date, 0, 1, 1, satellite);
                        case ARRIVAL_TIME -> new TDOA(station, second, date, 0, 1, 1, satellite);
                        case ARRIVAL_FREQUENCY -> new FDOA(station, second, frequency, date, 0, 1, 1, satellite);
                        case PHASE -> new Phase(station, date, 0, wavelength, 1, 1, satellite, new AmbiguityCache());
                        case ONE_WAY_RANGE -> new OneWayGNSSRange(station, date, 0, 1, 1, satellite);
                        case ONE_WAY_RANGE_RATE -> new OneWayGNSSRangeRate(station, date, 0, 1, 1, satellite);
                        case ONE_WAY_PHASE -> new OneWayGNSSPhase(station, date, 0, wavelength, 1, 1, satellite, new AmbiguityCache());
                    });
                    setAmbiguity(same.get(i), ambiguity);
                    if (real && r.nextBoolean() && choose(same.get(i))) chosen.add(15);
                    all.add(new Measurement(kind, twoWay, date, orbit.getDate(), state, point, near, GCRF.getStaticTransformTo(reference, date).getRotation(), other, pair ? new double[] {frequency} : new double[] {wavelength, ambiguity},
                        real ? details(clocks, offsets, chosen) : null));
                    states.add(new SpacecraftState(orbit));
                }
                String name = kind + (way == 1 ? ", two-way" : "") + (real ? ", real clocks and offsets" : "");
                int width = kind == Kind.AZIMUTH_ELEVATION || kind == Kind.RA_DEC ? 2 : 1;
                failures += compare(name, width, 1, RustMeasurements.values(ctx, earth, MU, all),
                    i -> same.get(i).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {states.get(i)}).getEstimatedValue());
                failures += compare(name + ", with derivatives", width, 23, RustMeasurements.valuesWithDerivatives(ctx, earth, MU, all), i -> {
                    EstimatedMeasurement<?> e = same.get(i).estimate(0, 0, new SpacecraftState[] {states.get(i)});
                    double[] row = new double[23 * width];
                    for (int j = 0; j < width; j++) {
                        row[23 * j] = e.getEstimatedValue()[j];
                        System.arraycopy(e.getStateDerivatives(0)[j], 0, row, 23 * j + 1, 6);
                        parameters(e, j, numbers.get(i), 15, row, 23 * j + 7);
                    }
                    return row;
                });
            }
            failures += windUp(ctx, earth, n / 4, start);
        }
        failures += links(n, start);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
