package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.UnivariateFunction;
import org.hipparchus.analysis.polynomials.PolynomialFunction;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.*;
import org.hipparchus.optim.nonlinear.vector.leastsquares.*;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.errors.OrekitIllegalArgumentException;
import org.orekit.estimation.leastsquares.*;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.estimation.measurements.modifiers.*;
import org.orekit.estimation.sequential.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.HolmesFeatherstoneAttractionModel;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.EarthStandardAtmosphereRefraction;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.models.earth.troposphere.*;
import org.orekit.models.earth.weather.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustManeuvers.*;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

/** Compares orbits found from simulated measurements with those that Orekit's BatchLSEstimator, KalmanEstimator, UnscentedKalmanEstimator and RtsSmoother find, bit for bit. */
public final class EstimationParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final String[] FILTERS = {"extended filter", "unscented filter", "both smoothed"};

    record Case(CartesianOrbit guess, double mass, double scale, double tolerance, double threshold, Supplier<List<ObservedMeasurement<?>>> java, List<Observation> rust,
        double[][] others, boolean coefficient, double first, double[][] covariance, double[][] noise, Growing growing, Method method, Spread spread, List<Maneuver> maneuvers, int[] thrusts) {
        /** A filter takes much longer than the fit, above all the unscented one with its many orbits, so it sees fewer measurements. */
        int filtered(boolean unscented) { return Math.min(unscented ? 10 : 30, rust.size()); }
        /** With drivers that no estimator has touched. */
        List<ObservedMeasurement<?>> measurements() { return java.get(); }
        /** What Orekit has as propagator. */
        NumericalPropagatorBuilder builder(List<ForceModel> forces) {
            var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory(guess, scale), new DormandPrince853IntegratorBuilder(0.001, 300, tolerance));
            builder.setMass(mass);
            for (ForceModel f : forces) builder.addForceModel(f);
            for (int k = 0; k < maneuvers.size(); k++) builder.addForceModel(burn(maneuvers.get(k), k));
            for (var d : builder.getPropagationParametersDrivers().getDrivers()) if (coefficient && d.getName().matches("(drag|reflection) coefficient")) d.setSelected(true);
                else if (d.getName().matches("thruster \\d thrust") && Arrays.stream(thrusts).anyMatch(k -> d.getName().equals("thruster " + k + " thrust"))) d.setSelected(true);
            return builder;
        }
    }

    /** Something that measurements depend on: the true value, the first guess, and the size of a small change if it is to be found, or else 0. */
    record Given(double truth, double guess, double scale) { }

    /** Random numbers for the driver of this name: terms of clocks, offsets of stations (m), ambiguities or biases. Half of the cases and those with the most measurements know them, and all biases except in every other case. */
    static Given given(SplittableRandom r, int i, String name) {
        if (name.equals("none")) return new Given(0, 0, 0);
        if (ofEarth(name)) return shifted(Seeds.random(100L * i + name.hashCode()), i, name);
        double x = r.nextDouble() - 0.5, scale, truth, often = i % 4 < 2 || i % 8 == 6 ? 0 : 0.3;
        if (name.startsWith("bias")) {
            int k = Integer.parseInt(name.substring(5));
            scale = k < 4 ? 4 : k < 8 ? 0.01 : 1e-5;
            truth = (k < 4 ? 10 : k < 8 ? 0.01 : 1e-4) * x;
            often = 1;
        } else if (name.startsWith("zenith") || name.startsWith("content")) {
            // the last ones are close to what Orekit allows at least or at most
            boolean delay = name.startsWith("zenith");
            int k = name.charAt(name.length() - 1) - '0';
            scale = delay ? 0.1 : 8;
            truth = delay ? k == 3 ? 0.01 : 2.4 + 0.4 * x : k == 3 ? 999 : k == 2 ? 1 : 50 + 90 * x;
            // fewer measurements show these
            often *= 2.5;
        } else if (name.startsWith("ambiguity")) { scale = 10; truth = Math.rint(1e6 * x); often *= 2; }
        else if (name.contains("offset")) { scale = 1; truth = 50 * x; }
        else if (name.endsWith("bias")) { scale = 1e-7; truth = 1e-3 * x; }
        else if (name.endsWith("drift")) { scale = 1e-11; truth = 1e-8 * x; often /= 2; }
        else { scale = 1e-15; truth = 1e-13 * x; often /= 8; }
        boolean wanted = r.nextDouble() < often;
        double guess = wanted ? truth + 3 * scale * (r.nextDouble() - 0.5) : truth;
        if (name.startsWith("zenith") || name.startsWith("content")) guess = Math.clamp(guess, 0, 1000);
        return new Given(truth, guess, wanted ? scale : 0);
    }

    /** Whether this is one of the six drivers for the frame of the Earth, which are the same ones for all stations. */
    static boolean ofEarth(String name) { return name.startsWith("prime") || name.startsWith("polar"); }

    static boolean seeksEarth(Function<String, Given> number) {
        return Stream.of("prime-meridian-offset", "prime-meridian-drift", "polar-offset-X", "polar-drift-X", "polar-offset-Y", "polar-drift-Y").anyMatch(name -> number.apply(name).scale > 0);
    }

    /** A number to be found, as in {@link Model#others}: first guess, scale, and the limits of Orekit's driver. */
    static double[] shown(String name, Given x) {
        boolean angle = ofEarth(name) && name.contains("offset"), delay = name.startsWith("zenith") || name.startsWith("content");
        return new double[] {x.guess, x.scale, angle ? -Math.PI : delay ? 0 : Double.NEGATIVE_INFINITY, angle ? Math.PI : name.startsWith("content") ? 1000 : Double.POSITIVE_INFINITY};
    }

    /** How the Earth is turned: in every third case, and half of these look for some of it. Now and then the meridian is at one of its limits. */
    static Given shifted(SplittableRandom r, int i, String name) {
        if (i % 3 != 1) return new Given(0, 0, 0);
        boolean offset = name.contains("offset"), wanted = i % 2 == 0 && r.nextInt(offset ? 2 : 4) == 0;
        double scale = 1.0 / (1 << 22), x = 2 * r.nextDouble() - 1, size = offset ? 1e-5 : 1e-10;
        double truth = i % 11 == 0 && name.startsWith("prime") && offset ? Math.copySign(Math.PI - 1e-8 * r.nextDouble(), x) : r.nextInt(4) == 0 ? 0 : size * x;
        double guess = wanted ? truth + (offset ? 3 * scale : 1e-10) * (r.nextDouble() - 0.5) : truth;
        return new Given(truth, offset ? Math.clamp(guess, -Math.PI, Math.PI) : guess, wanted ? scale : 0);
    }

    /** Each of them with a date of its own. */
    static AbsoluteDate since(String name, AbsoluteDate reference) { return name.startsWith("polar") ? reference.shiftedBy(name.endsWith("X") ? -700 : 1300) : reference; }

    /** All that take part in measurements, with drivers of their own, and how the antennas turn the phase, or null. */
    record World(ObservableSatellite satellite, List<GroundStation> stations, List<List<Moving>> moves, List<ObserverSatellite> others, AmbiguityCache ambiguities, WindUpParity.Turning turning) {
        /** With stations that nothing moves. */
        World(OneAxisEllipsoid earth, List<GeodeticPoint> points, List<CartesianOrbit> orbits) { this(earth, points, Collections.nCopies(points.size(), null), orbits); }

        World(OneAxisEllipsoid earth, List<GeodeticPoint> points, List<List<Moving>> moves, List<CartesianOrbit> orbits) { this(earth, points, moves, orbits, null); }

        World(OneAxisEllipsoid earth, List<GeodeticPoint> points, List<List<Moving>> moves, List<CartesianOrbit> orbits, WindUpParity.Turning turning) {
            this(new ObservableSatellite(0), IntStream.range(0, points.size()).mapToObj(k -> Moving.station(earth, points.get(k), "station " + k, moves.get(k))).toList(), moves,
                IntStream.range(0, orbits.size()).mapToObj(k -> new ObserverSatellite("other " + k, orbits.get(k))).toList(), new AmbiguityCache(), turning);
        }
    }

    static final double WAVELENGTH = 0.19, FREQUENCY = 1e9;

    /**
     * How to make a measurement: with a station and maybe a {@code second} one if there is a {@code kind}, of a signal from another satellite if there is a {@code link}, otherwise a position with or without velocity.
     * @param seed for the corrections
     */
    record Plan(Kind kind, boolean twoWay, Link link, AbsoluteDate date, int from, int second, List<CorrectionParity.Sort> sorts, long seed, double[] value, double[] sigma, double[] weight, String[] biases, Outlier outlier) {
        Frame reference() { return twoWay ? GCRF : FramesFactory.getEME2000(); }

        /** Who takes part, with the number of the first parameter of each. */
        Map<MeasurementParticipant, Integer> parts(World w) {
            Map<MeasurementParticipant, Integer> all = new LinkedHashMap<>();
            if (kind == null && link == null) return all;
            all.put(w.satellite, 0);
            all.put(link != null ? w.others.get(from) : w.stations.get(from), 3);
            if (paired()) all.put(w.stations.get(second), 9);
            return all;
        }

        boolean paired() { return kind != null && kind.compareTo(Kind.TURN_AROUND_RANGE) >= 0 && kind.compareTo(Kind.PHASE) < 0; }

        /** Whether the shift of the Earth moves both of two stations. */
        boolean turned(List<List<Moving>> moves) { return paired() && moves.get(from) != null && moves.get(second) != null; }

        /** That of a third of all positions, with or without velocities, whose errors go together; otherwise null. */
        double[][] covariance() {
            if (kind != null || link != null || seed == 0 || seed % 3 != 0) return null;
            var r = Seeds.random(seed);
            double[][] c = new double[sigma.length][sigma.length];
            for (int i = 0; i < c.length; i++) for (int j = 0; j <= i; j++) c[i][j] = c[j][i] = sigma[i] * sigma[j] * (i == j ? 0.8 + 0.4 * r.nextDouble() : 0.28 * (r.nextDouble() - 0.5));
            return c;
        }

        ObservedMeasurement<?> made(World w) {
            if (link != null) return MeasurementParity.received(link, w.others.get(from), w.satellite, date, value[0], sigma[0], weight[0], WAVELENGTH, w.ambiguities);
            if (kind != null) return MeasurementParity.measured(kind, twoWay, w.stations.get(from), paired() ? w.stations.get(second) : null, w.satellite, date, value, sigma, weight, reference(), FREQUENCY, WAVELENGTH, w.ambiguities);
            double[][] covariance = covariance();
            if (covariance != null) return value.length == 3 ? new PositionMeasurement(date, new Vector3D(value), covariance, weight[0], w.satellite)
                : new PVMeasurement(date, new Vector3D(value[0], value[1], value[2]), new Vector3D(value[3], value[4], value[5]), covariance, weight[0], w.satellite);
            if (value.length == 3) return new PositionMeasurement(date, new Vector3D(value), sigma, weight[0], w.satellite);
            return new PVMeasurement(date, new Vector3D(value[0], value[1], value[2]), new Vector3D(value[3], value[4], value[5]), sigma, weight[0], w.satellite);
        }

        /** The corrections for Rust. */
        List<Effect> correct(ObservedMeasurement<?> m, OneAxisEllipsoid earth) {
            if (sorts.isEmpty()) return List.of();
            var r = Seeds.random(seed);
            // a propagator points the axes of the satellite along those of GCRF
            var own = new Antenna(new Vector3D(r.nextDouble(), r.nextDouble(), r.nextDouble()), null, Rotation.IDENTITY);
            // a delay at zenith or a content is known here only, or one of four that measurements share
            int first = r.nextInt(8);
            int[] next = {first};
            var known = CorrectionParity.known(r);
            CorrectionParity.Numbers numbers = (what, d) -> {
                if (first > 3) return known.number(what, d);
                int k = next[0]++ % 4;
                d.setName(what + " " + k);
                return k;
            };
            List<Effect> effects = CorrectionParity.correct(r, m, sorts, earth, own, CorrectionParity.antenna(r, (int) (seed & 3)), numbers);
            return effects == null ? List.of() : effects;
        }

        /** With all that Orekit adds, and drivers as given. */
        ObservedMeasurement<?> whole(World w, OneAxisEllipsoid earth, Function<String, Given> numbers, AbsoluteDate reference, boolean truth) {
            ObservedMeasurement<?> m = made(w);
            correct(m, earth);
            if (w.turning != null) w.turning.add(this, m);
            if (biases != null) addBias(m, biases);
            if (outlier != null) addFilter(m, outlier);
            for (ParameterDriver d : m.getParametersDrivers()) {
                if (d.getName().startsWith(CorrectionParity.KNOWN)) continue;
                Given x = numbers.apply(d.getName());
                d.setReferenceDate(since(d.getName(), reference));
                d.setReferenceValue(x.guess);
                d.setValue(truth ? x.truth : x.guess);
                if (x.scale > 0) d.setScale(x.scale);
                d.setSelected(x.scale > 0);
            }
            return m;
        }

        /** An effect with the values of the drivers of {@code m}, and their numbers in {@code names}. What Orekit has no modifier for has no drivers. */
        static Effect now(Effect e, ObservedMeasurement<?> m, List<String> names) {
            Function<String, ParameterDriver> driver = name -> m.getParametersDrivers().stream().filter(d -> d.getName().equals(name)).findFirst().orElse(null);
            if (e.ionosphere() instanceof RustDelayPartials.Layer l && e.model() >= 0) {
                String name = "content " + e.model();
                ParameterDriver d = driver.apply(name);
                return d == null ? Effect.ionosphere(l, e.given()[0]) : Effect.ionosphere(new RustDelayPartials.Layer(d.getValue(), l.height()), e.given()[0], names.indexOf(name));
            }
            if (e.zenith().isEmpty()) return e;
            return Effect.troposphere(e.zenith().stream().map(z -> {
                if (z.found() < 0) return z;
                String name = "zenith " + z.found();
                ParameterDriver d = driver.apply(name);
                return d == null ? new ZenithDelay(z.since(), z.delay(), z.model()) : new ZenithDelay(z.since(), d.getValue(), z.model(), names.indexOf(name));
            }).toList());
        }

        /** The same for Rust, given one that {@link #whole} made of the first guesses, and the names of all numbers to be found. */
        Observation rust(ObservedMeasurement<?> m, World w, OneAxisEllipsoid earth, AbsoluteDate reference, List<String> names) {
            int[] found = new int[RustMeasurements.PARAMETERS], bias = new int[value.length];
            Arrays.fill(found, -1);
            Arrays.fill(bias, -1);
            if (biases != null) for (int j = 0; j < bias.length; j++) bias[j] = names.indexOf(biases[j]);
            List<RustMeasurements.Clock> clocks = new ArrayList<>();
            List<Vector3D> offsets = new ArrayList<>();
            List<EarthShift> shifts = new ArrayList<>();
            parts(w).forEach((x, first) -> {
                List<ParameterDriver> d = x.getParametersDrivers();
                for (int k = 0; k < d.size(); k++) if (d.get(k).isSelected()) found[MeasurementParity.number(first, k)] = names.indexOf(d.get(k).getName());
                clocks.add(new RustMeasurements.Clock(reference, d.get(0).getValue(), d.get(1).getValue(), d.get(2).getValue()));
                if (x instanceof GroundStation s) {
                    offsets.add(MeasurementParity.offset(s));
                    shifts.add(Moving.rust(s));
                }
            });
            double ambiguity = 0;
            for (ParameterDriver d : m.getParametersDrivers()) if (d instanceof AmbiguityDriver) {
                ambiguity = d.getValue();
                if (d.isSelected()) found[15] = names.indexOf(d.getName());
            }
            var details = new Details(clocks, offsets, Stream.concat(correct(made(w), earth).stream().map(e -> now(e, m, names)), w.turning == null ? Stream.of() : w.turning.effects(this)).toList(),
                kind == null ? List.of() : paired() ? Arrays.asList(Moving.rust(w.moves.get(from)), Moving.rust(w.moves.get(second))) : Collections.singletonList(Moving.rust(w.moves.get(from))), shifts);
            Measurement station = null;
            Between other = null;
            if (kind != null) station = new Measurement(kind, twoWay, date, date, PVCoordinates.ZERO, w.stations.get(from).getBaseFrame().getPoint(), 0, GCRF.getStaticTransformTo(reference(), date).getRotation(),
                paired() ? w.stations.get(second).getBaseFrame().getPoint() : null, paired() ? new double[] {FREQUENCY} : new double[] {WAVELENGTH, ambiguity}, details);
            if (link != null) {
                var o = w.others.get(from).getPVCoordinatesProvider().getPVCoordinates(reference, GCRF);
                other = new Between(link, Way.KNOWN, date, List.of(o, o), WAVELENGTH, ambiguity, details);
            }
            double[][] c = covariance();
            return new Observation(date, station, other, value, c == null ? sigma : IntStream.range(0, c.length).mapToDouble(j -> Math.sqrt(c[j][j])).toArray(), weight, bias, found, outlier, c);
        }
    }

    /** Measurement {@code k} of case {@code i}, still without its values. */
    static Plan plan(SplittableRandom r, int i, int k, AbsoluteDate date, boolean positions) {
        // the first four kinds, position, position and velocity, the other kinds, signals from other satellites
        int type = r.nextBoolean() ? r.nextInt(6) : r.nextInt(6, 18), s = r.nextInt(4);
        if (!positions && (type == 4 || type == 5)) type -= 4;
        Kind kind = type < 4 ? Kind.values()[type] : type > 5 && type < 15 ? Kind.values()[type - 2] : null;
        Link link = type < 15 ? null : Link.values()[type - 15];
        if (link != null) s = r.nextInt(3);
        double noise = Math.pow(10, -2 * r.nextDouble()), x = 20 * noise, y = 0.02 * noise, c = Constants.SPEED_OF_LIGHT;
        double[] sigma = type == 4 ? new double[] {x, x, x} : type == 5 ? new double[] {x, x, x, y, y, y} : link != null ? new double[] {link == Link.RANGE ? x : link == Link.RANGE_RATE ? y : x / WAVELENGTH}
            : switch (kind) {
                case AZIMUTH_ELEVATION, RA_DEC -> new double[] {1e-4 * noise, 2e-4 * noise};
                case RANGE_RATE, BISTATIC_RANGE_RATE, ONE_WAY_RANGE_RATE -> new double[] {y};
                case ARRIVAL_TIME -> new double[] {x / c};
                case ARRIVAL_FREQUENCY -> new double[] {y / c * FREQUENCY};
                case PHASE, ONE_WAY_PHASE -> new double[] {x / WAVELENGTH};
                default -> new double[] {x};
            };
        double[] weight = r.doubles(sigma.length, 0.1, 3).toArray();
        if (type == 4 || type == 5) Arrays.fill(weight, r.nextDouble());
        // every other case looks for biases: of the ranges and range rates of each station, and of the angles, sometimes one of them only
        String[] bias = null;
        if (i % 2 == 1 && type < 2) bias = new String[] {"bias %02d".formatted(4 * type + s)};
        if (i % 2 == 1 && (type == 2 || type == 3)) {
            bias = new String[] {"bias %02d".formatted(4 + 2 * type), "bias %02d".formatted(5 + 2 * type)};
            if (s == 1) bias[1] = "none"; else if (s == 2 && i % 8 == 7) bias[0] = "none";
        }
        List<CorrectionParity.Sort> sorts = new ArrayList<>(List.of(CorrectionParity.Sort.values()));
        Collections.shuffle(sorts, new Random(r.nextLong()));
        return new Plan(kind, r.nextBoolean(), link, date, s, (s + 1 + r.nextInt(3)) % 4, sorts.subList(0, i % 4 == 3 || type == 4 || type == 5 ? 0 : r.nextInt(5)), r.nextLong(), new double[sigma.length], sigma, weight, bias,
            i % 4 == 2 ? new Outlier(0, 0.5 + 3 * r.nextDouble(), false) : i % 3 == 0 || k % 2 == 0 ? null : new Outlier(r.nextInt(6), 0.5 + 3 * r.nextDouble(), r.nextBoolean()));
    }

    static Case make(SplittableRandom r, int i, AbsoluteDate start, double mu, OneAxisEllipsoid earth, List<ForceModel> forces, double usual) { return make(r, i, start, mu, earth, forces, usual, () -> null); }

    /** @param turning makes what turns the phases, always the same but new; if it gives something, all measurements are phases */
    static Case make(SplittableRandom r, int i, AbsoluteDate start, double mu, OneAxisEllipsoid earth, List<ForceModel> forces, double usual, Supplier<WindUpParity.Turning> turning) {
        CartesianOrbit truth = PropagationParity.orbit(r, start.shiftedBy(1e6 * r.nextDouble()), mu);
        // measurements after the date of the orbit, before it, or on both sides, and sometimes too few of them
        double span = 3600 * (1 + 8 * r.nextDouble()), side = i % 3 == 0 ? 0 : i % 3 == 1 ? -1 : -r.nextDouble();
        int n = i % 8 == 5 ? 2 : i % 8 == 6 ? 800 : 6 + r.nextInt(60);
        // now and then one or two burns, about half of them with a thrust to be found
        List<Maneuver> burns = new ArrayList<>(), planned = new ArrayList<>();
        var turned = new org.orekit.attitudes.LofOffset(GCRF, LOFType.TNW);
        if (i % 5 > 2) for (int k = 0; k < i % 5 - 2; k++) {
            double thrust = 1 + 10 * r.nextDouble();
            var b = Maneuver.burn(truth.getDate().shiftedBy(span * (side + 0.2 + 0.6 * r.nextDouble())), 60 + 300 * r.nextDouble(), thrust, 300, ManeuverParity.vector(r), Law.of(turned), Control3DVectorCostType.TWO_NORM);
            burns.add(b);
            planned.add(Maneuver.burn(b.date(), b.duration(), thrust * (0.9 + 0.2 * r.nextDouble()), 300, b.vector(), b.law(), b.cost()));
        }
        int[] thrusts = IntStream.range(0, burns.size()).filter(k -> r.nextBoolean()).toArray();
        List<ForceModel> all = new ArrayList<>(forces);
        for (int k = 0; k < burns.size(); k++) all.add(burn(burns.get(k), k));
        var p = PropagationParity.java(truth, ToleranceProvider.getDefaultToleranceProvider(1e-3).getTolerances(truth, OrbitParamsType.CARTESIAN), null, null, all.toArray(ForceModel[]::new));
        double mass = 100 + 1000 * r.nextDouble();
        p.setInitialState(new SpacecraftState(truth).withMass(mass));
        var generator = p.getEphemerisGenerator();
        p.propagate(truth.getDate().shiftedBy(span * side - 10), truth.getDate().shiftedBy(span * (side + 1) + 10));
        var ephemeris = generator.getGeneratedEphemeris();
        List<GeodeticPoint> places = Stream.generate(() -> new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble())).limit(4).toList();
        // those that may look for the shift of the Earth are close together below the orbit, as only a delay that both of two have shows which of them counts
        if (i % 6 == 4) {
            AbsoluteDate middle = truth.getDate().shiftedBy(span * (side + 0.5));
            var below = earth.transform(ephemeris.propagate(middle).getPosition(), GCRF, middle);
            places = places.stream().map(x -> new GeodeticPoint(0.98 * below.getLatitude() + 0.02 * x.getLatitude(), below.getLongitude() + 0.02 * x.getLongitude(), x.getAltitude())).toList();
        }
        List<GeodeticPoint> points = places;
        List<List<Moving>> moves = new ArrayList<>();
        for (GeodeticPoint x : points) moves.add(Moving.some(r, x, truth.getDate()));
        AbsoluteDate reference = truth.getDate().shiftedBy(1000 * r.nextDouble());
        List<CartesianOrbit> others = Stream.generate(() -> new CartesianOrbit(PropagationParity.orbit(r, reference, mu))).limit(3).toList();
        List<Plan> plans = new ArrayList<>();
        // mostly in the order of time; otherwise the filters have to go back and forth
        double[] when = r.doubles(n).toArray();
        if (i % 4 != 1) Arrays.sort(when);
        Map<String, Given> numbers = new TreeMap<>();
        Function<String, Given> number = name -> numbers.computeIfAbsent(name, x -> given(r, i, x));
        World real = new World(earth, points, moves, others, turning.get()), guessed = new World(earth, points, moves, others, turning.get());
        // Orekit fails for positions if the clock of the satellite is to be found (F195 in docs/UPSTREAM-FINDINGS.md)
        boolean positions = real.satellite.getParametersDrivers().stream().noneMatch(d -> number.apply(d.getName()).scale > 0);
        boolean seeksEarth = seeksEarth(number);
        // two stations that share the Earth only show which of them counts if a delay changes what they say about it
        boolean both = seeksEarth && i % 4 != 3 && moves.stream().filter(Objects::nonNull).count() > 1;
        for (int k = 0; k < n; k++) {
            // some of the measurements are made at the same time
            AbsoluteDate date = k % 7 == 6 ? plans.get(k - 1).date : truth.getDate().shiftedBy(span * (side + when[k]));
            Plan plan;
            // Orekit fails if two stations of a measurement look for the same one, except for this kind (F278 in docs/UPSTREAM-FINDINGS.md)
            do plan = plan(r, i, k, date, positions);
            while (real.turning != null ? !WindUpParity.isPhase(plan) : both && k % 5 == 0 ? plan.kind != Kind.TURN_AROUND_RANGE || !plan.turned(moves)
                    || !(plan.sorts.contains(CorrectionParity.Sort.TROPOSPHERE) || plan.sorts.contains(CorrectionParity.Sort.IONOSPHERE))
                : seeksEarth && plan.kind != Kind.TURN_AROUND_RANGE && plan.turned(moves));
            double[] sigma = plan.sigma;
            double[] value = plan.whole(real, earth, number, reference, true).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {ephemeris.propagate(date)}).getEstimatedValue();
            for (int j = 0; j < value.length; j++) {
                plan.value[j] = value[j] + sigma[j] * (r.nextDouble() + r.nextDouble() - 1);
                if (j == 0 && (plan.kind == Kind.AZIMUTH_ELEVATION || plan.kind == Kind.RA_DEC)) plan.value[j] += 2 * Math.PI * (r.nextInt(3) - 1);
            }
            plans.add(plan);
        }
        // what no measurement shows does not exist for Orekit
        Supplier<List<ObservedMeasurement<?>>> java = () -> {
            var w = new World(earth, points, moves, others, turning.get());
            return plans.stream().<ObservedMeasurement<?>>map(x -> x.whole(w, earth, numbers::get, reference, false)).toList();
        };
        List<ObservedMeasurement<?>> first = plans.stream().<ObservedMeasurement<?>>map(x -> x.whole(guessed, earth, numbers::get, reference, false)).toList();
        List<String> names = first.stream().flatMap(m -> m.getParametersDrivers().stream()).filter(ParameterDriver::isSelected).map(ParameterDriver::getName).distinct().sorted().toList();
        double[][] shown = names.stream().map(name -> shown(name, numbers.get(name))).toArray(double[][]::new);
        List<Observation> seen = IntStream.range(0, n).mapToObj(k -> plans.get(k).rust(first.get(k), guessed, earth, reference, names)).toList();
        double error = Math.pow(10, 4 * r.nextDouble());
        Vector3D dp = new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5), dv = new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
        PVCoordinates pv = truth.getPVCoordinates();
        var guess = new CartesianOrbit(new PVCoordinates(new Vector3D(1, pv.getPosition(), error, dp), new Vector3D(1, pv.getVelocity(), error / 1000, dv)), GCRF, truth.getDate(), mu);
        boolean coefficient = usual > 0 && i % 4 < 2;
        // errors that fit the first guess, and some correlation
        double[] sigma = new double[6 + (coefficient ? 1 : 0) + thrusts.length + shown.length];
        for (int j = 0; j < sigma.length; j++) sigma[j] = j < 3 ? error + 1 : j < 6 ? (error + 1) / 1000 : j == 6 && coefficient ? 0.5 : j < sigma.length - shown.length ? 0.3 : 3 * shown[j - sigma.length + shown.length][1];
        // sometimes far too large, so that the orbits of the unscented filter are far apart
        if (i % 4 == 2) for (int j = 0; j < sigma.length; j++) sigma[j] *= 30;
        double[][] covariance = new double[sigma.length][sigma.length], noise = new double[sigma.length][sigma.length];
        for (int j = 0; j < sigma.length; j++) for (int k = 0; k <= j; k++) {
            covariance[j][k] = covariance[k][j] = sigma[j] * sigma[k] * (j == k ? 1 : 0.1 * (r.nextDouble() - 0.5));
            noise[j][k] = noise[k][j] = i % 5 == 0 ? 0 : 1e-8 * covariance[j][k];
        }
        return new Case(guess, mass, Math.pow(10, 2 * r.nextDouble()), i % 2 == 0 ? 0.01 : 1, i % 4 == 0 ? 1e-6 : 1e-3, java, seen, shown, coefficient,
            coefficient ? usual + r.nextDouble() - 0.5 : usual, covariance, noise, i % 3 == 2 ? growing(Seeds.random(i), sigma) : null, r.nextBoolean() ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT,
            r.nextBoolean() ? new Spread(0, 0, 2 * r.nextInt(2) * r.nextDouble()) : new Spread(r.nextBoolean() ? 0.5 : 0.1 + 0.9 * r.nextDouble(), 2, r.nextInt(2) * r.nextDouble()), planned, thrusts);
    }

    /** Positions with narrow limits for outliers: in some of these fits, the orbit tried last is rejected and leaves out another number of them than the one that is found (F288 in docs/UPSTREAM-FINDINGS.md). */
    static Case narrow(int i, AbsoluteDate start, double mu, OneAxisEllipsoid earth) {
        var r = Seeds.random(i);
        CartesianOrbit truth = new CartesianOrbit(PropagationParity.orbit(r, start, mu));
        List<Plan> plans = IntStream.range(0, 20).mapToObj(k -> new Plan(null, false, null, start.shiftedBy(300 * k), 0, 1, List.of(), 0,
            truth.shiftedBy(300 * k).getPosition().add(new Vector3D(2 * r.nextDouble() - 1, 2 * r.nextDouble() - 1, 2 * r.nextDouble() - 1)).toArray(), new double[] {1, 1, 1}, new double[] {1, 1, 1}, null, new Outlier(0, 0.9, false))).toList();
        Supplier<List<ObservedMeasurement<?>>> java = () -> {
            var w = new World(earth, List.of(), List.of());
            return plans.stream().<ObservedMeasurement<?>>map(x -> x.whole(w, earth, y -> new Given(0, 0, 0), start, false)).toList();
        };
        var w = new World(earth, List.of(), List.of());
        List<ObservedMeasurement<?>> first = java.get();
        List<Observation> seen = IntStream.range(0, 20).mapToObj(k -> plans.get(k).rust(first.get(k), w, earth, start, List.of())).toList();
        double[][] covariance = new double[6][6];
        for (int j = 0; j < 6; j++) covariance[j][j] = j < 3 ? 1 : 1e-6;
        return new Case(truth, 1000, 1, 0.01, 1e-12, java, seen, new double[0][], false, 0, covariance, new double[6][6], null, Method.LEVENBERG_MARQUARDT, new Spread(0.5, 2, 0), List.of(), new int[0]);
    }

    /** Polynomials of degree 2 that reach some thousandth of {@code sigma} after an hour. */
    static Growing growing(SplittableRandom r, double[] sigma) {
        var frames = Stream.of(LOFType.values()).filter(f -> !f.name().equals("EQW")).toList();
        return new Growing(frames.get(r.nextInt(frames.size())), Arrays.stream(sigma).mapToObj(s -> new double[] {1e-3 * s * r.nextDouble(), 1e-6 * s * r.nextDouble(), r.nextBoolean() ? 0 : 1e-10 * s * r.nextDouble()}).toArray(double[][]::new));
    }

    static CovarianceMatrixProvider provider(double[][] covariance, double[][] noise, Growing growing, int propagation) {
        var first = MatrixUtils.createRealMatrix(covariance);
        if (growing == null) return new ConstantProcessNoise(first, MatrixUtils.createRealMatrix(noise));
        UnivariateFunction[] f = Arrays.stream(growing.coefficients()).map(PolynomialFunction::new).toArray(UnivariateFunction[]::new);
        return new UnivariateProcessNoise(first, growing.frame(), PositionAngleType.MEAN, Arrays.copyOf(f, 6), Arrays.copyOfRange(f, 6, propagation), Arrays.copyOfRange(f, propagation, f.length));
    }

    static ConstantThrustManeuver burn(Maneuver m, int k) {
        return new ConstantThrustManeuver(m.date(), m.duration(), m.thrust(), m.isp(), new org.orekit.attitudes.LofOffset(GCRF, LOFType.TNW), m.vector(), "thruster " + k + " ");
    }

    /** Orekit takes drivers of the same name in several measurements for one. */
    @SuppressWarnings("unchecked")
    static <T extends ObservedMeasurement<T>> void addBias(ObservedMeasurement<?> m, String[] names) {
        int n = names.length;
        double[] ones = new double[n], least = new double[n], most = new double[n];
        Arrays.fill(ones, 1);
        Arrays.fill(least, Double.NEGATIVE_INFINITY);
        Arrays.fill(most, Double.POSITIVE_INFINITY);
        ((T) m).addModifier(new Bias<T>(names, new double[n], ones, least, most));
    }

    @SuppressWarnings("unchecked")
    static <T extends ObservedMeasurement<T>> void addFilter(ObservedMeasurement<?> m, Outlier o) {
        ((T) m).addModifier(o.dynamic() ? new DynamicOutlierFilter<>(o.warmup(), o.maxSigma()) : new OutlierFilter<>(o.warmup(), o.maxSigma()));
    }

    /** State, root mean square, parameters, covariance, then the estimates and residuals; only the number of iterations if there is no result. */
    static double[] orekit(Case c, List<ForceModel> forces) {
        return orNothing(orekit(c.builder(forces), c.measurements(), c.method, c.threshold));
    }

    /** No result also where Orekit could not say how fast the satellite turns. */
    static double[] orNothing(double[] found) { return found == LOST ? new double[] {Double.NaN} : found; }

    static double[] orekit(NumericalPropagatorBuilder builder, List<ObservedMeasurement<?>> all, Method method, double threshold) {
        return orekit(builder, all, method, threshold, x -> PropagationParity.values(x.getPVCoordinates()));
    }

    static double[] orekit(PropagatorBuilder builder, List<ObservedMeasurement<?>> all, Method method, double threshold, Function<SpacecraftState, double[]> values) {
        var estimator = new BatchLSEstimator(method == Method.GAUSS_NEWTON ? new GaussNewtonOptimizer() : new LevenbergMarquardtOptimizer(), builder);
        estimator.setParametersConvergenceThreshold(threshold);
        return orekit(estimator, all, values);
    }

    static double[] orekit(BatchLSEstimator estimator, List<ObservedMeasurement<?>> all, Function<SpacecraftState, double[]> values) {
        // what is known already makes the steps shorter (F480)
        estimator.setMaxIterations(estimator instanceof SequentialBatchLSEstimator ? 80 : 30);
        estimator.setMaxEvaluations(estimator instanceof SequentialBatchLSEstimator ? 80 : 50);
        for (var m : all) estimator.addMeasurement(m);
        // Orekit keeps the estimates of the last orbit it tried only, which a method may have rejected; the same orbit may be tried twice, with a cost that differs since signals start from what was found before
        List<Map.Entry<double[], Map<ObservedMeasurement<?>, EstimatedMeasurement<?>>>> tried = new ArrayList<>();
        estimator.setObserver((iterations, evaluations, orbits, orbital, propagation, measurement, provider, evaluation) -> tried.add(Map.entry(join(evaluation.getPoint().toArray(), new double[] {evaluation.getCost()}), new IdentityHashMap<>(estimator.getLastEstimations()))));
        try {
            var out = new ArrayList<Double>();
            var state = estimator.estimate()[0].getInitialState();
            out.add((double) estimator.getIterationsCount());
            for (double x : values.apply(state)) out.add(x);
            out.add(state.getMass());
            out.add(estimator.getOptimum().getRMS());
            // the drivers of the measurements hold what was tried last, so the point says what was found (F95)
            double[] point = estimator.getOptimum().getPoint().toArray();
            int k = 6;
            for (var list : List.of(estimator.getPropagationParametersDrivers(true), estimator.getMeasurementsParametersDrivers(true))) for (var d : list.getDrivers()) out.add(d.getReferenceValue() + d.getScale() * point[k++]);
            int size = out.size() - 3;
            double[][] covariance;
            RustErrors.Error why = null;
            try { covariance = estimator.getPhysicalCovariances(1e-11).getData(); } catch (OrekitException e) { why = RustErrors.why(e); covariance = new double[size][size]; for (double[] row : covariance) Arrays.fill(row, Double.NaN); }
            for (double[] row : covariance) for (double x : row) out.add(x);
            // one that goes by what is known has another cost, but always ends with the orbit it tried last
            var estimated = estimator instanceof SequentialBatchLSEstimator ? tried.getLast().getValue() : tried.stream().filter(x -> Arrays.equals(x.getKey(), join(point, new double[] {estimator.getOptimum().getCost()}))).findFirst().orElseThrow().getValue();
            for (var m : all) {
                boolean outlier = estimated.get(m).getStatus() == EstimatedMeasurementBase.Status.REJECTED;
                double[] value = estimated.get(m).getEstimatedValue(), real = m.getObservedValue(), sigma = m.getTheoreticalStandardDeviation(), weight = m.getBaseWeight();
                for (int j = 0; j < 6; j++) out.add(j < value.length ? value[j] : Double.NaN);
                for (int j = 0; j < 6; j++) out.add(j < value.length && !outlier ? weight[j] * (value[j] - real[j]) / sigma[j] : Double.NaN);
            }
            return because(why, out.stream().mapToDouble(x -> x).toArray());
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException | NullPointerException e) {
            // the last one is from the shadow of the Earth for an orbit that is no longer a number
            rethrowUnlessLimb(e);
            return lost(e) ? LOST : because(RustErrors.why(e), new double[] {Double.NaN});
        }
    }

    /** Why there is nothing, by the arrays that stand for it, until these are compared. */
    private static final Map<Object, RustErrors.Error> REASONS = Collections.synchronizedMap(new IdentityHashMap<>());

    /** The same array, whose reason, if it has one, is kept. */
    static <T> T because(RustErrors.Error why, T nothing) {
        if (why != null) REASONS.put(nothing, why);
        return nothing;
    }

    /** What is different between the reasons of Orekit and Rust for the lack of a result; {@code null} if nothing is, or only one of them lacks it. */
    static String reasons(Object java, Object rust) { return RustErrors.difference(REASONS.remove(java), REASONS.remove(rust)); }

    /** Counts such a difference. */
    private static void reasons(long[][] counts, int k, StringBuilder text, String what, String difference) {
        if (difference == null) return;
        if (counts[k][1]++ < 3) text.append("  ").append(what).append(": ").append(difference).append('\n');
    }

    /** With sunlight, Orekit fails with an error of Java once the state is not a number (F354). */
    static void rethrowUnlessLimb(RuntimeException e) { if (e instanceof NullPointerException && !e.getStackTrace()[0].getMethodName().equals("pointOnLimb")) throw e; }

    /** Orekit stops here since it cannot say how fast the satellite turns, for example after a guess of 1000 km/s. Rust asks for that only if a force needs it, so these are not compared (F75). */
    static final double[] LOST = {};

    static boolean lost(RuntimeException e) {
        return Arrays.stream((e.getCause() == null ? e : e.getCause()).getStackTrace()).anyMatch(s -> s.getMethodName().equals("inverseCrossProducts"));
    }

    /** After each measurement: state, parameters, covariance, the values as predicted and corrected. Ends where Orekit throws. */
    static Smoothed orekitFilter(Case c, List<ForceModel> forces, boolean unscented) {
        return orekitFilter(c.builder(forces), c.measurements(), c.filtered(unscented), c.covariance, provider(c.covariance, c.noise, c.growing, c.covariance.length - c.others.length), unscented ? c.spread : null);
    }

    /** @param spread null for an extended filter */
    static Smoothed orekitFilter(NumericalPropagatorBuilder builder, List<ObservedMeasurement<?>> given, int first, double[][] covariance, CovarianceMatrixProvider noise, Spread spread) {
        List<ObservedMeasurement<?>> all = given.subList(0, first);
        var parameters = new ParameterDriversList();
        for (var m : given) for (var d : m.getParametersDrivers()) if (d.isSelected()) parameters.add(d);
        parameters.sort();
        int n = covariance.length;
        AbstractKalmanEstimator estimator;
        Function<ObservedMeasurement<?>, Propagator[]> step;
        if (spread != null) {
            var transform = spread.alpha() == 0 ? new JulierUnscentedTransform(n, spread.kappa()) : new MerweUnscentedTransform(n, spread.alpha(), spread.beta(), spread.kappa());
            var filter = new UnscentedKalmanEstimatorBuilder().estimatedMeasurementsParameters(parameters, null).addPropagationConfiguration(builder, noise).unscentedTransformProvider(transform).build();
            estimator = filter;
            step = filter::estimationStep;
        } else {
            var filter = new KalmanEstimatorBuilder().estimatedMeasurementsParameters(parameters, null).addPropagationConfiguration(builder, noise).build();
            estimator = filter;
            step = filter::estimationStep;
        }
        KalmanEstimation[] last = new KalmanEstimation[1];
        var smoother = new RtsSmoother(estimator);
        estimator.setObserver(new KalmanObserver() {
            public void init(KalmanEstimation e) { smoother.init(e); }
            public void evaluationPerformed(KalmanEstimation e) {
                smoother.evaluationPerformed(e);
                last[0] = e;
            }
        });
        double[][] out = new double[all.size()][], matrices = new double[out.length][];
        try {
            for (int i = 0; i < out.length; i++) {
                double mass = step.apply(all.get(i))[0].getInitialState().getMass();
                double[] state = estimator.getPhysicalEstimatedState().toArray();
                out[i] = join(Arrays.copyOf(state, 6), new double[] {mass}, Arrays.copyOfRange(state, 6, state.length),
                    Arrays.stream(estimator.getPhysicalEstimatedCovarianceMatrix().getData()).flatMapToDouble(Arrays::stream).toArray(),
                    six(last[0].getPredictedMeasurement().getEstimatedValue()), six(last[0].getCorrectedMeasurement().getEstimatedValue()));
                matrices[i] = matrices(last[0]);
            }
            return new Smoothed(out, smoother.backwardsSmooth().stream().map(x -> join(x.getState().toArray(), join(x.getCovarianceMatrix().getData()))).toArray(double[][]::new), matrices, null);
        } catch (OrekitException | MathRuntimeException | NullPointerException e) {
            rethrowUnlessLimb(e);
            if (lost(e)) for (int i = 0; i < out.length; i++) if (out[i] == null) out[i] = LOST;
            return new Smoothed(out, null, matrices, lost(e) ? null : RustErrors.why(e));
        }
    }

    /** All matrices that Orekit shows of a correction, one after the other; not numbers for those it lacks. */
    static double[] matrices(KalmanEstimation e) {
        int n = e.getPhysicalEstimatedCovarianceMatrix().getRowDimension(), m = e.getPredictedMeasurement().getObservedMeasurement().getDimension();
        return join(numbers(e.getPhysicalStateTransitionMatrix(), n * n), numbers(e.getPhysicalMeasurementJacobian(), n * m), numbers(e.getPhysicalInnovationCovarianceMatrix(), m * m), numbers(e.getPhysicalKalmanGain(), n * m));
    }

    private static double[] numbers(RealMatrix m, int size) { return m == null ? DoubleStream.generate(() -> Double.NaN).limit(size).toArray() : join(m.getData()); }

    static double[] six(double[] x) { return DoubleStream.concat(Arrays.stream(x), DoubleStream.generate(() -> Double.NaN)).limit(6).toArray(); }

    static double[] join(double[]... parts) { return Arrays.stream(parts).flatMapToDouble(Arrays::stream).toArray(); }

    static double[] rust(RustContext ctx, RustPropagation.Settings set, Case c, double area) {
        return numbers(RustEstimation.fit(ctx, set, job(set, c, area), model(set, c), c.rust, c.method, c.threshold, 30, 50));
    }

    /** In the order of {@link #orekit}. */
    static double[] numbers(Fit f) {
        if (f.iterations() < 0) return because(f.why(), new double[] {Double.NaN, f.iterations()});
        return because(f.why(), join(new double[] {f.iterations()}, f.state(), new double[] {f.rms()}, f.parameters(), f.covariance(), join(f.estimates())));
    }

    static RustPropagation.Job job(RustPropagation.Settings set, Case c, double area) {
        boolean light = !set.bodies().isEmpty();
        return new RustPropagation.Job(c.guess.getDate(), c.guess.getPVCoordinates(), c.mass, new double[2][7], c.guess.getDate(), light ? area : 0, c.first, light ? 0 : area, c.first);
    }

    static Model model(RustPropagation.Settings set, Case c) {
        boolean light = !set.bodies().isEmpty();
        return new Model(c.coefficient && !light, c.coefficient && light, c.maneuvers, c.thrusts, c.others, c.scale, c.tolerance);
    }

    /** All forces of a case; {@code coefficient} is that of drag or reflection. */
    static List<ForceModel> forces(String name, OneAxisEllipsoid earth, NormalizedSphericalHarmonicsProvider field, double mu, double area, double coefficient) {
        List<ForceModel> forces = new ArrayList<>();
        if (field != null) forces.add(new HolmesFeatherstoneAttractionModel(earth.getBodyFrame(), field));
        if (name.contains("sunlight")) {
            forces.addAll(List.of(PropagationParity.extra(mu)));
            forces.add(new SolarRadiationPressure(CelestialBodyFactory.getSun(), earth, new IsotropicRadiationSingleCoefficient(area, coefficient)));
        }
        if (name.contains("drag")) forces.add(new DragForce(new HarrisPriester(CelestialBodyFactory.getSun(), earth), new IsotropicDragBuilder(area).addDragCoeff(coefficient).build()));
        return forces;
    }

    /**
     * @param counts for the filters and the fit: values, how many differ, how many are missing, and whether Orekit throws
     * @param rms null if Orekit finds no orbit
     */
    record Result(long[][] counts, int iterations, Double rms, String text) { }

    /** One value of filter {@code k}, or 3 for the fit. */
    static void check(long[][] counts, int k, double w, double v, StringBuilder text, Supplier<String> what) {
        counts[k][0]++;
        if (Double.isNaN(w)) counts[k][2]++;
        if (!MathParity.same(w, v) && counts[k][1]++ < 3) text.append("  %s: Orekit %s, Rust %s%n".formatted(what.get(), w, v));
    }

    static Result compared(RustContext ctx, RustPropagation.Settings settings, Case c, String name, int i, double area, Supplier<List<ForceModel>> forces) {
        long[][] counts = new long[5][4];
        var text = new StringBuilder();
        double[] x = orekit(c, forces.get()), y = rust(ctx, settings, c, area);
        for (int way = 0; way < 2; way++) {
            int f = way;
            Smoothed java = orekitFilter(c, forces.get(), way == 1);
            var seen = c.rust.subList(0, c.filtered(way == 1));
            Smoothed rust = c.growing == null ? RustEstimation.smooth(ctx, settings, job(settings, c, area), model(settings, c), seen, way == 1 ? c.spread : null, c.covariance, c.noise)
                : RustEstimation.smooth(ctx, settings, job(settings, c, area), model(settings, c), seen, way == 1 ? c.spread : null, c.covariance, c.growing);
            double[][] steps = java.after(), same = rust.after(), smooth = java.smoothed(), better = rust.smoothed();
            for (int k = 0; k < steps.length && steps[k] != LOST; k++) for (int j = 0; j < same[k].length; j++) {
                int m = k, value = j;
                check(counts, way, steps[k] == null ? Double.NaN : steps[k][j], same[k][j], text, () -> name + FILTERS[f] + " %d, measurement %d, value %d".formatted(i, m, value));
            }
            for (int k = 0; k < steps.length && java.matrices()[k] != null; k++) for (int j = 0; j < rust.matrices()[k].length; j++) {
                int m = k, value = j;
                check(counts, way, java.matrices()[k][j], rust.matrices()[k][j], text, () -> name + FILTERS[f] + " %d, measurement %d, value %d of the matrices".formatted(i, m, value));
            }
            reasons(counts, way, text, name + FILTERS[f] + " " + i, RustErrors.difference(java.why(), rust.why()));
            if (steps[steps.length - 1] == null) counts[way][3]++;
            if (smooth == null) counts[2][3]++;
            if (steps[steps.length - 1] != LOST) for (int k = 0; k < better.length; k++) for (int j = 0; j < better[k].length; j++) {
                int m = k, value = j;
                check(counts, 2, smooth == null ? 0 : smooth[k][j], better[k][j], text, () -> name + FILTERS[f] + " %d, smoothed %d, value %d".formatted(i, m, value));
            }
        }
        boolean none = Double.isNaN(x[0]), same = none == Double.isNaN(y[0]);
        for (int j = 0; j < (same ? x.length : 1); j++) {
            int value = j;
            check(counts, 3, x[j], y[j], text, () -> name + "fit %d, value %d".formatted(i, value));
        }
        reasons(counts, 3, text, name + "fit " + i, reasons(x, y));
        otherSearches(ctx, settings, c, name, i, area, forces, counts, text);
        return new Result(counts, (int) (Double.isNaN(y[0]) ? y[1] : y[0]), none ? null : x[8], text.toString());
    }

    /** Fits that end when the root mean square stays the same; and two after each other, where the first starts with a covariance and the second goes by what the first has learned. */
    private static void otherSearches(RustContext ctx, RustPropagation.Settings settings, Case c, String name, int i, double area, Supplier<List<ForceModel>> forces, long[][] counts, StringBuilder text) {
        var r = Seeds.random(1000L * name.hashCode() + i);
        Function<SpacecraftState, double[]> values = s -> PropagationParity.values(s.getPVCoordinates());
        Function<Search, Function<Earlier[], double[]>> rust = way -> learned -> numbers(RustEstimation.fit(ctx, settings, job(settings, c, area), model(settings, c), c.rust, way, learned));
        // most first steps make the residuals much smaller, which only a threshold near 1 tells from an increase
        double threshold = (i % 3 == 0 ? 0.9 + 0.6 * r.nextDouble() : Math.pow(10, -1 - 5 * r.nextDouble())) * (r.nextBoolean() ? 1 : -1);
        var byRms = new BatchLSEstimator(c.method == Method.GAUSS_NEWTON ? new GaussNewtonOptimizer() : new LevenbergMarquardtOptimizer(), c.builder(forces.get()));
        byRms.setConvergenceChecker(new RMSConvergenceChecker(threshold));
        together(counts, orNothing(orekit(byRms, c.measurements(), values)), rust.apply(new Search(c.method, true, threshold, 30, 50, null)).apply(null), text, name + "fit %d by the root mean square".formatted(i));

        int n = c.covariance.length;
        boolean usual = r.nextBoolean();
        double[] size = new double[n];
        for (int j = 0; j < n; j++) size[j] = Math.pow(10, i % 4 == 3 ? 6 * r.nextDouble() - 1 : 1 + 3 * r.nextDouble()) / Math.sqrt(c.covariance[j][j]);
        double[][] covariance = new double[n][n];
        for (int j = 0; j < n; j++) for (int k = 0; k < n; k++) covariance[j][k] = usual && j != k ? 0 : c.covariance[j][k] * size[j] * size[k];
        SequentialGaussNewtonOptimizer optimizer = null;
        RuntimeException refused = null;
        RealVector zero = MatrixUtils.createRealVector(n);
        RealMatrix matrix = MatrixUtils.createRealMatrix(covariance);
        try { optimizer = usual ? new SequentialGaussNewtonOptimizer().withAPrioriData(zero, matrix) : new SequentialGaussNewtonOptimizer().withAPrioriData(zero, matrix, 1e-6, 1e-8); } catch (MathRuntimeException e) { refused = e; }
        Earlier known = Earlier.of(covariance, usual ? 1e-15 : 1e-6, usual ? 1e-10 : 1e-8);
        check(counts, 4, optimizer == null ? 0 : 1, known == null ? 0 : 1, text, () -> name + "covariance %d can be used".formatted(i));
        if (refused != null && known == null) reasons(counts, 4, text, name + "covariance " + i, RustErrors.difference(refused, ctx, true));
        for (int k = 0; k < 2 && optimizer != null && known != null; k++) {
            var estimator = new SequentialBatchLSEstimator(optimizer, c.builder(forces.get()));
            estimator.setParametersConvergenceThreshold(c.threshold);
            Earlier[] learned = new Earlier[1];
            double[] java = orNothing(orekit(estimator, c.measurements(), values));
            together(counts, java, rust.apply(new Search(Method.GAUSS_NEWTON, false, c.threshold, 80, 80, known)).apply(learned), text, name + "fit %d with what is known, number %d".formatted(i, k));
            known.close();
            known = learned[0];
            optimizer = Double.isNaN(java[0]) ? null : optimizer.withEvaluation(estimator.getOptimum());
        }
        if (known != null) known.close();
    }

    private static void together(long[][] counts, double[] x, double[] y, StringBuilder text, String what) {
        boolean none = Double.isNaN(x[0]);
        if (none) counts[4][3]++;
        for (int j = 0; j < (none == Double.isNaN(y[0]) ? x.length : 1); j++) {
            int value = j;
            check(counts, 4, x[j], y[j], text, () -> what + ", value " + value);
        }
        reasons(counts, 4, text, what, reasons(x, y));
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 8;
        var names = List.of("two-body", "gravity 8x8", "gravity 12x12, Moon, Sun, relativity, sunlight", "gravity 4x4, Harris-Priester drag");
        if (args.length > 1) names = names.subList(0, Integer.parseInt(args[1]));
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        long failures = 0;
        try (RustContext ctx = new RustContext(data)) {
            CorrectionParity.open(ctx, earth, start);
            Moving.open(data, earth, start.shiftedBy(-10 * 86400), start.shiftedBy(30 * 86400));
            var planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), start.shiftedBy(-90 * 86400), start.shiftedBy(90 * 86400));
            for (String name : names) {
                int degree = name.equals("two-body") ? 0 : Integer.parseInt(name.replaceAll("gravity (\\d+)x.*", "$1"));
                boolean light = name.contains("sunlight"), drag = name.contains("drag");
                double area = light ? 15 : drag ? 4 : 0, coefficient = light ? 1.3 : drag ? 2.2 : 0;
                var field = degree == 0 ? null : GravityFieldFactory.getConstantNormalizedProvider(degree, degree, start);
                double mu = degree == 0 ? 3.986004418e14 : field.getMu();
                RustGravity g = degree == 0 ? null : new RustGravity(field, start);
                var settings = new RustPropagation.Settings(g, planets, light ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), light, null, 4, mu,
                    Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 300, false, 1);
                SplittableRandom r = Seeds.random(name.length());
                List<Case> cases = new ArrayList<>();
                while (cases.size() < n) {
                    // some orbits come too close to the Earth to be followed
                    try { cases.add(make(r, cases.size(), start, mu, earth, forces(name, earth, field, mu, area, coefficient), coefficient)); } catch (OrekitException e) { }
                }
                // the first of these ends after a rejected orbit
                if (degree == 0) for (int i = 67; i < 71; i++) cases.add(narrow(i, start, mu, earth));
                var results = IntStream.range(0, cases.size()).parallel().mapToObj(i -> {
                    Case c = cases.get(i);
                    return compared(ctx, settings, c, name + ", ", i, area, () -> forces(name, earth, field, mu, area, c.first));
                }).toList();
                if (g != null) g.close();
                int none = 0, iterations = 0;
                double worst = 0;
                Map<Integer, Integer> why = new TreeMap<>();
                long[][] sum = new long[5][4];
                for (Result x : results) {
                    System.out.print(x.text);
                    if (x.rms == null) none++; else worst = Math.max(worst, x.rms);
                    if (x.iterations < 0) why.merge(x.iterations, 1, Integer::sum); else iterations += x.iterations;
                    for (int k = 0; k < 5; k++) for (int j = 0; j < 4; j++) sum[k][j] += x.counts[k][j];
                }
                long bad = Arrays.stream(sum).mapToLong(s -> s[1]).sum();
                System.out.printf("%-4s %s: %d fits, %d iterations, %,d values, %,d differ (Orekit throws for %d, Rust says %s; largest rms %.2f)%n", sum[3][1] == 0 ? "PASS" : "FAIL", name, cases.size(), iterations, sum[3][0], sum[3][1], none, why, worst);
                for (int k = 0; k < 5; k++) if (k != 3) System.out.printf("%-4s %s, %s: %,d values, %,d differ (Orekit throws in %d, %,d values are missing)%n", sum[k][1] == 0 ? "PASS" : "FAIL", name, k == 4 ? "fits that end by the root mean square, or go by what is known" : FILTERS[k], sum[k][0], sum[k][1], sum[k][3], sum[k][2]);
                failures += bad;
                // the others would tell nothing new
                if (failures > 0) break;
            }
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
