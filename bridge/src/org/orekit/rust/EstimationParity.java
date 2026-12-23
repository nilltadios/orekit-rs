package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.stream.DoubleStream;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.optim.nonlinear.vector.leastsquares.GaussNewtonOptimizer;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.estimation.leastsquares.BatchLSEstimator;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.modifiers.Bias;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.HolmesFeatherstoneAttractionModel;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustMeasurements.Kind;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/** Compares orbits found from simulated measurements with those that Orekit's BatchLSEstimator finds, bit for bit. */
public final class EstimationParity {
    static final Frame GCRF = FramesFactory.getGCRF();

    record Case(CartesianOrbit guess, double mass, double scale, double tolerance, double threshold, List<ObservedMeasurement<?>> java, List<Observation> rust,
        double[][] biases, boolean coefficient, double first) { }

    static Case make(SplittableRandom r, int i, AbsoluteDate start, double mu, OneAxisEllipsoid earth, List<ForceModel> forces, double coefficient) {
        CartesianOrbit truth = PropagationParity.orbit(r, start.shiftedBy(1e6 * r.nextDouble()), mu);
        // measurements after the date of the orbit, before it, or on both sides, and sometimes too few of them
        double span = 3600 * (1 + 8 * r.nextDouble()), from = i % 3 == 0 ? 0 : i % 3 == 1 ? -1 : -r.nextDouble();
        int n = i % 8 == 5 ? 2 : i % 8 == 6 ? 800 : 6 + r.nextInt(60);
        var p = PropagationParity.java(truth, ToleranceProvider.getDefaultToleranceProvider(1e-3).getTolerances(truth, OrbitParamsType.CARTESIAN), null, null, forces.toArray(ForceModel[]::new));
        double mass = 100 + 1000 * r.nextDouble();
        p.setInitialState(new SpacecraftState(truth).withMass(mass));
        var generator = p.getEphemerisGenerator();
        p.propagate(truth.getDate().shiftedBy(span * from - 10), truth.getDate().shiftedBy(span * (from + 1) + 10));
        var ephemeris = generator.getGeneratedEphemeris();
        var stations = new ArrayList<GroundStation>();
        for (int k = 0; k < 4; k++) {
            var station = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble()), "station " + k));
            for (ParameterDriver d : station.getParametersDrivers()) d.setReferenceDate(truth.getDate());
            stations.add(station);
        }
        ObservableSatellite satellite = new ObservableSatellite(0);
        for (ParameterDriver d : satellite.getParametersDrivers()) d.setReferenceDate(truth.getDate());
        List<ObservedMeasurement<?>> java = new ArrayList<>();
        List<Observation> rust = new ArrayList<>();
        double[] zero = {0, 0};
        // every other case looks for biases: of the ranges and range rates of each station, and of the angles, sometimes one of them only
        double[][] biases = new double[i % 2 == 0 ? 0 : 12][];
        for (int k = 0; k < biases.length; k++) biases[k] = new double[] {(k < 4 ? 10 : k < 8 ? 0.01 : 1e-4) * (r.nextDouble() - 0.5), k < 4 ? 4 : k < 8 ? 0.01 : 1e-5};
        double[] shift = r.doubles(biases.length).map(x -> x - 0.5).toArray();
        for (int k = 0; k < n; k++) {
            // some of the measurements are made at the same time
            AbsoluteDate date = k % 7 == 6 ? rust.get(k - 1).date() : truth.getDate().shiftedBy(span * (from + r.nextDouble()));
            Kind kind = Kind.values()[r.nextInt(4)];
            GroundStation station = stations.get(r.nextInt(4));
            boolean twoWay = r.nextBoolean();
            Frame reference = twoWay ? GCRF : FramesFactory.getEME2000();
            double noise = Math.pow(10, -2 * r.nextDouble());
            double[] sigma = kind == Kind.RANGE ? new double[] {20 * noise} : kind == Kind.RANGE_RATE ? new double[] {0.02 * noise} : new double[] {1e-4 * noise, 2e-4 * noise};
            double[] weight = r.doubles(sigma.length, 0.1, 3).toArray();
            double[] value = observed(kind, station, reference, date, zero, sigma, weight, twoWay, satellite)
                .estimateWithoutDerivatives(0, 0, new SpacecraftState[] {ephemeris.propagate(date)}).getEstimatedValue().clone();
            for (int j = 0; j < value.length; j++) value[j] += sigma[j] * (r.nextDouble() + r.nextDouble() - 1) + (j == 0 && kind.ordinal() > 1 ? 2 * Math.PI * (r.nextInt(3) - 1) : 0);
            int s = stations.indexOf(station), b = kind.ordinal() < 2 ? 4 * kind.ordinal() + s : 4 + 2 * kind.ordinal();
            int[] bias = biases.length == 0 ? new int[] {-1, -1} : kind.ordinal() < 2 ? new int[] {b, -1} : s == 1 ? new int[] {b, -1} : s == 2 && i % 8 == 7 ? new int[] {-1, b + 1} : new int[] {b, b + 1};
            for (int j = 0; j < value.length; j++) if (bias[j] >= 0) value[j] += biases[bias[j]][0] + 3 * biases[bias[j]][1] * shift[bias[j]];
            java.add(observed(kind, station, reference, date, value, sigma, weight, twoWay, satellite));
            rust.add(new Observation(kind, twoWay, date, station.getBaseFrame().getPoint(), GCRF.getStaticTransformTo(reference, date).getRotation(), value, sigma, weight, bias));
            if (biases.length > 0) addBias(java.getLast(), biases, bias);
        }
        // biases that no measurement shows do not exist for Orekit
        int[] used = rust.stream().flatMapToInt(o -> Arrays.stream(o.bias())).filter(b -> b >= 0).distinct().sorted().toArray();
        for (Observation o : rust) for (int j = 0; j < o.bias().length; j++) if (o.bias()[j] >= 0) o.bias()[j] = Arrays.binarySearch(used, o.bias()[j]);
        double[][] shown = Arrays.stream(used).mapToObj(b -> biases[b]).toArray(double[][]::new);
        double error = Math.pow(10, 4 * r.nextDouble());
        Vector3D dp = new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5), dv = new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
        PVCoordinates pv = truth.getPVCoordinates();
        var guess = new CartesianOrbit(new PVCoordinates(new Vector3D(1, pv.getPosition(), error, dp), new Vector3D(1, pv.getVelocity(), error / 1000, dv)), GCRF, truth.getDate(), mu);
        return new Case(guess, mass, Math.pow(10, 2 * r.nextDouble()), i % 2 == 0 ? 0.01 : 1, i % 4 == 0 ? 1e-6 : 1e-3, java, rust, shown, coefficient > 0 && i % 4 < 2, i % 4 < 2 ? coefficient + r.nextDouble() - 0.5 : coefficient);
    }

    /** Orekit takes drivers of the same name in several measurements for one. */
    @SuppressWarnings("unchecked")
    static <T extends ObservedMeasurement<T>> void addBias(ObservedMeasurement<?> m, double[][] biases, int[] numbers) {
        int n = m.getDimension();
        String[] names = new String[n];
        double[] first = new double[n], scale = new double[n], least = new double[n], most = new double[n];
        for (int j = 0; j < n; j++) {
            int k = numbers[j];
            names[j] = k < 0 ? "none" : "bias %02d".formatted(k);
            first[j] = k < 0 ? 0 : biases[k][0];
            scale[j] = k < 0 ? 1 : biases[k][1];
            least[j] = Double.NEGATIVE_INFINITY;
            most[j] = Double.POSITIVE_INFINITY;
        }
        var bias = new Bias<T>(names, first, scale, least, most);
        for (int j = 0; j < n; j++) bias.getParametersDrivers().get(j).setSelected(numbers[j] >= 0);
        ((T) m).addModifier(bias);
    }

    static ObservedMeasurement<?> observed(Kind kind, GroundStation station, Frame reference, AbsoluteDate date, double[] value, double[] sigma, double[] weight, boolean twoWay, ObservableSatellite satellite) {
        return switch (kind) {
            case RANGE -> new Range(station, twoWay, date, value[0], sigma[0], weight[0], satellite);
            case RANGE_RATE -> new RangeRate(station, date, value[0], sigma[0], weight[0], twoWay, satellite);
            case AZIMUTH_ELEVATION -> new AngularAzEl(station, date, value, sigma, weight, satellite);
            case RA_DEC -> new AngularRaDec(station, reference, date, value, sigma, weight, satellite);
        };
    }

    /** State, root mean square, parameters, covariance, then the estimates and residuals; only the number of iterations if there is no result. */
    static double[] orekit(Case c, List<ForceModel> forces) {
        var builder = new NumericalPropagatorBuilder(new CartesianOrbitFactory(c.guess, c.scale), new DormandPrince853IntegratorBuilder(0.001, 300, c.tolerance));
        builder.setMass(c.mass);
        for (ForceModel f : forces) builder.addForceModel(f);
        for (var d : builder.getPropagationParametersDrivers().getDrivers()) if (c.coefficient && d.getName().matches("(drag|reflection) coefficient")) d.setSelected(true);
        var estimator = new BatchLSEstimator(new GaussNewtonOptimizer(), builder);
        estimator.setParametersConvergenceThreshold(c.threshold);
        estimator.setMaxIterations(12);
        estimator.setMaxEvaluations(100);
        for (var m : c.java) estimator.addMeasurement(m);
        try {
            var out = new ArrayList<Double>();
            var state = estimator.estimate()[0].getInitialState();
            out.add((double) estimator.getIterationsCount());
            for (double x : PropagationParity.values(state.getPVCoordinates())) out.add(x);
            out.add(state.getMass());
            out.add(estimator.getOptimum().getRMS());
            for (var list : List.of(estimator.getPropagationParametersDrivers(true), estimator.getMeasurementsParametersDrivers(true))) for (var d : list.getDrivers()) out.add(d.getValue());
            int size = out.size() - 3;
            double[][] covariance;
            try { covariance = estimator.getPhysicalCovariances(1e-11).getData(); } catch (OrekitException e) { covariance = new double[size][size]; for (double[] row : covariance) Arrays.fill(row, Double.NaN); }
            for (double[] row : covariance) for (double x : row) out.add(x);
            for (var m : c.java) {
                double[] value = estimator.getLastEstimations().get(m).getEstimatedValue(), real = m.getObservedValue(), sigma = m.getTheoreticalStandardDeviation(), weight = m.getBaseWeight();
                for (int j = 0; j < 2; j++) out.add(j < value.length ? value[j] : Double.NaN);
                for (int j = 0; j < 2; j++) out.add(j < value.length ? weight[j] * (value[j] - real[j]) / sigma[j] : Double.NaN);
            }
            return out.stream().mapToDouble(x -> x).toArray();
        } catch (OrekitException | MathRuntimeException e) { return new double[] {Double.NaN}; }
    }

    static double[] rust(RustContext ctx, RustPropagation.Settings set, Case c, double area) {
        boolean light = !set.bodies().isEmpty();
        var job = new RustPropagation.Job(c.guess.getDate(), c.guess.getPVCoordinates(), c.mass, new double[2][7], c.guess.getDate(), light ? area : 0, c.first, light ? 0 : area, c.first);
        Fit f = RustEstimation.run(ctx, set, job, new Search(c.coefficient && !light, c.coefficient && light, c.biases, c.scale, c.tolerance, c.threshold, 12), c.rust);
        if (f.iterations() < 0) return new double[] {Double.NaN, f.iterations()};
        var out = DoubleStream.concat(DoubleStream.of(f.iterations()), Arrays.stream(f.state()));
        for (double[] x : new double[][] {{f.rms()}, f.parameters(), f.covariance(), Arrays.stream(f.estimates()).flatMapToDouble(Arrays::stream).toArray()}) out = DoubleStream.concat(out, Arrays.stream(x));
        return out.toArray();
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

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 8;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        long failures = 0;
        try (RustContext ctx = new RustContext(data)) {
            var planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), start.shiftedBy(-90 * 86400), start.shiftedBy(90 * 86400));
            for (String name : new String[] {"two-body", "gravity 8x8", "gravity 12x12, Moon, Sun, relativity, sunlight", "gravity 4x4, Harris-Priester drag"}) {
                int degree = name.equals("two-body") ? 0 : Integer.parseInt(name.replaceAll("gravity (\\d+)x.*", "$1"));
                boolean light = name.contains("sunlight"), drag = name.contains("drag");
                double area = light ? 15 : drag ? 4 : 0, coefficient = light ? 1.3 : drag ? 2.2 : 0;
                var field = degree == 0 ? null : GravityFieldFactory.getConstantNormalizedProvider(degree, degree, start);
                double mu = degree == 0 ? 3.986004418e14 : field.getMu();
                RustGravity g = degree == 0 ? null : new RustGravity(field, start);
                var settings = new RustPropagation.Settings(g, planets, light ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), light, null, 4, mu,
                    Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 300, false, 1);
                SplittableRandom r = new SplittableRandom(name.length());
                long values = 0, bad = 0;
                int none = 0, iterations = 0;
                double worst = 0;
                Map<Integer, Integer> why = new TreeMap<>();
                for (int i = 0; i < n; i++) {
                    Case c = make(r, i, start, mu, earth, forces(name, earth, field, mu, area, coefficient), coefficient);
                    double[] x = orekit(c, forces(name, earth, field, mu, area, c.first)), y = rust(ctx, settings, c, area);
                    if (Double.isNaN(x[0])) none++; else { iterations += (int) x[0]; worst = Math.max(worst, x[8]); }
                    if (Double.isNaN(y[0])) why.merge((int) y[1], 1, Integer::sum);
                    for (int j = 0; j < x.length; j++) {
                        values++;
                        if (x[j] != y[j] && !(Double.isNaN(x[j]) && Double.isNaN(y[j])) && bad++ < 5) System.out.printf("  %s, fit %d, value %d: Orekit %s, Rust %s%n", name, i, j, x[j], y[j]);
                        if (Double.isNaN(x[0]) != Double.isNaN(y[0])) break;
                    }
                }
                if (g != null) g.close();
                System.out.printf("%-4s %s: %d fits, %d iterations, %,d values, %,d differ (Orekit throws for %d, Rust says %s; largest rms %.2f)%n", bad == 0 ? "PASS" : "FAIL", name, n, iterations, values, bad, none, why, worst);
                failures += bad;
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
