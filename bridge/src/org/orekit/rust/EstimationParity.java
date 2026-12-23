package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.MatrixUtils;
import org.hipparchus.optim.nonlinear.vector.leastsquares.*;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.estimation.leastsquares.BatchLSEstimator;
import org.orekit.estimation.measurements.*;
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
import org.orekit.rust.RustMeasurements.Kind;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

/** Compares orbits found from simulated measurements with those that Orekit's BatchLSEstimator, KalmanEstimator, UnscentedKalmanEstimator and RtsSmoother find, bit for bit. */
public final class EstimationParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final String[] FILTERS = {"extended filter", "unscented filter", "both smoothed"};

    record Case(CartesianOrbit guess, double mass, double scale, double tolerance, double threshold, List<Supplier<ObservedMeasurement<?>>> java, List<Observation> rust,
        double[][] biases, boolean coefficient, double first, double[][] covariance, double[][] noise, Method method, Spread spread, List<Maneuver> maneuvers, int[] thrusts) {
        /** A filter takes much longer than the fit, above all the unscented one with its many orbits, so it sees fewer measurements. */
        int filtered(boolean unscented) { return Math.min(unscented ? 10 : 30, rust.size()); }
        /** With drivers that no estimator has touched. */
        List<ObservedMeasurement<?>> measurements() { return java.stream().<ObservedMeasurement<?>>map(Supplier::get).toList(); }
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

    static Case make(SplittableRandom r, int i, AbsoluteDate start, double mu, OneAxisEllipsoid earth, List<ForceModel> forces, double usual) {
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
        var stations = new ArrayList<GroundStation>();
        for (int k = 0; k < 4; k++) {
            var station = new GroundStation(new TopocentricFrame(earth, new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble()), "station " + k));
            for (ParameterDriver d : station.getParametersDrivers()) d.setReferenceDate(truth.getDate());
            stations.add(station);
        }
        List<Observation> seen = new ArrayList<>();
        // mostly in the order of time; otherwise the filters have to go back and forth
        double[] when = r.doubles(n).toArray();
        if (i % 4 != 1) Arrays.sort(when);
        List<GroundStation> from = new ArrayList<>();
        // every other case looks for biases: of the ranges and range rates of each station, and of the angles, sometimes one of them only
        double[][] biases = new double[i % 2 == 0 ? 0 : 12][];
        for (int k = 0; k < biases.length; k++) biases[k] = new double[] {(k < 4 ? 10 : k < 8 ? 0.01 : 1e-4) * (r.nextDouble() - 0.5), k < 4 ? 4 : k < 8 ? 0.01 : 1e-5};
        double[] shift = r.doubles(biases.length).map(x -> x - 0.5).toArray();
        for (int k = 0; k < n; k++) {
            // some of the measurements are made at the same time
            AbsoluteDate date = k % 7 == 6 ? seen.get(k - 1).date() : truth.getDate().shiftedBy(span * (side + when[k]));
            int type = r.nextInt(6), s = r.nextInt(4);
            Kind kind = type < 4 ? Kind.values()[type] : null;
            double noise = Math.pow(10, -2 * r.nextDouble()), x = 20 * noise, y = 0.02 * noise;
            double[] sigma = new double[][] {{x}, {y}, {1e-4 * noise, 2e-4 * noise}, {1e-4 * noise, 2e-4 * noise}, {x, x, x}, {x, x, x, y, y, y}}[type];
            double[] weight = type < 4 ? r.doubles(sigma.length, 0.1, 3).toArray() : new double[sigma.length];
            if (type > 3) Arrays.fill(weight, r.nextDouble());
            int[] bias = new int[sigma.length];
            Arrays.fill(bias, -1);
            if (biases.length > 0 && type < 2) bias[0] = 4 * type + s;
            if (biases.length > 0 && (type == 2 || type == 3)) for (int j = 0; j < 2; j++) if (!(s == 1 && j == 1 || s == 2 && j == 0 && i % 8 == 7)) bias[j] = 4 + 2 * type + j;
            boolean twoWay = r.nextBoolean();
            GroundStation station = stations.get(s);
            Frame reference = twoWay ? GCRF : FramesFactory.getEME2000();
            var o = new Observation(kind, twoWay, date, station.getBaseFrame().getPoint(), GCRF.getStaticTransformTo(reference, date).getRotation(), new double[sigma.length], sigma, weight, bias, correction(r, i),
                i % 4 == 2 ? new Outlier(0, 0.5 + 3 * r.nextDouble(), false) : i % 3 == 0 || k % 2 == 0 ? null : new Outlier(r.nextInt(6), 0.5 + 3 * r.nextDouble(), r.nextBoolean()));
            double[] value = observed(o, station, biases).estimateWithoutDerivatives(0, 0, new SpacecraftState[] {ephemeris.propagate(date)}).getEstimatedValue();
            for (int j = 0; j < value.length; j++) {
                o.value()[j] = value[j] + sigma[j] * (r.nextDouble() + r.nextDouble() - 1);
                if (j == 0 && (type == 2 || type == 3)) o.value()[j] += 2 * Math.PI * (r.nextInt(3) - 1);
                if (bias[j] >= 0) o.value()[j] += 3 * biases[bias[j]][1] * shift[bias[j]];
            }
            seen.add(o);
            from.add(station);
        }
        // biases that no measurement shows do not exist for Orekit
        int[] used = seen.stream().flatMapToInt(o -> Arrays.stream(o.bias())).filter(b -> b >= 0).distinct().sorted().toArray();
        for (Observation o : seen) for (int j = 0; j < o.bias().length; j++) if (o.bias()[j] >= 0) o.bias()[j] = Arrays.binarySearch(used, o.bias()[j]);
        double[][] shown = Arrays.stream(used).mapToObj(b -> biases[b]).toArray(double[][]::new);
        List<Supplier<ObservedMeasurement<?>>> java = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            Observation o = seen.get(k);
            GroundStation station = from.get(k);
            java.add(() -> observed(o, station, shown));
        }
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
            coefficient ? usual + r.nextDouble() - 0.5 : usual, covariance, noise, r.nextBoolean() ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT,
            r.nextBoolean() ? new Spread(0, 0, 2 * r.nextInt(2) * r.nextDouble()) : new Spread(r.nextBoolean() ? 0.5 : 0.1 + 0.9 * r.nextDouble(), 2, r.nextInt(2) * r.nextDouble()), planned, thrusts);
    }

    static ConstantThrustManeuver burn(Maneuver m, int k) {
        return new ConstantThrustManeuver(m.date(), m.duration(), m.thrust(), m.isp(), new org.orekit.attitudes.LofOffset(GCRF, LOFType.TNW), m.vector(), "thruster " + k + " ");
    }

    static ObservedMeasurement<?> observed(Observation o, GroundStation station, double[][] biases) {
        ObservableSatellite satellite = new ObservableSatellite(0);
        double[] value = o.value(), sigma = o.sigma(), weight = o.weight();
        var m = o.kind() == null ? value.length == 3 ? new PositionMeasurement(o.date(), new Vector3D(value), sigma, weight[0], satellite)
            : new PVMeasurement(o.date(), new Vector3D(value[0], value[1], value[2]), new Vector3D(value[3], value[4], value[5]), sigma, weight[0], satellite)
            : switch (o.kind()) {
                case RANGE -> new Range(station, o.twoWay(), o.date(), value[0], sigma[0], weight[0], satellite);
                case RANGE_RATE -> new RangeRate(station, o.date(), value[0], sigma[0], weight[0], o.twoWay(), satellite);
                case AZIMUTH_ELEVATION -> new AngularAzEl(station, o.date(), value, sigma, weight, satellite);
                case RA_DEC -> new AngularRaDec(station, o.twoWay() ? GCRF : FramesFactory.getEME2000(), o.date(), value, sigma, weight, satellite);
            };
        for (ParameterDriver d : m.getParametersDrivers()) d.setReferenceDate(o.date());
        if (o.correction() != null) addCorrection(m, o.correction());
        if (Arrays.stream(o.bias()).anyMatch(b -> b >= 0)) addBias(m, biases, o.bias());
        if (o.outlier() != null) addFilter(m, o.outlier());
        return m;
    }

    /** For any kind of measurement: a delay does nothing to angles, and refraction nothing to a range. Orekit has no modifiers for that. */
    static Correction correction(SplittableRandom r, int i) {
        if (i % 4 == 3) return null;
        double pressure = 1e5 - 3e4 * r.nextDouble(), temperature = 260 + 40 * r.nextDouble();
        int model = r.nextInt(4);
        return model == 0 ? new Refraction(pressure, temperature)
            : new Troposphere(RustTroposphere.Model.values()[model], 0.4 + 0.8 * r.nextDouble(), new double[] {3000 * r.nextDouble(), pressure, temperature, 2000 * r.nextDouble()});
    }

    static void addCorrection(ObservedMeasurement<?> m, Correction correction) {
        switch (correction) {
            case Refraction c -> { if (m instanceof AngularAzEl a) a.addModifier(new AngularRadioRefractionModifier(new EarthStandardAtmosphereRefraction(c.pressure(), c.temperature()))); }
            case Troposphere c -> {
                double[] w = c.weather();
                var weather = new ConstantPressureTemperatureHumidityProvider(new PressureTemperatureHumidity(w[0], w[1], w[2], w[3], Double.NaN, Double.NaN));
                TroposphericModel model = switch (c.model()) {
                    case MODIFIED_SAASTAMOINEN -> new ModifiedSaastamoinenModel(weather);
                    case MARINI_MURRAY -> new MariniMurray(c.micrometres(), TroposphericModelUtils.MICRO_M, weather);
                    default -> new MendesPavlisModel(weather, c.micrometres(), TroposphericModelUtils.MICRO_M);
                };
                if (m instanceof Range a) a.addModifier(new RangeTroposphericDelayModifier(model));
                if (m instanceof RangeRate a) a.addModifier(new RangeRateTroposphericDelayModifier(model, a.isTwoWay()));
            }
        }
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

    @SuppressWarnings("unchecked")
    static <T extends ObservedMeasurement<T>> void addFilter(ObservedMeasurement<?> m, Outlier o) {
        ((T) m).addModifier(o.dynamic() ? new DynamicOutlierFilter<>(o.warmup(), o.maxSigma()) : new OutlierFilter<>(o.warmup(), o.maxSigma()));
    }

    /** State, root mean square, parameters, covariance, then the estimates and residuals; only the number of iterations if there is no result. */
    static double[] orekit(Case c, List<ForceModel> forces) { return orekit(c.builder(forces), c.measurements(), c.method, c.threshold); }

    static double[] orekit(NumericalPropagatorBuilder builder, List<ObservedMeasurement<?>> all, Method method, double threshold) {
        var estimator = new BatchLSEstimator(method == Method.GAUSS_NEWTON ? new GaussNewtonOptimizer() : new LevenbergMarquardtOptimizer(), builder);
        estimator.setParametersConvergenceThreshold(threshold);
        estimator.setMaxIterations(12);
        estimator.setMaxEvaluations(20);
        for (var m : all) estimator.addMeasurement(m);
        try {
            var out = new ArrayList<Double>();
            var state = estimator.estimate()[0].getInitialState();
            out.add((double) estimator.getIterationsCount());
            for (double x : PropagationParity.values(state.getPVCoordinates())) out.add(x);
            out.add(state.getMass());
            out.add(estimator.getOptimum().getRMS());
            // the drivers of the measurements hold what was tried last, so the point says what was found (F95)
            double[] point = estimator.getOptimum().getPoint().toArray();
            int k = 6;
            for (var list : List.of(estimator.getPropagationParametersDrivers(true), estimator.getMeasurementsParametersDrivers(true))) for (var d : list.getDrivers()) out.add(d.getReferenceValue() + d.getScale() * point[k++]);
            int size = out.size() - 3;
            double[][] covariance;
            try { covariance = estimator.getPhysicalCovariances(1e-11).getData(); } catch (OrekitException e) { covariance = new double[size][size]; for (double[] row : covariance) Arrays.fill(row, Double.NaN); }
            for (double[] row : covariance) for (double x : row) out.add(x);
            // Orekit keeps the estimates of the last orbit it tried, which a method may have rejected; only those of the result are compared
            double[] residuals = estimator.getOptimum().getResiduals().toArray(), tried = new double[residuals.length];
            var estimated = estimator.getLastEstimations();
            int row = 0;
            for (var m : estimated.keySet()) for (int j = 0; j < m.getDimension(); j++) tried[row++] = estimated.get(m).getStatus() == EstimatedMeasurementBase.Status.REJECTED ? 0
                : 0 - m.getBaseWeight()[j] * (estimated.get(m).getEstimatedValue()[j] - m.getObservedValue()[j]) / m.getTheoreticalStandardDeviation()[j];
            Arrays.sort(residuals);
            Arrays.sort(tried);
            if (!Arrays.equals(residuals, tried)) return out.stream().mapToDouble(x -> x).toArray();
            for (var m : all) {
                boolean outlier = estimated.get(m).getStatus() == EstimatedMeasurementBase.Status.REJECTED;
                double[] value = estimator.getLastEstimations().get(m).getEstimatedValue(), real = m.getObservedValue(), sigma = m.getTheoreticalStandardDeviation(), weight = m.getBaseWeight();
                for (int j = 0; j < 6; j++) out.add(j < value.length ? value[j] : Double.NaN);
                for (int j = 0; j < 6; j++) out.add(j < value.length && !outlier ? weight[j] * (value[j] - real[j]) / sigma[j] : Double.NaN);
            }
            return out.stream().mapToDouble(x -> x).toArray();
        } catch (OrekitException | MathRuntimeException e) { return new double[] {Double.NaN}; }
    }

    /** After each measurement: state, parameters, covariance, the values as predicted and corrected. Ends where Orekit throws. */
    static Smoothed orekitFilter(Case c, List<ForceModel> forces, boolean unscented) {
        return orekitFilter(c.builder(forces), c.measurements(), c.filtered(unscented), c.covariance, c.noise, unscented ? c.spread : null);
    }

    /** @param spread null for an extended filter */
    static Smoothed orekitFilter(NumericalPropagatorBuilder builder, List<ObservedMeasurement<?>> given, int first, double[][] covariance, double[][] added, Spread spread) {
        List<ObservedMeasurement<?>> all = given.subList(0, first);
        var parameters = new ParameterDriversList();
        for (var m : given) for (var d : m.getParametersDrivers()) if (d.isSelected()) parameters.add(d);
        parameters.sort();
        var noise = new ConstantProcessNoise(MatrixUtils.createRealMatrix(covariance), MatrixUtils.createRealMatrix(added));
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
        double[][] out = new double[all.size()][];
        try {
            for (int i = 0; i < out.length; i++) {
                double mass = step.apply(all.get(i))[0].getInitialState().getMass();
                double[] state = estimator.getPhysicalEstimatedState().toArray();
                out[i] = join(Arrays.copyOf(state, 6), new double[] {mass}, Arrays.copyOfRange(state, 6, state.length),
                    Arrays.stream(estimator.getPhysicalEstimatedCovarianceMatrix().getData()).flatMapToDouble(Arrays::stream).toArray(),
                    six(last[0].getPredictedMeasurement().getEstimatedValue()), six(last[0].getCorrectedMeasurement().getEstimatedValue()));
            }
            return new Smoothed(out, smoother.backwardsSmooth().stream().map(x -> join(x.getState().toArray(), join(x.getCovarianceMatrix().getData()))).toArray(double[][]::new));
        } catch (OrekitException | MathRuntimeException e) { return new Smoothed(out, null); }
    }

    static double[] six(double[] x) { return DoubleStream.concat(Arrays.stream(x), DoubleStream.generate(() -> Double.NaN)).limit(6).toArray(); }

    static double[] join(double[]... parts) { return Arrays.stream(parts).flatMapToDouble(Arrays::stream).toArray(); }

    static double[] rust(RustContext ctx, RustPropagation.Settings set, Case c, double area) {
        return numbers(RustEstimation.fit(ctx, set, job(set, c, area), model(set, c), c.rust, c.method, c.threshold, 12, 20));
    }

    /** In the order of {@link #orekit}. */
    static double[] numbers(Fit f) {
        if (f.iterations() < 0) return new double[] {Double.NaN, f.iterations()};
        return join(new double[] {f.iterations()}, f.state(), new double[] {f.rms()}, f.parameters(), f.covariance(), join(f.estimates()));
    }

    static RustPropagation.Job job(RustPropagation.Settings set, Case c, double area) {
        boolean light = !set.bodies().isEmpty();
        return new RustPropagation.Job(c.guess.getDate(), c.guess.getPVCoordinates(), c.mass, new double[2][7], c.guess.getDate(), light ? area : 0, c.first, light ? 0 : area, c.first);
    }

    static Model model(RustPropagation.Settings set, Case c) {
        boolean light = !set.bodies().isEmpty();
        return new Model(c.coefficient && !light, c.coefficient && light, c.maneuvers, c.thrusts, c.biases, c.scale, c.tolerance);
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
                long[] filtered = new long[3], missing = new long[3], wrong = new long[3], stopped = new long[3];
                int none = 0, iterations = 0;
                double worst = 0;
                Map<Integer, Integer> why = new TreeMap<>();
                for (int i = 0; i < n; i++) {
                    Case c = make(r, i, start, mu, earth, forces(name, earth, field, mu, area, coefficient), coefficient);
                    double[] x = orekit(c, forces(name, earth, field, mu, area, c.first)), y = rust(ctx, settings, c, area);
                    for (int way = 0; way < 2; way++) {
                        Smoothed java = orekitFilter(c, forces(name, earth, field, mu, area, c.first), way == 1);
                        Smoothed rust = RustEstimation.smooth(ctx, settings, job(settings, c, area), model(settings, c), c.rust.subList(0, c.filtered(way == 1)), way == 1 ? c.spread : null, c.covariance, c.noise);
                        double[][] steps = java.after(), same = rust.after();
                        for (int k = 0; k < steps.length; k++) for (int j = 0; j < same[k].length; j++) {
                            double w = steps[k] == null ? Double.NaN : steps[k][j], v = same[k][j];
                            filtered[way]++;
                            if (Double.isNaN(w)) missing[way]++;
                            if (w != v && !(Double.isNaN(w) && Double.isNaN(v)) && wrong[way]++ < 5) System.out.printf("  %s, %s %d, measurement %d, value %d: Orekit %s, Rust %s%n", name, FILTERS[way], i, k, j, w, v);
                        }
                        if (steps[steps.length - 1] == null) stopped[way]++;
                        steps = java.smoothed();
                        same = rust.smoothed();
                        if (steps == null) stopped[2]++;
                        for (int k = 0; k < same.length; k++) for (int j = 0; j < same[k].length; j++) {
                            double w = steps == null ? 0 : steps[k][j], v = same[k][j];
                            filtered[2]++;
                            if (w != v && !(Double.isNaN(w) && Double.isNaN(v)) && wrong[2]++ < 5) System.out.printf("  %s, %s %d, smoothed %d, value %d: Orekit %s, Rust %s%n", name, FILTERS[way], i, k, j, w, v);
                        }
                    }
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
                for (int k = 0; k < 3; k++) System.out.printf("%-4s %s, %s: %,d values, %,d differ (Orekit throws in %d, %,d values are missing)%n", wrong[k] == 0 ? "PASS" : "FAIL", name, FILTERS[k], filtered[k], wrong[k], stopped[k], missing[k]);
                failures += bad + wrong[0] + wrong[1] + wrong[2];
                // the others would tell nothing new
                if (failures > 0) break;
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
