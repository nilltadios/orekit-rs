package org.orekit.rust;

import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.RealMatrix;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.DataContext;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.LOFType;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.covariance.StateCovariance;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.*;
import org.orekit.rust.RustManeuvers.*;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/**
 * Compares state transition matrices and derivatives with respect to parameters with Orekit, bit for bit: for each force
 * alone and all together, at the end and at dates in between, forward and backward, from circular to eccentric orbits.
 */
public final class PartialsParity {
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING;
    static final int SAMPLES = 12;
    static long failures = 0;

    /** Everything both sides need. */
    static final class World implements AutoCloseable {
        final Path data = Setup.orekitData();
        final RustContext ctx = new RustContext(data);
        final AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        final TidesParity.Exact exact = new TidesParity.Exact(false);
        final OneAxisEllipsoid earth = new OneAxisEllipsoid(RADIUS, FLATTENING, exact.itrf);
        final RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400));
        final RustWeather weather = new RustWeather(ctx, Setup.weather(data));
        final Atmosphere harris = new HarrisPriester(CelestialBodyFactory.getSun(), earth);
        final Atmosphere msis = new NRLMSISE00(new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES), CelestialBodyFactory.getSun(), earth);
        final byte[] oceanFile = Files.readAllBytes(data.resolve("fes2004_Cnm-Snm.dat"));

        World() throws Exception { }

        @Override public void close() { weather.close(); planets.close(); ctx.close(); }
    }

    /** Forces, by the words in the name of a case. */
    record Case(String name, int degree, OrbitParamsType type, PositionAngleType angle) {
        Case(String name, int degree) { this(name, degree, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE); }
        boolean has(String word) { return name.contains(word); }
        /** Next to the central attraction, the last bits of a small force would not be seen. These cases make one large. */
        double mu(double mu) { return has("strong field") ? 1e6 * mu : mu; }
        double lightness() { return has("balloon") ? 1000 : 1; }
        /** Such orbits do not last long. */
        double haste() { return has("strong field") ? 1e-3 : has("drag of a balloon") ? 0.03 : 1; }
        List<Parameter> parameters() {
            List<Parameter> p = new ArrayList<>();
            if (has("thrust")) { p.add(Parameter.thrust(1)); p.add(Parameter.thrust(0)); }
            if (has("epoch")) p.add(Parameter.EPOCH);
            if (has("mu")) p.add(Parameter.CENTRAL_ATTRACTION);
            if (has("Cd")) p.add(Parameter.DRAG_COEFFICIENT);
            if (has("Cr")) p.add(Parameter.REFLECTION_COEFFICIENT);
            return p;
        }
    }

    static String name(Parameter p) {
        return switch (p.id()) { case -1 -> "epoch"; case 0 -> NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT; case 1 -> DragSensitive.DRAG_COEFFICIENT; case 2 -> RadiationSensitive.REFLECTION_COEFFICIENT;
            default -> p.id() <= -10 ? BodyFramesParity.body(RustBodyFrames.Center.valueOf(RustEphemeris.Body.values()[-10 - p.id()].name())).getName() + " attraction coefficient" : "burn " + (p.id() - 3) + "thrust"; };
    }

    /** One satellite: the same for both sides, and Orekit's answer. */
    static final class Satellite {
        CartesianOrbit orbit;
        RustPropagation.Job job;
        List<AbsoluteDate> dates;
        final List<ForceModel> burns = new ArrayList<>();
        final List<EventDetector> impulses = new ArrayList<>();
        final List<Maneuver> maneuvers = new ArrayList<>();
        /** At the end and then at the dates: 6 values of the state, 36 of the matrix and 6 for each parameter. */
        double[][] want;
    }

    static Satellite draw(World w, Case c, SplittableRandom r, int i, double mu, double longest) { return draw(w, c, r, i, mu, longest, false); }

    /** An odd one has elements without derivatives, or an engine so weak that the square of its thrust is zero. */
    static Satellite draw(World w, Case c, SplittableRandom r, int i, double mu, double longest, boolean odd) {
        Satellite s = new Satellite();
        AbsoluteDate start = w.date.shiftedBy(r.nextDouble() * 1e6);
        s.orbit = PropagationParity.orbit(r, start, mu);
        CartesianOrbit usual = s.orbit;
        if (odd && c.type != OrbitParamsType.CARTESIAN) {
            // above the equator
            double a = s.orbit.getPosition().getNorm(), v = Math.sqrt(mu / a);
            s.orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(a, 0, 0), new Vector3D(0.1 * v, 1.05 * v, 0)), ManeuverParity.GCRF, start, mu);
        }
        if (c.has("near the Moon")) {
            // 15,000 to 60,000 km from it, with up to 1 km/s
            PVCoordinates moon = CelestialBodyFactory.getMoon().getPVCoordinates(start, ManeuverParity.GCRF);
            s.orbit = new CartesianOrbit(new PVCoordinates(moon.getPosition().add(ManeuverParity.vector(r).normalize().scalarMultiply(1.5e7 * Math.pow(4, r.nextDouble()))),
                moon.getVelocity().add(ManeuverParity.vector(r).normalize().scalarMultiply(1000 * r.nextDouble()))), ManeuverParity.GCRF, start, mu);
        }
        double span = (i % 3 == 0 ? -1 : 1) * r.nextDouble() * longest * c.haste();
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 2 == 0 ? 0.01 : 10).getTolerances(c.type == OrbitParamsType.CARTESIAN ? s.orbit : usual, c.type, c.angle);
        s.job = new RustPropagation.Job(s.orbit.getDate(), s.orbit.getPVCoordinates(), 500, tol, s.orbit.getDate().shiftedBy(span), c.has("sunlight") ? c.lightness() * (1 + 20 * r.nextDouble()) : 0, 1.3,
            c.has("drag") ? c.lightness() * (1 + 5 * r.nextDouble()) : 0, 2.2);
        s.dates = r.doubles(SAMPLES).sorted().mapToObj(x -> s.orbit.getDate().shiftedBy(x * span)).toList();
        if (c.has("thrust")) for (int k = 0; k < 2; k++) {
            LOFType[] axes = {LOFType.TNW, LOFType.QSW, LOFType.LVLH_CCSDS, LOFType.VNC, LOFType.EQW, LOFType.NTW, LOFType.ENU, LOFType.NED};
            AttitudeProvider law = switch (odd ? 0 : (i + k) % 5) {
                case 0 -> new FrameAlignedProvider(ManeuverParity.GCRF);
                case 1 -> new NadirPointing(ManeuverParity.GCRF, w.earth);
                case 2 -> new BodyCenterPointing(ManeuverParity.GCRF, w.earth);
                default -> ManeuverParity.local(axes[r.nextInt(axes.length)], r);
            };
            AbsoluteDate from = s.orbit.getDate().shiftedBy(r.nextDouble() * span);
            double duration = 1000 * r.nextDouble(), thrust = odd ? 1e-200 : (i + k) % 11 == 0 ? 0 : 20 * r.nextDouble(), isp = 300;
            Vector3D direction = ManeuverParity.vector(r);
            s.burns.add(new ConstantThrustManeuver(from, duration, thrust, isp, law, direction, "burn " + k));
            s.maneuvers.add(Maneuver.burn(from, duration, thrust, isp, direction, Law.of(law), Control3DVectorCostType.TWO_NORM));
        }
        if (c.has("impulses")) {
            // the matrix does not change there, although the state does
            AttitudeProvider law = ManeuverParity.local(LOFType.TNW, r);
            Vector3D change = ManeuverParity.vector(r).scalarMultiply(5);
            AbsoluteDate at = start.shiftedBy(r.nextDouble() * span);
            var cost = Control3DVectorCostType.TWO_NORM;
            s.impulses.add(new ImpulseManeuver(new DateDetector(at), law, change, 300));
            s.maneuvers.add(Maneuver.impulse(at, change, 300, Law.of(law), cost));
            var settings = new EventDetectionSettings(600, 1e-6, 100);
            s.impulses.add(new ImpulseManeuver(new NodeDetector(settings, new org.orekit.propagation.events.handlers.StopOnEvent(), ManeuverParity.GCRF), law, change, 300));
            s.maneuvers.add(Maneuver.atNodes(RustManeuvers.Crossing.ALL, 600, 1e-6, change, 300, Law.of(law), cost));
        }
        return s;
    }

    static ForceModel attraction(Case c, CelestialBody body) { return c.has("epoch") ? new ThirdBodyAttractionEpoch(body) : new ThirdBodyAttraction(body); }

    static NumericalPropagator java(World w, Case c, Satellite s, NormalizedSphericalHarmonicsProvider field, double mu) throws Exception {
        RustPropagation.Job j = s.job;
        List<ForceModel> more = new ArrayList<>();
        if (c.has("Moon")) more.add(attraction(c, CelestialBodyFactory.getMoon()));
        if (c.has("Sun")) more.add(attraction(c, CelestialBodyFactory.getSun()));
        if (c.has("relativity")) more.add(new Relativity(mu));
        if (c.has("sunlight")) more.add(new SolarRadiationPressure(CelestialBodyFactory.getSun(), w.earth, new IsotropicRadiationSingleCoefficient(j.area(), j.reflection())));
        if (c.has("drag")) more.add(new DragForce(c.has("NRLMSISE") ? w.msis : w.harris, new IsotropicDragBuilder(j.dragArea()).addDragCoeff(j.dragCoefficient()).build()));
        if (c.has("solid")) more.add(new HolmesFeatherstoneAttractionModel(w.exact.itrf, w.exact.solid(field.getAe(), mu, new RustTides.Solid(true, true))));
        if (c.has("ocean")) more.add(new HolmesFeatherstoneAttractionModel(w.exact.itrf, w.exact.ocean(field.getAe(), mu, 10, 8, true, DataContext.getDefault().getGravityFields())));
        more.addAll(s.burns);
        NumericalPropagator p = PropagationParity.java(s.orbit, j.tolerances(), c.degree == 0 ? null : w.exact.itrf, field, more.toArray(new ForceModel[0]));
        p.setOrbitParamsType(c.type);
        p.setPositionAngleType(c.angle);
        s.impulses.forEach(p::addEventDetector);
        return p;
    }

    /** What gives the values below for the states of a propagator. */
    static java.util.function.Function<SpacecraftState, double[]> derivatives(NumericalPropagator p, Case c, List<Parameter> parameters) {
        if (!c.has("epoch")) {
            MatricesHarvester h = harvester(p, parameters);
            return state -> values(h, parameters, state);
        }
        select(p, parameters);
        EpochDerivativesEquations equations = new EpochDerivativesEquations("epoch", p);
        p.setInitialState(equations.setInitialJacobians(p.getInitialState()));
        // the parameters by name, and then the date
        List<String> names = new ArrayList<>(parameters.stream().map(PartialsParity::name).filter(n -> !n.equals("epoch")).sorted().toList());
        names.add("epoch");
        return state -> {
            double[] all = state.getAdditionalState("epoch"), v = Arrays.copyOf(PropagationParity.values(state.getPVCoordinates()), 42 + 6 * names.size());
            System.arraycopy(all, 0, v, 6, 36);
            for (int k = 0; k < names.size(); k++) for (int i = 0; i < 6; i++) v[42 + 6 * k + i] = all[36 + i * names.size() + names.indexOf(name(parameters.get(k)))];
            return v;
        };
    }

    static void select(NumericalPropagator p, List<Parameter> parameters) {
        Set<String> names = new HashSet<>(parameters.stream().map(PartialsParity::name).toList());
        for (ForceModel f : p.getAllForceModels()) for (ParameterDriver d : f.getParametersDrivers()) d.setSelected(names.contains(d.getName()));
    }

    static MatricesHarvester harvester(NumericalPropagator p, List<Parameter> parameters) {
        select(p, parameters);
        return p.setupMatricesComputation("stm", null, null);
    }

    static double[] values(MatricesHarvester h, List<Parameter> parameters, SpacecraftState state) {
        double[] v = new double[42 + 6 * parameters.size()];
        System.arraycopy(PropagationParity.values(state.getPVCoordinates()), 0, v, 0, 6);
        RealMatrix m = h.getStateTransitionMatrix(state), columns = h.getParametersJacobian(state);
        for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) v[6 + 6 * i + j] = m.getEntry(i, j);
        for (int k = 0; k < parameters.size(); k++) {
            int column = h.getJacobiansColumnsNames().indexOf(name(parameters.get(k)));
            for (int i = 0; i < 6; i++) v[42 + 6 * k + i] = columns.getEntry(i, column);
        }
        return v;
    }

    static RustPropagation.Settings settings(World w, Case c, RustGravity g, RustTides tides, double mu, int threads) {
        Set<RustEphemeris.Body> bodies = EnumSet.noneOf(RustEphemeris.Body.class);
        if (c.has("Moon")) bodies.add(RustEphemeris.Body.MOON);
        if (c.has("Sun")) bodies.add(RustEphemeris.Body.SUN);
        return new RustPropagation.Settings(g, w.planets, bodies, c.has("relativity"), c.has("NRLMSISE") ? w.weather : null, 4, mu, RADIUS, FLATTENING, 0.001, 1000, false, threads, tides)
            .integrating(c.type, c.angle, false);
    }

    static RustTides tides(World w, Case c, NormalizedSphericalHarmonicsProvider field) throws Exception {
        if (!c.has("solid") && !c.has("ocean")) return null;
        return new RustTides(field.getAe(), field.getMu(), c.has("solid") ? new RustTides.Solid(true, true) : null, c.has("ocean") ? new RustTides.Ocean(w.oceanFile, 10, 8, true) : null);
    }

    static boolean differ(double x, double y) { return Double.doubleToLongBits(x) != Double.doubleToLongBits(y); }

    static void compare(World w, Case c, int drawn, double longest) throws Exception {
        int sats = drawn + 1;
        var field = GravityFieldFactory.getConstantNormalizedProvider(Math.max(c.degree, 2), Math.max(c.degree, 2), w.date);
        double mu = c.mu(field.getMu());
        SplittableRandom r = Seeds.random(c.name.hashCode());
        List<Satellite> all = new ArrayList<>();
        for (int i = 0; i < sats; i++) all.add(draw(w, c, r, i, mu, longest, i == drawn));
        List<Parameter> parameters = c.parameters();
        var refused = new java.util.concurrent.atomic.AtomicInteger();
        all.parallelStream().forEach(s -> {
            try {
                NumericalPropagator p = java(w, c, s, field, mu);
                var values = derivatives(p, c, parameters);
                EphemerisGenerator generator = p.getEphemerisGenerator();
                double[] last = values.apply(p.propagate(s.job.end()));
                var ephemeris = generator.getGeneratedEphemeris();
                s.want = new double[SAMPLES + 1][];
                s.want[0] = last;
                for (int k = 0; k < SAMPLES; k++) s.want[k + 1] = values.apply(ephemeris.propagate(s.dates.get(k)));
            } catch (org.orekit.errors.OrekitException e) {
                // elements that cannot describe the orbit, or a satellite that hits something: both must refuse it
                refused.incrementAndGet();
                s.want = new double[SAMPLES + 1][42 + 6 * parameters.size()];
                for (double[] row : s.want) Arrays.fill(row, Double.NaN);
            } catch (Exception e) { throw new IllegalStateException(e); }
        });
        try (RustGravity g = c.degree == 0 ? null : new RustGravity(field, w.date); RustTides tides = tides(w, c, field)) {
            var settings = settings(w, c, g, tides, mu, 4);
            var batch = RustPartials.run(w.ctx, settings, all.stream().map(s -> s.job).toList(), all.stream().map(s -> s.maneuvers).toList(), List.of(), parameters);
            var plain = RustManeuvers.run(w.ctx, settings, all.stream().map(s -> s.job).toList(), all.stream().map(s -> s.maneuvers).toList(), List.of());
            long[] bad = new long[4], count = new long[4];
            double[] worst = new double[4];
            for (int i = 0; i < sats; i++) {
                Satellite s = all.get(i);
                var one = RustPartials.run(w.ctx, settings, List.of(s.job), List.of(s.maneuvers), s.dates, parameters);
                for (int k = 0; k <= SAMPLES; k++) {
                    double[] state = k == 0 ? one.states().last()[0] : one.states().sampled()[0][k - 1];
                    int size = 36 + 6 * parameters.size();
                    for (int j = 0; j < s.want[k].length; j++) {
                        int kind = j < 6 ? 0 : j < 42 ? 1 : 2;
                        double want = s.want[k][j], got = kind == 0 ? state[j] : one.tangents()[0][size * k + j - 6];
                        count[kind]++;
                        if (differ(want, got)) { bad[kind]++; worst[kind] = Math.max(worst[kind], Double.isNaN(got) ? 1e300 : Math.abs(got - want) / Math.max(Math.abs(want), 1e-300)); }
                    }
                }
                // many at once, and the orbit without derivatives
                for (int j = 0; j < one.tangents()[0].length / (SAMPLES + 1); j++) { count[3]++; if (differ(one.tangents()[0][j], batch.tangents()[i][j])) bad[3]++; }
                for (int j = 0; j < 7; j++) { count[3]++; if (differ(plain.last()[i][j], one.states().last()[0][j])) bad[3]++; }
            }
            long sum = Arrays.stream(bad).sum();
            // too few left to compare
            if (refused.get() > sats / 2) sum++;
            failures += sum;
            System.out.printf("%-4s %s%s%s: %d satellites, %,d force evaluations; %,d of %,d state, %,d of %,d matrix and %,d of %,d parameter values differ, %,d of %,d between runs%s%s%n",
                sum == 0 ? "PASS" : "FAIL", c.name, c.degree == 0 ? "" : ", gravity " + c.degree + "x" + c.degree, c.type == OrbitParamsType.CARTESIAN ? "" : ", in " + c.type + " " + c.angle, sats, batch.states().evaluations(),
                bad[0], count[0], bad[1], count[1], bad[2], count[2], bad[3], count[3], refused.get() == 0 ? "" : ", " + refused + " fail in Orekit", sum == 0 ? "" : ", worst relative " + Arrays.toString(worst));
        }
    }

    static final int[] STEPS = {-1, 1};
    /** Seconds by which the start is moved to see what that changes. */
    static final double LATE = 100;

    /** Derivatives against differences of the plain propagation, to the accuracy that these allow. */
    static void differences(World w, Case c, int sats, double longest, double accuracy) throws Exception {
        var field = GravityFieldFactory.getConstantNormalizedProvider(Math.max(c.degree, 2), Math.max(c.degree, 2), w.date);
        double mu = c.mu(field.getMu()), worst = 0, raw = 0;
        SplittableRandom r = Seeds.random(c.name.hashCode());
        List<Parameter> parameters = c.parameters();
        for (int i = 0; i < sats; i++) {
            Satellite s = draw(w, c, r, i, mu, longest);
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(c.has("balloon") ? 1e-5 : 1e-3).getTolerances(s.orbit, OrbitParamsType.CARTESIAN);
            RustPropagation.Job j = s.job;
            PVCoordinates pv = j.pv();
            double[] state = {pv.getPosition().getX(), pv.getPosition().getY(), pv.getPosition().getZ(), pv.getVelocity().getX(), pv.getVelocity().getY(), pv.getVelocity().getZ()};
            RealMatrix matrix = null, columns = null;
            // large enough to stand out from the errors of the integration, small enough for the second order; the coefficients of
            // drag and reflection have almost no second order
            double part = c.has("balloon") ? 1e-2 : 0.1, m = c.has("balloon") ? 10 : 1;
            double[] h = {m, m, m, 1e-3 * m, 1e-3 * m, 1e-3 * m};
            double[][] ends = new double[2 * (6 + parameters.size())][];
            for (int k = -1; k < 6 + parameters.size(); k++) for (int sign : STEPS) {
                double[] x = state.clone();
                if (k >= 0 && k < 6) x[k] += sign * h[k];
                int id = k < 6 ? -1 : parameters.get(k - 6).id();
                double shift = 1 + sign * part;
                double newMu = id == 0 ? mu * (1 + sign * 1e-8) : mu, late = k >= 6 && id == -1 ? sign * LATE : 0;
                var job = new RustPropagation.Job(j.start().shiftedBy(late), new PVCoordinates(new Vector3D(x[0], x[1], x[2]), new Vector3D(x[3], x[4], x[5])), 500, tol, j.end().shiftedBy(late), j.area(),
                    id == 2 ? j.reflection() * shift : j.reflection(), j.dragArea(), id == 1 ? j.dragCoefficient() * shift : j.dragCoefficient());
                List<Maneuver> burns = new ArrayList<>(s.maneuvers);
                // more thrust from the same flow of propellant
                if (id >= 3) { Maneuver b = burns.get(id - 3); burns.set(id - 3, Maneuver.burn(b.date(), b.duration(), b.thrust() * (1 + sign * 1e-3), b.isp() * (1 + sign * 1e-3), b.vector(), b.law(), b.cost())); }
                var changed = withMu(field, newMu);
                try (RustGravity g = c.degree == 0 ? null : new RustGravity(changed, w.date); RustTides tides = tides(w, c, changed)) {
                    var settings = settings(w, c, g, tides, newMu, 1);
                    if (k < 0) {
                        var result = RustPartials.run(w.ctx, settings, List.of(job), List.of(burns), List.of(), parameters);
                        matrix = result.transition(0, 0);
                        columns = result.jacobian(0, 0);
                    } else ends[2 * k + (sign + 1) / 2] = RustManeuvers.run(w.ctx, settings, List.of(job), List.of(burns), List.of()).last()[0];
                }
            }
            for (int k = 0; k < 6 + parameters.size(); k++) {
                int id = k < 6 ? -1 : parameters.get(k - 6).id();
                double step = k < 6 ? h[k] : id == -1 ? LATE : id == 0 ? mu * 1e-8 : id == 1 ? j.dragCoefficient() * part : id == 2 ? j.reflection() * part : ((ConstantThrustManeuver) s.burns.get(id - 3)).getThrustMagnitude() * 1e-3;
                if (step == 0) continue;
                for (int half = 0; half < 6; half += 3) {
                    double size = 0, error = 0, changes = 0;
                    for (int l = half; l < half + 3; l++) {
                        double got = k < 6 ? matrix.getEntry(l, k) : columns.getEntry(l, k - 6), change = ends[2 * k + 1][l] - ends[2 * k][l];
                        size = Math.max(size, Math.abs(got));
                        changes = Math.max(changes, Math.abs(change));
                        error = Math.max(error, Math.abs(change / (2 * step) - got));
                    }
                    raw = Math.max(raw, error / Math.max(size, 1e-300));
                    // less what rounding and the integration leave: 0.1 mm and 0.1 um/s
                    double noise = (half == 0 ? 1e-4 : 1e-7) / (2 * step);
                    worst = Math.max(worst, Math.max(0, error - noise) / Math.max(size, 1e-300));
                }
            }
        }
        boolean fine = worst < accuracy;
        if (!fine) failures++;
        System.out.printf("%-4s %s%s against differences: %d satellites, largest error %.1e of the largest value, %.1e beyond 0.1 mm and 0.1 um/s (at most %.0e)%n", fine ? "PASS" : "FAIL", c.name, c.degree == 0 ? "" : ", gravity " + c.degree + "x" + c.degree, sats, raw, worst, accuracy);
    }

    static NormalizedSphericalHarmonicsProvider withMu(NormalizedSphericalHarmonicsProvider field, double mu) {
        return (NormalizedSphericalHarmonicsProvider) java.lang.reflect.Proxy.newProxyInstance(PartialsParity.class.getClassLoader(), new Class<?>[] {NormalizedSphericalHarmonicsProvider.class},
            (proxy, method, args) -> method.getName().equals("getMu") ? mu : method.invoke(field, args));
    }

    /** A covariance propagated by Orekit's provider, about each set of variables. */
    static void propagated(World w, int sats) {
        SplittableRandom r = Seeds.random(77);
        Case c = new Case("covariance", 8);
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, w.date);
        double mu = field.getMu();
        long bad = 0, count = 0;
        try (RustGravity g = new RustGravity(field, w.date)) {
            for (int i = 0; i < sats; i++) {
                Satellite s = draw(w, c, r, i, mu, 40000);
                double[][] m = new double[6][6];
                for (int j = 0; j < 36; j++) m[j / 6][j % 6] = (r.nextDouble() - 0.5) * (j % 6 < 3 ? 100 : 0.1);
                RealMatrix start = new org.hipparchus.linear.Array2DRowRealMatrix(m).multiplyTransposed(new org.hipparchus.linear.Array2DRowRealMatrix(m));
                OrbitParamsType type = i % 4 == 0 ? OrbitParamsType.CARTESIAN : SETS.get(i % 4 - 1);
                PositionAngleType angle = PositionAngleType.values()[i % 3];
                NumericalPropagator p = java(w, c, s, field, mu);
                MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
                var reference = new StateCovariance(start, s.orbit.getDate(), s.orbit.getFrame(), type, angle);
                var provider = new org.orekit.propagation.covariance.StateCovarianceMatrixProvider("covariance", "stm", h, reference);
                p.addAdditionalDataProvider(provider);
                RealMatrix want = provider.getStateCovariance(p.propagate(s.job.end())).getMatrix();
                var kind = new RustCovariance.Representation(type, angle);
                var cartesian = new RustCovariance.Representation(OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
                var result = RustPartials.run(w.ctx, settings(w, c, g, null, mu, 1), List.of(s.job), List.of(), List.of());
                double[] y = result.states().last()[0];
                RealMatrix[] first = RustCovariance.convert(List.of(s.job.pv()), mu, kind, cartesian, null, new RealMatrix[] {start});
                RealMatrix got = RustCovariance.convert(List.of(new PVCoordinates(new Vector3D(y[0], y[1], y[2]), new Vector3D(y[3], y[4], y[5]))), mu, cartesian, kind, new RealMatrix[] {result.transition(0, 0)}, first)[0];
                for (int j = 0; j < 36; j++) { count++; if (differ(want.getEntry(j / 6, j % 6), got.getEntry(j / 6, j % 6))) bad++; }
            }
        } catch (Exception e) { throw new IllegalStateException(e); }
        failures += bad;
        System.out.printf("%-4s covariances from StateCovarianceMatrixProvider: %d satellites, %,d of %,d values differ%n", bad == 0 ? "PASS" : "FAIL", sats, bad, count);
    }

    static final List<OrbitParamsType> SETS = List.of(OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL);

    static List<Case> inElements() {
        List<Case> all = new ArrayList<>();
        for (OrbitParamsType type : SETS) for (PositionAngleType angle : PositionAngleType.values()) all.add(new Case("elements, two-body, mu", 0, type, angle));
        for (OrbitParamsType type : SETS) all.add(new Case("elements, Moon, Sun, relativity, sunlight, Harris-Priester drag, thrust, mu, Cd, Cr", 8, type, PositionAngleType.values()[SETS.indexOf(type)]));
        return all;
    }

    /** Conversions of covariances between all variables and local orbital frames, with and without propagation. */
    static void covariances(int n) {
        List<RustCovariance.Representation> kinds = new ArrayList<>();
        kinds.add(new RustCovariance.Representation(OrbitParamsType.CARTESIAN, PositionAngleType.TRUE));
        for (OrbitParamsType type : SETS) for (PositionAngleType angle : PositionAngleType.values()) kinds.add(new RustCovariance.Representation(type, angle));
        int variables = kinds.size();
        for (LOFType frame : LOFType.values()) kinds.add(new RustCovariance.Representation(frame));
        SplittableRandom r = Seeds.random(8);
        double mu = Constants.EIGEN5C_EARTH_MU;
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        List<CartesianOrbit> orbits = new ArrayList<>();
        RealMatrix[] given = new RealMatrix[n], steps = new RealMatrix[n];
        for (int i = 0; i < n; i++) {
            CartesianOrbit o = PropagationParity.orbit(r, date, mu);
            if (i % 5 == 0) o = new CartesianOrbit(new KeplerianOrbit(-2e7 * (1 + r.nextDouble()), 1.3 + r.nextDouble(), 0.1 + 2.9 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), r.nextDouble() - 0.5,
                PositionAngleType.TRUE, ManeuverParity.GCRF, date, mu));
            // exactly on the x axis, or in the equator
            Vector3D p = o.getPosition(), v = o.getVelocity();
            if (i % 40 == 7 || i % 40 == 8) o = new CartesianOrbit(new PVCoordinates(new Vector3D(p.getNorm(), 0, 0), new Vector3D(0, v.getNorm() * 0.6, v.getNorm() * 0.8)), ManeuverParity.GCRF, date, mu);
            if (i % 40 == 17 || i % 40 == 18) o = new CartesianOrbit(new PVCoordinates(new Vector3D(p.getX(), p.getY(), 0), new Vector3D(v.getX(), v.getY(), 0)), ManeuverParity.GCRF, date, mu);
            // a known acceleration turns the local orbital frames
            if (i % 2 == 0) o = new CartesianOrbit(new TimeStampedPVCoordinates(date, o.getPosition(), o.getVelocity(), o.getPVCoordinates().getAcceleration().add(ManeuverParity.vector(r).scalarMultiply(1e-3))), o.getFrame(), mu);
            orbits.add(o);
            double[][] m = new double[6][6], t = new double[6][6];
            for (int j = 0; j < 36; j++) { m[j / 6][j % 6] = r.nextDouble() - 0.5; t[j / 6][j % 6] = r.nextDouble() - 0.5; }
            RealMatrix root = new org.hipparchus.linear.Array2DRowRealMatrix(m);
            given[i] = root.multiplyTransposed(root);
            steps[i] = new org.hipparchus.linear.Array2DRowRealMatrix(t);
        }
        // without an acceleration, Rust takes that of two bodies as Orekit's orbits do
        List<PVCoordinates> places = new ArrayList<>(orbits.stream().map(Orbit::getPVCoordinates).toList());
        for (int i = 1; i < n; i += 4) places.set(i, new PVCoordinates(places.get(i).getPosition(), places.get(i).getVelocity()));
        long[] bad = new long[2], count = new long[2];
        int refused = 0;
        for (int from = 0; from < kinds.size(); from++) for (int to = 0; to < kinds.size(); to++) {
            // each kind against the variables, and each local frame against a few others
            if (from >= variables && to >= variables && (from + to) % 4 != 0) continue;
            var a = kinds.get(from);
            var b = kinds.get(to);
            boolean step = (from + to) % 2 == 0;
            RealMatrix[] got = RustCovariance.convert(places, mu, a, b, step ? steps : null, given);
            for (int i = 0; i < n; i++) {
                RealMatrix start = step ? steps[i].multiply(given[i].multiplyTransposed(steps[i])) : given[i], want = null;
                Orbit o = orbits.get(i);
                try {
                    var c = a.frame() == null ? new StateCovariance(start, date, o.getFrame(), a.type(), a.angle()) : new StateCovariance(start, date, a.frame());
                    if (b.frame() != null) c = c.changeCovarianceFrame(o, b.frame());
                    else c = (a.frame() == null ? c : c.changeCovarianceFrame(o, o.getFrame())).changeCovarianceType(o, b.type(), b.angle());
                    want = c.getMatrix();
                } catch (RuntimeException e) { refused++; }
                int kind = from >= variables || to >= variables ? 1 : 0;
                for (int j = 0; j < 36; j++) {
                    double x = want == null ? Double.NaN : want.getEntry(j / 6, j % 6), y = got[i].getEntry(j / 6, j % 6);
                    count[kind]++;
                    if (differ(x, y)) bad[kind]++;
                }
            }
        }
        failures += bad[0] + bad[1];
        System.out.printf("%-4s covariances: %,d of %,d values between variables and %,d of %,d with local orbital frames differ, %,d matrices refused by both%n", bad[0] + bad[1] == 0 ? "PASS" : "FAIL", bad[0], count[0], bad[1], count[1], refused);
    }

    static final List<Case> CASES = List.of(
        new Case("two-body, mu", 0), new Case("gravity alone, mu", 8), new Case("gravity alone", 36), new Case("near the Moon", 0), new Case("near the Moon, Sun", 8), new Case("relativity in a strong field, mu", 0),
        new Case("epoch near the Moon", 0), new Case("epoch near the Moon, Sun, mu", 8), new Case("epoch, Moon, Sun, sunlight, thrust, mu, Cr", 4), new Case("epoch, Moon, sunlight in elements", 0, OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN),
        new Case("solid tides, mu", 2), new Case("ocean tides, mu", 2), new Case("Harris-Priester drag of a balloon, Cd", 0), new Case("Harris-Priester drag", 8), new Case("NRLMSISE-00 drag of a balloon, Cd", 8),
        new Case("sunlight on a balloon, Cr", 0), new Case("sunlight", 8), new Case("thrust", 0), new Case("thrust, mu", 8), new Case("thrust, impulses, sunlight, Cr", 8),
        new Case("Moon, Sun, relativity, sunlight, NRLMSISE-00 drag, solid and ocean tides, thrust, mu, Cd, Cr", 12));

    public static void main(String[] args) throws Exception {
        String only = args.length > 0 ? args[0] : "";
        int sats = args.length > 1 ? Integer.parseInt(args[1]) : 24;
        try (World w = new World()) {
            if ("covariances".contains(only)) { covariances(200); propagated(w, 24); }
            for (Case c : inElements()) if (c.name.contains(only)) compare(w, c, sats, c.name.length() > 30 ? 20000 : 50000);
            for (Case c : CASES) if (c.name.contains(only)) compare(w, c, sats, c.name.length() > 60 ? 20000 : 50000);
            // moving the start also turns the Earth, which these derivatives leave out: they are compared where only the bodies matter
            for (Case c : CASES) if (("differences " + c.name).contains(only) && !c.has("impulses") && !(c.has("epoch") && (c.degree > 0 || c.has("sunlight")))) {
                // the steps are chosen for the orbit alone, which leaves larger errors in the derivatives where a force changes fast
                differences(w, c, 4, 10000, c.has("balloon") ? 1e-3 : 1e-4);
            }
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
