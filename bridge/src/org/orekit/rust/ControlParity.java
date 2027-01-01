package org.orekit.rust;

import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.*;
import org.orekit.control.heuristics.lambert.*;
import org.orekit.control.indirect.adjoint.*;
import org.orekit.control.indirect.adjoint.cost.*;
import org.orekit.control.indirect.shooting.*;
import org.orekit.control.indirect.shooting.boundary.*;
import org.orekit.control.indirect.shooting.propagation.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.RustControl.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares optimal control with Orekit, bit for bit: the equations of the adjoint variables and the Hamiltonian, paths flown with them, the search for
 * those that lead to a wanted state, and corrected Lambert transfers; for every cost, with and without loss of mass, forward and backward.
 */
public final class ControlParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final String NAME = "adjoint";
    static final int SAMPLES = 6;
    static long failures = 0;

    /** Forces: other bodies, and the axis of J2 (0 for none, 1 for z of GCRF, 2 for that of the Earth). */
    record Forces(Set<RustEphemeris.Body> bodies, int axis) {
        @Override public String toString() { return (bodies.isEmpty() ? "two-body" : bodies.toString()) + (axis == 0 ? "" : axis == 1 ? ", J2" : ", J2 of the turning Earth"); }
    }
    static final List<Forces> FORCES = List.of(new Forces(Set.of(), 0), new Forces(EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN), 0), new Forces(Set.of(), 1),
        new Forces(EnumSet.of(RustEphemeris.Body.JUPITER, RustEphemeris.Body.MOON, RustEphemeris.Body.SUN), 2));

    /** Everything both sides need. */
    static final class World implements AutoCloseable {
        final RustContext ctx = new RustContext(Setup.orekitData());
        final AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        final Frame itrf = new TidesParity.Exact(false).itrf;
        final RustEphemeris planets = new RustEphemeris(Setup.ephemeris(java.nio.file.Path.of(System.getProperty("orekit.data"))), Set.of(RustEphemeris.Body.SUN, RustEphemeris.Body.JUPITER),
            date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400));

        World() throws Exception { }

        @Override public void close() { planets.close(); ctx.close(); }
    }

    static CelestialBody body(RustEphemeris.Body b) {
        return switch (b) { case MOON -> CelestialBodyFactory.getMoon(); case SUN -> CelestialBodyFactory.getSun(); case JUPITER -> CelestialBodyFactory.getJupiter(); default -> throw new IllegalArgumentException(); };
    }

    /** One problem as Orekit describes it, next to the settings of the other side. */
    record Setting(World w, Forces f, Settings rust) {
        List<ForceModel> models() {
            List<ForceModel> all = new ArrayList<>();
            for (var b : f.bodies) all.add(new ThirdBodyAttraction(body(b)));
            if (f.axis > 0) all.add(new J2OnlyPerturbation(rust.mu(), PartialsParity.RADIUS, rust.oblateness().j2(), f.axis == 1 ? GCRF : w.itrf));
            all.add(new NewtonianAttraction(rust.mu()));
            return all;
        }

        CartesianAdjointEquationTerm[] terms() {
            List<CartesianAdjointEquationTerm> all = new ArrayList<>();
            for (var b : f.bodies) all.add(new CartesianAdjointThirdBodyTerm(body(b).getGM(), body(b)));
            if (f.axis > 0) all.add(new CartesianAdjointJ2Term(rust.mu(), PartialsParity.RADIUS, rust.oblateness().j2(), f.axis == 1 ? GCRF : w.itrf));
            all.add(new CartesianAdjointKeplerianTerm(rust.mu()));
            return all.toArray(new CartesianAdjointEquationTerm[0]);
        }

        CartesianAdjointDynamicsProvider provider() { return provider(terms()); }

        CartesianAdjointDynamicsProvider provider(CartesianAdjointEquationTerm[] terms) {
            double q = rust.massFlowRateFactor(), most = rust.cost().thrust(), epsilon = rust.cost().epsilon();
            EventDetectionSettings events = rust.detection();
            return switch (rust.cost().kind()) {
                case FLIGHT_DURATION -> CartesianAdjointDynamicsProviderFactory.buildFlightDurationProvider(NAME, q, most, terms);
                case UNBOUNDED_ENERGY_NEGLECTING_MASS -> CartesianAdjointDynamicsProviderFactory.buildUnboundedEnergyProviderNeglectingMass(NAME, terms);
                case UNBOUNDED_ENERGY -> CartesianAdjointDynamicsProviderFactory.buildUnboundedEnergyProvider(NAME, q, events, terms);
                case BOUNDED_ENERGY -> CartesianAdjointDynamicsProviderFactory.buildBoundedEnergyProvider(NAME, q, most, events, terms);
                case FUEL -> CartesianAdjointDynamicsProviderFactory.buildBoundedFuelCostProvider(NAME, q, most, events, terms);
                case QUADRATIC_PENALTY_FUEL -> CartesianAdjointDynamicsProviderFactory.buildQuadraticPenaltyFuelCostProvider(NAME, q, most, epsilon, events, terms);
                case LOGARITHMIC_BARRIER_FUEL -> CartesianAdjointDynamicsProviderFactory.buildLogarithmicBarrierFuelCostProvider(NAME, q, most, epsilon, terms);
            };
        }

        double[] adjoint(double[] state) { return Arrays.copyOfRange(state, 7, 7 + provider().getDimension()); }

        NewtonFixedBoundaryCartesianSingleShooting shooting(Problem p, PVCoordinates target, Search how) {
            var integration = ShootingIntegrationSettingsFactory.getDormandPrince853IntegratorSettings(rust.minStep(), rust.maxStep(), ToleranceProvider.getDefaultToleranceProvider(p.accuracy));
            var settings = new ShootingPropagationSettings(models(), provider(), GCRF, integration, new org.orekit.attitudes.FrameAlignedProvider(GCRF));
            var checker = new NormBasedCartesianConditionChecker(how.maxIterations(), how.tolerances()[0], how.tolerances()[1]);
            var shooting = new NewtonFixedBoundaryCartesianSingleShooting(settings,
                new FixedTimeBoundaryOrbits(p.orbit, new CartesianOrbit(new TimeStampedPVCoordinates(p.end, target), GCRF, rust.mu())), checker);
            shooting.setToleranceMassAdjoint(how.tolerances()[2]);
            shooting.setScalePositionDefects(how.defects()[0]);
            shooting.setScaleVelocityDefects(how.defects()[1]);
            shooting.setSingularityThreshold(how.singular());
            shooting.setStepFactor(how.stepFactor());
            return shooting;
        }
    }

    static Settings settings(World w, Forces f, Kind kind, SplittableRandom r, boolean massless) {
        // kinds without the kind of a rate of flow that fits them take 0
        double thrust = 0.05 + 2 * r.nextDouble(), epsilon = switch (r.nextInt(6)) { case 0 -> 1; case 1 -> 1e-3 * r.nextDouble(); default -> r.nextDouble(); };
        double flow = massless || kind == Kind.UNBOUNDED_ENERGY_NEGLECTING_MASS ? 0 : (r.nextInt(4) == 0 ? -1 : 1) / (Constants.G0_STANDARD_GRAVITY * (200 + 3000 * r.nextDouble()));
        // as an acceleration
        if (kind == Kind.FLIGHT_DURATION) thrust *= 1e-3;
        return new Settings(Constants.EIGEN5C_EARTH_MU * (1 + 0.1 * r.nextDouble()), w.planets, f.bodies, f.axis == 0 ? null : new Oblateness(1e-3 * (1 + r.nextDouble()), PartialsParity.RADIUS, f.axis == 2), new Cost(kind, thrust, epsilon), flow,
            r.nextBoolean() ? EventDetectionSettings.getDefaultEventDetectionSettings() : new EventDetectionSettings(60 + 500 * r.nextDouble(), 1e-3 * r.nextDouble() + 1e-9, 50), 0.001, 1000, 4);
    }

    record Problem(CartesianOrbit orbit, double[] state, AbsoluteDate end, double accuracy) {
        Job job() { return new Job(orbit.getDate(), state, ToleranceProvider.getDefaultToleranceProvider(accuracy).getTolerances(orbit, OrbitParamsType.CARTESIAN), end); }
    }

    /** Adjoint variables for which the thrust is neither always off nor always full. */
    static Problem draw(World w, Settings s, SplittableRandom r, int i, double longest) {
        CartesianOrbit o = PropagationParity.orbit(r, w.date.shiftedBy(r.nextDouble() * 1e6), s.mu());
        double mass = 100 + 2000 * r.nextDouble();
        double size = switch (s.cost().kind()) {
            case FLIGHT_DURATION -> 100;
            case UNBOUNDED_ENERGY_NEGLECTING_MASS -> 2e-3;
            case UNBOUNDED_ENERGY, BOUNDED_ENERGY -> mass * s.cost().thrust();
            default -> 2 * mass;
        };
        double rate = Math.sqrt(s.mu() / Math.pow(o.getPosition().getNorm(), 3));
        Vector3D v = ManeuverParity.vector(r).scalarMultiply(size), p = ManeuverParity.vector(r).scalarMultiply(size * rate);
        double[] state = Arrays.copyOf(PropagationParity.values(o.getPVCoordinates()), 14);
        state[6] = mass;
        System.arraycopy(p.toArray(), 0, state, 7, 3);
        System.arraycopy(v.toArray(), 0, state, 10, 3);
        if (s.massFlowRateFactor() != 0) state[13] = (r.nextDouble() - 0.5) * size / mass / Math.abs(s.massFlowRateFactor()) * (i % 2 == 0 ? 4 : 1e-2);
        return new Problem(o, state, o.getDate().shiftedBy((i % 3 == 0 ? -1 : 1) * r.nextDouble() * longest), i % 2 == 0 ? 0.01 : 10);
    }

    /** Makes the thrust of least fuel start or stop some time after the start, in the direction of the propagation. */
    static void switchSoon(double[] y, double q, double time) {
        double n = Math.sqrt(y[10] * y[10] + y[11] * y[11] + y[12] * y[12]), m = y[6], rate = -(y[7] * y[10] + y[8] * y[11] + y[9] * y[12]) / n / m;
        double size = m * (1 + Math.abs(q) * y[13] - rate * time) / n;
        if (size > 0) for (int j = 10; j < 13; j++) y[j] *= size;
    }

    static double[] values(SpacecraftState s) {
        double[] v = Arrays.copyOf(PropagationParity.values(s.getPVCoordinates()), 14), a = s.getAdditionalState(NAME);
        v[6] = s.getMass();
        System.arraycopy(a, 0, v, 7, a.length);
        return v;
    }

    static boolean differ(double x, double y) { return Double.doubleToLongBits(x) != Double.doubleToLongBits(y); }
    static int differ(double[] x, double[] y) { return x.length != y.length ? Math.max(x.length, y.length) : (int) IntStream.range(0, x.length).filter(i -> differ(x[i], y[i])).count(); }
    static double[] none() { double[] v = new double[14]; Arrays.fill(v, Double.NaN); return v; }

    static void report(String what, long bad, String text, Object... values) {
        failures += bad;
        System.out.printf("%-4s %s: %s; %,d differ%n", bad == 0 ? "PASS" : "FAIL", what, text.formatted(values), bad);
    }

    /** All rates of change, the Hamiltonian, the cost and the functions that tell when the control changes. */
    static void equations(World w, Kind kind, int n) {
        SplittableRandom r = Seeds.random(kind.ordinal());
        long bad = 0, count = 0, thrusting = 0;
        for (int i = 0; i < 32; i++) {
            Settings drawn = settings(w, FORCES.get(i % 4), kind, r, i % 8 > 3);
            // a penalty without weight, with and without the mass: a barrier then gives 0 / 0 where the engine should be off
            Setting s = new Setting(w, FORCES.get(i % 4), i == 27 || i == 31 ? drawn.with(new Cost(kind, drawn.cost().thrust(), 0)) : drawn);
            List<Problem> all = IntStream.range(0, n).mapToObj(k -> draw(w, s.rust, r, k, 1)).toList();
            List<Rates> got = RustControl.rates(w.ctx, s.rust, all.stream().map(p -> p.orbit.getDate()).toList(), all.stream().map(p -> p.state).toList());
            var provider = s.provider().buildAdditionalDerivativesProvider();
            var cost = provider.getCost();
            List<EventDetector> detectors = cost.getEventDetectors().toList();
            for (int k = 0; k < n; k++) {
                Problem p = all.get(k);
                double[] adjoint = s.adjoint(p.state), want = new double[14];
                SpacecraftState state = new SpacecraftState(p.orbit).withMass(p.state[6]).addAdditionalData(NAME, adjoint);
                var push = provider.combinedDerivatives(state);
                System.arraycopy(p.state, 3, want, 0, 3);
                Vector3D a = Vector3D.ZERO;
                List<ForceModel> models = s.models();
                for (ForceModel m : models.subList(0, models.size() - 1)) a = a.add(m.acceleration(state, m.getParameters()));
                double r2 = p.orbit.getPosition().getNorm2Sq();
                a = a.add(p.orbit.getPosition().scalarMultiply(-s.rust.mu() / (r2 * Math.sqrt(r2))));
                double[] main = push.getMainStateDerivativesIncrements(), sum = a.toArray();
                for (int j = 0; j < 3; j++) want[3 + j] = sum[j] + main[3 + j];
                want[6] = 0 + main[6];
                System.arraycopy(push.getAdditionalDerivatives(), 0, want, 7, adjoint.length);
                if (main[3] != 0) thrusting++;
                // the Hamiltonian of Orekit's provider takes the adjoint variables for the state
                double h = adjoint[0] * p.state[3] + adjoint[1] * p.state[4] + adjoint[2] * p.state[5];
                for (var term : s.terms()) h += term.getHamiltonianContribution(state.getDate(), p.state, adjoint, GCRF);
                if (adjoint.length != 6) h -= adjoint[6] * cost.getMassFlowRateFactor() * cost.getThrustAccelerationVector(adjoint, p.state[6]).getNorm() * p.state[6];
                double running = cost.getHamiltonianContribution(adjoint, p.state[6]);
                double[] more = {h + running, -running}, switches = detectors.stream().mapToDouble(d -> d.getEventFunction().value(state)).toArray();
                Rates g = got.get(k);
                if (VERBOSE) for (int j = 0; j < 14; j++) if (differ(want[j], g.rates()[j])) System.out.println("  " + FORCES.get(i % 4) + " " + i + " " + k + " [" + j + "] " + want[j] + " " + g.rates()[j]);
                if (VERBOSE && differ(more, new double[] {g.hamiltonian(), g.cost()}) > 0) System.out.println("  " + FORCES.get(i % 4) + " " + i + " " + k + Arrays.toString(more) + " " + g.hamiltonian() + " " + g.cost());
                bad += differ(want, g.rates()) + differ(more, new double[] {g.hamiltonian(), g.cost()}) + differ(switches, g.switches());
                count += 16 + switches.length;
            }
        }
        report("equations, " + kind, bad, "%,d values, thrust in %,d of %,d states", count, thrusting, 32L * n);
    }

    /** Paths with the states at dates in between. */
    static void paths(World w, Kind kind, int n, double longest) {
        SplittableRandom r = Seeds.random(100 + kind.ordinal());
        long bad = 0, count = 0;
        var refused = new AtomicInteger();
        var switches = new AtomicInteger();
        for (int i = 0; i < 8; i++) {
            Setting s = new Setting(w, FORCES.get(i % 4), settings(w, FORCES.get(i % 4), kind, r, i > 3));
            List<Problem> all = IntStream.range(0, n).mapToObj(k -> draw(w, s.rust, r, k, longest)).toList();
            List<List<AbsoluteDate>> dates = all.stream().map(p -> r.doubles(SAMPLES).sorted().mapToObj(x -> p.orbit.getDate().shiftedBy(x * p.end.durationFrom(p.orbit.getDate()))).toList()).toList();
            var reasons = new RustErrors.Reasons();
            double[][][] want = IntStream.range(0, n).parallel().mapToObj(k -> {
                Problem p = all.get(k);
                double[][] rows = new double[SAMPLES + 1][];
                try {
                    NumericalPropagator java = s.shooting(p, p.orbit.getPVCoordinates(), Search.of(1, 1, 1)).buildPropagator(s.adjoint(p.state), p.state[6]);
                    var logger = new EventsLogger();
                    s.provider().buildAdditionalDerivativesProvider().getCost().getEventDetectors().forEach(d -> java.addEventDetector(logger.monitorDetector(d)));
                    var generator = java.getEphemerisGenerator();
                    rows[0] = values(java.propagate(p.end));
                    var ephemeris = generator.getGeneratedEphemeris();
                    for (int j = 0; j < SAMPLES; j++) rows[j + 1] = values(ephemeris.propagate(dates.get(k).get(j)));
                    switches.addAndGet(logger.getLoggedEvents().size());
                } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) {
                    refused.incrementAndGet();
                    reasons.add(k, e);
                    Arrays.setAll(rows, j -> none());
                }
                return rows;
            }).toArray(double[][][]::new);
            List<RustControl.Path> together = RustControl.propagate(w.ctx, s.rust, all.stream().map(Problem::job).toList(), List.of());
            bad += reasons.compare("path, " + kind + " " + i, w.ctx);
            for (int k = 0; k < n; k++) {
                var got = RustControl.propagate(w.ctx, s.rust, List.of(all.get(k).job()), dates.get(k)).getFirst();
                bad += differ(want[k][0], got.last()) + differ(want[k][0], together.get(k).last());
                for (int j = 0; j < SAMPLES; j++) bad += differ(want[k][j + 1], got.sampled()[j]);
                count += 14 * (SAMPLES + 2);
            }
        }
        report("paths, " + kind, bad + (refused.get() > 4 * n ? 1 : 0), "%,d values, %d changes of the control, %d of %d paths refused by both", count, switches.get(), refused.get(), 8 * n);
    }

    /** Searches that start near and far from a solution. */
    static void shooting(World w, Kind kind, int n, double longest) {
        SplittableRandom r = Seeds.random(200 + kind.ordinal());
        long bad = 0, count = 0;
        int refused = 0, reached = 0, turns = 0;
        long tries = 0;
        for (int i = 0; i < 8; i++) {
            Setting s = new Setting(w, FORCES.get(i % 4), settings(w, FORCES.get(i % 4), kind, r, i > 3));
            boolean massless = s.rust.massFlowRateFactor() == 0;
            double[] scales = i % 2 == 0 ? new double[] {1, 1, 1, 1, 1, 1, 1} : IntStream.range(0, 7).mapToDouble(k -> Math.pow(10, 2 - 4 * r.nextDouble())).toArray();
            // one of them ends right after the first path
            Search how = new Search(new double[] {10, 0.01, i % 4 < 2 ? 1e-10 : 1e3}, Math.min(2 + r.nextInt(7), i == 4 ? 2 : 9), scales, i % 2 == 0 ? new double[] {1, 1} : new double[] {1e4, 10}, i % 3 == 0 ? 1 : 0.5 + r.nextDouble(), i % 2 == 0 ? 1e-11 : 0);
            List<Problem> found = IntStream.range(0, n).mapToObj(k -> draw(w, s.rust, r, k, longest)).toList(), guesses = new ArrayList<>();
            List<PVCoordinates> targets = new ArrayList<>();
            List<RustControl.Path> flown = RustControl.propagate(w.ctx, s.rust, found.stream().map(Problem::job).toList(), List.of());
            for (int k = 0; k < n; k++) {
                Problem p = found.get(k);
                double[] end = flown.get(k).last(), guess = p.state.clone();
                double miss = k % 7 == 0 ? 0 : Math.pow(10, -5 * r.nextDouble());
                for (int j = 7; j < 14; j++) guess[j] *= 1 + miss * (r.nextDouble() - 0.5);
                if (Double.isNaN(end[0])) end = p.state;
                // mostly within the first step
                if (kind == Kind.FUEL && k % 3 == 1) switchSoon(guess, s.rust.massFlowRateFactor(), Math.copySign(0.05 * r.nextDouble(), p.end.durationFrom(p.orbit.getDate())));
                CartesianOrbit from = p.orbit;
                // Orekit gives the start back with another sign of zero once it has tried another one; some of these searches lead to numbers beyond all bounds
                if (k == 5) { guess[5] = -0.0; from = new CartesianOrbit(new PVCoordinates(p.orbit.getPosition(), new Vector3D(guess[3], guess[4], guess[5])), GCRF, p.orbit.getDate(), s.rust.mu()); }
                // in the plane z = 0, also with another sign, which stays so to the end if the path goes back
                AbsoluteDate until = p.end;
                if (k == 4) {
                    guess[2] = guess[5] = -0.0;
                    guess[9] = guess[12] = 0;
                    until = p.orbit.getDate().shiftedBy(-Math.abs(p.end.durationFrom(p.orbit.getDate())));
                    from = new CartesianOrbit(new PVCoordinates(new Vector3D(guess[0], guess[1], guess[2]), new Vector3D(guess[3], guess[4], guess[5])), GCRF, p.orbit.getDate(), s.rust.mu());
                }
                guesses.add(new Problem(from, guess, until, p.accuracy));
                targets.add(new PVCoordinates(new Vector3D(end[0], end[1], end[2]), new Vector3D(end[3], end[4], end[5])));
            }
            var reasons = new RustErrors.Reasons();
            Shot[] want = IntStream.range(0, n).parallel().mapToObj(k -> {
                Problem p = guesses.get(k);
                try {
                    var shot = s.shooting(p, targets.get(k), how).solve(p.state[6], s.adjoint(p.state), massless ? Arrays.copyOf(scales, 6) : scales);
                    return new Shot(false, shot.isConverged(), shot.getIterationCount(), values(shot.getInitialState()), values(shot.getTerminalState()));
                } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) { reasons.add(k, e); return new Shot(true, false, 0, none(), none()); }
            }).toArray(Shot[]::new);
            List<Shot> got = RustControl.shoot(w.ctx, s.rust, how, guesses.stream().map(Problem::job).toList(), targets);
            bad += reasons.compare("shooting, " + kind + " " + i, w.ctx);
            for (int k = 0; k < n; k++) {
                Shot x = want[k], y = got.get(k);
                if (x.failed()) refused++; else tries += x.iterations();
                if (x.converged()) { reached++; turns += x.iterations(); }
                int wrong = differ(x.start(), y.start()) + differ(x.end(), y.end()) + (x.failed() != y.failed() || x.converged() != y.converged() || x.iterations() != y.iterations() ? 1 : 0);
                if (wrong > 0 && VERBOSE) System.out.println("  " + FORCES.get(i % 4) + " " + i + " " + k + "\n   " + text(x) + "\n   " + text(y));
                bad += wrong;
                count += 29;
            }
        }
        report("shooting, " + kind, bad + (refused > 4 * n ? 1 : 0), "%,d values, %d of %d searches successful after %.1f iterations, %d iterations in all, %d refused by both", count, reached, 8 * n, turns / Math.max(1.0, reached), tries, refused);
    }
    static String text(Shot s) { return s.failed() + " " + s.converged() + " " + s.iterations() + " " + Arrays.toString(s.start()) + " " + Arrays.toString(s.end()); }
    static final boolean VERBOSE = Boolean.getBoolean("verbose");

    /** Lambert transfers corrected for a gravity field and other bodies. */
    static void lambert(World w, OrbitParamsType type, int n) throws Exception {
        SplittableRandom r = Seeds.random(300 + type.ordinal());
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, w.date);
        double mu = field.getMu();
        long bad = 0, count = 0;
        int refused = 0, missed = 0, turns = 0;
        try (RustGravity gravity = new RustGravity(field, w.date)) {
            for (PositionAngleType angle : type == OrbitParamsType.CARTESIAN ? Collections.nCopies(3, PositionAngleType.TRUE).toArray(PositionAngleType[]::new) : PositionAngleType.values()) {
                List<CartesianOrbit> starts = new ArrayList<>();
                List<Vector3D> targets = new ArrayList<>(), guesses = new ArrayList<>();
                List<RustPropagation.Job> jobs = new ArrayList<>();
                int most = 2 + r.nextInt(6);
                double accuracy = r.nextBoolean() ? 1e-4 : 1;
                for (int i = 0; i < n; i++) {
                    CartesianOrbit o = PropagationParity.orbit(r, w.date.shiftedBy(r.nextDouble() * 1e6), mu);
                    double span = (i % 3 == 0 ? -1 : 1) * o.getKeplerianPeriod() * (i % 10 == 0 ? 3 : 0.9) * r.nextDouble(), off = i % 5 == 0 ? 500 : 5;
                    AbsoluteDate end = o.getDate().shiftedBy(span);
                    targets.add(o.shiftedBy(span).getPosition().add(ManeuverParity.vector(r).scalarMultiply(1e4)));
                    guesses.add(o.getVelocity().add(ManeuverParity.vector(r).scalarMultiply(off)));
                    starts.add(o);
                    var guess = new CartesianOrbit(new PVCoordinates(o.getPosition(), guesses.get(i)), GCRF, o.getDate(), mu);
                    jobs.add(new RustPropagation.Job(o.getDate(), guess.getPVCoordinates(), 500, ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(o, type, angle), end));
                }
                var reasons = new RustErrors.Reasons();
                Corrected[] want = IntStream.range(0, n).parallel().mapToObj(i -> {
                    try {
                        CartesianOrbit o = starts.get(i);
                        var java = PropagationParity.java(o, jobs.get(i).tolerances(), w.itrf, field, new ThirdBodyAttraction(CelestialBodyFactory.getMoon()));
                        java.setOrbitParamsType(type);
                        java.setPositionAngleType(angle);
                        var corrector = new LambertDifferentialCorrector(new LambertBoundaryConditions(o.getDate(), o.getPosition(), jobs.get(i).end(), targets.get(i), GCRF));
                        corrector.setInitialMass(500);
                        corrector.setPositionTolerance(accuracy);
                        corrector.setMaxIter(most);
                        var v = corrector.solve(java, guesses.get(i));
                        return v == null ? new Corrected(false, null, null, most) : new Corrected(false, v.getInitialVelocity(), v.getTerminalVelocity(), corrector.getCurrentIter());
                    } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) { reasons.add(i, e); return Corrected.FAILED; }
                }).toArray(Corrected[]::new);
                var set = RustPropagation.Settings.of(gravity, mu, false, 4);
                set = new RustPropagation.Settings(gravity, w.planets, Set.of(RustEphemeris.Body.MOON), false, null, 4, mu, set.radius(), set.flattening(), 0.001, 1000, false, 4).integrating(type, angle, false);
                List<Corrected> got = RustControl.correct(w.ctx, set, jobs, targets, new RustControl.Correcting(accuracy, org.hipparchus.util.Precision.EPSILON, most));
                bad += reasons.compare("Lambert, " + type + " " + angle, w.ctx);
                for (int i = 0; i < n; i++) {
                    Corrected x = want[i], y = got.get(i);
                    if (x.failed()) refused++; else if (x.initial() == null) missed++; else turns += x.iterations();
                    int wrong = x.failed() != y.failed() || x.iterations() != y.iterations() || (x.initial() == null) != (y.initial() == null) ? 7
                        : x.initial() == null ? 0 : differ(x.initial().toArray(), y.initial().toArray()) + differ(x.terminal().toArray(), y.terminal().toArray());
                    if (wrong > 0 && VERBOSE) System.out.println("  " + angle + " " + i + "\n   " + x + "\n   " + y);
                    bad += wrong;
                    count += 7;
                }
            }
        }
        long all = count / 7;
        report("Lambert, " + type, bad + (all >= 50 && refused + missed > all * 2 / 3 ? 1 : 0), "%,d values, %d of %d transfers found after %.1f corrections, %d refused by both", count, all - refused - missed, all,
            turns / Math.max(1.0, all - refused - missed), refused);
    }

    static void speed(World w) {
        SplittableRandom r = Seeds.random(9);
        Settings base = settings(w, FORCES.get(1), Kind.FUEL, r, false);
        Setting s = new Setting(w, FORCES.get(1), new Settings(base.mu(), base.ephemeris(), base.bodies(), null, base.cost(), base.massFlowRateFactor(), base.detection(), 0.001, 1000, 1));
        Search how = Search.of(10, 0.01, 6);
        List<Problem> all = IntStream.range(0, 40).mapToObj(k -> draw(w, s.rust, r, k, 10000)).toList();
        List<PVCoordinates> targets = all.stream().<PVCoordinates>map(p -> p.orbit.shiftedBy(p.end.durationFrom(p.orbit.getDate())).getPVCoordinates()).toList();
        double[] best = {1e9, 1e9};
        for (int turn = 0; turn < 4; turn++) {
            long t = System.nanoTime();
            for (int k = 0; k < all.size(); k++) try { s.shooting(all.get(k), targets.get(k), how).solve(all.get(k).state[6], s.adjoint(all.get(k).state)); } catch (RuntimeException e) { /* both refuse it */ }
            long u = System.nanoTime();
            RustControl.shoot(w.ctx, s.rust, how, all.stream().map(Problem::job).toList(), targets);
            best[0] = Math.min(best[0], (u - t) / 1e6 / all.size());
            best[1] = Math.min(best[1], (System.nanoTime() - u) / 1e6 / all.size());
        }
        System.out.printf("     a search with one thread: Orekit %.2f ms, Rust %.2f ms, %.1fx%n", best[0], best[1], best[0] / best[1]);
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 800;
        String only = args.length > 1 ? args[1] : "";
        try (World w = new World()) {
            for (Kind k : Kind.values()) if ("equations".contains(only)) equations(w, k, cases);
            if ("transfers".contains(only)) failures += ControlShootingParity.compare(w, Math.max(4, cases / 100), false);
            if ("frames".contains(only)) failures += ControlFrames.compare(w, Math.max(8, cases / 4), false);
            for (Kind k : Kind.values()) if ("paths".contains(only)) paths(w, k, Math.max(4, cases / 25), 20000);
            for (Kind k : Kind.values()) if ("shooting".contains(only)) shooting(w, k, Math.max(4, cases / 25), 15000);
            for (OrbitParamsType t : OrbitParamsType.values()) if ("lambert".contains(only)) lambert(w, t, Math.max(6, cases / 20));
            if ("speed".contains(only)) speed(w);
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
