package org.orekit.rust;

import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.control.indirect.adjoint.CartesianAdjointEquationTerm;
import org.orekit.control.indirect.shooting.*;
import org.orekit.control.indirect.shooting.boundary.*;
import org.orekit.control.indirect.shooting.propagation.*;
import org.orekit.propagation.ToleranceProvider;
import org.orekit.rust.ControlFrames.Pull;
import org.orekit.rust.ControlParity.*;
import org.orekit.rust.FrameTreeParity.Pair;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustControl.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static org.orekit.control.indirect.shooting.propagation.ShootingIntegrationSettingsFactory.*;
import static org.orekit.rust.ControlFrames.*;
import static org.orekit.rust.ControlParity.*;

/** Compare each intermediate state, the returned guess and the last candidate, including unsuccessful searches. */
public final class ControlShootingParity {
    private ControlShootingParity() { }

    static ShootingIntegrationSettings integration(Method method, Settings s, ToleranceProvider tolerance) {
        return switch (method) {
            case MIDPOINT -> getMidpointIntegratorSettings(s.maxStep());
            case CLASSICAL_RUNGE_KUTTA -> getClassicalRungeKuttaIntegratorSettings(s.maxStep());
            case LUTHER -> getLutherIntegratorSettings(s.maxStep());
            case DORMAND_PRINCE_54 -> getDormandPrince54IntegratorSettings(s.minStep(), s.maxStep(), tolerance);
            case DORMAND_PRINCE_853 -> getDormandPrince853IntegratorSettings(s.minStep(), s.maxStep(), tolerance);
        };
    }

    static PVCoordinates pv(double[] y) {
        return new PVCoordinates(new Vector3D(y[0], y[1], y[2]), new Vector3D(y[3], y[4], y[5]));
    }

    static Search search(SplittableRandom r, int i) {
        double[] scales = r.doubles(7, -2., 2.).map(x -> Math.pow(10, x)).toArray();
        double[] defects = {1 + r.nextDouble() * 1e4, 1 + r.nextDouble() * 10};
        int limit = switch (i % 13) { case 0 -> -2; case 1 -> 0; case 2 -> 1; case 3 -> 2; default -> 3 + r.nextInt(4); };
        double[] tolerance = {-1.e-4, -1.e-7, i % 3 == 0 ? -1.e-10 : -1.e5};
        if (i % 13 == 4) tolerance[0] = 0;
        if (i % 13 == 5) tolerance[1] = 0;
        if (i % 13 == 6) tolerance[2] = 0;
        if (i % 13 == 7) scales[1] = 0;
        if (i % 13 == 8) defects[0] = 0;
        return new Search(tolerance, limit, scales, defects, i % 2 == 0 ? 1 : -r.nextDouble(), i % 7 == 0 ? 1e-11 : 0);
    }

    static NewtonFixedBoundaryCartesianSingleShooting solver(ShootingPropagationSettings settings, AbsolutePVCoordinates start,
            AbsolutePVCoordinates end, Search search) {
        var checker = new NormBasedCartesianConditionChecker(search.maxIterations(), search.tolerances()[0], search.tolerances()[1]);
        var solver = new NewtonFixedBoundaryCartesianSingleShooting(settings, new FixedTimeCartesianBoundaryStates(start, end), checker);
        solver.setToleranceMassAdjoint(search.tolerances()[2]);
        solver.setScalePositionDefects(search.defects()[0]);
        solver.setScaleVelocityDefects(search.defects()[1]);
        solver.setStepFactor(search.stepFactor());
        solver.setSingularityThreshold(search.singular());
        return solver;
    }

    static final class Results {
        final RustContext ctx;
        int paths, refused, reached, failed, iterations;
        long bad;

        Results(RustContext ctx) { this.ctx = ctx; }

        void compare(String label, double[] want, double[] got) {
            int wrong = differ(want, got);
            if (wrong > 0 && (bad < 60 || VERBOSE)) System.out.println(label + "\n Java " + Arrays.toString(want) + "\n Rust " + Arrays.toString(got));
            bad += wrong;
        }

        void run(SplittableRandom r, String label, int i, Problem p, Transfer rust, ShootingPropagationSettings java,
                 ToleranceProvider tolerance, Pair frame, Pair from, Pair to) {
            double[] y = p.state();
            AbsoluteDate date = p.orbit().getDate();
            double duration = p.end().durationFrom(date);
            if (rust.set().cost().kind() == Kind.FUEL) switchSoon(y, rust.set().massFlowRateFactor(), duration * 0.15);
            if (i % 29 == 11) y[5] = -0.;
            if (i % 37 == 12) Arrays.fill(y, 10, 13, 0.);
            var at = new AbsolutePVCoordinates(frame.orekit(), date, pv(y));
            var job = new Job(date, y, tolerance.getTolerances(at), p.end());
            var dates = r.doubles(3).sorted().mapToObj(x -> date.shiftedBy(x * duration)).toList();
            var actual = rust.propagate(List.of(job), dates).getFirst();
            var how = search(r, i);
            int n = java.getAdjointDynamicsProvider().getDimension();
            double[] initial = Arrays.copyOfRange(y, 7, 7 + n);
            double[][] path = new double[dates.size() + 1][];
            try {
                var example = solver(java, at, new AbsolutePVCoordinates(frame.orekit(), p.end(), pv(y)), how);
                var propagator = example.buildPropagator(initial, y[6]);
                ((CartesianAdjointDynamicsProvider) java.getAdjointDynamicsProvider()).buildAdditionalDerivativesProvider().getCost().getEventDetectors().forEach(propagator::addEventDetector);
                var generator = propagator.getEphemerisGenerator();
                path[0] = values(propagator.propagate(p.end()));
                var ephemeris = generator.getGeneratedEphemeris();
                for (int j = 0; j < dates.size(); j++) path[j + 1] = values(ephemeris.propagate(dates.get(j)));
            } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) {
                if (VERBOSE) System.out.println(label + " path refused " + e);
                Arrays.setAll(path, j -> none());
                refused++;
                bad += RustErrors.Reasons.of(e).compare(label + " path", ctx);
            }
            paths++;
            compare(label + " path", path[0], actual.last());
            for (int j = 0; j < dates.size(); j++) compare(label + " sample " + j, path[j + 1], actual.sampled()[j]);

            double[] target = Double.isNaN(path[0][0]) ? y.clone() : path[0].clone();
            if (i % 4 != 0) {
                target[0] += r.nextDouble(-100, 100);
                target[4] += r.nextDouble(-0.1, 0.1);
            }
            var start = new AbsolutePVCoordinates(from.orekit(), date, pv(y));
            var end = new AbsolutePVCoordinates(to.orekit(), p.end(), new AbsolutePVCoordinates(frame.orekit(), p.end(), pv(target)).getPVCoordinates(to.orekit()));
            var input = new Job(date, y, tolerance.getTolerances(new AbsolutePVCoordinates(frame.orekit(), start.getPVCoordinates(frame.orekit()))), p.end());
            Shot want;
            RuntimeException refusal = null;
            try {
                var result = solver(java, start, end, how).solve(y[6], initial, Arrays.copyOf(how.scales(), n));
                want = new Shot(false, result.isConverged(), result.getIterationCount(), values(result.getInitialState()), values(result.getTerminalState()));
            } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) {
                if (VERBOSE) System.out.println(label + " search refused " + e);
                want = new Shot(true, false, 0, none(), none());
                refusal = e;
            }
            Shot got = rust.shoot(from.rust(), to.rust(), how, List.of(input), List.of(end.getPVCoordinates())).getFirst();
            if (refusal != null) bad += RustErrors.Reasons.of(refusal).compare(label + " search", ctx);
            if (want.failed()) failed++;
            if (want.converged()) reached++;
            iterations += want.iterations();
            if (want.failed() != got.failed() || want.converged() != got.converged() || want.iterations() != got.iterations()) {
                if (bad++ < 60 || VERBOSE) System.out.println(label + " outcome\n " + text(want) + "\n " + text(got));
            }
            compare(label + " guess", want.start(), got.start());
            compare(label + " terminal", want.end(), got.end());
        }
    }

    /** Exactly on each tolerance, on either side, and with a negative iteration limit. */
    static long boundaries(World w, RustFrameTree tree) {
        var r = Seeds.random(755);
        var s = settings(w, FORCES.getFirst(), Kind.UNBOUNDED_ENERGY, r, false);
        var provider = new Setting(w, FORCES.getFirst(), s).provider(new CartesianAdjointEquationTerm[0]);
        var tolerance = ToleranceProvider.getDefaultToleranceProvider(1.);
        var method = Method.DORMAND_PRINCE_853;
        var java = new ShootingPropagationSettings(List.of(), provider, GCRF, integration(method, s, tolerance), new FrameAlignedProvider(GCRF));
        var rust = new Transfer(tree, 0, s, List.of(), method);
        long bad = 0;
        for (int i = 0; i < 3; i++) {
            for (double limit : new double[] {Math.nextDown(1.), 1., Math.nextUp(1.)}) {
                double[] y = {7.e6, 0, 0, 0, 7000, 0, 1000, 0, 0, 0, 1, 2, 3, i == 2 ? 1 : 0};
                double[] wanted = y.clone();
                if (i != 2) wanted[i * 3] += 1;
                var start = new AbsolutePVCoordinates(GCRF, w.date, pv(y));
                var end = new AbsolutePVCoordinates(GCRF, w.date, pv(wanted));
                var how = Search.of(-limit, -limit, -1);
                how.tolerances()[2] = -limit;
                var shot = solver(java, start, end, how).solve(y[6], Arrays.copyOfRange(y, 7, 14));
                var job = new Job(w.date, y, tolerance.getTolerances(start), w.date);
                var got = rust.shoot(0, 0, how, List.of(job), List.of(pv(wanted))).getFirst();
                if (shot.isConverged() != got.converged() || got.failed() || got.iterations() != shot.getIterationCount()) bad++;
                bad += differ(values(shot.getInitialState()), got.start()) + differ(values(shot.getTerminalState()), got.end());
            }
        }
        System.out.printf("%s Cartesian and mass boundaries, 9 searches, %d differ%n", bad == 0 ? "PASS" : "FAIL", bad);
        return bad;
    }

    /** Cartesian orbits in another pseudo-inertial frame, including a different frame at the target. */
    static long orbits(World w, RustFrameTree tree, Pair frame) {
        var r = Seeds.random(756);
        var s = settings(w, FORCES.getFirst(), Kind.UNBOUNDED_ENERGY_NEGLECTING_MASS, r, true);
        var setting = new Setting(w, FORCES.getFirst(), s);
        long bad = 0;
        int count = 0;
        for (var method : Method.values()) {
            for (int k = 0; k < 4; k++) {
                Problem p = draw(w, s, r, k, 5000.);
                var initial = new org.orekit.orbits.CartesianOrbit(p.orbit().getPVCoordinates(), frame.orekit(), s.mu());
                var tolerance = ToleranceProvider.getDefaultToleranceProvider(p.accuracy());
                var java = new ShootingPropagationSettings(setting.models(), setting.provider(), frame.orekit(), integration(method, s, tolerance), new FrameAlignedProvider(frame.orekit()));
                var rust = new Transfer(tree, frame.rust(), s, List.of(Term.kepler(s.mu())), method);
                var job = new Job(initial.getDate(), p.state(), tolerance.getTolerances(initial, org.orekit.orbits.OrbitParamsType.CARTESIAN), p.end());
                var desired = initial.shiftedBy(p.end().durationFrom(initial.getDate()));
                var other = k % 2 == 0 ? frame : new Pair(GCRF, 0);
                var target = new org.orekit.orbits.CartesianOrbit(desired.getPVCoordinates(other.orekit()), other.orekit(), s.mu());
                var how = Search.of(0.01, 1.e-6, 4);
                var solver = new NewtonFixedBoundaryCartesianSingleShooting(java, new FixedTimeBoundaryOrbits(initial, target),
                    new NormBasedCartesianConditionChecker(4, 0.01, 1.e-6));
                var got = rust.shoot(frame.rust(), other.rust(), how, List.of(job), List.of(target.getPVCoordinates())).getFirst();
                try {
                    var shot = solver.solve(p.state()[6], setting.adjoint(p.state()));
                    if (shot.isConverged() != got.converged() || got.failed() || got.iterations() != shot.getIterationCount()) bad++;
                    bad += differ(values(shot.getInitialState()), got.start()) + differ(values(shot.getTerminalState()), got.end());
                } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException | org.orekit.errors.OrekitIllegalArgumentException e) {
                    if (!got.failed()) bad++;
                    bad += RustErrors.Reasons.of(e).compare("orbital boundaries " + method + " " + k, w.ctx);
                }
                count++;
            }
        }
        System.out.printf("%s orbital boundaries in other frames, %d searches, %d differ%n", bad == 0 ? "PASS" : "FAIL", count, bad);
        return bad;
    }

    static long compare(World w, int n, boolean free) {
        long bad = 0;
        try (var tree = new RustFrameTree(w.ctx)) {
            Pair earth = new Pair(GCRF, 0), moon = bodyFrame(w, tree, Center.MOON, Axes.FIXED);
            Pair lunar = bodyFrame(w, tree, Center.MOON, Axes.EQUATOR);
            Pair icrf = bodyFrame(w, tree, Center.SOLAR_SYSTEM_BARYCENTER, Axes.ICRF);
            if (!free) bad += boundaries(w, tree) + orbits(w, tree, lunar);
            for (Method method : Method.values()) {
                var r = Seeds.random((free ? 733 : 713) + method.ordinal());
                var results = new Results(w.ctx);
                for (int mask = 0; mask < (free ? 16 : 32); mask++) {
                    Pair other = FrameTreeParity.hang(r, tree, earth, w.date, "moving " + mask);
                    Pair frame = (mask & 1) == 0 ? (mask == 2 ? moon : mask % 4 == 0 ? earth : lunar) : mask % 4 == 1 ? moon : other;
                    Kind kind = Kind.values()[mask % Kind.values().length];
                    Settings s = settings(w, FORCES.getFirst(), kind, r, mask % 3 == 0);
                    s = new Settings(s.mu(), s.ephemeris(), s.bodies(), null, s.cost(), s.massFlowRateFactor(), s.detection(), s.minStep(), 20 + 80 * r.nextDouble(), 1);
                    var pulls = forces(w, tree, r, mask, mask % 3 == 0 ? icrf : earth, mask % 3 == 1 ? other : earth, s.mu());
                    var provider = new Setting(w, FORCES.getFirst(), s).provider(pulls.stream().map(Pull::term).toArray(CartesianAdjointEquationTerm[]::new));
                    var rust = new Transfer(tree, frame.rust(), s, pulls.stream().map(Pull::rust).toList(), method);
                    for (int k = 0; k < n; k++) {
                        int i = mask + k;
                        var p = draw(w, s, r, i, 600);
                        var tolerance = ToleranceProvider.getDefaultToleranceProvider(p.accuracy());
                        var settings = new ShootingPropagationSettings(pulls.stream().map(Pull::model).toList(), provider, frame.orekit(),
                            integration(method, s, tolerance), new FrameAlignedProvider(frame.orekit()));
                        String label = method + " mask " + mask + " " + kind + " " + k;
                        results.run(r, label, i, p, rust, settings, tolerance, frame, i % 9 == 5 ? earth : frame, i % 6 == 1 ? lunar : frame);
                    }
                }
                System.out.printf("%s %s %s, %d paths (%d refused), %d searches (%d converged, %d refused, %d iterations), %d differ%n",
                    results.bad == 0 ? "PASS" : "FAIL", free ? "free" : "frame", method, results.paths, results.refused,
                    results.paths, results.reached, results.failed, results.iterations, results.bad);
                bad += results.bad;
            }
        }
        return bad;
    }

    public static void main(String[] args) throws Exception {
        try (World w = new World()) {
            long bad = compare(w, args.length > 0 ? Integer.parseInt(args[0]) : 8, args.length > 1 && args[1].equals("free"));
            System.out.println("  " + RustErrors.compared());
            System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " VALUES DIFFER");
            System.exit(bad == 0 ? 0 : 1);
        }
    }
}
