package org.orekit.rust;

import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.SmoothStepFactory;
import org.hipparchus.linear.*;
import org.hipparchus.ode.nonstiff.ClassicalRungeKuttaIntegrator;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.data.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.frames.encounter.*;
import org.orekit.forces.gravity.potential.GravityFieldFactory;
import org.orekit.models.earth.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.covariance.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.DSSTZonal;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.InterpolationParity.*;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.rust.RustInterpolation.Use;
import org.orekit.rust.RustOrbitCovariances.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Covariances of orbits around any body in any frame of a tree, for the comparisons of {@link CovarianceParity} and {@link InterpolationParity}. */
final class OrbitCovariances implements AutoCloseable {
    /** Trees with this many frames, a few of them known. */
    static final int FRAMES = 9;
    final World world;
    final List<Known> earth, all;
    final List<AbsoluteDate> centers = new ArrayList<>();
    final GeoMagneticField field;
    final RustMagneticField rustField;
    private final RustMagneticField.Models models;
    private final double[] attractions;

    /** For the dates in reasons. */
    private static RustContext reasons;

    OrbitCovariances(Path data) throws Exception {
        reasons = new RustContext(data);
        TimeScale tdb = TimeScalesFactory.getTDB();
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, tdb);
        // all dates of the random navigation messages, those of Galileo up to 2047
        world = new World(data, new AbsoluteDate(1980, 1, 1, tdb), new AbsoluteDate(2048, 1, 1, tdb));
        earth = world.earth();
        all = new ArrayList<>(earth);
        all.addAll(world.bodies());
        // Orekit reads the ephemeris again for each new hundred days
        SplittableRandom r = Seeds.random(77);
        for (int i = 0; i < 6; i++) centers.add(from.shiftedBy(86400.0 * (400 + r.nextInt(12000))));
        Path files = Path.of(System.getProperty("orekit.repo"), "src/test/resources/earth");
        DataProvidersManager manager = new DataProvidersManager();
        manager.addProvider(new DirectoryCrawler(files.toFile()));
        field = new LazyLoadedGeoMagneticFields(manager).getIGRF(2012.5);
        models = new RustMagneticField.Models(files.resolve("IGRF.COF"));
        rustField = models.in(2012.5);
        attractions = new double[] {InterpolationParity.MU, InterpolationParity.MU, CelestialBodyFactory.getSun().getGM(), CelestialBodyFactory.getMoon().getGM(), CelestialBodyFactory.getMars().getGM(),
            CelestialBodyFactory.getJupiter().getGM()};
    }

    @Override public void close() { rustField.close(); models.close(); world.close(); reasons.close(); }

    /** Something that a covariance can be about, on both sides: the variables and a frame, or a local orbital frame. */
    record Subject(Frame frame, LOF lof, OrbitParamsType type, PositionAngleType angle, About rust) {
        StateCovariance covariance(RealMatrix m, AbsoluteDate date) { return lof != null ? new StateCovariance(m, date, lof) : new StateCovariance(m, date, frame, type, angle); }
        StateCovariance changed(StateCovariance c, Orbit orbit) { return lof != null ? c.changeCovarianceFrame(orbit, lof) : c.changeCovarianceFrame(orbit, frame); }
        @Override public String toString() { return lof != null ? lof.getName() + (lof instanceof LOFType ? "" : " " + System.identityHashCode(lof)) : type + " " + angle + " in " + frame + (frame.isPseudoInertial() ? "" : ", which turns"); }
    }

    /** A tree near some date, with random frames in it, and one inertial frame around a body for orbits. */
    final class Scene implements AutoCloseable {
        final SplittableRandom r;
        final AbsoluteDate date;
        final RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false));
        final List<Pair> frames = new ArrayList<>(), inertial;
        final Pair home;
        final Home around;

        Scene(SplittableRandom r) {
            this.r = r;
            date = centers.get(r.nextInt(centers.size())).shiftedBy(1e5 * (r.nextDouble() - 0.5));
            frames.add(earth.getFirst().in(tree));
            List<Known> known = r.nextInt(3) == 0 ? all : earth;
            while (frames.size() < FRAMES) frames.add(r.nextInt(3) == 0 ? known.get(r.nextInt(known.size())).in(tree) : FrameTreeParity.hang(r, tree, some(frames), date, "frame " + frames.size()));
            inertial = frames.stream().filter(p -> p.orekit().isPseudoInertial()).toList();
            home = some(inertial);
            around = new Home(home.orekit(), attractions[r.nextInt(attractions.length)]);
        }

        /** The frame of Orekit with this number in the tree; none in a local orbital frame. */
        Object known(int number) { return number == -1 ? "none" : frames.stream().filter(p -> p.rust() == number).findFirst().<Object>map(Pair::orekit).orElse("unknown"); }

        <T> T some(List<T> list) { return list.get(r.nextInt(list.size())); }

        /** The same place and velocity around a heavier body. */
        Both heavier(Orbit o, AbsoluteDate date) { return Track.both(r, o.getType(), o.getPVCoordinates(), date, false, new Home(home.orekit(), 1.001 * around.mu())); }

        /** Any frame, more often that of the orbits or another inertial one. */
        Pair frame() { return switch (r.nextInt(4)) { case 0 -> home; case 1 -> some(inertial); default -> some(frames); }; }

        Track track(int n) {
            OrbitParamsType type = InterpolationParity.TYPES[r.nextInt(4)];
            return new Track(r, date, n, type, r.nextInt(4) > 0, around);
        }

        /** Local orbital frames of every kind, and variables in any frame; seldom elements in one that turns, which Orekit refuses. */
        Subject subject(Orbit orbit) {
            if (r.nextInt(3) == 0) return local(orbit);
            Pair in = frame();
            boolean elements = r.nextInt(3) > 0 && (in.orekit().isPseudoInertial() || r.nextInt(10) == 0);
            return in(in, elements ? InterpolationParity.TYPES[1 + r.nextInt(3)] : OrbitParamsType.CARTESIAN, InterpolationParity.ANGLES[r.nextInt(3)]);
        }

        Subject in(Pair frame, OrbitParamsType type, PositionAngleType angle) { return new Subject(frame.orekit(), null, type, angle, new About(new Representation(type, angle), frame.rust(), null)); }

        Subject local(Orbit orbit) {
            Representation cartesian = new Representation(OrbitParamsType.CARTESIAN, PositionAngleType.TRUE);
            int kind = r.nextInt(8);
            if (kind < 2) {
                // now and then with the same velocity, for which there is no such frame
                PVCoordinates pv = orbit.getPVCoordinates(), other = new PVCoordinates(pv.getPosition().add(CollisionParity.vector(r, 1e3)), pv.getVelocity().add(CollisionParity.vector(r, r.nextInt(20) == 0 ? 0 : 1e2)));
                LOF lof = kind == 0 ? new DefaultEncounterLOF(other) : new ValsecchiEncounterFrame(other);
                return new Subject(null, lof, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, new About(cartesian, -1, new Encounter(kind == 1, other)));
            }
            if (kind == 2) {
                var side = RustBodyFrames.Reference.values()[r.nextInt(6)];
                Pair in = some(inertial), ground = some(frames);
                LOF lof = new LocalMagneticFieldFrame(in.orekit(), field, LocalMagneticFieldFrame.LOFBuilderVector.valueOf(side.name()), ground.orekit());
                return new Subject(null, lof, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, new About(cartesian, -1, new Magnetic(rustField, side, in.rust(), ground.rust())));
            }
            LOFType type = LOFType.values()[r.nextInt(LOFType.values().length)];
            return new Subject(null, type, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, new About(new Representation(type), -1, null));
        }

        /** Not quite symmetric, as after some conversions. */
        RealMatrix matrix(Subject about) {
            double s = Math.pow(10, 3 * r.nextDouble()), k = FastMath.cbrt(around.mu() / InterpolationParity.MU), v = about.type == OrbitParamsType.CARTESIAN ? s / 1000 : s / (7e6 * k), p = about.type == OrbitParamsType.CARTESIAN ? s : v;
            RealMatrix m = CollisionParity.matrix(r, new double[] {s, p, p, v, v, v});
            if (r.nextInt(3) > 0) m.walkInOptimizedOrder(new DefaultRealMatrixChangingVisitor() {
                @Override public double visit(int row, int column, double x) { return switch (r.nextInt(3)) { case 0 -> x; case 1 -> Math.nextUp(x); default -> Math.nextDown(x); }; }
            });
            return m;
        }

        @Override public void close() { tree.close(); }
    }

    static final double[] NONE = new double[36];
    static { Arrays.fill(NONE, Double.NaN); }

    /** A covariance of Orekit as numbers, and in words what it is about. */
    record Told(double[] numbers, String about, Frame frame, RuntimeException why) {
        static Told of(Supplier<StateCovariance> make) {
            try {
                StateCovariance c = make.get();
                double[] numbers = InterpolationParity.flat(c.getMatrix());
                return new Told(numbers, c.getLOF() != null ? "null null" : words(c.getOrbitParamsType(), c.getPositionAngleType()), c.getFrame(), null);
            } catch (RuntimeException e) { return new Told(NONE, "none", null, e); }
        }
        static String words(OrbitParamsType type, PositionAngleType angle) { return type + " " + (type == OrbitParamsType.CARTESIAN ? null : angle); }
        void compare(Scene s, Count count, Answers answers, String what, Changed got) { compare(s, count, answers, what, got, RustErrors.noted(reasons), 0); }
        /** Also why neither side has anything, if it is known: Rust's reason is at this place of what the call noted. */
        void compare(Scene s, Count count, Answers answers, String what, Changed got, Map<Integer, String> noted, int place) {
            count.compare(what, numbers, InterpolationParity.flat(got.covariance()));
            if (why != null) {
                if (noted.containsKey(place)) { count.why(0, why); count.reasons(what, noted.get(place)); }
                return;
            }
            answers.add(about, words(got.type(), got.angle()), what);
            answers.add(frame == null ? "none" : frame, s.known(got.frame()), what + ", frame");
        }
    }

    /** Covariances in other frames and variables, and at other dates. */
    void changes(int n, long seed) {
        SplittableRandom r = Seeds.random(seed);
        Count frames = new Count(), types = new Count(), shifts = new Count();
        Answers answers = new Answers("variables of covariances in trees");
        for (int i = 0; i < n; i++) try (Scene s = new Scene(r)) {
            for (int k = 0; k < 8; k++) {
                Both both = s.track(1).orbits.getFirst();
                Orbit orbit = both.orbit();
                Subject from = s.subject(orbit), to = r.nextInt(8) == 0 ? from : s.subject(orbit);
                RealMatrix m = s.matrix(from);
                List<AbsoluteDate> date = List.of(orbit.getDate());
                List<RustInterpolation.Row> rows = List.of(both.row());
                RealMatrix[] one = {m};
                String what = i + "." + k + ", " + from + " to ";
                Told.of(() -> to.changed(from.covariance(m, orbit.getDate()), orbit)).compare(s, frames, answers, what + to + ", " + orbit, RustOrbitCovariances.inFrame(s.tree, date, rows, s.home.rust(), from.rust, to.rust, one)[0]);
                Subject other = s.in(s.home, InterpolationParity.TYPES[r.nextInt(4)], InterpolationParity.ANGLES[r.nextInt(3)]);
                Told.of(() -> from.covariance(m, orbit.getDate()).changeCovarianceType(orbit, other.type, other.angle)).compare(s, types, answers, what + other.type + " " + other.angle + ", " + orbit,
                    RustOrbitCovariances.ofType(s.tree, date, rows, s.home.rust(), from.rust, other.rust, one)[0]);
                double dt = switch (r.nextInt(10)) { case 0 -> 0; case 1 -> -1e-20; case 2 -> 1e5 * (r.nextDouble() - 0.5); default -> 1e3 * (r.nextDouble() - 0.5); };
                Told.of(() -> from.covariance(m, orbit.getDate()).shiftedBy(orbit, dt)).compare(s, shifts, answers, what + dt + " s later, " + orbit, RustOrbitCovariances.shifted(s.tree, date, rows, s.home.rust(), from.rust, dt, one)[0]);
            }
        }
        frames.report("covariances of orbits in other frames of trees");
        types.report("covariances of orbits in other variables");
        shifts.report("covariances of orbits at other dates");
        answers.report();
    }

    /** An orbit as Rust makes the same, from its elements or from its place. */
    static RustInterpolation.Row row(Orbit o) {
        RustInterpolation.Row elements = RustInterpolation.Row.of(o);
        double[] place = RustInterpolation.array(o.getPVCoordinates());
        try {
            if (Arrays.equals(place, RustInterpolation.array(elements.orbit(o.getFrame(), o.getDate()).getPVCoordinates()))) return elements;
        } catch (OrekitIllegalArgumentException e) { /* a hyperbola, which these elements only describe if it is made from a place */ }
        return RustInterpolation.Row.through(o.getType(), o.getPVCoordinates(), o.getMu());
    }

    enum Model { KEPLER, BROUWER_LYDDANE, ECKSTEIN_HECHLER, TLE, GNSS, NUMERICAL, DSST }

    /** A propagator of Orekit in the frame of the scene, or for two-line elements in TEME. */
    static Propagator propagator(Model model, Scene s, Pair teme) {
        SplittableRandom r = s.r;
        Frame frame = s.home.orekit();
        var still = new org.orekit.attitudes.FrameAlignedProvider(frame);
        PropagationType type = PropagationType.values()[r.nextInt(2)];
        OrbitParamsType set = InterpolationParity.TYPES[r.nextInt(4)];
        PositionAngleType angle = InterpolationParity.ANGLES[r.nextInt(3)];
        Orbit start = s.track(1).orbits.getFirst().orbit();
        Supplier<Orbit> near = () -> {
            KeplerianOrbit k = (KeplerianOrbit) OrbitParamsType.KEPLERIAN.convertType(AnalyticalParity.orbit(r, model != Model.BROUWER_LYDDANE, s.date));
            return set.convertType(new KeplerianOrbit(k.getA(), k.getE(), k.getI(), k.getPeriapsisArgument(), k.getRightAscensionOfAscendingNode(), k.getTrueAnomaly(), PositionAngleType.TRUE, frame, s.date, k.getMu()));
        };
        return switch (model) {
            case KEPLER -> new KeplerianPropagator(start, still);
            case BROUWER_LYDDANE, ECKSTEIN_HECHLER -> MatricesParity.propagator(RustMatrices.Theory.valueOf(model.name()), near.get(), type, 0, r);
            case TLE -> TLEPropagator.selectExtrapolator(new TLE(1, 'U', 2000, 1, "A", 0, 1, s.date, Math.sqrt(Constants.EIGEN5C_EARTH_MU / Math.pow(7.2e6 + 2e7 * r.nextDouble(), 3)), 0, 0, 0.05 * r.nextDouble(),
                0.01 + 3 * r.nextDouble(), 1, 2, 3, 1, 1e-5, TimeScalesFactory.getUTC()), teme.orekit());
            case GNSS -> GnssMatricesParity.propagator(GnssParity.random(r.nextInt(5), r.nextBoolean()), frame, GnssParity.itrf);
            case NUMERICAL -> {
                var p = new NumericalPropagator(new ClassicalRungeKuttaIntegrator(30), still);
                p.setOrbitParamsType(set);
                p.setPositionAngleType(angle);
                p.addForceModel(new org.orekit.forces.gravity.J2OnlyPerturbation(start.getMu(), 6.4e6 * FastMath.cbrt(start.getMu() / InterpolationParity.MU), 1e-3, frame));
                p.setInitialState(new SpacecraftState(start));
                yield p;
            }
            case DSST -> {
                var p = new DSSTPropagator(new ClassicalRungeKuttaIntegrator(3600), type, still);
                p.addForceModel(new DSSTZonal(frame, GravityFieldFactory.getUnnormalizedProvider(4, 0)));
                p.setInitialState(new SpacecraftState(near.get()), type);
                yield p;
            }
        };
    }

    /** Covariances along every kind of propagator with state transition matrices, given in any frame. */
    void propagated(int n, long seed) {
        SplittableRandom r = Seeds.random(seed);
        Answers answers = new Answers("variables of covariances along propagators");
        for (Model model : Model.values()) {
            Count here = new Count(), there = new Count();
            int left = 0, lost = 0;
            // Orekit takes long to fit the elements of navigation satellites in any inertial frame
            for (int i = 0; i < (model == Model.GNSS ? (n + 3) / 4 : n); i++) try (Scene s = new Scene(r)) {
                Pair teme = earth.getLast().in(s.tree), home = model == Model.TLE ? teme : s.home;
                s.frames.add(teme);
                Propagator p;
                SpacecraftState start;
                try {
                    p = propagator(model, s, teme);
                    start = p.getInitialState();
                    start.getPVCoordinates();
                } catch (RuntimeException e) { left++; continue; }
                Orbit first = start.getOrbit();
                Subject about = s.subject(first), to = s.subject(first);
                RealMatrix m = s.matrix(about);
                MatricesHarvester harvester = p.setupMatricesComputation("stm", null, null);
                // not among those of the propagator, which would end the propagation where Orekit refuses the covariance
                StateCovarianceMatrixProvider provider;
                RuntimeException refused = null;
                try {
                    provider = new StateCovarianceMatrixProvider("covariance", "stm", harvester, about.covariance(m, first.getDate()));
                    provider.init(start, first.getDate());
                } catch (RuntimeException e) { provider = null; refused = e; }
                var ready = provider;
                var unready = refused;
                List<SpacecraftState> states = new ArrayList<>();
                List<RealMatrix> transitions = new ArrayList<>();
                double span = model == Model.DSST ? 3e5 : 5e3;
                for (int k = 0; k < 3; k++) try {
                    SpacecraftState at = p.propagate(first.getDate().shiftedBy(k == 0 ? 0 : span * (r.nextDouble() - 0.5)));
                    transitions.add(harvester.getStateTransitionMatrix(at).getSubMatrix(0, 5, 0, 5));
                    states.add(at);
                } catch (RuntimeException e) { left++; }
                int count = Math.min(states.size(), transitions.size());
                if (count == 0) continue;
                List<AbsoluteDate> dates = states.stream().map(SpacecraftState::getDate).toList();
                List<RustInterpolation.Row> rows;
                try { rows = states.stream().map(at -> row(at.getOrbit())).toList(); } catch (RuntimeException e) { left++; continue; }
                Changed[] got = RustOrbitCovariances.propagated(s.tree, home.rust(), first.getDate(), row(first), harvester.getOrbitParamsType(), harvester.getPositionAngleType(), about.rust, m, dates, rows,
                    transitions.toArray(RealMatrix[]::new));
                Map<Integer, String> noted = RustErrors.noted(reasons);
                for (int k = 0; k < count; k++) {
                    SpacecraftState at = states.get(k);
                    String what = model + " " + i + "." + k + ", " + about + ", " + at.getOrbit() + " in " + home.orekit() + " at " + at.getDate();
                    Supplier<StateCovariance> found = () -> { if (ready == null) throw unready; return ready.getStateCovariance(at); };
                    if (at.getPosition().isNaN()) {
                        // a covariance of position and velocity does not need the orbit, and Orekit gives one; the port may give none without a state, but no other one
                        lost++;
                        if (Double.isNaN(got[k].covariance().getEntry(0, 0))) continue;
                    }
                    Told.of(found).compare(s, here, answers, what, got[k], noted, k);
                    if (Double.isNaN(got[k].covariance().getEntry(0, 0)) || to.lof != null) continue;
                    // in the frame of the orbits, or in the same local one
                    About now = got[k].type() == null ? about.rust : new About(new Representation(got[k].type(), got[k].angle() == null ? PositionAngleType.TRUE : got[k].angle()), home.rust(), null);
                    Told.of(() -> { found.get(); return ready.getStateCovariance(at, to.frame); }).compare(s, there, answers, what + " to " + to,
                        RustOrbitCovariances.inFrame(s.tree, List.of(at.getDate()), List.of(rows.get(k)), home.rust(), now, to.rust, new RealMatrix[] {got[k].covariance()})[0]);
                }
            }
            here.report("covariances along " + model + " from any frame (" + left + " orbits or dates left out that the propagator refuses, " + lost + " states are not numbers)");
            there.report("covariances along " + model + " in any frame");
        }
        answers.report();
    }

    /** Covariances between dates, by blending or by Hermite interpolation. */
    void between(int n, long seed) {
        SplittableRandom r = Seeds.random(seed);
        Answers answers = new Answers("variables of covariances between dates");
        for (boolean blend : new boolean[] {true, false}) {
            Count count = new Count();
            for (int i = 0; i < n; i++) try (Scene s = new Scene(r)) {
                int size = 2 + r.nextInt(6), step = blend ? r.nextInt(8) - 1 : RustInterpolation.HERMITE;
                // seldom the steps that Hipparchus computes wrongly
                if (step == -1 && blend) step = RustInterpolation.QUADRATIC; else if (step > 5) step -= 5;
                Track t = s.track(size);
                if (!t.ordered()) continue;
                // seldom an orbit around a body that attracts more than that of the others
                int heavy = r.nextInt(20 * size);
                if (heavy < size) t.orbits.set(heavy, s.heavier(t.orbits.get(heavy).orbit(), t.dates.get(heavy)));
                List<Orbit> orbits = t.orbits.stream().map(Both::orbit).toList();
                Use path = new Use(2 + r.nextInt(size - 1), r.nextInt(3), 0.005), nodes = blend ? new Use(2, 0, 0) : InterpolationParity.use(r, path.points());
                // an encounter would be one with something else at each date
                Subject from = s.subject(orbits.getFirst()), to = s.subject(orbits.getFirst());
                Pair in = r.nextInt(3) > 0 ? s.home : s.some(s.inertial);
                while (to.lof != null && !(to.lof instanceof LOFType)) to = s.local(orbits.getFirst());
                Subject wanted = to;
                RealMatrix[] m = IntStream.range(0, size).mapToObj(k -> s.matrix(from)).toArray(RealMatrix[]::new);
                var interpolator = new OrbitHermiteInterpolator(path.points(), path.threshold(), in.orekit(), InterpolationParity.FILTERS[path.derivatives()]);
                AbstractStateCovarianceInterpolator orekit = blend ? blender(step, interpolator, wanted) : hermite(nodes, interpolator, wanted);
                List<AbsoluteDate> dates = t.wanted(r, 4);
                RustOrbitCovariances.Uncertain[] got = RustOrbitCovariances.between(s.tree, t.dates, t.rows(), s.home.rust(), m, from.rust, in.rust(), to.rust, step, nodes, path, dates);
                Map<Integer, String> noted = RustErrors.noted(reasons);
                for (int k = 0; k < dates.size(); k++) {
                    AbsoluteDate date = dates.get(k);
                    Orbit[] there = new Orbit[1];
                    String what = i + "." + k + ", " + from + " to " + to + ", step " + step + ", " + nodes + ", orbits " + path + " of " + size + " from " + s.home.orekit() + " in " + in.orekit();
                    Told told = Told.of(() -> {
                        var found = orekit.interpolate(date, IntStream.range(0, size).mapToObj(j -> new TimeStampedPair<>(orbits.get(j), from.covariance(m[j], t.dates.get(j)))).toList());
                        there[0] = found.getFirst();
                        return found.getSecond();
                    });
                    told.compare(s, count, answers, what, got[k].covariance(), noted, k);
                    if (there[0] != null) count.compare(what + ", orbit", InterpolationParity.numbers(there[0]), InterpolationParity.numbers(got[k].orbit()));
                }
            }
            count.report((blend ? "blended covariances" : "covariances between two-body motions") + " in any frame");
        }
        answers.report();
    }

    private static StateCovarianceBlender blender(int step, OrbitHermiteInterpolator orbits, Subject to) {
        var weight = step == RustInterpolation.QUADRATIC ? SmoothStepFactory.getQuadratic() : SmoothStepFactory.getGeneralOrder(step);
        return to.lof != null ? new StateCovarianceBlender(weight, orbits, (LOFType) to.lof) : new StateCovarianceBlender(weight, orbits, to.frame, to.type, to.angle);
    }

    private static StateCovarianceKeplerianHermiteInterpolator hermite(Use nodes, OrbitHermiteInterpolator orbits, Subject to) {
        CartesianDerivativesFilter f = InterpolationParity.FILTERS[nodes.derivatives()];
        return to.lof != null ? new StateCovarianceKeplerianHermiteInterpolator(nodes.points(), nodes.threshold(), orbits, f, (LOFType) to.lof)
            : new StateCovarianceKeplerianHermiteInterpolator(nodes.points(), nodes.threshold(), orbits, f, to.frame, to.type, to.angle);
    }

    /** Covariances that follow the orbits of a trajectory. */
    void followed(int n, long seed) {
        SplittableRandom r = Seeds.random(seed);
        Answers answers = new Answers("variables of covariances along a trajectory");
        Count count = new Count();
        for (int i = 0; i < n; i++) try (Scene s = new Scene(r)) {
            Track t = s.track(4);
            Subject about = s.subject(t.orbits.getFirst().orbit());
            RealMatrix m = s.matrix(about);
            // seldom an orbit in another frame than the one before, which no propagator gives
            Pair[] in = new Pair[4];
            Orbit[] orbits = new Orbit[4];
            List<RustInterpolation.Row> rows = new ArrayList<>();
            boolean moves = r.nextInt(8) == 0;
            for (int k = 0; k < 4; k++) {
                Both b = t.orbits.get(k);
                in[k] = moves && r.nextBoolean() ? s.some(s.inertial) : s.home;
                if (in[k] != s.home) b = Track.both(r, b.orbit().getType(), b.orbit().getPVCoordinates(in[k].orekit()), t.dates.get(k), false, new Home(in[k].orekit(), s.around.mu()));
                orbits[k] = b.orbit();
                rows.add(b.row());
            }
            Changed[] got = RustOrbitCovariances.follow(s.tree, t.dates, rows, Arrays.stream(in).mapToInt(Pair::rust).toArray(), m, about.rust);
            Map<Integer, String> noted = RustErrors.noted(reasons);
            LinearKeplerianCovarianceHandler handler;
            boolean[] lost = new boolean[1];
            try {
                handler = new LinearKeplerianCovarianceHandler(about.covariance(m, t.dates.getFirst()));
                handler.init(new SpacecraftState(orbits[0]), t.dates.getLast(), 1);
            } catch (RuntimeException e) { handler = null; lost[0] = true; }
            var along = handler;
            for (int k = 1; k < 4; k++) {
                SpacecraftState state = new SpacecraftState(orbits[k]);
                Told told = Told.of(() -> {
                    if (lost[0]) throw new IllegalStateException();
                    along.handleStep(state);
                    return along.getStatesCovariances().getLast();
                });
                int place = lost[0] ? 0 : k;
                lost[0] |= Double.isNaN(told.numbers[0]);
                told.compare(s, count, answers, i + "." + k + ", " + about + ", " + orbits[k - 1] + " in " + in[k - 1].orekit() + " to " + orbits[k] + " in " + in[k].orekit(), got[k], noted, place);
            }
        }
        count.report("covariances along a trajectory in any frame");
        answers.report();
    }
}
