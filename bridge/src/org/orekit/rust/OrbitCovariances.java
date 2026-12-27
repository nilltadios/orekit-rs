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

    OrbitCovariances(Path data) throws Exception {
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

    @Override public void close() { rustField.close(); models.close(); world.close(); }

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
    record Told(double[] numbers, String about, Frame frame) {
        static Told of(Supplier<StateCovariance> make) {
            try {
                StateCovariance c = make.get();
                double[] numbers = InterpolationParity.flat(c.getMatrix());
                return new Told(numbers, c.getLOF() != null ? "null null" : words(c.getOrbitParamsType(), c.getPositionAngleType()), c.getFrame());
            } catch (RuntimeException e) { return new Told(NONE, "none", null); }
        }
        static String words(OrbitParamsType type, PositionAngleType angle) { return type + " " + (type == OrbitParamsType.CARTESIAN ? null : angle); }
        void compare(Scene s, Count count, Answers answers, String what, Changed got) {
            count.compare(what, numbers, InterpolationParity.flat(got.covariance()));
            if (about.equals("none")) return;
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
}
