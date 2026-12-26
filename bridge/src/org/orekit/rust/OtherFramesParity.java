package org.orekit.rust;

import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares numerical propagation in other frames than GCRF with Orekit, bit for bit: the frames are those of {@link FrameTreeParity}, which Orekit builds itself, and
 * own ones below them. Arguments: number of propagations of each part or 0 for the usual ones, a number for other random cases, and only these parts, separated by commas. With -Dcase=7 only that one.
 */
public final class OtherFramesParity {
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING;
    static final int SAMPLES = 8, ONE = Integer.getInteger("case", -1), MOST = 200;
    static final IERSConventions IERS = IERSConventions.IERS_2010;
    static long failures, series;

    /** What all cases share. */
    static final class Setting implements AutoCloseable {
        final AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        final World world;
        final RustContext ctx;
        final RustWeather weather;
        final TidesParity.Exact exact = new TidesParity.Exact(false);
        /** Also right with derivatives, which the laws that look at the point below ask for. */
        final Frame itrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(false, true), "exact ITRF");
        final CssiSpaceWeatherData cssi;
        final NormalizedSphericalHarmonicsProvider field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, date);
        final RustGravity gravity = new RustGravity(field, date);
        final List<Known> frames, turning, inertial;
        final Known icrf;
        final List<RustTides> tides = new ArrayList<>();
        final List<Tides> kinds;

        Setting(Path data) throws Exception {
            world = new World(data, date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400));
            ctx = world.context(IERS, false);
            weather = new RustWeather(ctx, Setup.weather(data));
            cssi = new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES);
            frames = world.earth();
            inertial = frames.stream().filter(k -> k.orekit().isPseudoInertial()).toList();
            turning = frames.stream().filter(k -> !k.orekit().isPseudoInertial()).toList();
            icrf = new Known(FramesFactory.getICRF(), tree -> tree.body(world.ephemeris, new BodyFrame(Center.SOLAR_SYSTEM_BARYCENTER, Axes.EQUATOR)));
            var solid = new RustTides.Solid(false, true);
            var ocean = new RustTides.Ocean(Files.readAllBytes(data.resolve("fes2004_Cnm-Snm.dat")), 6, 6, true);
            kinds = List.of(new Tides(solid, null), new Tides(null, ocean), new Tides(solid, ocean));
            for (Tides t : kinds) tides.add(new RustTides(field.getAe(), field.getMu(), t.solid, t.ocean));
        }

        @Override public void close() { tides.forEach(RustTides::close); gravity.close(); weather.close(); world.close(); }
    }

    record Tides(RustTides.Solid solid, RustTides.Ocean ocean) {
        List<ForceModel> in(Setting s, Frame body) throws Exception {
            List<ForceModel> all = new ArrayList<>();
            double ae = s.field.getAe(), mu = s.field.getMu();
            if (solid != null) all.add(new HolmesFeatherstoneAttractionModel(body, OtherTidesParity.solid(body, s.exact.ut1, ae, mu, solid)));
            if (ocean != null) all.add(new HolmesFeatherstoneAttractionModel(body, OtherTidesParity.ocean(body, s.exact.ut1, ae, mu, ocean)));
            return all;
        }
    }

    /** What came out: states at some dates and at the end, or a reason why there are none. */
    record Outcome(double[][] states, String error) { }

    /** Counts of one part. */
    static final class Count {
        long propagations, values, bad, failed, endless, changed, attitudes, unrated;
        final Map<String, Integer> reasons = new TreeMap<>(), places = new TreeMap<>();
        String first = "";
        synchronized void add(Runnable r) { r.run(); }
        void report(String name) {
            failures += bad;
            System.out.printf("%-4s %s: %,d propagations, %,d values, %,d differ; %,d fail in both, the mass changes in %,d, %,d left out whose impulses do not end%s%n",
                bad == 0 ? "PASS" : "FAIL", name, propagations, values, bad, failed, changed, endless, bad == 0 ? "" : "; first " + first);
            if (attitudes > 0) System.out.printf("     %,d attitudes, %,d laws without their rate%n", attitudes, unrated);
            System.out.println("     frames: " + places + (reasons.isEmpty() ? "" : "; failures: " + reasons));
        }
    }

    static Vector3D small(SplittableRandom r, double size) { return r.nextInt(3) == 0 ? Vector3D.ZERO : new Vector3D(size * (r.nextDouble() - 0.5), size * (r.nextDouble() - 0.5), size * (r.nextDouble() - 0.5)); }

    /** A change to a frame of the user that is slow enough for orbits. */
    static Transform slow(SplittableRandom r) {
        AbsoluteDate any = AbsoluteDate.ARBITRARY_EPOCH;
        return new Transform(any, new Transform(any, new PVCoordinates(small(r, 1e5), small(r, 1), small(r, 1e-6))), new Transform(any, new AngularCoordinates(FrameTreeParity.rotation(r), small(r, 1e-6), small(r, 1e-12))));
    }

    /** A frame of the user below another one. The three kinds of changes to it may have nothing to do with each other, which shows the one that was asked for. */
    static Pair below(SplittableRandom r, RustFrameTree tree, Pair parent, AbsoluteDate near, String name, boolean inertial) {
        if (r.nextInt(3) == 0) {
            Transform change = slow(r);
            return new Pair(new Frame(parent.orekit(), change, name, inertial), tree.fixed(parent.rust(), change, name, inertial));
        }
        Way way = r.nextBoolean() ? new Way(near, slow(r)) : new Way(near, slow(r), slow(r), slow(r));
        return new Pair(new Frame(parent.orekit(), way.provider(), name, inertial), tree.moving(parent.rust(), way.from(), name, inertial, way.changes()));
    }

    static <T> T any(SplittableRandom r, List<T> all) { return all.get(r.nextInt(all.size())); }

    /** An inertial frame: a known one, one of the user below it, or one that was frozen at a date. */
    static Pair inertial(SplittableRandom r, Setting s, RustFrameTree tree, AbsoluteDate near, String name) {
        Pair known = r.nextInt(12) == 0 ? s.icrf.in(tree) : any(r, s.inertial).in(tree);
        return switch (r.nextInt(6)) {
            case 0, 1 -> below(r, tree, known, near, name, true);
            case 2 -> {
                Pair turning = any(r, s.turning).in(tree);
                yield new Pair(turning.orekit().getFrozenFrame(known.orekit(), near, name), tree.frozen(turning.rust(), known.rust(), near, name));
            }
            default -> known;
        };
    }

    static AttitudeProvider law(SplittableRandom r, Frame laws, OneAxisEllipsoid earth) {
        return switch (r.nextInt(8)) {
            case 0, 1 -> new FrameAlignedProvider(FrameTreeParity.rotation(r), laws);
            case 2 -> new BodyCenterPointing(laws, earth);
            case 3 -> new NadirPointing(laws, earth);
            default -> ManeuverParity.local(any(r, List.of(LOFType.values())), r, laws);
        };
    }

    static CartesianOrbit orbit(SplittableRandom r, Frame frame, AbsoluteDate date, double mu, double radius) {
        double perigee = radius + 300e3 + r.nextDouble() * (r.nextInt(3) == 0 ? 3e7 : 1e6), e = r.nextInt(3) == 0 ? r.nextDouble() * 0.7 : r.nextDouble() * 0.01;
        return new CartesianOrbit(new KeplerianOrbit(perigee / (1 - e), e, 0.01 + 3.1 * r.nextDouble(), r.nextDouble() * 6, r.nextDouble() * 6, r.nextDouble() * 6, PositionAngleType.MEAN, frame, date, mu));
    }

    /** Orekit refuses something for a known reason; everything else is a mistake of this comparison. */
    static boolean expected(RuntimeException e) { return e instanceof OrekitException || e instanceof OrekitIllegalArgumentException || e instanceof org.hipparchus.exception.MathRuntimeException; }

    /** The first words of a message, for counting. */
    static String reason(RuntimeException e) { return String.valueOf(e.getMessage()).replaceAll("[-+]?[\\d,.]+(E[-+]?\\d+)?", "#").replaceAll("[\"“].*[\"”]", "...").replaceAll("^(.{60}).*", "$1"); }

    /** Orekit's states at dates and at the end. */
    static Outcome follow(NumericalPropagator p, AbsoluteDate end, List<AbsoluteDate> dates) {
        double[][] want = new double[dates.size() + 1][];
        try {
            EphemerisGenerator generator = p.getEphemerisGenerator();
            want[dates.size()] = ManeuverParity.result(p.propagate(end));
            var ephemeris = generator.getGeneratedEphemeris();
            for (int k = 0; k < dates.size(); k++) want[k] = ManeuverParity.result(ephemeris.propagate(dates.get(k)));
            return new Outcome(want, null);
        } catch (ManeuverParity.Endless e) { return null; } catch (RuntimeException e) {
            if (!expected(e)) throw e;
            return failed(dates.size(), reason(e));
        }
    }

    static Outcome failed(int dates, String reason) {
        double[][] none = new double[dates + 1][];
        for (int k = 0; k <= dates; k++) none[k] = ElementsParity.nan(7);
        return new Outcome(none, reason);
    }

    static void compare(Count n, String what, String place, Outcome want, RustPropagation.Result got) {
        n.add(() -> {
            n.propagations++;
            n.places.merge(place.replaceAll(" ?[\\d-].*", "").replaceAll("^(own|frozen).*", "$1"), 1, Integer::sum);
            if (want.error != null) { n.failed++; n.reasons.merge(want.error, 1, Integer::sum); }
            long bad = 0;
            int last = want.states.length - 1;
            for (int k = 0; k <= last; k++) for (int j = 0; j < 7; j++) if (!MathParity.same(want.states[k][j], k == last ? got.last()[0][j] : got.sampled()[0][k][j])) bad++;
            n.values += 7L * (last + 1);
            if (want.states[last][6] != 500 && want.error == null) n.changed++;
            if (bad > 0 && n.bad == 0) n.first = what + (want.error == null ? "" : " (" + want.error + ")") + " java=" + Arrays.toString(want.states[last]) + " rust=" + Arrays.toString(got.last()[0]);
            if (bad > 0 && System.getenv("SHOW") != null) System.out.println("  " + bad + " " + what + " " + want.error + " java=" + Arrays.toString(want.states[last]) + " rust=" + Arrays.toString(got.last()[0]));
            n.bad += bad;
        });
    }

    /** Attitudes of some states by a law, alone and with their rate. */
    static void attitudes(Count n, RustContext ctx, RustPlace place, AttitudeProvider java, Law law, Frame frame, boolean rated, double radius, double flattening, List<AbsoluteDate> dates, double[][] states, String what) {
        List<PVCoordinates> pv = IntStream.range(0, dates.size()).mapToObj(k -> new PVCoordinates(new Vector3D(Arrays.copyOf(states[k], 3)), new Vector3D(Arrays.copyOfRange(states[k], 3, 6)))).toList();
        for (boolean rate : rated ? new boolean[] {false, true} : new boolean[] {false}) {
            Rotation[] got = RustManeuvers.attitudes(ctx, place, rate, law, radius, flattening, dates, pv);
            for (int k = 0; k < got.length; k++) {
                PVCoordinatesProvider at = new AbsolutePVCoordinates(frame, dates.get(k), pv.get(k));
                double[] want;
                try {
                    // as a state of the propagation, which has no acceleration of its own
                    Orbit orbit = new CartesianOrbit(new TimeStampedPVCoordinates(dates.get(k), pv.get(k).getPosition(), pv.get(k).getVelocity()), frame, Constants.EIGEN5C_EARTH_MU);
                    want = ManeuverParity.values(rate ? java.getAttitude(orbit, dates.get(k), frame).getRotation() : java.getAttitudeRotation(orbit, dates.get(k), frame));
                } catch (RuntimeException e) { if (!expected(e)) throw e; want = ElementsParity.nan(4); }
                double[] have = ManeuverParity.values(got[k]), wanted = want;
                n.add(() -> {
                    n.attitudes++;
                    n.values += 4;
                    for (int j = 0; j < 4; j++) if (!MathParity.same(wanted[j], have[j])) { if (n.bad++ == 0) n.first = "attitude " + (rate ? "with rate " : "") + java.getClass().getSimpleName() + ", " + what + " java=" + Arrays.toString(wanted) + " rust=" + Arrays.toString(have); }
                });
            }
        }
        if (!rated) n.add(() -> n.unrated++);
    }

    /** A law without its rate, for which Orekit would need frames with derivatives, which those of the user do not have here. */
    static AttitudeProvider still(AttitudeProvider law) {
        return new AttitudeProvider() {
            @Override public Attitude getAttitude(PVCoordinatesProvider pv, AbsoluteDate date, Frame frame) { return new Attitude(date, frame, law.getAttitudeRotation(pv, date, frame), Vector3D.ZERO, Vector3D.ZERO); }
            @Override public Rotation getAttitudeRotation(PVCoordinatesProvider pv, AbsoluteDate date, Frame frame) { return law.getAttitudeRotation(pv, date, frame); }
            @Override public <T extends org.hipparchus.CalculusFieldElement<T>> FieldAttitude<T> getAttitude(FieldPVCoordinatesProvider<T> pv, FieldAbsoluteDate<T> date, Frame frame) { throw new UnsupportedOperationException(); }
        };
    }

    /** Whether laws with their rate are known: not for the point below in other frames. */
    static boolean rated(AttitudeProvider law, Frame laws, int ground) { return !(law instanceof NadirPointing) || laws == FramesFactory.getGCRF() && ground == RustPlace.EARTH; }

    /** Orbits around the Earth in other inertial frames. */
    static void earth(Setting s, int i, Count n) throws Exception {
        SplittableRandom r = new SplittableRandom(1_000_003L * i + 77_777_777L * series + 1);
        AbsoluteDate start = s.date.shiftedBy(r.nextDouble() * 1e6);
        double mu = s.field.getMu(), length = (r.nextInt(3) == 0 ? -1 : 1) * (600 + r.nextDouble() * 2e4);
        try (RustFrameTree tree = new RustFrameTree(s.ctx)) {
            boolean broken = i % 40 == 7, crooked = i % 40 == 27;
            Pair frame = broken ? any(r, s.turning).in(tree) : inertial(r, s, tree, start, "own"), laws = crooked ? any(r, s.turning).in(tree) : r.nextBoolean() ? frame : inertial(r, s, tree, start, "own for laws");
            if (r.nextInt(4) == 0) laws = new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF);
            boolean usual = r.nextBoolean();
            Pair body = usual ? new Pair(s.itrf, RustPlace.EARTH) : any(r, s.turning).in(tree);
            if (!usual && r.nextInt(3) == 0) body = below(r, tree, body, start, "own ground", false);
            OneAxisEllipsoid earth = new OneAxisEllipsoid(RADIUS, FLATTENING, body.orekit());
            // each alone at times, which shows every bit
            int only = i % 3 == 0 ? r.nextInt(8) : -1;
            boolean gravity = only == 0 || only < 0 && r.nextBoolean(), relativity = only == 1 || only < 0 && r.nextInt(3) == 0, light = only == 2 || only < 0 && r.nextInt(3) == 0,
                drag = only == 3 || only < 0 && r.nextInt(3) == 0, tided = only == 4 || only < 0 && r.nextInt(6) == 0, burning = only == 5 || only < 0 && r.nextInt(3) == 0, msis = r.nextBoolean();
            Set<RustEphemeris.Body> bodies = EnumSet.noneOf(RustEphemeris.Body.class);
            for (var b : RustEphemeris.Body.values()) if (only == 6 && r.nextInt(3) == 0 || only < 0 && r.nextInt(8) == 0) bodies.add(b);
            OrbitParamsType set = OrbitParamsType.values()[r.nextInt(4)];
            PositionAngleType angle = PositionAngleType.values()[r.nextInt(3)];
            int tides = r.nextInt(3);

            Frame unusual = frame.orekit();
            CartesianOrbit o = orbit(r, broken ? FramesFactory.getGCRF() : unusual, start, mu, RADIUS);
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, start.shiftedBy(length), light ? 1 + 20 * r.nextDouble() : 0, 1.3, drag ? 1 + 5 * r.nextDouble() : 0, 2.2);
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(job.end());
            String what = "case " + i + " in " + unusual + ", laws in " + laws.orekit() + ", ground " + body.orekit() + ", " + set + " " + angle + (gravity ? " gravity" : "") + (relativity ? " relativity" : "") + (light ? " light" : "")
                + (drag ? msis ? " NRLMSISE-00" : " Harris-Priester" : "") + (tided ? " tides " + tides : "") + (burning ? " manoeuvres" : "") + " " + bodies;

            var settings = new RustPropagation.Settings(gravity ? s.gravity : null, s.world.ephemeris, bodies, relativity, msis ? s.weather : null, 4, mu, RADIUS, FLATTENING, 0.001, 1000, false, 1, tided ? s.tides.get(tides) : null).integrating(set, angle, false);
            Outcome want;
            AttitudeProvider common = null;
            List<ManeuverParity.Both> maneuvers = List.of();
            Law refused = new Law(3, Rotation.IDENTITY);
            try {
                CartesianOrbit there = new CartesianOrbit(o.getPVCoordinates(), unusual, start, mu);
                common = crooked ? new LofOffset(laws.orekit(), LOFType.TNW) : law(r, laws.orekit(), earth);
                boolean rated = rated(common, laws.orekit(), body.rust());
                AttitudeProvider own = rated ? common : still(common);
                NumericalPropagator p = PropagationParity.java(there, tol, gravity ? body.orekit() : null, s.field);
                p.setOrbitParamsType(set);
                p.setPositionAngleType(angle);
                p.setAttitudeProvider(own);
                p.setInitialState(new SpacecraftState(there, own.getAttitude(there, start, unusual)).withMass(500));
                for (var b : RustEphemeris.Body.values()) if (bodies.contains(b)) p.addForceModel(new ThirdBodyAttraction(BodyFramesParity.body(Center.valueOf(b.name()))));
                if (relativity) p.addForceModel(new Relativity(mu));
                if (light) p.addForceModel(new SolarRadiationPressure(CelestialBodyFactory.getSun(), earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
                if (drag) p.addForceModel(new DragForce(msis ? new NRLMSISE00(s.cssi, CelestialBodyFactory.getSun(), earth) : new HarrisPriester(CelestialBodyFactory.getSun(), earth), new IsotropicDragBuilder(job.dragArea()).addDragCoeff(job.dragCoefficient()).build()));
                if (tided) for (ForceModel t : s.kinds.get(tides).in(s, body.orekit())) p.addForceModel(t);
                if (burning && rated) maneuvers = ManeuverParity.draw(r, r.nextInt(100), start, length, common, earth, o.getKeplerianPeriod(), MOST, unusual, laws.orekit());
                for (var m : maneuvers) if (m.burn() != null) p.addForceModel(m.burn()); else p.addEventDetector(m.impulse());
                want = follow(p, job.end(), dates);
            } catch (OrekitException | OrekitIllegalArgumentException e) { want = failed(SAMPLES, reason(e)); }
            if (want == null) { n.add(() -> n.endless++); return; }
            var rust = crooked && common == null ? List.of(RustManeuvers.Maneuver.burn(start, 1, 1, 300, Vector3D.PLUS_I, refused, org.orekit.forces.maneuvers.Control3DVectorCostType.TWO_NORM)) : maneuvers.stream().map(ManeuverParity.Both::rust).toList();
            try (RustPlace place = new RustPlace(tree, s.world.ephemeris, frame.rust(), laws.rust(), body.rust(), 0)) {
                compare(n, what, unusual.getName(), want, RustManeuvers.run(s.ctx, settings.in(place), List.of(job), List.of(rust), dates));
                if (want.error == null) attitudes(n, s.ctx, place, common, Law.of(common, laws.orekit()), unusual, rated(common, laws.orekit(), body.rust()), RADIUS, FLATTENING, dates.subList(0, 3), want.states, what);
            }
        }
    }

    interface One { void run(Setting s, int i, Count n) throws Exception; }

    record Part(String name, String title, int cases, One one) { }

    static final List<Part> PARTS = List.of(new Part("earth", "orbits around the Earth in other inertial frames", 600, OtherFramesParity::earth));

    public static void main(String[] args) throws Exception {
        int asked = args.length > 0 ? Integer.parseInt(args[0]) : 0;
        if (args.length > 1) series = Long.parseLong(args[1]);
        List<String> wanted = args.length > 2 ? List.of(args[2].split(",")) : PARTS.stream().map(Part::name).toList();
        try (Setting s = new Setting(Setup.orekitData())) {
            for (Part p : PARTS) {
                if (!wanted.contains(p.name)) continue;
                int cases = asked > 0 ? asked : p.cases;
                Count n = new Count();
                IntStream.range(0, cases).parallel().filter(i -> ONE < 0 || i == ONE).forEach(i -> {
                    try { p.one.run(s, i, n); } catch (Exception e) { throw new IllegalStateException("case " + i + " of " + p.name, e); }
                });
                n.report(p.title);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
