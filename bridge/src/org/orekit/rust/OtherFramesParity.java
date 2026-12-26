package org.orekit.rust;

import java.lang.foreign.Arena;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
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
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustEvents.Change;
import org.orekit.rust.RustEvents.Event;
import org.orekit.rust.RustEvents.Scene;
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
        /** The Earth with each of three frames that are fixed to it: the exact one, one that Orekit knows, and one of the user below another. */
        final List<Home> earths;
        final List<Home> others = new ArrayList<>();
        /** Where the cases that run now are. */
        Home home;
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
            Known one = turning.get(3), above = turning.get(8);
            Frame own;
            try (RustFrameTree tree = new RustFrameTree(ctx)) { own = below(new SplittableRandom(5), tree, above.in(tree), date, "own ground", false).orekit(); }
            earths = Stream.of(new Known(itrf, tree -> RustPlace.EARTH), one, new Known(own, tree -> below(new SplittableRandom(5), tree, above.in(tree), date, "own ground", false).rust()))
                .map(ground -> new Home(null, ground, RADIUS, FLATTENING, field, gravity, inertial, turning)).toList();
            for (Center c : List.of(Center.MOON, Center.MARS, Center.SUN, Center.VENUS, Center.JUPITER)) others.add(Home.around(c, date, world.ephemeris));

            // the parts with detectors and less common forces draw them where they are compared in GCRF
            EventParity.frames();
            EventParity.epoch = ForceParity.DATE = date;
            EventParity.teme = frames.stream().filter(k -> k.orekit().getName().equals("TEME")).findFirst().orElseThrow().orekit();
            ForceParity.sun = CelestialBodyFactory.getSun();
            ForceParity.moon = CelestialBodyFactory.getMoon();
            ForceParity.weather = cssi;
            Path sol = data.resolve("Space-Environment-Data/SOLFSMY.TXT"), dtc = data.resolve("Space-Environment-Data/DTCFILE.TXT"), marshall = Path.of(System.getProperty("orekit.repo"), "src/test/resources/atmosphere/Jan2011F10.txt");
            ForceParity.indices = ThreadLocal.withInitial(() -> new JB2008SpaceEnvironmentData(new org.orekit.data.DataSource(sol.toFile()), new org.orekit.data.DataSource(dtc.toFile()), TimeScalesFactory.getUTC()));
            ForceParity.predictions = new MarshallSolarActivityFutureEstimation(new org.orekit.data.DataSource(marshall.toFile()), MarshallSolarActivityFutureEstimation.StrengthLevel.STRONG, TimeScalesFactory.getUTC());
            ForceParity.rustWeather = weather;
            ForceParity.rustIndices = new RustAirDensity.SolarIndices(ctx, sol, dtc);
            ForceParity.rustPredictions = new RustEarthModels.Forecast(ctx, RustEarthModels.Forecast.Strength.STRONG, Files.readAllBytes(marshall));
        }

        /** Goes to a central body for all cases that share it. */
        void at(Home home) {
            this.home = home;
            EventParity.earth = ForceParity.earth = new OneAxisEllipsoid(ForceParity.RADIUS = home.radius, ForceParity.FLATTENING = home.flattening, EventParity.itrf = home.ground.orekit());
        }

        @Override public void close() { others.forEach(h -> h.gravity.close()); ForceParity.rustIndices.close(); ForceParity.rustPredictions.close(); tides.forEach(RustTides::close); gravity.close(); weather.close(); world.close(); }
    }

    /** A central body, null for the Earth, with a frame that is fixed to it, and frames around it. */
    record Home(Center body, Known ground, double radius, double flattening, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, List<Known> inertial, List<Known> turning) {
        double mu() { return field.getMu(); }

        /** Not one of Orekit's gravity fields is about right for these bodies, so they get numbers of their own. */
        static Home around(Center c, AbsoluteDate date, RustEphemeris ephemeris) {
            CelestialBody body = BodyFramesParity.body(c);
            double[] size = switch (c) { case MOON -> new double[] {1738000, 0.0012}; case MARS -> new double[] {3396190, 1 / 169.9}; case VENUS -> new double[] {6051800, 0}; case JUPITER -> new double[] {71492000, 1 / 15.41}; default -> new double[] {695700000, 0}; };
            SplittableRandom r = new SplittableRandom(c.ordinal());
            double[][] cs = new double[9][], ss = new double[9][];
            for (int n = 0; n < 9; n++) {
                cs[n] = r.doubles(n + 1, -1e-5, 1e-5).toArray();
                ss[n] = r.doubles(n + 1, -1e-5, 1e-5).toArray();
                ss[n][0] = 0;
            }
            cs[0][0] = 1;
            cs[1][0] = cs[1][1] = ss[1][1] = 0;
            cs[2][0] = -5e-4;
            var field = GravityFieldFactory.getNormalizedProvider(size[0], body.getGM(), TideSystem.UNKNOWN, cs, ss);
            java.util.function.Function<Axes, Known> frame = a -> new Known(BodyFramesParity.frame(new BodyFrame(c, a)), tree -> tree.body(ephemeris, new BodyFrame(c, a)));
            Known fixed = frame.apply(Axes.FIXED);
            return new Home(c, fixed, size[0], size[1], field, new RustGravity(field, date), List.of(frame.apply(Axes.ICRF), frame.apply(Axes.EQUATOR)), List.of(fixed));
        }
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
        long propagations, values, bad, failed, endless, changed, attitudes, unrated, events, stops;
        final Map<String, Integer> reasons = new TreeMap<>(), places = new TreeMap<>();
        String first = "";
        synchronized void add(Runnable r) { r.run(); }
        void report(String name) {
            failures += bad;
            System.out.printf("%-4s %s: %,d propagations, %,d values, %,d differ; %,d fail in both, the mass changes in %,d, %,d left out whose impulses do not end%s%n",
                bad == 0 ? "PASS" : "FAIL", name, propagations, values, bad, failed, changed, endless, bad == 0 ? "" : "; first " + first);
            if (attitudes > 0) System.out.printf("     %,d attitudes, %,d laws without their rate%n", attitudes, unrated);
            if (events > 0) System.out.printf("     %,d events, %,d stopped by them%n", events, stops);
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
        Pair known = s.home.body == null && r.nextInt(12) == 0 ? s.icrf.in(tree) : any(r, s.home.inertial).in(tree);
        return switch (r.nextInt(6)) {
            case 0, 1 -> below(r, tree, known, near, name, true);
            case 2 -> {
                Pair turning = any(r, s.home.turning).in(tree);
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

    /** The usual forces. */
    static void usual(Setting s, int i, Count n) throws Exception {
        SplittableRandom r = new SplittableRandom(1_000_003L * i + 77_777_777L * series + 1);
        AbsoluteDate start = s.date.shiftedBy(r.nextDouble() * 1e6);
        double mu = s.home.mu(), length = (r.nextInt(3) == 0 ? -1 : 1) * (600 + r.nextDouble() * 2e4);
        try (RustFrameTree tree = new RustFrameTree(s.ctx)) {
            boolean broken = i % 40 == 7, crooked = i % 40 == 27;
            Pair frame = broken ? any(r, s.turning).in(tree) : inertial(r, s, tree, start, "own"), laws = crooked ? any(r, s.turning).in(tree) : r.nextBoolean() ? frame : inertial(r, s, tree, start, "own for laws");
            if (r.nextInt(4) == 0) laws = new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF);
            Home h = s.home;
            boolean far = h.body != null, usual = r.nextBoolean();
            Pair body = usual ? h.ground.in(tree) : any(r, h.turning).in(tree);
            if (!usual && r.nextInt(3) == 0) body = below(r, tree, body, start, "own ground", false);
            OneAxisEllipsoid earth = new OneAxisEllipsoid(h.radius, h.flattening, body.orekit());
            double fromEarth = far && r.nextBoolean() ? CelestialBodyFactory.getEarth().getGM() : 0;
            // each alone at times, which shows every bit
            int only = i % 3 == 0 ? r.nextInt(8) : -1;
            boolean gravity = only == 0 || only < 0 && r.nextBoolean(), relativity = only == 1 || only < 0 && r.nextInt(3) == 0, light = only == 2 || only < 0 && r.nextInt(3) == 0,
                drag = only == 3 || only < 0 && r.nextInt(3) == 0, tided = !far && (only == 4 || only < 0 && r.nextInt(6) == 0), burning = only == 5 || only < 0 && r.nextInt(3) == 0, msis = r.nextBoolean();
            Set<RustEphemeris.Body> bodies = EnumSet.noneOf(RustEphemeris.Body.class);
            for (var b : RustEphemeris.Body.values()) if (far && b.name().equals(h.body.name())) continue; else if (only == 6 && r.nextInt(3) == 0 || only < 0 && r.nextInt(8) == 0) bodies.add(b);
            OrbitParamsType set = OrbitParamsType.values()[r.nextInt(4)];
            PositionAngleType angle = PositionAngleType.values()[r.nextInt(3)];
            int tides = r.nextInt(3);

            Frame unusual = frame.orekit();
            CartesianOrbit o = orbit(r, broken ? FramesFactory.getGCRF() : unusual, start, mu, h.radius);
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, start.shiftedBy(length), light ? 1 + 20 * r.nextDouble() : 0, 1.3, drag ? 1 + 5 * r.nextDouble() : 0, 2.2);
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(job.end());
            String what = "case " + i + " in " + unusual + ", laws in " + laws.orekit() + ", ground " + body.orekit() + ", " + set + " " + angle + (gravity ? " gravity" : "") + (relativity ? " relativity" : "") + (light ? " light" : "")
                + (drag ? msis ? " NRLMSISE-00" : " Harris-Priester" : "") + (tided ? " tides " + tides : "") + (burning ? " manoeuvres" : "") + " " + bodies + (fromEarth > 0 ? " and the Earth" : "");

            var settings = new RustPropagation.Settings(gravity ? h.gravity : null, s.world.ephemeris, bodies, relativity, msis ? s.weather : null, 4, mu, h.radius, h.flattening, 0.001, 1000, false, 1, tided ? s.tides.get(tides) : null).integrating(set, angle, false);
            Outcome want;
            AttitudeProvider common = null;
            List<ManeuverParity.Both> maneuvers = List.of();
            Law refused = new Law(3, Rotation.IDENTITY);
            try {
                CartesianOrbit there = new CartesianOrbit(o.getPVCoordinates(), unusual, start, mu);
                common = crooked ? new LofOffset(laws.orekit(), LOFType.TNW) : law(r, laws.orekit(), earth);
                boolean rated = rated(common, laws.orekit(), body.rust());
                AttitudeProvider own = rated ? common : still(common);
                NumericalPropagator p = PropagationParity.java(there, tol, gravity ? body.orekit() : null, h.field);
                p.setOrbitParamsType(set);
                p.setPositionAngleType(angle);
                p.setAttitudeProvider(own);
                p.setInitialState(new SpacecraftState(there, own.getAttitude(there, start, unusual)).withMass(500));
                for (var b : RustEphemeris.Body.values()) if (bodies.contains(b)) p.addForceModel(new ThirdBodyAttraction(BodyFramesParity.body(Center.valueOf(b.name()))));
                if (fromEarth > 0) p.addForceModel(new ThirdBodyAttraction(CelestialBodyFactory.getEarth()));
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
            try (RustPlace place = new RustPlace(tree, s.world.ephemeris, frame.rust(), laws.rust(), body.rust(), fromEarth)) {
                compare(n, what, unusual.getName(), want, RustManeuvers.run(s.ctx, settings.in(place), List.of(job), List.of(rust), dates));
                if (want.error == null) attitudes(n, s.ctx, place, common, Law.of(common, laws.orekit()), unusual, rated(common, laws.orekit(), body.rust()), h.radius, h.flattening, dates.subList(0, 3), want.states, what);
            }
        }
    }

    /** The frames of one propagation, and what detectors look from there. */
    record Around(RustFrameTree tree, Pair frame, Pair laws, Known ground, double fromEarth, List<EventParity.Looked> among) {
        static Around draw(SplittableRandom r, Setting s, RustFrameTree tree, AbsoluteDate start) {
            Pair frame = inertial(r, s, tree, start, "own"), laws = switch (r.nextInt(4)) { case 0 -> new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF); case 1 -> inertial(r, s, tree, start, "own for laws"); default -> frame; };
            var among = new ArrayList<EventParity.Looked>();
            among.add(looked(frame));
            for (int k = 0; k < 4; k++) among.add(looked(any(r, s.frames).in(tree)));
            among.add(looked(below(r, tree, any(r, s.frames).in(tree), start, "own to look from", r.nextBoolean())));
            among.add(new EventParity.Looked(FramesFactory.getGCRF(), RustEvents.Frame.GCRF));
            among.add(new EventParity.Looked(EventParity.teme, RustEvents.Frame.TEME));
            among.add(new EventParity.Looked(EventParity.moonFixed, RustEvents.Frame.MOON));
            among.add(new EventParity.Looked(s.home.ground.orekit(), RustEvents.Frame.ITRF));
            if (s.home.body != null) for (Known k : s.home.inertial) among.add(looked(k.in(tree)));
            return new Around(tree, frame, laws, s.home.ground, s.home.body != null && r.nextBoolean() ? CelestialBodyFactory.getEarth().getGM() : 0, List.copyOf(among));
        }
        private static EventParity.Looked looked(Pair p) { return new EventParity.Looked(p.orekit(), RustEvents.Frame.tree(p.rust())); }
        /** A law whose rate is known. */
        AttitudeProvider law(SplittableRandom r) {
            while (true) { AttitudeProvider law = OtherFramesParity.law(r, laws.orekit(), EventParity.earth); if (rated(law, laws.orekit(), ground.in(tree).rust())) return law; }
        }
        RustPlace place(Setting s) { return new RustPlace(tree, s.world.ephemeris, frame.rust(), laws.rust(), ground.in(tree).rust(), fromEarth); }
        /** The Earth among the other bodies. */
        void disturb(NumericalPropagator p) { if (fromEarth > 0) p.addForceModel(new ThirdBodyAttraction(CelestialBodyFactory.getEarth())); }
        @Override public String toString() { return frame.orekit() + ", laws in " + laws.orekit() + ", ground " + ground.orekit() + (fromEarth > 0 ? ", attracted by the Earth" : ""); }
    }

    static NumericalPropagator propagator(Setting s, CartesianOrbit o, double[][] tol, OrbitParamsType set, PositionAngleType angle, boolean gravity, AttitudeProvider law) {
        NumericalPropagator p = PropagationParity.java(o, tol, gravity ? s.home.ground.orekit() : null, s.home.field);
        p.setOrbitParamsType(set);
        p.setPositionAngleType(angle);
        p.setAttitudeProvider(law);
        p.setInitialState(new SpacecraftState(o, law.getAttitude(o, o.getDate(), o.getFrame())).withMass(500));
        return p;
    }

    static List<AbsoluteDate> dates(SplittableRandom r, AbsoluteDate start, double length) {
        List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
        dates.add(start.shiftedBy(length));
        return dates;
    }

    static final List<OrbitParamsType> SETS = List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL);

    /** The less common forces. */
    static void forces(Setting s, int i, Count n) throws Exception {
        SplittableRandom r = new SplittableRandom(1_000_003L * i + 77_777_777L * series + 2);
        AbsoluteDate start = s.date.shiftedBy(r.nextDouble() * 1e6);
        double mu = s.home.mu(), length = (r.nextInt(3) == 0 ? -1 : 1) * (1000 + r.nextDouble() * 2e4);
        try (RustFrameTree tree = new RustFrameTree(s.ctx)) {
            Around at = Around.draw(r, s, tree, start);
            CartesianOrbit o = orbit(r, at.frame.orekit(), start, mu, s.home.radius);
            var around = new ForceParity.Around(o, start, length, null, at.laws.orekit(), x -> law(x, at.laws.orekit(), EventParity.earth), at.among);
            List<String> kinds = new ArrayList<>(List.of(ForceParity.KINDS.get(i / s.earths.size() % ForceParity.KINDS.size())));
            if (r.nextInt(3) > 0) for (int k = r.nextInt(3); k > 0; k--) kinds.add(r.nextInt(kinds.size() + 1), any(r, ForceParity.KINDS));
            List<ForceParity.Both> forces = kinds.stream().map(k -> ForceParity.draw(k, r, around)).toList();
            OrbitParamsType set = any(r, SETS);
            PositionAngleType angle = any(r, List.of(PositionAngleType.values()));
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            var dates = dates(r, start, length);
            AttitudeProvider law = at.law(r);
            Outcome want;
            try {
                NumericalPropagator p = propagator(s, o, tol, set, angle, false, law);
                at.disturb(p);
                for (var b : forces) p.addForceModel(b.java());
                want = follow(p, start.shiftedBy(length), dates);
            } catch (OrekitException | OrekitIllegalArgumentException e) { want = failed(SAMPLES, reason(e)); }
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, start.shiftedBy(length), 0, 0, 0, 0);
            var settings = ForceParity.settings(s.world.ephemeris, null, mu).integrating(set, angle, false).with(List.of(RustForces.More.of(Law.of(law, at.laws.orekit()), forces.stream().map(ForceParity.Both::rust).toList())));
            try (RustPlace place = at.place(s)) {
                compare(n, "case " + i + " in " + at + ", " + set + " " + angle + " " + kinds + " " + forces.stream().map(ForceParity.Both::name).toList(), at.frame.orekit().getName(), want, RustPropagation.run(s.ctx, settings.in(place), List.of(job), dates));
            }
        }
    }

    /** Detectors, some of which stop the propagation, with the states at dates before that. */
    static void events(Setting s, int i, Count n) throws Exception {
        SplittableRandom r = new SplittableRandom(1_000_003L * i + 77_777_777L * series + 3);
        AbsoluteDate start = s.date.shiftedBy(r.nextDouble() * 1e6);
        double mu = s.home.mu(), length = (r.nextInt(3) == 0 ? -1 : 1) * (4000 + r.nextDouble() * 2e4);
        try (RustFrameTree tree = new RustFrameTree(s.ctx)) {
            Around at = Around.draw(r, s, tree, start);
            CartesianOrbit o = orbit(r, at.frame.orekit(), start, mu, s.home.radius);
            AbsoluteDate end = start.shiftedBy(length);
            var satellite = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(o), null, at.among);
            var motion = r.nextInt(3) == 0 ? EventParity.Motion.TLE : EventParity.Motion.KEPLER;
            var others = Stream.generate(() -> EventParity.satellite(r, motion, null, start)).limit(1 + r.nextInt(2)).toList();
            List<String> kinds = EventParity.KINDS.keySet().stream().filter(k -> !List.of("position angle", "later or earlier", "magnetic field").contains(k) && EventParity.allowed(satellite, k)).toList();
            List<EventParity.Asked> asked = new ArrayList<>();
            do asked.add(EventParity.asked(r, satellite, others, start, end, asked.isEmpty() ? kinds.get(i / s.earths.size() % kinds.size()) : any(r, kinds))); while (r.nextInt(5) < 2);
            OrbitParamsType set = any(r, SETS);
            PositionAngleType angle = any(r, List.of(PositionAngleType.values()));
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.01 : 10).getTolerances(o, set, angle);
            boolean gravity = r.nextInt(4) == 0;
            var dates = dates(r, start, length);
            AttitudeProvider law = at.law(r);
            List<ManeuverParity.Both> maneuvers = r.nextInt(4) > 0 ? List.of() : ManeuverParity.draw(r, r.nextInt(100), start, length, law, EventParity.earth, o.getKeplerianPeriod(), MOST, at.frame.orekit(), at.laws.orekit());
            List<Event> log = new ArrayList<>();
            boolean[] stopped = {false};
            double[] last;
            String error = null;
            double[][] sampled = new double[SAMPLES][];
            try {
                NumericalPropagator p = propagator(s, o, tol, set, angle, gravity, law);
                at.disturb(p);
                for (var m : maneuvers) if (m.burn() != null) p.addForceModel(m.burn()); else p.addEventDetector(m.impulse());
                for (int k = 0; k < asked.size(); k++) p.addEventDetector(EventParity.recording(asked.get(k), k, log, stopped));
                EphemerisGenerator generator = p.getEphemerisGenerator();
                SpacecraftState ended = p.propagate(end);
                last = ManeuverParity.result(ended);
                if (stopped[0]) log.add(new Event(0, log.getLast().detector(), ended.getDate(), Change.STOPPED));
                var ephemeris = generator.getGeneratedEphemeris();
                for (int k = 0; k < SAMPLES; k++) if (length * dates.get(k).durationFrom(ended.getDate()) < 0) sampled[k] = ManeuverParity.result(ephemeris.propagate(dates.get(k)));
            } catch (ManeuverParity.Endless e) { n.add(() -> n.endless++); return; } catch (RuntimeException e) {
                if (!expected(e) && !(e instanceof OrekitInternalError)) throw e;
                error = reason(e);
                last = ElementsParity.nan(7);
                log = List.of(new Event(0, 0, start, Change.FAILED));
            }
            var settings = new RustPropagation.Settings(gravity ? s.home.gravity : null, s.world.ephemeris, Set.of(), false, null, 4, mu, s.home.radius, s.home.flattening, 0.001, 1000, false, 1).integrating(set, angle, false);
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, 0, 0, 0, 0);
            RustEvents.Watched got;
            try (RustPlace place = at.place(s); Arena arena = Arena.ofConfined(); var models = EventParity.Models.of(s.ctx, arena, others)) {
                Scene scene = new Scene(s.ctx, EventParity.earth, s.world.ephemeris).with(models.fleet()).with(Law.of(law, at.laws.orekit()));
                got = RustEvents.propagate(scene, settings.in(place), List.of(job), List.of(maneuvers.stream().map(ManeuverParity.Both::rust).toList()), asked.stream().map(EventParity.Asked::rust).toList(), dates);
            }
            String what = "case " + i + " in " + at + ", " + set + " " + angle + (gravity ? " gravity " : " ") + asked.stream().map(EventParity.Asked::kind).toList() + ", " + maneuvers.size() + " manoeuvres";
            List<Event> want = log;
            double[] state = last;
            String why = error;
            n.add(() -> {
                n.propagations++;
                n.places.merge(at.frame.orekit().getName().replaceAll(" ?[\\d-].*", "").replaceAll("^(own|frozen).*", "$1"), 1, Integer::sum);
                long bad = want.equals(got.events()) ? 0 : 1;
                n.values += 3L * want.size();
                if (why != null) { n.failed++; n.reasons.merge(why, 1, Integer::sum); } else n.events += want.size();
                if (stopped[0]) n.stops++;
                if (why == null && state[6] != 500) n.changed++;
                for (int k = 0; k <= SAMPLES; k++) {
                    double[] a = k == SAMPLES ? state : sampled[k], b = k == SAMPLES ? got.result().last()[0] : got.result().sampled()[0][k];
                    if (a == null) continue;
                    for (int j = 0; j < 7; j++) if (!MathParity.same(a[j], b[j])) bad++;
                    n.values += 7;
                }
                String text = bad == 0 ? "" : what + (why == null ? "" : " (" + why + ")") + (want.equals(got.events()) ? " java=" + Arrays.toString(state) + " rust=" + Arrays.toString(got.result().last()[0]) : EventParity.describe(want, got.events()));
                if (bad > 0 && n.bad == 0) n.first = text;
                if (bad > 0 && System.getenv("SHOW") != null) System.out.println("  " + bad + " " + text);
                n.bad += bad;
            });
        }
    }

    interface One { void run(Setting s, int i, Count n) throws Exception; }

    /** The cases take turns with the places. */
    record Part(String name, String title, int cases, java.util.function.Function<Setting, List<Home>> homes, One one) { }

    static final List<Part> PARTS = List.of(
        new Part("earth", "orbits around the Earth in other inertial frames", 600, s -> s.earths.subList(0, 1), OtherFramesParity::usual),
        new Part("forces", "less common forces there", 1200, s -> s.earths, OtherFramesParity::forces),
        new Part("events", "events there", 1200, s -> s.earths, OtherFramesParity::events),
        new Part("bodies", "orbits around other bodies", 600, s -> s.others, OtherFramesParity::usual),
        new Part("bodies-forces", "less common forces there", 600, s -> s.others, OtherFramesParity::forces),
        new Part("bodies-events", "events there", 600, s -> s.others, OtherFramesParity::events));

    public static void main(String[] args) throws Exception {
        int asked = args.length > 0 ? Integer.parseInt(args[0]) : 0;
        if (args.length > 1) series = Long.parseLong(args[1]);
        List<String> wanted = args.length > 2 ? List.of(args[2].split(",")) : PARTS.stream().map(Part::name).toList();
        try (Setting s = new Setting(Setup.orekitData())) {
            for (Part p : PARTS) {
                if (!wanted.contains(p.name)) continue;
                int cases = asked > 0 ? asked : p.cases;
                Count n = new Count();
                List<Home> homes = p.homes.apply(s);
                int turns = homes.size();
                for (int turn = 0; turn < turns; turn++) {
                    int now = turn;
                    s.at(homes.get(turn));
                    IntStream.range(0, cases).parallel().filter(i -> i % turns == now && (ONE < 0 || i == ONE)).forEach(i -> {
                        try { p.one.run(s, i, n); } catch (Exception e) { throw new IllegalStateException("case " + i + " of " + p.name, e); }
                    });
                }
                n.report(p.title);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
