package org.orekit.rust;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.lang.reflect.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.function.*;
import org.hipparchus.linear.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.CelestialBodies;
import org.orekit.data.*;
import org.orekit.files.ccsds.definitions.*;
import org.orekit.files.ccsds.ndm.*;
import org.orekit.files.ccsds.ndm.adm.acm.*;
import org.orekit.files.ccsds.ndm.adm.aem.*;
import org.orekit.files.ccsds.ndm.adm.apm.*;
import org.orekit.files.ccsds.ndm.cdm.Cdm;
import org.orekit.files.ccsds.ndm.odm.CartesianCovariance;
import org.orekit.files.ccsds.ndm.odm.ocm.*;
import org.orekit.files.ccsds.ndm.odm.oem.*;
import org.orekit.files.ccsds.ndm.odm.omm.Omm;
import org.orekit.files.ccsds.ndm.odm.opm.Opm;
import org.orekit.files.ccsds.ndm.tdm.Tdm;
import org.orekit.files.ccsds.utils.ContextBinding;
import org.orekit.files.ccsds.utils.lexical.*;
import org.orekit.forces.gravity.potential.GravityFields;
import org.orekit.frames.*;
import org.orekit.models.earth.GeoMagneticFields;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.covariance.StateCovariance;
import org.orekit.rust.BodyFramesParity.Table;
import org.orekit.rust.CcsdsParity.Input;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.Detail;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.rust.RustNames.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.units.Unit;

import static org.orekit.rust.FrameTreeParity.*;

/**
 * Compares the frames that CCSDS messages name, and states, orbits, attitudes and covariances of messages in any frame, with Orekit, bit for bit:
 * the examples of Orekit's tests with other frames and centers, and made-up messages. Argument: how many messages of each kind.
 */
public final class CcsdsFramesParity {
    static final int ALL = RustNames.CELESTIAL | RustNames.ORBITAL | RustNames.SPACECRAFT;
    static final List<String> FRAMES = List.of("EME2000", "J2000", "GCRF", "GRC", "GTOD", "ICRF", "ITRF", "MCI", "TDR", "TEME", "TOD", "FIXED_EARTH", "WGS84", "TOD_EARTH", "TOD EARTH", "ITRF88", "ITRF89", "ITRF90", "ITRF91", "ITRF92", "ITRF93", "ITRF94",
        "ITRF96", "ITRF97", "ITRF00", "ITRF2000", "ITRF-2005", "ITRF2008", "ITRF08", "ITRF2014", "ITRF2020", "ITRF87", "ITRF2010", "ITRF 2014", "itrf-97", "PLANET", "SC_BODY_1", "GYRO_FRAME_1"), CENTERS = List.of("SUN", "MERCURY", "VENUS", "EARTH", "MOON",
        "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE", "PLUTO", "SOLAR SYSTEM BARYCENTER", "SOLAR_SYSTEM_BARYCENTER", "SSB", "EARTH MOON BARYCENTER", "EARTH-MOON BARYCENTER", "EARTH BARYCENTER", "EMB", "CERES", "Earth", "EARTH_MOON");
    static final double MU = CcsdsParity.MU;

    static SplittableRandom r = Seeds.random(23);
    static World world;
    static DataContext exact;
    static AbsoluteDate from, to;
    /** Answers about frames and errors, and numbers. */
    static Answers answers = new Answers("frames and errors of messages");
    static final Map<String, Table> STATES = new TreeMap<>();
    static Table changes = new Table(), orbits = new Table(), attitudes = new Table(), covariances = new Table();

    /** Orekit's own data, but with frames that are not interpolated. */
    static DataContext exact() throws Exception {
        DataContext own = DataContext.getDefault();
        Map<String, EarthFramesParity.Exact> parts = new HashMap<>();
        for (IERSConventions c : IERSConventions.values()) for (boolean simple : new boolean[] {false, true}) parts.put(c + " " + simple, new EarthFramesParity.Exact(c, !simple, FramesFactory.getEOPHistory(c, simple)));
        Frames frames = (Frames) Proxy.newProxyInstance(Frames.class.getClassLoader(), new Class<?>[] {Frames.class}, (proxy, method, args) -> {
            Object result;
            try { result = method.invoke(own.getFrames(), args); } catch (InvocationTargetException e) { throw e.getCause(); }
            if (!(result instanceof Frame f)) return result;
            // those that are asked for without conventions, but with corrections, are of 1996 and have tides
            boolean old = args == null ? method.getName().equals("getTEME") : args.length == 1 && args[0] instanceof Boolean;
            Object conventions = old ? IERSConventions.IERS_1996 : IERSConventions.IERS_2010, simple = args == null;
            if (args != null) for (Object a : args) { if (a instanceof IERSConventions) conventions = a; if (a instanceof Boolean && !old) simple = a; }
            return world.exact(f, parts.get(conventions + " " + simple));
        });
        return new DataContext() {
            @Override public TimeScales getTimeScales() { return own.getTimeScales(); }
            @Override public Frames getFrames() { return frames; }
            @Override public CelestialBodies getCelestialBodies() { return own.getCelestialBodies(); }
            @Override public GravityFields getGravityFields() { return own.getGravityFields(); }
            @Override public GeoMagneticFields getGeoMagneticFields() { return own.getGeoMagneticFields(); }
        };
    }

    /** A tree with some frames to convert to. */
    record Trees(RustFrameTree tree, RustNames names, List<Pair> targets) implements AutoCloseable {
        static Trees make(List<Known> known) {
            RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false));
            List<Pair> targets = new ArrayList<>(List.of(known.get(0).in(tree)));
            for (int i = 0; i < 3; i++) targets.add(known.get(r.nextInt(known.size())).in(tree));
            return new Trees(tree, new RustNames(tree, world.context(IERSConventions.IERS_2010, false), world.ephemeris), targets);
        }
        Pair target() { return targets.get(r.nextInt(targets.size())); }
        @Override public void close() { names.close(); tree.close(); }
    }

    static ContextBinding binding(DataContext data) {
        return new ContextBinding(() -> IERSConventions.IERS_2010, () -> true, () -> data, () -> ParsedUnitsBehavior.CONVERT_COMPATIBLE, () -> null, () -> TimeSystem.UTC, () -> 0, () -> 1);
    }
    static ParseToken token(String content) { return new ParseToken(TokenType.ENTRY, "X", content, Unit.NONE, 1, "none"); }
    static FrameFacade facade(String name, DataContext data, int allowed) {
        FrameFacade[] out = new FrameFacade[1];
        token(name).processAsFrame(f -> out[0] = f, binding(data), (allowed & 1) != 0, (allowed & 2) != 0, (allowed & 4) != 0);
        return out[0];
    }
    static BodyFacade center(String name, DataContext data) {
        BodyFacade[] out = new BodyFacade[1];
        token(name).processAsCenter(f -> out[0] = f, data.getCelestialBodies());
        return out[0];
    }

    /** The last two exceptions of {@link #made}: if neither side has an answer, those of Orekit and of Rust. */
    static Exception before, last;

    static Exception failed(Exception e) { before = last; last = e; return e; }

    /** Neither side has an answer: compares the errors. */
    static void errors(String where) { errors(before, where); }

    static void errors(Exception orekit, String where) {
        String difference = RustErrors.difference(orekit, CcsdsParity.ctx, "none", false);
        answers.add("", Objects.requireNonNullElse(difference, ""), where);
    }

    /** The answer or the text of the exception. */
    static <T> Object made(Callable<T> action) {
        try { return action.call(); } catch (IllegalArgumentException | org.orekit.errors.OrekitException | org.hipparchus.exception.MathRuntimeException | NullPointerException e) { return String.valueOf(failed(e).getMessage()); }
        catch (Exception e) { throw new IllegalStateException(e); }
    }

    /** Makes a frame on both sides, or the same error; null if there is no frame. */
    static Pair frame(Trees t, Callable<Frame> orekit, IntSupplier rust, AbsoluteDate date, String where) {
        Object want = made(orekit), got = made(rust::getAsInt);
        if (want instanceof String && got instanceof String) { errors(where); return null; }
        if (want instanceof String || got instanceof String) { answers.add(String.valueOf(want), String.valueOf(got), where); return null; }
        Pair pair = new Pair((Frame) want, (int) got);
        answers.add(pair.orekit().getName() + pair.orekit().isPseudoInertial() + pair.orekit().getDepth(), t.tree.about(pair.rust()).name() + t.tree.about(pair.rust()).inertial() + t.tree.about(pair.rust()).depth(), where);
        if (usable(date)) for (Detail d : Detail.values()) {
            Pair other = t.target();
            add(changes, date, () -> BodyFramesParity.transform(d, pair.orekit(), other.orekit(), date), t.tree.transforms(d, pair.rust(), other.rust(), List.of(date))[0]);
        }
        return pair;
    }

    static boolean usable(AbsoluteDate d) { return d != null && d.isBetween(from, to); }

    static AbsoluteDate date() { return from.shiftedBy(r.nextDouble() * to.durationFrom(from)); }

    /** Every name of a frame, alone and around every center, and names for frames. */
    static void names(List<Known> known) {
        CcsdsFrameMapper mapper = new OrekitCcsdsFrameMapper();
        AbsoluteDate[] near = {date(), new AbsoluteDate(2016, 12, 31, 23, 59, 60.5, TimeScalesFactory.getUTC()), date()};
        List<String> all = new ArrayList<>(FRAMES), centers = new ArrayList<>(CENTERS);
        for (OrbitRelativeFrame f : OrbitRelativeFrame.values()) all.add(f.name());
        all.add(null);
        centers.add(null);
        Answers names = new Answers("names of frames and centers");
        for (String name : all) try (Trees t = Trees.make(known)) {
            for (int allowed : new int[] {ALL, r.nextInt(8)}) for (int c = -1; c < centers.size(); c++) {
                String center = c < 0 ? null : centers.get(c), where = name + " around " + center;
                boolean around = c >= 0;
                Function<DataContext, Frame> make = data -> {
                    FrameFacade f = name == null ? null : facade(name, data, allowed);
                    return around ? mapper.buildCcsdsFrame(center == null ? null : center(center, data), f, null) : mapper.buildCcsdsFrame(f, null);
                };
                Pair pair = frame(t, () -> make.apply(exact), () -> around ? t.names.frame(center, name, allowed) : t.names.frame(name, allowed), near[r.nextInt(3)], where);
                if (pair != null) named(names, t, pair, where);
            }
        }
        // frames of the user, which only their names tell apart
        try (Trees t = Trees.make(known)) {
            for (String name : List.of("Mars/inertial", "MARS/inertial", "my GTOD", "TOD/x", "ITRF Equinox", "ITRF CIO", "CIO", "my ITRF/CIO", "ITRF-2014", "ITRF2014", "ITRF14", "moon/ICRF", "/ICRF", "x/ICRF/y", "EME2000", "J2000", "TOD_EARTH", "TOD EARTH", "GCRF", "ICRF", "a/b", "", "Ünï/x",
                "MCI", "WGS84", "FIXED_EARTH", "eme2000", "ITRF1997", "ITRF-05", "GRC", "TDR")) {
                Pair parent = t.target();
                named(names, t, new Pair(new Frame(parent.orekit(), Transform.IDENTITY, name, false), t.tree.fixed(parent.rust(), Transform.IDENTITY, name, false)), "a frame of the user, " + name);
            }
        }
        names.report();
    }

    static void named(Answers names, Trees t, Pair pair, String where) {
        Object name = made(() -> CelestialBodyFrame.map(pair.orekit()));
        names.add(name instanceof CelestialBodyFrame f ? f.getName() : "none", String.valueOf(Objects.requireNonNullElse(t.names.name(pair.rust()), "none")), "name of " + where);
        names.add(CenterName.guessCenter(pair.orekit()), t.names.center(pair.rust()), "center of " + where);
    }

    /** Changes between two frames given by names over an inertial one. */
    static void between(List<Known> known, int n) {
        Table table = new Table();
        List<String> all = new ArrayList<>(FRAMES);
        for (int i = 0; i < 2; i++) for (OrbitRelativeFrame f : OrbitRelativeFrame.values()) all.add(f.name());
        for (int i = 0; i < n; i++) try (Trees t = Trees.make(known)) {
            AbsoluteDate date = date();
            for (int k = 0; k < 10; k++) {
                String a = all.get(r.nextInt(all.size())), b = all.get(r.nextInt(all.size()));
                Pair pivot = t.target();
                PVCoordinates pv = motion();
                PVCoordinatesProvider satellite = still(pv);
                Object want = made(() -> FrameFacade.getTransform(facade(a, exact, ALL), facade(b, exact, ALL), pivot.orekit(), date, satellite));
                Object got = made(() -> t.names.transform(facade(a, exact, ALL).getName(), facade(b, exact, ALL).getName(), pivot.rust(), date, pv));
                if (want instanceof String && got instanceof String) errors(a + " to " + b);
                    else answers.add(want instanceof String s ? s : "", got instanceof String s ? s : "", a + " to " + b + " over " + pivot.orekit());
                if (!(want instanceof Transform w) || got instanceof String) continue;
                add(table, date, () -> BodyFramesParity.join(w.getRotation(), w.getRotationRate(), w.getRotationAcceleration(), w.getTranslation(), w.getVelocity(), w.getAcceleration()), (double[]) got);
            }
        }
        table.compare("changes between frames by name");
    }

    /** Motion of a satellite on any orbit. */
    static PVCoordinates motion() { return FrameTreeParity.orbit(r, FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH).getPVCoordinates(); }

    /** A satellite with the same motion in every frame and at every date. */
    static PVCoordinatesProvider still(PVCoordinates pv) { return (date, frame) -> new TimeStampedPVCoordinates(date, pv); }

    static double[] numbers(PVCoordinates pv) { return RustInterpolation.array(pv); }

    /** An orbit, refused on both sides or the same on both. */
    static Placed orbit(Trees t, Callable<? extends Orbit> orekit, RustCcsds rust, int i, boolean cartesian, String where) {
        Object want = made(orekit), got = made(() -> t.names.orbit(rust, i, cartesian));
        if (want instanceof String && got instanceof String) { errors(where); return null; }
        answers.add(want instanceof String, got instanceof String, where + ": " + want + ", " + got);
        if (!(want instanceof Orbit o) || !(got instanceof Placed p)) return null;
        answers.add(o.getFrame().getName(), t.tree.about(p.frame()).name(), where);
        answers.add(o.getMu(), p.orbit().mu(), where);
        answers.add(o.getType(), p.orbit().type(), where);
        add(orbits, o.getDate(), () -> FrameTreeParity.numbers(Row.of(o)), FrameTreeParity.numbers(p.orbit()));
        return p;
    }

    /** A covariance of a message with an orbit at its date, in some frame or local orbital one. */
    static void covariance(Trees t, CartesianCovariance c, RustCcsds rust, int i, int j, String where) {
        AbsoluteDate date = c.getEpoch();
        frame(t, c::getFrame, () -> t.names.frame(rust, Part.COVARIANCE, i, j), date, where);
        if (!usable(date)) return;
        Pair home = t.target(), target = t.target();
        if (!home.orekit().isPseudoInertial()) home = t.targets.getFirst();
        Orbit orbit = FrameTreeParity.orbit(r, home.orekit(), date);
        LOFType lof = r.nextBoolean() ? null : LOFType.values()[r.nextInt(LOFType.values().length)];
        int from = home.rust();
        Object want = made(() -> {
            FrameFacade f = c.getReferenceFrame();
            StateCovariance own = f.asOrbitRelativeFrame().isPresent() ? new StateCovariance(c.getCovarianceMatrix(), date, Objects.requireNonNullElseGet(f.asOrbitRelativeFrame().get().getLofType(), () -> { throw new org.orekit.errors.OrekitException(org.orekit.errors.OrekitMessages.INTERNAL_ERROR, "no axes"); }))
                : new StateCovariance(c.getCovarianceMatrix(), date, c.getFrame(), OrbitParamsType.CARTESIAN, PositionAngleType.MEAN);
            return (lof == null ? own.changeCovarianceFrame(orbit, target.orekit()) : own.changeCovarianceFrame(orbit, lof)).getMatrix();
        });
        Object got = made(() -> t.names.covariance(rust, i, j, date, Row.of(orbit), from, lof == null ? new Representation(OrbitParamsType.CARTESIAN, PositionAngleType.MEAN) : new Representation(lof), target.rust()));
        if (want instanceof String && got instanceof String) errors(where);
            else answers.add(want instanceof String, got instanceof String, where + ": " + want + ", " + got);
        if (want instanceof RealMatrix m && got instanceof double[] g) add(covariances, date, () -> flat(m), g);
    }

    static double[] flat(RealMatrix m) {
        double[] out = new double[36];
        for (int k = 0; k < 36; k++) out[k] = m.getEntry(k / 6, k % 6);
        return out;
    }

    /** Attitudes of one satellite or block in some frame. */
    static void attitudes(Trees t, Callable<BiFunction<PVCoordinatesProvider, AbsoluteDate, Function<Frame, Attitude>>> orekit, RustCcsds rust, int part, String satellite, List<AbsoluteDate> dates, String where) {
        Pair target = t.target();
        Object provider = made(orekit);
        Exception failure = last;
        for (AbsoluteDate d : dates) {
            if (!usable(d)) continue;
            PVCoordinates pv = motion();
            Object want = provider instanceof String ? provider : made(() -> ((BiFunction<PVCoordinatesProvider, AbsoluteDate, Function<Frame, Attitude>>) provider).apply(still(pv), d).apply(target.orekit()));
            Object got = made(() -> t.names.attitudes(rust, part, satellite, target.rust(), List.of(d), List.of(pv))[0]);
            // Rust gives no numbers outside of the data
            if (want instanceof String w && got instanceof double[] g) { answers.add(true, Double.isNaN(g[0]), where + ": " + w); continue; }
            if (want instanceof String) { errors(provider instanceof String ? failure : before, where); continue; }
            answers.add(false, got instanceof String, where + ": " + got);
            if (got instanceof double[] g) add(attitudes, d, () -> CcsdsParity.motion(((Attitude) want).getOrientation()), g);
        }
    }

    static List<AbsoluteDate> within(AbsoluteDate start, AbsoluteDate stop) {
        double span = stop.durationFrom(start);
        return List.of(start, stop, start.shiftedBy(span * r.nextDouble()), start.shiftedBy(span * (1.4 * r.nextDouble() - 0.2)));
    }

    /** The Rust side of an ephemeris. */
    interface Asked { double[][] ask(int to, Wanted what); }

    /** What a propagator made from a file gives, for a satellite or a segment. */
    static void ephemeris(Trees t, Callable<BoundedPropagator> orekit, boolean alone, List<AbsoluteDate> dates, String where, Asked rust) {
        Object made = made(orekit);
        Pair target = t.target();
        for (Wanted w : Wanted.values()) {
            Object got = made(() -> rust.ask(target.rust(), w));
            if (made instanceof String && got instanceof String) { errors(where); return; }
            answers.add(made instanceof String, got instanceof String, where + ": " + made + ", " + got);
            if (!(made instanceof BoundedPropagator p) || !(got instanceof double[][] rows)) return;
            for (int k = 0; k < rows.length; k++) {
                AbsoluteDate d = dates.get(k);
                if (!usable(d)) continue;
                double[] want = new double[9];
                Arrays.fill(want, Double.NaN);
                add(STATES.computeIfAbsent((alone ? "segments" : "satellites") + ", " + w, name -> new Table()), d, () -> switch (w) {
                    case STATE -> numbers(p.getPVCoordinates(d, target.orekit()));
                    case POSITION -> { System.arraycopy(p.getPosition(d, target.orekit()).toArray(), 0, want, 0, 3); yield want; }
                    case VELOCITY -> { System.arraycopy(p.getVelocity(d, target.orekit()).toArray(), 0, want, 3, 3); yield want; }
                    case ORBIT -> numbers(orbit(p, d).getPVCoordinates());
                }, rows[k]);
            }
        }
    }

    /** The orbit at a date. Orekit propagates from the start of the data, where it fails if several states have that date; then the orbit at the date alone counts. */
    static Orbit orbit(BoundedPropagator p, AbsoluteDate d) {
        try { return p.propagate(d).getOrbit(); } catch (org.orekit.errors.OrekitException e) {
            BoundedPropagator one = p instanceof AggregateBoundedPropagator all && all.getPropagatorsMap().get(d) != null ? all.getPropagatorsMap().get(d) : p;
            return ((AbstractAnalyticalPropagator) one).propagateOrbit(d);
        }
    }

    static AbsoluteDate first(AbsoluteDate d) { return usable(d) ? d : date(); }

    static void message(Trees t, Object message, RustCcsds rust, String file) {
        switch (message) {
            case Opm m -> {
                var s = m.getSegments().getFirst();
                AbsoluteDate date = first(s.getData().getStateVectorBlock().getEpoch());
                frame(t, s.getMetadata()::getFrame, () -> t.names.frame(rust, Part.STATES, 0, 0), date, file);
                orbit(t, m::generateCartesianOrbit, rust, 0, true, file);
                orbit(t, m::generateKeplerianOrbit, rust, 0, false, file);
                s.getData().getCovarianceBlock().ifPresent(c -> covariance(t, c, rust, 0, 0, file));
            }
            case Omm m -> {
                var s = m.getSegments().getFirst();
                frame(t, s.getMetadata()::getFrame, () -> t.names.frame(rust, Part.STATES, 0, 0), first(s.getData().getKeplerianElementsBlock().getEpoch()), file);
                orbit(t, m::generateKeplerianOrbit, rust, 0, false, file);
                s.getData().getCovarianceBlock().ifPresent(c -> covariance(t, c, rust, 0, 0, file));
            }
            case Oem m -> {
                for (int i = 0; i < m.getSegments().size(); i++) {
                    OemSegment s = m.getSegments().get(i);
                    int part = i;
                    frame(t, s::getFrame, () -> t.names.frame(rust, Part.STATES, part, 0), first(s.getStart()), file);
                    for (int j = 0; j < s.getCovarianceMatrices().size(); j++) covariance(t, s.getCovarianceMatrices().get(j), rust, i, j, file);
                    List<AbsoluteDate> dates = within(s.getStart(), s.getStop());
                    ephemeris(t, s::getPropagator, true, dates, file, (target, what) -> t.names.states(rust, true, part, s.getMu(), target, what, dates));
                }
                try (RustEphemerisFile have = rust.ephemeris()) {
                    for (int i = 0; i < have.satellites.size(); i++) {
                        var satellite = m.getSatellites().get(have.satellites.get(i).id());
                        List<AbsoluteDate> dates = new ArrayList<>();
                        satellite.getSegments().forEach(s -> dates.addAll(within(s.getStart(), s.getStop())));
                        int number = i;
                        ephemeris(t, satellite::getPropagator, false, dates, file, (target, what) -> t.names.states(rust, false, number, satellite.getMu(), target, what, dates));
                    }
                }
            }
            case Ocm m -> {
                OcmData d = m.getData();
                AbsoluteDate date = first(m.getMetadata().getEpochT0());
                for (int i = 0; i < d.getTrajectoryBlocks().size(); i++) { int k = i; frame(t, d.getTrajectoryBlocks().get(i).getMetadata()::getFrame, () -> t.names.frame(rust, Part.STATES, k, 0), date, file); }
                for (int i = 0; i < d.getCovarianceBlocks().size(); i++) { int k = i; frame(t, d.getCovarianceBlocks().get(i).getMetadata()::getCovFrame, () -> t.names.frame(rust, Part.COVARIANCE, k, 0), date, file); }
                for (int i = 0; i < d.getManeuverBlocks().size(); i++) { int k = i; frame(t, d.getManeuverBlocks().get(i).getMetadata()::getManFrame, () -> t.names.frame(rust, Part.MANEUVER, k, 0), date, file); }
                d.getPhysicBlock().ifPresent(p -> frame(t, p::getOebParent, () -> t.names.frame(rust, Part.SIZE, 0, 0), date, file));
            }
            case Cdm m -> {
                for (int i = 0; i < m.getSegments().size(); i++) {
                    var s = m.getSegments().get(i).getMetadata();
                    int k = i;
                    AbsoluteDate date = first(m.getRelativeMetadata().getTca());
                    frame(t, s::getFrame, () -> t.names.frame(rust, Part.STATES, k, 0), date, file);
                    if (s.getAltCovRefFrame().isPresent()) frame(t, () -> s.getAltCovFrame().get(), () -> t.names.frame(rust, Part.COVARIANCE, k, 0), date, file);
                }
            }
            case Tdm m -> {
                for (int i = 0; i < m.getSegments().size(); i++) {
                    var s = m.getSegments().get(i);
                    int k = i;
                    if (s.getMetadata().getReferenceFrame().isPresent())
                        frame(t, () -> s.getMetadata().getRadecFrame().get(), () -> t.names.frame(rust, Part.MANEUVER, k, 0), date(), file);
                }
            }
            case Aem m -> {
                for (int i = 0; i < m.getSegments().size(); i++) {
                    AemSegment s = m.getSegments().get(i);
                    int k = i;
                    frame(t, s.getMetadata().getEndpoints()::getExternal, () -> t.names.frame(rust, Part.ATTITUDE, k, 0), first(s.getStart()), file);
                    attitudes(t, () -> { var p = s.getAttitudeProvider(); return (pv, d) -> f -> p.getAttitude(pv, d, f); }, rust, i, "", within(s.getStart(), s.getStop()), file);
                }
                m.getSatellites().forEach((id, satellite) -> {
                    List<AbsoluteDate> dates = new ArrayList<>();
                    satellite.getSegments().forEach(s -> dates.addAll(within(s.getStart(), s.getStop())));
                    attitudes(t, () -> { var p = satellite.getAttitudeProvider(); return (pv, d) -> f -> p.getAttitude(pv, d, f); }, rust, -1, id, dates, file);
                });
            }
            case Acm m -> {
                List<AttitudeStateHistory> blocks = m.getData().getAttitudeBlocks();
                for (int i = 0; i < blocks.size(); i++) {
                    AttitudeStateHistory s = blocks.get(i);
                    int k = i;
                    frame(t, s.getMetadata().getEndpoints()::getExternal, () -> t.names.frame(rust, Part.ATTITUDE, k, 0), date(), file);
                    if (!s.getAttitudeStates().isEmpty()) attitudes(t, () -> { var p = s.getAttitudeProvider(); return (pv, d) -> f -> p.getAttitude(pv, d, f); }, rust, i, "", within(s.getStart(), s.getStop()), file);
                }
                if (blocks.isEmpty() || blocks.stream().anyMatch(s -> s.getAttitudeStates().isEmpty())) return;
                List<AbsoluteDate> dates = new ArrayList<>();
                blocks.forEach(s -> dates.addAll(within(s.getStart(), s.getStop())));
                attitudes(t, () -> { var p = m.getSatellites().values().iterator().next().getAttitudeProvider(); return (pv, d) -> f -> p.getAttitude(pv, d, f); }, rust, -1, "", dates, file);
            }
            case Apm m -> {
                ApmData d = m.getData();
                var ends = d.getQuaternionBlock().map(b -> b.getEndpoints()).or(() -> d.getEulerBlock().map(b -> b.getEndpoints())).or(() -> d.getSpinStabilizedBlock().map(b -> b.getEndpoints()));
                if (ends.isEmpty()) return;
                frame(t, ends.get()::getExternal, () -> t.names.frame(rust, Part.ATTITUDE, 0, 0), first(d.getEpoch()), file);
                attitudes(t, () -> (pv, date) -> f -> m.getAttitude(f, pv), rust, 0, "", List.of(d.getEpoch()), file);
            }
            default -> { }
        }
    }

    static Object java(Input f) {
        DataSource source = new DataSource(f.name(), () -> new ByteArrayInputStream(f.text()));
        ParserBuilder builder = new ParserBuilder(exact).withMu(MU).withDefaultMass(CcsdsParity.MASS);
        return switch (f.kind()) {
            case OPM -> builder.buildOpmParser().parseMessage(source);
            case OMM -> builder.buildOmmParser().parseMessage(source);
            case CDM -> builder.buildCdmParser().parseMessage(source);
            case TDM -> builder.buildTdmParser().parseMessage(source);
            case APM -> builder.buildApmParser().parseMessage(source);
            case OCM -> builder.buildOcmParser().parseMessage(source);
            case AEM -> builder.buildAemParser().parseMessage(source);
            case ACM -> builder.buildAcmParser().parseMessage(source);
            case NDM -> builder.buildNdmParser().parseMessage(source);
            case OEM -> builder.buildOemParser().parseMessage(source);
        };
    }

    /** What both sides can read; the other comparisons deal with what they refuse. */
    static boolean compare(Input f, List<Known> known) {
        Object java;
        try { java = java(f); } catch (RuntimeException e) { return false; }
        try (RustCcsds rust = CcsdsParity.rust(f); Trees t = Trees.make(known)) { message(t, java, rust, f.kind() + " " + f.name()); return true; } catch (IOException e) { return false; }
    }

    /** As {@code changeCovarianceFrame}, from any representation to any other. */
    static void changes(List<Known> known, int n) {
        Table table = new Table();
        Answers kinds = new Answers("whether covariances are Cartesian afterwards");
        for (int i = 0; i < n; i++) try (Trees t = Trees.make(known)) {
            AbsoluteDate date = date();
            for (int k = 0; k < 8; k++) {
                Pair home = t.target(), a = r.nextInt(3) == 0 ? home : t.target(), b = r.nextInt(4) == 0 ? a : t.target();
                if (!home.orekit().isPseudoInertial()) home = t.targets.getFirst();
                Orbit orbit = FrameTreeParity.orbit(r, home.orekit(), date);
                double[][] m = new double[6][6];
                for (int x = 0; x < 6; x++) for (int y = 0; y <= x; y++) m[x][y] = m[y][x] = (x == y ? 2 : 1) * (r.nextDouble() - (x == y ? 0 : 0.5)) * (x < 3 ? 1e3 : 1) * (y < 3 ? 1e3 : 1);
                RealMatrix c = new Array2DRowRealMatrix(m);
                Representation own = r.nextInt(3) == 0 ? new Representation(LOFType.values()[r.nextInt(LOFType.values().length)])
                    : r.nextInt(3) == 0 ? new Representation(OrbitParamsType.values()[r.nextInt(4)], PositionAngleType.values()[r.nextInt(3)]) : new Representation(OrbitParamsType.CARTESIAN, PositionAngleType.MEAN);
                Representation other = r.nextInt(3) == 0 ? new Representation(LOFType.values()[r.nextInt(LOFType.values().length)]) : new Representation(own.frame() == null ? own.type() : OrbitParamsType.CARTESIAN, own.frame() == null ? own.angle() : PositionAngleType.MEAN);
                StateCovariance[] changed = new StateCovariance[1];
                Converted got = RustNames.covariances(t.tree, List.of(date), List.of(Row.of(orbit)), home.rust(), own, a.rust(), other, b.rust(), new RealMatrix[] {c});
                add(table, date, () -> {
                    StateCovariance given = own.frame() != null ? new StateCovariance(c, date, own.frame()) : new StateCovariance(c, date, a.orekit(), own.type(), own.angle());
                    changed[0] = other.frame() != null ? given.changeCovarianceFrame(orbit, other.frame()) : given.changeCovarianceFrame(orbit, b.orekit());
                    return flat(changed[0].getMatrix());
                }, flat(got.covariances()[0]));
                if (changed[0] != null) kinds.add(changed[0].getOrbitParamsType() == OrbitParamsType.CARTESIAN, got.cartesian(), own + " to " + other);
            }
        }
        table.compare("covariances in other frames");
        kinds.report();
    }

    static void prepare(Path data) throws Exception {
        TimeScale tdb = TimeScalesFactory.getTDB();
        from = new AbsoluteDate(1995, 1, 1, tdb).shiftedBy(86400);
        to = new AbsoluteDate(2030, 1, 1, tdb).shiftedBy(-86400);
        world = new World(data, from.shiftedBy(-86400), to.shiftedBy(86400));
        exact = exact();
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 60;
        CcsdsParity.start();
        prepare(Setup.orekitData());
        List<Known> earth = world.earth(), known = new ArrayList<>(earth);
        known.addAll(world.bodies());
        names(known);
        between(known, 20 * n);
        changes(known, 40 * n);
        List<Input> files = CcsdsParity.files();
        files.addAll(CcsdsParity.xml().stream().filter(f -> f.kind() == RustCcsds.Kind.OEM).toList());
        for (EphemerisFileParity.Input f : EphemerisFileParity.files()) if (f.format() == RustEphemerisFile.Format.OEM) files.add(new Input(RustCcsds.Kind.OEM, f.name(), f.text()));
        files.removeIf(f -> f.kind() == RustCcsds.Kind.NDM || f.text().length > 300_000);
        Map<RustCcsds.Kind, int[]> read = new EnumMap<>(RustCcsds.Kind.class);
        BiConsumer<RustCcsds.Kind, Input> one = (kind, f) -> { int[] c = read.computeIfAbsent(kind, k -> new int[2]); c[0]++; if (compare(f, known)) c[1]++; };
        // a second segment, whose GM becomes that of the message
        for (Input f : List.copyOf(files)) if (f.kind() == RustCcsds.Kind.OMM && f.name().endsWith("xml"))
            files.add(new Input(f.kind(), f.name() + " twice", new String(f.text(), StandardCharsets.UTF_8).replaceFirst("(?s)(<segment>.*</segment>)", "$1$1").replaceFirst("(<GM[^>]*>)[\\d.]+", "$1398600.4").getBytes(StandardCharsets.UTF_8)));
        for (Input f : files) {
            one.accept(f.kind(), f);
            for (int i = 0; i < Math.max(2, n / 6); i++) one.accept(f.kind(), new Input(f.kind(), f.name(), CcsdsParity.rewritten(f.text())));
        }
        for (int i = 0; i < n; i++) {
            List<Input> made = new ArrayList<>(List.of(CcsdsParity.attitude(), CcsdsParity.attitudes(CcsdsParity.TYPES[i % CcsdsParity.TYPES.length]), CcsdsParity.orbits(CcsdsParity.one(List.of(OrbitElementsType.values()))),
                CcsdsParity.attitudes(CcsdsParity.one(List.of(AttitudeElementsType.values())), CcsdsParity.one(List.of(RateElementsType.values())))));
            for (Input f : made) one.accept(f.kind(), new Input(f.kind(), f.name(), CcsdsParity.rewritten(f.text())));
        }
        read.forEach((kind, c) -> System.out.println(kind + ": " + c[1] + " of " + c[0] + " messages read by both"));
        answers.report();
        System.out.println(RustErrors.compared());
        RustErrors.OTHER.values().forEach(System.out::println);
        changes.compare("frames of messages to other ones");
        STATES.forEach((name, table) -> table.compare("ephemerides in other frames, " + name));
        orbits.compare("orbits of messages");
        attitudes.compare("attitudes of messages in other frames");
        covariances.compare("covariances of messages in other frames");
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(BodyFramesParity.failures == 0 ? 0 : 1);
    }
}
