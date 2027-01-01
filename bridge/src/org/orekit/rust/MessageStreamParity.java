package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.Attitude;
import org.orekit.data.DataSource;
import org.orekit.files.ccsds.definitions.*;
import org.orekit.files.ccsds.ndm.*;
import org.orekit.files.ccsds.ndm.adm.aem.*;
import org.orekit.files.ccsds.ndm.odm.ocm.*;
import org.orekit.files.ccsds.ndm.odm.oem.*;
import org.orekit.files.ccsds.utils.FileFormat;
import org.orekit.files.ccsds.utils.generation.*;
import org.orekit.files.general.*;
import org.orekit.files.sp3.SP3Parser;
import org.orekit.frames.*;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.sampling.OrekitFixedStepHandler;
import org.orekit.rust.RustCcsds.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares messages written in Rust piece by piece, or whole from other files, with those of Orekit's streaming and ephemeris writers, byte for byte: OEM, OCM with every
 * kind of elements, and AEM of every type, as text and XML, from templates with and without optional entries. Then the speed.
 */
public final class MessageStreamParity {
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING, MU = CcsdsParity.MU;
    /** Where Orekit fails and Rust does not: identifiers of trajectories without a number, and the frame of angular velocities, which is lost. */
    static final List<String> LENIENT = List.of("Flags = '0'", "cannot use optional CCSDS value because not present", "key ANGVEL_FRAME has not been initialized");

    static RustContext ctx;
    static SplittableRandom random = Seeds.random(29);
    static long compared, differ, refused, lenient;
    static String first = "";
    static final Map<String, Integer> reasons = new TreeMap<>();

    static <T> T one(List<T> of) { return of.get(random.nextInt(of.size())); }
    static String maybe(String line) { return random.nextInt(3) == 0 ? line + "\n" : ""; }

    /** What a side makes of an input: a text, or the reason why not. */
    record Result(String text, String problem, Exception why) { }
    interface Maker { String make() throws Exception; }
    static Result of(Maker maker) {
        try { return new Result(maker.make(), null, null); }
        catch (Exception e) { return new Result(null, e.getClass().getSimpleName() + " " + String.valueOf(e.getMessage()).lines().findFirst().orElse(""), e); }
    }
    /** The same by Rust, without the errors of something before. */
    static Result rust(Maker maker) { RustErrors.last(ctx, ""); return of(maker); }

    static void same(String what, Result java, Result rust) {
        if (java.text == null && LENIENT.stream().anyMatch(java.problem::contains)) { lenient++; return; }
        if (java.text == null && rust.text == null) {
            refused++;
            reasons.merge(java.problem.replaceAll("[-\\d.,:TZ]+", "#") + " / " + rust.problem.replaceAll("[-\\d.,:TZ]+", "#"), 1, Integer::sum);
            String difference = RustErrors.difference(java.why, ctx, "", false);
            if (difference != null && differ++ == 0) first = what + ": " + difference;
            return;
        }
        compared++;
        if (java.text != null && java.text.equals(rust.text)) return;
        if (differ++ > 0) return;
        if (java.text == null) { first = what + ": only Orekit refuses it: " + java.problem; return; }
        if (rust.text == null) { first = what + ": only Rust refuses it: " + rust.problem; return; }
        List<String> a = java.text.lines().toList(), b = rust.text.lines().toList();
        int i = 0;
        while (i < Math.min(a.size(), b.size()) && a.get(i).equals(b.get(i))) i++;
        first = what + ", line " + (i + 1) + ": Orekit [" + (i < a.size() ? a.get(i) : "end") + "], Rust [" + (i < b.size() ? b.get(i) : "end") + "]";
    }

    // templates

    /** What becomes of templates before they are used, for {@link MessageTimesParity}. */
    static java.util.function.UnaryOperator<String> change = t -> t;

    static final List<String> FRAMES = List.of("EME2000", "GCRF", "ICRF", "TEME", "TOD", "ITRF2014", "ITRF", "J2000", "GTOD", "MCI", "ITRF2000", "WGS84", "TDR", "GRC");

    static String header(String kind, String version) {
        return "CCSDS_" + kind + "_VERS = " + version + "\n" + maybe("COMMENT made for a test") + maybe("COMMENT  another  one") + "CREATION_DATE = 2021-04-13T08:41:42." + random.nextInt(1000) + "\nORIGINATOR = " + one(List.of("X", "ABC DEF")) + "\n"
            + (version.equals("3.0") ? maybe("MESSAGE_ID = m 7") : "");
    }

    static String oem(String id, String frame) {
        boolean three = random.nextBoolean();
        return header("OEM", three ? "3.0" : "2.0") + "META_START\n" + maybe("COMMENT in the metadata") + "OBJECT_NAME = SOME SATELLITE\nOBJECT_ID = " + id + "\nCENTER_NAME = " + one(List.of("EARTH", "MOON")) + "\nREF_FRAME = " + frame + "\n"
            + maybe("REF_FRAME_EPOCH = 2001-11-06T11:17:33") + "TIME_SYSTEM = " + one(List.of("UTC", "TAI", "GPS", "TT", "TDB")) + "\nSTART_TIME = 2021-01-01T00:00:00\n" + maybe("USEABLE_START_TIME = 2021-01-01T00:10:00") + maybe("USEABLE_STOP_TIME = 2021-01-01T00:20:00")
            + "STOP_TIME = 2021-01-02T00:00:00\n" + maybe("INTERPOLATION = " + one(List.of("HERMITE", "LAGRANGE"))) + maybe("INTERPOLATION_DEGREE = " + random.nextInt(9)) + "META_STOP\n2021-01-01T00:00:00 1 2 3 4 5 6\n";
    }

    static String ocm(String id, String frame, OrbitElementsType type) {
        return header("OCM", "3.0") + "META_START\n" + maybe("COMMENT in the metadata") + maybe("OBJECT_NAME = SOME SATELLITE") + (random.nextInt(6) == 0 ? "OBJECT_DESIGNATOR = " + id + "\n" : "INTERNATIONAL_DESIGNATOR = " + id + "\n" + maybe("OBJECT_DESIGNATOR = 123")) + maybe("ALTERNATE_NAMES = A,B")
            + maybe("ORIGINATOR_POC = me") + maybe("TECH_ORG = us") + maybe("PREVIOUS_MESSAGE_ID = p") + maybe("NEXT_MESSAGE_ID = n") + maybe("OPERATOR = o") + maybe("OBJECT_TYPE = PAYLOAD") + "TIME_SYSTEM = " + one(List.of("UTC", "TAI", "TDB")) + "\nEPOCH_TZERO = 2016-12-31T23:59:50.25\n"
            + maybe("OPS_STATUS = OPERATIONAL") + maybe("PREVIOUS_MESSAGE_EPOCH = 2016-12-30T00:00:00") + maybe("START_TIME = 2017-01-01T00:00:00") + maybe("STOP_TIME = 2018-01-01T00:00:00") + maybe("TIME_SPAN = 20") + maybe("TAIMUTC_AT_TZERO = 36") + maybe("UT1MUTC_AT_TZERO = 0.3") + "META_STOP\n"
            + "TRAJ_START\n" + maybe("COMMENT of the trajectory") + (random.nextInt(4) == 0 ? "" : "TRAJ_ID = " + one(List.of("t1", "OD-09", "run_99", "x", "A007", "2024-0999")) + "\n") + maybe("TRAJ_PREV_ID = t0") + maybe("TRAJ_NEXT_ID = q") + maybe("TRAJ_BASIS = PREDICTED") + maybe("TRAJ_BASIS_ID = b")
            + maybe("INTERPOLATION = LAGRANGE") + maybe("INTERPOLATION_DEGREE = 7") + maybe("PROPAGATOR = p") + "CENTER_NAME = " + one(List.of("EARTH", "MOON")) + "\nTRAJ_REF_FRAME = " + frame + "\n" + maybe("TRAJ_FRAME_EPOCH = 2001-11-06T11:17:33") + maybe("USEABLE_START_TIME = 2017-01-01T00:00:00")
            + (random.nextBoolean() ? "ORB_REVNUM = 17\nORB_REVNUM_BASIS = 1\n" : "") + maybe("ORB_AVERAGING = OSCULATING") + "TRAJ_TYPE = " + type.name() + "\n" + (type == OrbitElementsType.CARTPV ? maybe("TRAJ_UNITS = [km,km,km,km/s,km/s,km/s]") : "")
            + "2017-01-01T00:00:00" + " 0.5".repeat(type.getUnits().size()) + "\nTRAJ_STOP\n";
    }

    static String aem(String type) { return new String(CcsdsParity.attitudes(type).text(), StandardCharsets.UTF_8).replace("EME2000", one(FRAMES)).replaceFirst("META_START\n", "META_START\n" + maybe("COMMENT in the metadata")).replaceFirst("(?=TIME_SYSTEM)", maybe("CENTER_NAME = EARTH"))
        .replaceFirst("(?=STOP_TIME)", maybe("USEABLE_START_TIME = 2021-12-31T00:00:01")).replaceFirst("(?<=DATA_START\n)", maybe("COMMENT on the data")).replaceFirst("INTERPOLATION_METHOD.*\nINTER.*\n", random.nextBoolean() ? "$0" : ""); }

    static Object java(Kind kind, String text) { return CcsdsParity.java(new CcsdsParity.Input(kind, "template", text.getBytes(StandardCharsets.UTF_8))); }
    static RustCcsds rust(Kind kind, String text) throws IOException { return new RustCcsds(ctx, kind, text.getBytes(StandardCharsets.UTF_8), MU, 1000, CcsdsParity.mission); }

    static Generator generator(StringBuilder out, int width, Style style) throws IOException {
        return style == Style.TEXT ? new KvnGenerator(out, width, "", 0, 0) : new XmlGenerator(out, XmlGenerator.DEFAULT_INDENT, "", 0, style == Style.XML_WITH_UNITS, XmlGenerator.NDM_XML_V3_SCHEMA_LOCATION);
    }

    static WriterBuilder builder(boolean body) { return body ? CcsdsParity.writers().withEquatorialRadius(RADIUS).withFlattening(FLATTENING) : CcsdsParity.writers(); }

    // data that are computed

    /** A segment of made-up states: near an orbit around the Earth, or anywhere. */
    static List<SpacecraftState> states(Frame frame, AbsoluteDate start) {
        List<SpacecraftState> states = new ArrayList<>();
        boolean wild = random.nextInt(4) == 0, odd = random.nextInt(6) == 0;
        double r = random.nextDouble(6.6e6, 4.3e7), i = random.nextInt(5) == 0 ? 0 : random.nextDouble(0, 3), n = Math.sqrt(MU / (r * r * r)), phase = random.nextDouble(6), speed = random.nextDouble(0.8, 1.5);
        double step = one(List.of(60.0, 600.0, 0.1 * random.nextInt(1, 9000), random.nextDouble(1, 5000)));
        for (int k = random.nextInt(1, 40); k > 0; k--) {
            AbsoluteDate date = start.shiftedBy(states.size() * step);
            double a = phase + n * states.size() * step;
            Vector3D p = new Vector3D(r * Math.cos(a), r * Math.sin(a) * Math.cos(i), r * Math.sin(a) * Math.sin(i)), v = new Vector3D(-r * n * speed * Math.sin(a), r * n * speed * Math.cos(a) * Math.cos(i), r * n * speed * Math.cos(a) * Math.sin(i));
            if (wild) p = p.add(vector(3e6));
            if (odd) p = new Vector3D((float) p.getX(), Math.rint(p.getY()), random.nextInt(3) * random.nextInt(-1, 2) * 1e6);
            Vector3D acceleration = random.nextInt(3) == 0 ? Vector3D.ZERO : new Vector3D(-MU / Math.pow(p.getNorm(), 3), p, 1, vector(1e-3));
            Attitude attitude = new Attitude(date, frame, new Rotation(vector(1).normalize(), random.nextDouble(-3, 3), RotationConvention.VECTOR_OPERATOR), vector(random.nextInt(4) == 0 ? 0 : 0.01), vector(1e-5));
            var pv = new TimeStampedPVCoordinates(date, p, v, acceleration);
            states.add(random.nextInt(8) == 0 && !frame.isPseudoInertial() || !frame.isPseudoInertial() ? new SpacecraftState(new AbsolutePVCoordinates(frame, pv), attitude) : new SpacecraftState(new CartesianOrbit(pv, frame, MU), attitude));
        }
        return states;
    }

    static Vector3D vector(double size) { return new Vector3D(random.nextDouble(-1, 1) * size, random.nextDouble(-1, 1) * size, random.nextDouble(-1, 1) * size); }

    static MemorySegment points(Arena arena, List<? extends TimeStampedPVCoordinates> pvs) {
        MemorySegment points = arena.allocate(88L * pvs.size() + 8, 8);
        for (int i = 0; i < pvs.size(); i++) {
            TimeStampedPVCoordinates pv = pvs.get(i);
            points.setAtIndex(JAVA_LONG, 11L * i, pv.getDate().getSeconds());
            points.setAtIndex(JAVA_LONG, 11L * i + 1, pv.getDate().getAttoSeconds());
            double[] values = Stream.of(pv.getPosition(), pv.getVelocity(), pv.getAcceleration()).flatMapToDouble(v -> Arrays.stream(v.toArray())).toArray();
            MemorySegment.copy(values, 0, points, JAVA_DOUBLE, 88L * i + 16, 9);
        }
        return points;
    }

    static MemorySegment epochs(Arena arena, List<? extends TimeStamped> of) { return arena.allocateFrom(JAVA_LONG, of.stream().flatMapToLong(d -> LongStream.of(d.getDate().getSeconds(), d.getDate().getAttoSeconds())).toArray()); }

    static MemorySegment motions(Arena arena, List<? extends AngularCoordinates> of) {
        return arena.allocateFrom(JAVA_DOUBLE, of.stream().flatMapToDouble(a -> DoubleStream.concat(DoubleStream.of(a.getRotation().getQ0(), a.getRotation().getQ1(), a.getRotation().getQ2(), a.getRotation().getQ3()),
            Stream.of(a.getRotationRate(), a.getRotationAcceleration()).flatMapToDouble(v -> Arrays.stream(v.toArray())))).toArray());
    }

    /** One message, by both sides. */
    static void stream(Kind kind, OrbitElementsType elements, String type) throws Exception {
        List<Frame> frames = List.of(FramesFactory.getEME2000(), FramesFactory.getGCRF(), FramesFactory.getTEME(), FramesFactory.getITRF(ITRFVersion.ITRF_2014, IERSConventions.IERS_2010, true), FramesFactory.getTOD(true), FramesFactory.getICRF(), FramesFactory.getGTOD(IERSConventions.IERS_2010, true));
        String name = one(FRAMES), template = change.apply(switch (kind) { case OEM -> oem("2020-001A", name); case OCM -> ocm("2020-001A", name, elements); default -> aem(type); });
        Style style = one(List.of(Style.values()));
        boolean own = kind == Kind.AEM || random.nextInt(4) > 0, accelerations = random.nextBoolean(), body = elements == OrbitElementsType.GEODETIC || random.nextBoolean();
        Object parsed;
        try { parsed = java(kind, template); } catch (RuntimeException e) {
            try (RustCcsds made = rust(kind, template)) { if (differ++ == 0) first = "only Orekit refuses the template: " + e.getMessage(); } catch (IOException refusal) { refused++; }
            return;
        }
        Frame fixed = switch (parsed) { case Oem m when !own -> m.getSegments().getFirst().getMetadata().getFrame(); case Ocm m when !own -> m.getData().getTrajectoryBlocks().getFirst().getMetadata().getTrajReferenceFrame().asFrame().orElseThrow(); default -> null; };
        AbsoluteDate start = new AbsoluteDate(2024, 2, 28, 23, random.nextInt(60), random.nextInt(4) == 0 ? 0 : random.nextDouble(60), TimeScalesFactory.getUTC());
        List<List<SpacecraftState>> segments = new ArrayList<>();
        List<AbsoluteDate> ends = new ArrayList<>();
        for (int k = random.nextInt(1, 5); k > 0; k--) {
            segments.add(states(one(elements == OrbitElementsType.GEODETIC || kind == Kind.OEM || elements != null && elements.name().startsWith("CART") ? frames : random.nextInt(6) == 0 ? frames : frames.subList(0, 3)), start));
            start = segments.getLast().getLast().getDate().shiftedBy(random.nextInt(2) * random.nextDouble(100));
            ends.add(random.nextInt(60) == 0 ? segments.getLast().getFirst().getDate().shiftedBy(-1) : start);
        }
        Result java = of(() -> {
            StringBuilder out = new StringBuilder();
            WriterBuilder b = builder(body);
            interface Handlers { OrekitFixedStepHandler next(); }
            Generator generator = generator(out, kind == Kind.OCM ? OcmWriter.KVN_PADDING_WIDTH : kind == Kind.OEM ? OemWriter.KVN_PADDING_WIDTH : AemWriter.KVN_PADDING_WIDTH, style);
            try (generator) {
                AutoCloseable writer;
                Handlers handlers;
                switch (parsed) {
                    case Oem m -> { var w = new StreamingOemWriter(generator, b.buildOemWriter(), m.getHeader(), m.getSegments().getFirst().getMetadata(), own, accelerations); writer = w; handlers = w::newSegment; }
                    case Ocm m -> { var w = new StreamingOcmWriter(generator, b.buildOcmWriter(), m.getHeader(), m.getMetadata(), m.getData().getTrajectoryBlocks().getFirst().getMetadata(), own); writer = w; handlers = w::newBlock; }
                    case Aem m -> { var w = new StreamingAemWriter(generator, b.buildAemWriter(), m.getHeader(), m.getSegments().getFirst().getMetadata()); writer = w; handlers = w::newSegment; }
                    default -> throw new IllegalStateException();
                }
                for (int i = 0; i < segments.size(); i++) {
                    var handler = handlers.next();
                    handler.init(segments.get(i).getFirst(), ends.get(i), 1);
                    segments.get(i).forEach(handler::handleStep);
                    handler.finish(segments.get(i).getLast());
                }
                writer.close();
            }
            return out.toString();
        });
        try (Arena arena = Arena.ofConfined(); RustCcsds from = rust(kind, template); RustMessageStream out = new RustMessageStream(ctx, from, style, body ? RADIUS : Double.NaN, FLATTENING)) {
            same(kind + " " + (elements == null ? type == null ? "" : type : elements) + " " + style + "\n" + (System.getProperty("trace") == null ? "" : template), java, rust(() -> {
                StringBuilder text = new StringBuilder();
                for (int i = 0; i < segments.size(); i++) {
                    List<SpacecraftState> states = segments.get(i);
                    Frame frame = own ? states.getFirst().getAttitude().getReferenceFrame() : fixed;
                    out.start(own ? FrameFacade.map(frame).getName() : null, states.getFirst().getDate(), ends.get(i), states.getFirst().isOrbitDefined() ? MU : Double.NaN);
                    int cut = random.nextInt(states.size() + 1);
                    for (List<SpacecraftState> part : List.of(states.subList(0, cut), states.subList(cut, states.size()))) {
                        if (kind == Kind.AEM) out.attitudes(part.size(), epochs(arena, part), motions(arena, part.stream().map(s -> s.getAttitude().getOrientation()).toList()));
                            else out.points(part.size(), points(arena, part.stream().map(s -> s.getPVCoordinates(frame)).toList()), accelerations);
                        if (random.nextBoolean()) text.append(new String(out.take(), StandardCharsets.UTF_8));
                    }
                    out.end();
                }
                return text + new String(out.finish(), StandardCharsets.UTF_8);
            }));
        }
    }

    // data from files

    static String written(Object template, EphemerisFile<?, ?> orbits, Aem attitudes, Style style, boolean body) throws IOException {
        StringBuilder out = new StringBuilder();
        FileFormat format = style == Style.TEXT ? FileFormat.KVN : FileFormat.XML;
        int units = style == Style.XML_WITH_UNITS ? 1 : 0;
        WriterBuilder b = builder(body);
        switch (template) {
            case Oem m -> write(new EphemerisOemWriter(b.buildOemWriter(), m.getHeader(), m.getSegments().getFirst().getMetadata(), format, "", 0, units), out, orbits);
            case Ocm m -> write(new EphemerisOcmWriter(b.buildOcmWriter(), m.getHeader(), m.getMetadata(), m.getData().getTrajectoryBlocks().getFirst().getMetadata(), format, "", 0, units), out, orbits);
            case Aem m -> new AttitudeWriter(b.buildAemWriter(), m.getHeader(), m.getSegments().getFirst().getMetadata(), format, "", 0, units).write(out, attitudes);
            default -> throw new IllegalStateException();
        }
        return out.toString();
    }

    static <C extends TimeStampedPVCoordinates, S extends EphemerisFile.EphemerisSegment<C>> void write(EphemerisFileWriter writer, StringBuilder out, EphemerisFile<C, S> file) throws IOException { writer.write(out, file); }

    /** The segments of a satellite given to Rust one by one. */
    static String pieces(RustCcsds template, List<? extends EphemerisFile.EphemerisSegment<?>> segments, boolean named, Style style, boolean body) throws Exception {
        if (segments.isEmpty()) return "";
        try (Arena arena = Arena.ofConfined(); RustMessageStream out = new RustMessageStream(ctx, template, style, body ? RADIUS : Double.NaN, FLATTENING, segments.getFirst().getStart(), segments.getLast().getStop())) {
            for (var s : segments) {
                out.start(named ? FrameFacade.map(s.getFrame()).getName() : null, s.getStart(), s.getStop(), s.getInterpolationSamples(), null, s.getMu());
                out.points(s.getCoordinates().size(), points(arena, s.getCoordinates()), s.getAvailableDerivatives() == CartesianDerivativesFilter.USE_PVA);
                out.end();
            }
            return new String(out.finish(), StandardCharsets.UTF_8);
        }
    }

    static OrbitElementsType elements() { return one(List.of(OrbitElementsType.values())); }

    /** A file of orbits, of a kind that Rust reads or not, as OEM and OCM of each of its satellites. */
    static void whole(String name, EphemerisFile<?, ?> java, RustEphemerisFile rust, int copies) throws Exception {
        List<String> ids = new ArrayList<>(java.getSatellites().keySet());
        ids.removeIf(String::isBlank);
        if (ids.isEmpty()) return;
        for (int i = 0; i < copies; i++) {
            String id = random.nextInt(20) == 0 && !ids.contains(STK) ? "2001-001A" : one(ids);
            boolean oem = random.nextBoolean(), body = random.nextBoolean();
            OrbitElementsType type = one(List.of(OrbitElementsType.CARTP, OrbitElementsType.CARTPV, OrbitElementsType.CARTPVA, OrbitElementsType.GEODETIC, OrbitElementsType.KEPLERIAN, OrbitElementsType.KEPLERIANMEAN, OrbitElementsType.EQUINOCTIAL, OrbitElementsType.EQUINOCTIALMOD, elements()));
            String template = oem ? oem(id, one(FRAMES)) : ocm(id, one(FRAMES), type);
            Style style = one(List.of(Style.values()));
            Object parsed = java(oem ? Kind.OEM : Kind.OCM, template);
            try (RustCcsds from = rust(oem ? Kind.OEM : Kind.OCM, template)) {
                var satellite = java.getSatellites().get(id);
                // of a file that only Orekit reads, Rust gets the segments, which it cannot refuse if there are none or no velocities
                if (rust == null && (satellite == null || oem && satellite.getSegments().stream().anyMatch(s -> s.getAvailableDerivatives() == CartesianDerivativesFilter.USE_P))) continue;
                same(name + " " + id + " as " + (oem ? "OEM" : "OCM " + type) + " " + style, of(() -> written(parsed, java, null, style, body)), rust(() -> {
                    if (rust != null) return new String(RustMessageStream.whole(ctx, from, rust, style, body ? RADIUS : Double.NaN, FLATTENING, MU), StandardCharsets.UTF_8);
                    return pieces(from, satellite.getSegments(), oem, style, body);
                }));
            }
        }
    }

    static void attitudes(String text, String template) throws Exception {
        Style style = one(List.of(Style.values()));
        Aem data = (Aem) java(Kind.AEM, text);
        Object parsed = java(Kind.AEM, template);
        try (RustCcsds from = rust(Kind.AEM, template); RustCcsds file = rust(Kind.AEM, text)) {
            same("AEM " + style, of(() -> written(parsed, null, data, style, false)), rust(() -> new String(RustMessageStream.whole(ctx, from, file, style, Double.NaN, 0, MU), StandardCharsets.UTF_8)));
        }
    }

    interface Check { void run() throws Exception; }
    static int failed;

    static void check(String what, int least, Check check) throws Exception {
        compared = differ = refused = lenient = 0;
        first = "";
        check.run();
        boolean good = differ == 0 && compared >= least;
        if (!good) failed++;
        System.out.printf("%s %s: %,d messages, %,d differ, %,d refused by both, %,d only by Orekit%s%n", good ? "PASS" : "FAIL", what, compared, differ, refused, lenient, differ == 0 ? "" : "; first: " + first);
    }

    /** The satellite of STK files, which do not name it. */
    static final String STK = "2020-001A";

    static void repeat(int n, Check check) throws Exception { for (int i = 0; i < n; i++) check.run(); }

    static void speed() throws Exception {
        List<SpacecraftState> states = new ArrayList<>();
        while (states.size() < 20000) states.addAll(states(FramesFactory.getEME2000(), new AbsoluteDate(2024, 1, 1, TimeScalesFactory.getUTC()).shiftedBy(states.size() * 1.0)));
        String template = oem("2020-001A", "EME2000");
        Oem m = (Oem) java(Kind.OEM, template);
        double java = Double.MAX_VALUE, rust = Double.MAX_VALUE;
        try (Arena arena = Arena.ofConfined(); RustCcsds from = rust(Kind.OEM, template)) {
            MemorySegment points = points(arena, states.stream().map(SpacecraftState::getPVCoordinates).toList());
            for (int k = 0; k < 8; k++) {
                long t0 = System.nanoTime();
                StringBuilder out = new StringBuilder();
                try (Generator generator = generator(out, OemWriter.KVN_PADDING_WIDTH, Style.TEXT); var w = new StreamingOemWriter(generator, new WriterBuilder().buildOemWriter(), m.getHeader(), m.getSegments().getFirst().getMetadata())) {
                    var handler = w.newSegment();
                    handler.init(states.getFirst(), states.getLast().getDate(), 1);
                    states.forEach(handler::handleStep);
                    handler.finish(states.getLast());
                }
                long t1 = System.nanoTime();
                byte[] text;
                try (RustMessageStream s = new RustMessageStream(ctx, from, Style.TEXT, Double.NaN, 0)) {
                    s.start("EME2000", states.getFirst().getDate(), states.getLast().getDate(), MU);
                    s.points(states.size(), points, true);
                    s.end();
                    text = s.finish();
                }
                java = Math.min(java, t1 - t0);
                rust = Math.min(rust, System.nanoTime() - t1);
                if (text.length != out.length()) throw new IllegalStateException();
            }
        }
        System.out.printf("OEM written while states come in, per state: Orekit %.0f ns, Rust %.0f ns (%.1fx)%n", java / states.size(), rust / states.size(), java / rust);
    }

    public static void main(String[] args) throws Exception {
        CcsdsParity.start();
        ctx = EphemerisFileParity.ctx = CcsdsParity.ctx;
        EphemerisFileParity.tides = new RustContext(Setup.orekitData(), true);
        EphemerisFileParity.tidalItrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(true), "exact ITRF with tides");
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1500;
        check("orbits as they come, as OEM", n / 2, () -> repeat(n, () -> stream(Kind.OEM, null, null)));
        for (OrbitElementsType type : OrbitElementsType.values()) {
            boolean supported = type.name().matches("CARTP.*|KEPL.*|EQUI.*|GEOD.*");
            check("orbits as they come, as OCM with " + type.name(), supported ? n / 20 : 0, () -> repeat(supported ? n / 5 : 5, () -> stream(Kind.OCM, type, null)));
        }
        for (String type : CcsdsParity.TYPES) check("attitudes as they come, as AEM with " + type, type.contains("ANGVEL") ? 0 : n / 20, () -> repeat(n / 5, () -> stream(Kind.AEM, null, type)));
        for (var format : List.of(RustEphemerisFile.Format.OEM, RustEphemerisFile.Format.CPF, RustEphemerisFile.Format.STK)) check(format + " files as OEM and OCM", 6, () -> {
            for (EphemerisFileParity.Input f : EphemerisFileParity.files()) {
                if (f.format() != format || f.text().length > 300_000) continue;
                EphemerisFile<?, ?> java;
                RustEphemerisFile rust;
                try { EphemerisFileParity.stk = STK; java = EphemerisFileParity.java(f); rust = EphemerisFileParity.rust(f); } catch (RuntimeException | IOException e) { continue; }
                try (rust) { whole(f.name(), java, rust, (format == RustEphemerisFile.Format.CPF ? 12 : 4) + n / 100); }
            }
        });
        check("SP3 files as OEM and OCM", 10, () -> {
            Path files = Path.of(System.getProperty("orekit.repo"), "src/test/resources/sp3");
            for (String name : List.of("example-a-1.sp3", "example-c-1.sp3", "example-d-3.sp3", "gbm19500_large_gap.sp3", "three-hours.sp3")) whole(name, new SP3Parser().parse(new DataSource(files.resolve(name).toFile())), null, 5 + n / 50);
        });
        for (String type : CcsdsParity.TYPES) check("AEM of made-up attitudes as AEM with " + type, type.contains("ANGVEL") ? 0 : n / 20, () -> repeat(n / 5, () -> attitudes(aem(one(List.of(CcsdsParity.TYPES))), aem(type))));
        if (System.getProperty("trace") != null) reasons.forEach((why, times) -> System.out.println(times + " " + why));
        System.out.println(RustErrors.compared());
        RustErrors.OTHER.values().forEach(System.out::println);
        // the messages have different lengths otherwise
        if (failed == 0) speed();
        System.out.println(failed == 0 ? "ALL BYTES IDENTICAL" : failed + " TESTS FAILED");
        System.exit(failed == 0 ? 0 : 1);
    }
}
