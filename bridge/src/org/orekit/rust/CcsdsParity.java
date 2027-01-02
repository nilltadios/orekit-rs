package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.regex.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.Rotation;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.files.ccsds.definitions.*;
import org.orekit.files.ccsds.ndm.*;
import org.orekit.files.ccsds.ndm.adm.*;
import org.orekit.files.ccsds.ndm.adm.acm.*;
import org.orekit.files.ccsds.ndm.adm.aem.*;
import org.orekit.files.ccsds.ndm.adm.apm.*;
import org.orekit.files.ccsds.ndm.cdm.*;
import org.orekit.files.ccsds.ndm.odm.*;
import org.orekit.files.ccsds.ndm.odm.oem.*;
import org.orekit.files.ccsds.ndm.tdm.*;
import org.orekit.files.ccsds.ndm.odm.StateVectorKey;
import org.orekit.files.ccsds.ndm.odm.ocm.*;
import org.orekit.files.ccsds.ndm.odm.omm.*;
import org.orekit.files.ccsds.ndm.odm.opm.*;
import org.orekit.files.ccsds.ndm.odm.opm.Maneuver;
import org.orekit.files.ccsds.ndm.odm.opm.ManeuverKey;
import org.orekit.files.ccsds.section.*;
import org.orekit.files.ccsds.utils.generation.*;
import org.orekit.files.general.AttitudeEphemerisFile;
import org.orekit.frames.*;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.propagation.analytical.tle.TLEPropagator;
import org.orekit.rust.RustCcsds.Kind;
import org.orekit.rust.RustCcsds.Section;
import org.orekit.rust.RustCcsds.Style;
import org.orekit.time.AbsoluteDate;
import org.orekit.time.TimeOffset;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares CCSDS messages with Orekit, bit for bit: every value read, what is computed from them, the
 * messages written, and which files are refused. It uses the files of Orekit's own tests, copies of them that are damaged or
 * have other numbers, and made-up attitudes and orbits. Arguments: copies of each file, differing copies to print, one kind
 * of message, and a part of the outcomes whose copies are printed. Without arguments there are fewer copies that are mixed or have a change at one entry, which take longest.
 */
public final class CcsdsParity {
    static final double MU = Constants.EIGEN5C_EARTH_MU, MASS = 1234.5;
    /** Reasons why only Rust refuses a file: Orekit drops or invents data there, or the feature is not ported. */
    static final List<String> STRICTER = List.of("is not supported", "message without data", "data without metadata");

    record Input(Kind kind, String name, byte[] text) { }

    /** Values that Orekit read, in the form of the sections of {@link RustCcsds}. */
    static final class Expected {
        final List<Section> sections = new ArrayList<>();
        /** Pairs of keys that mean the same, by section. */
        final List<java.util.function.BiPredicate<String, String>> twins = new ArrayList<>();

        void add(String name, List<String> comments, Map<String, String> values, java.util.function.BiPredicate<String, String> same) {
            sections.add(new Section(name, comments, values));
            twins.add(same);
        }
        void block(String name, CommentsContainer of, Class<?>... keys) { if (of != null) block(name, of.getComments(), of, keys); }
        void block(String name, List<String> comments, Object of, Class<?>... keys) {
            add(name, comments, CcsdsKeys.values(of, keys), (a, b) -> CcsdsKeys.twins(of.getClass(), keys, a, b));
        }
        void map(String name, Object... keysAndValues) {
            Map<String, String> values = new LinkedHashMap<>();
            for (int i = 0; i < keysAndValues.length; i += 2) {
                String v = CcsdsKeys.show(keysAndValues[i + 1]);
                if (v != null) values.put((String) keysAndValues[i], v);
            }
            add(name, List.of(), values, (a, b) -> false);
        }
        void header(Header h) {
            block("header", h, HeaderKey.class);
            sections.getLast().values().put("version", CcsdsKeys.show(h.getFormatVersion()));
        }
        void user(UserDefined u) {
            if (u != null) add("user defined", u.getComments(), u.getParameters().entrySet().stream().collect(Collectors.toMap(Map.Entry::getKey, e -> "t:" + e.getValue())), (a, b) -> false);
        }
    }

    static RustContext ctx;
    static SplittableRandom random = Seeds.random(11), other = Seeds.random(12);
    static long compared, differ;
    static String first = "";
    /** For messages with rarer time systems, see {@link MessageTimesParity}. */
    static AbsoluteDate mission;
    static org.orekit.data.DataContext data;

    /** Which units count, and what is not read as it is, see {@link RustCcsds} and {@link MessageSettingsParity}. */
    static ParsedUnitsBehavior units = ParsedUnitsBehavior.CONVERT_COMPATIBLE;
    static String changes = "";
    /** Whether the parsers are not given a gravitational parameter, so that it comes from the message or its center; and those of all centers. */
    static boolean withoutMu;
    private static double[] gm;

    private static double[] gm() {
        CelestialBodies b = (data == null ? org.orekit.data.DataContext.getDefault() : data).getCelestialBodies();
        if (gm == null) gm = Stream.of(b.getMercury(), b.getVenus(), b.getEarthMoonBarycenter(), b.getMars(), b.getJupiter(), b.getSaturn(), b.getUranus(), b.getNeptune(), b.getPluto(), b.getMoon(), b.getSun(), b.getEarth(),
            b.getSolarSystemBarycenter()).mapToDouble(CelestialBody::getGM).toArray();
        return gm;
    }

    static ParserBuilder parsers() {
        ParserBuilder b = (data == null ? new ParserBuilder() : new ParserBuilder(data)).withMissionReferenceDate(mission).withParsedUnitsBehavior(units);
        return changes.isEmpty() ? b : b.withFilter(MessageSettingsParity.filter(changes));
    }
    static WriterBuilder writers() { return (data == null ? new WriterBuilder() : new WriterBuilder(data)).withMissionReferenceDate(mission); }

    static Object java(Input f) {
        // some from a source of characters
        DataSource source = f.text.length % 7 == 0 && StandardCharsets.US_ASCII.newEncoder().canEncode(new String(f.text, StandardCharsets.ISO_8859_1))
            ? new DataSource(f.name, () -> new StringReader(new String(f.text, StandardCharsets.US_ASCII))) : new DataSource(f.name, () -> new ByteArrayInputStream(f.text));
        ParserBuilder builder = (withoutMu ? parsers() : parsers().withMu(MU)).withDefaultMass(MASS);
        return switch (f.kind) {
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

    /** What was noted in messages read like Orekit. */
    static final Map<String, Integer> problems = new TreeMap<>();

    /** Read like Orekit; reading strictly must refuse the same message if and only if something was noted. */
    static RustCcsds rust(Input f) throws IOException {
        try (RustReading how = RustReading.likeOrekit()) {
            double mu = withoutMu ? Double.NaN : MU;
            double[] gm = withoutMu ? gm() : null;
            RustCcsds read = new RustCcsds(ctx, f.kind, f.text, mu, MASS, mission, how, units, changes, gm);
            String strict = null;
            try { new RustCcsds(ctx, f.kind, f.text, mu, MASS, mission, null, units, changes, gm).close(); } catch (IOException e) { strict = e.getMessage(); }
            if ((strict == null) != how.problems().isEmpty() && differ++ == 0) first = "strictly: " + strict + ", but the problems are " + how.problems();
            how.problems().stream().map(RustReading.Problem::what).distinct().forEach(p -> problems.merge(p, 1, Integer::sum));
            return read;
        }
    }

    static Expected expected(Object message) {
        Expected e = new Expected();
        switch (message) {
            case Opm m -> {
                e.header(m.getHeader());
                for (var s : m.getSegments()) {
                    OpmData d = s.getData();
                    e.block("metadata", s.getMetadata(), MetadataKey.class, OdmMetadataKey.class, CommonMetadataKey.class);
                    frameEpoch(e, s.getMetadata());
                    e.block("state vector", d.getStateVectorBlock(), StateVectorKey.class);
                    elements(e, d.getKeplerianElementsBlock().orElse(null));
                    e.block("spacecraft", d.getSpacecraftParametersBlock().orElse(null), SpacecraftParametersKey.class);
                    e.block("covariance", d.getCovarianceBlock().orElse(null), CartesianCovarianceKey.class);
                    for (Maneuver man : d.getManeuvers()) e.block("maneuver", man, ManeuverKey.class);
                    e.user(d.getUserDefinedBlock().orElse(null));
                    e.map("body", "mass", d.getMass(), "mu", field(m, "mu"));
                }
            }
            case Omm m -> {
                e.header(m.getHeader());
                for (var s : m.getSegments()) {
                    OmmData d = s.getData();
                    e.block("metadata", s.getMetadata(), MetadataKey.class, OdmMetadataKey.class, CommonMetadataKey.class, OmmMetadataKey.class);
                    frameEpoch(e, s.getMetadata());
                    elements(e, d.getKeplerianElementsBlock());
                    e.block("spacecraft", d.getSpacecraftParametersBlock().orElse(null), SpacecraftParametersKey.class);
                    e.block("TLE parameters", d.getTLEBlock().orElse(null), OmmTleKey.class);
                    e.block("covariance", d.getCovarianceBlock().orElse(null), CartesianCovarianceKey.class);
                    e.user(d.getUserDefinedBlock().orElse(null));
                    e.map("body", "mass", d.getMass(), "mu", field(m, "mu"));
                }
            }
            case Cdm m -> {
                e.header(m.getHeader());
                e.sections.getLast().values().putAll(CcsdsKeys.values(m.getHeader(), CdmHeaderKey.class));
                e.block("relative metadata", m.getRelativeMetadata().getComment(), m.getRelativeMetadata(), CdmRelativeMetadataKey.class);
                for (var s : m.getSegments()) {
                    CdmData d = s.getData();
                    CdmMetadata md = s.getMetadata();
                    e.block("metadata", md, MetadataKey.class, CdmMetadataKey.class);
                    md.getGravityModel().ifPresent(g -> e.sections.getLast().values().put("GRAVITY_MODEL", "t:" + g + ": " + md.getGravityDegree().get() + "D " + md.getGravityOrder().get() + "O"));
                    e.add("data", d.getComments(), Map.of(), (a, b) -> false);
                    e.block("orbit determination", d.getODParametersBlock().orElse(null), ODParametersKey.class);
                    e.block("additional parameters", d.getAdditionalParametersBlock().orElse(null), AdditionalParametersKey.class);
                    e.block("state vector", d.getStateVectorBlock(), org.orekit.files.ccsds.ndm.cdm.StateVectorKey.class);
                    e.block("RTN covariance", d.getRTNCovarianceBlock(), RTNCovarianceKey.class);
                    e.block("XYZ covariance", d.getXYZCovarianceBlock().orElse(null), XYZCovarianceKey.class);
                    e.block("covariance axes", d.getSig3EigVec3CovarianceBlock().orElse(null), SigmaEigenvectorsCovarianceKey.class);
                    e.block("covariance details", d.getAdditionalCovMetadataBlock().orElse(null), AdditionalCovarianceMetadataKey.class);
                    e.user(d.getUserDefinedBlock().orElse(null));
                }
            }
            case Tdm m -> {
                e.header(m.getHeader());
                for (var s : m.getSegments()) {
                    // after an end of data too many both can be null
                    if (s.getMetadata() == null) e.add("metadata", List.of(), Map.of(), (a, b) -> false);
                    e.block("metadata", s.getMetadata(), MetadataKey.class, TdmMetadataKey.class);
                    e.add("data", s.getData() == null ? List.of() : s.getData().getComments(), Map.of(), (a, b) -> false);
                    // Orekit fails where these are not there (F86)
                    var told = s.getMetadata();
                    org.orekit.files.ccsds.ndm.tdm.RangeUnitsConverter units = new org.orekit.files.ccsds.ndm.tdm.RangeUnitsConverter() {
                        @Override public double ruToMeters(TdmMetadata metadata, AbsoluteDate date, double range) { return range; }
                        @Override public double metersToRu(TdmMetadata metadata, AbsoluteDate date, double range) { return range; }
                    };
                    e.map("distances", "RANGE_MODULUS", told == null || told.getRawRangeModulus().isEmpty() ? null : told.getRangeModulus(units).get(),
                        "CORRECTION_RANGE", told == null || told.getRawCorrectionRange().isEmpty() ? null : told.getCorrectionRange(units).get());
                }
            }
            case Aem m -> {
                e.header(m.getHeader());
                for (var s : m.getSegments()) {
                    e.block("metadata", s.getMetadata(), MetadataKey.class, AdmMetadataKey.class, AdmCommonMetadataKey.class, AemMetadataKey.class);
                    endpoints(e, s.getMetadata().getEndpoints(), "ATTITUDE_DIR");
                    e.add("data", s.getData().getComments(), Map.of(), (a, b) -> false);
                }
            }
            case Apm m -> {
                e.header(m.getHeader());
                for (var s : m.getSegments()) {
                    ApmData d = s.getData();
                    e.block("metadata", s.getMetadata(), MetadataKey.class, AdmMetadataKey.class, AdmCommonMetadataKey.class);
                    e.add("data", d.getComments(), Map.of("EPOCH", String.valueOf(CcsdsKeys.show(date(d.getEpoch())))), (a, b) -> false);
                    d.getQuaternionBlock().ifPresent(b -> { e.block("quaternion", b, ApmQuaternionKey.class); endpoints(e, b.getEndpoints(), "Q_DIR"); });
                    d.getEulerBlock().ifPresent(b -> { e.block("Euler angles", b, EulerKey.class); endpoints(e, b.getEndpoints(), "EULER_DIR"); });
                    d.getAngularVelocityBlock().ifPresent(b -> { e.block("angular velocity", b, AngularVelocityKey.class); endpoints(e, b.getEndpoints(), ""); });
                    d.getSpinStabilizedBlock().ifPresent(b -> { e.block("spin", b, SpinStabilizedKey.class); endpoints(e, b.getEndpoints(), "SPIN_DIR"); });
                    d.getInertiaBlock().ifPresent(b -> e.block("inertia", b, InertiaKey.class));
                    for (var man : d.getManeuvers()) e.block("maneuver", man, org.orekit.files.ccsds.ndm.adm.apm.ManeuverKey.class);
                }
            }
            case Ocm m -> {
                e.header(m.getHeader());
                OcmData d = m.getData();
                e.block("metadata", m.getMetadata(), MetadataKey.class, OdmMetadataKey.class, OcmMetadataKey.class);
                for (var b : d.getTrajectoryBlocks()) e.block("trajectory", b.getMetadata(), TrajectoryStateHistoryMetadataKey.class);
                for (var b : d.getCovarianceBlocks()) e.block("covariances", b.getMetadata(), OrbitCovarianceHistoryMetadataKey.class);
                for (var b : d.getManeuverBlocks()) {
                    e.block("maneuvers", b.getMetadata(), OrbitManeuverHistoryMetadataKey.class);
                    if (b.getMetadata().getManComposition().contains(ManeuverFieldType.DEPLOY_ID))
                        e.sections.getLast().values().put("DEPLOY_ID", CcsdsKeys.show(b.getManeuvers().stream().map(OrbitManeuver::getDeployId).toList()));
                }
                e.block("physical properties", d.getPhysicBlock().orElse(null), OrbitPhysicalPropertiesKey.class);
                d.getPerturbationsBlock().ifPresent(p -> {
                    e.block("perturbations", p, PerturbationsKey.class);
                    p.getGravityModel().ifPresent(g -> e.sections.getLast().values().put("GRAVITY_MODEL", "t:" + g + ": " + p.getGravityDegree().get() + "D " + p.getGravityOrder().get() + "O"));
                });
                e.block("orbit determination", d.getOrbitDeterminationBlock().orElse(null), OrbitDeterminationKey.class);
                e.user(d.getUserDefinedBlock().orElse(null));
                e.map("body", "mu", field(m, "mu"));
            }
            case Acm m -> {
                e.header(m.getHeader());
                AcmData d = m.getData();
                e.block("metadata", m.getMetadata(), MetadataKey.class, AdmMetadataKey.class, AcmMetadataKey.class);
                for (var b : d.getAttitudeBlocks()) {
                    e.block("attitudes", b.getMetadata(), AttitudeStateHistoryMetadataKey.class);
                    endpoints(e, b.getMetadata().getEndpoints(), "");
                }
                e.block("physical properties", d.getPhysicBlock().orElse(null), AttitudePhysicalPropertiesKey.class);
                for (var b : d.getCovarianceBlocks()) e.block("covariances", b.getMetadata(), AttitudeCovarianceHistoryMetadataKey.class);
                for (var b : d.getManeuverBlocks()) e.block("maneuver", b, AttitudeManeuverKey.class);
                d.getAttitudeDeterminationBlock().ifPresent(b -> {
                    e.block("attitude determination", b, AttitudeDeterminationKey.class);
                    endpoints(e, b.getEndpoints(), "");
                    for (var s : b.getSensorsUsed()) e.block("sensor", s, AttitudeDeterminationSensorKey.class);
                });
                e.user(d.getUserDefinedBlock().orElse(null));
            }
            case Ndm m -> e.add("ndm", m.getComments(), Map.of(), (a, b) -> false);
            case Oem m -> e.header(m.getHeader());
            default -> throw new IllegalStateException();
        }
        return e;
    }

    static void endpoints(Expected e, AttitudeEndpoints ends, String direction) {
        var values = e.sections.getLast().values();
        values.put("REF_FRAME_A", CcsdsKeys.show(ends.getFrameA()));
        values.put("REF_FRAME_B", CcsdsKeys.show(ends.getFrameB()));
        if (field(ends, "a2b") != null) values.put(direction, CcsdsKeys.show(field(ends, "a2b")));
    }

    static Object field(Object of, String name) {
        try {
            var f = of.getClass().getDeclaredField(name);
            f.setAccessible(true);
            return f.get(of);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** The parsed date instead of its text. */
    static void frameEpoch(Expected e, OdmCommonMetadata m) {
        m.getFrameEpoch().ifPresent(d -> e.sections.getLast().values().put("REF_FRAME_EPOCH", CcsdsKeys.show(d)));
    }

    /** Both anomalies share a field. */
    static void elements(Expected e, KeplerianElements k) {
        if (k == null) return;
        e.block("elements", k, KeplerianElementsKey.class);
        e.sections.getLast().values().remove(k.getAnomalyType() == org.orekit.orbits.PositionAngleType.TRUE ? "MEAN_ANOMALY" : "TRUE_ANOMALY");
    }

    static void same(String what, Object java, Object rust) {
        compared++;
        if (!Objects.equals(java, rust) && differ++ == 0) first = what + ": java=" + java + " rust=" + rust;
    }

    static void sections(Expected e, List<Section> got) {
        same("sections", e.sections.stream().map(Section::name).toList(), got.stream().map(Section::name).toList());
        for (int i = 0; i < Math.min(e.sections.size(), got.size()); i++) {
            Section want = e.sections.get(i), have = got.get(i);
            var twins = e.twins.get(i);
            same("comments of " + want.name(), want.comments(), have.comments());
            Set<String> keys = new TreeSet<>(want.values().keySet());
            keys.addAll(have.values().keySet());
            for (String key : keys) {
                String v = have.values().get(key);
                // the value may be stored under another name of the key
                if (v == null) v = have.values().keySet().stream().filter(k -> twins.test(key, k)).findFirst().map(have.values()::get).orElse(null);
                same(want.name() + " " + key, want.values().get(key), v);
            }
        }
    }

    /** States from the mean elements of an OMM with the SGP4 model. */
    static void sgp4(Omm m, RustCcsds rust) {
        if (m.getSegments().isEmpty()) return;
        List<AbsoluteDate> dates = IntStream.range(0, 20).mapToObj(i -> m.getDate().shiftedBy(3000.0 * (i - 5))).toList();
        List<PVCoordinates> states = null;
        boolean made = false;
        try {
            TLE tle = m.generateTLE();
            made = true;
            TLEPropagator p = TLEPropagator.selectExtrapolator(tle, GroundParity.teme);
            states = dates.stream().map(d -> { try { return p.getPVCoordinates(d); } catch (RuntimeException e) { return new PVCoordinates(org.hipparchus.geometry.euclidean.threed.Vector3D.NaN, org.hipparchus.geometry.euclidean.threed.Vector3D.NaN); } }).toList();
        } catch (RuntimeException e) { }
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(48L * dates.size(), 8);
            boolean usable = true;
            try { rust.sgp4(dates.size(), RustTles.epochs(arena, dates), out); } catch (IllegalArgumentException e) { usable = false; }
            // from an epoch that is not a number Orekit makes a model without states, or none; the port makes none
            if (Double.isNaN(m.getDate().durationFrom(AbsoluteDate.J2000_EPOCH))) {
                same("SGP4 without an epoch", states == null || states.stream().allMatch(s -> s.getPosition().isNaN()), !usable);
                return;
            }
            same("SGP4 can be used", made, usable);
            // Orekit refuses at once elements without a state at their epoch
            if (made && states == null) same("SGP4 state at the epoch", Double.NaN, out.getAtIndex(JAVA_DOUBLE, 6L * 5));
            for (int i = 0; usable && states != null && i < dates.size(); i++) for (int k = 0; k < 6; k++)
                same("SGP4 state", (k < 3 ? states.get(i).getPosition() : states.get(i).getVelocity()).toArray()[k % 3], out.getAtIndex(JAVA_DOUBLE, 6L * i + k));
        }
    }

    static void observations(ObservationsBlock want, RustCcsds.Table have) {
        List<Observation> list = want.getObservations();
        same("number of observations", (long) list.size(), have == null ? null : have.rows());
        if (have == null) return;
        for (int i = 0; i < Math.min(list.size(), have.rows()); i++) {
            Observation o = list.get(i);
            same("kind of observation", o.getType().ordinal(), (int) have.kinds().get(JAVA_BYTE, i));
            same("date of observation", o.getEpoch(), have.date(i));
            same("observation", o.getMeasurement(), have.value(i, 0));
        }
    }

    static double[] motion(AngularCoordinates a) {
        return new double[] {
            a.getRotation().getQ0(), a.getRotation().getQ1(), a.getRotation().getQ2(), a.getRotation().getQ3(), a.getRotationRate().getX(), a.getRotationRate().getY(),
            a.getRotationRate().getZ(), a.getRotationAcceleration().getX(), a.getRotationAcceleration().getY(), a.getRotationAcceleration().getZ()
        };
    }

    static void tables(Ocm m, RustCcsds rust) {
        OcmData d = m.getData();
        var body = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, FramesFactory.getGCRF());
        int i = 0;
        for (var b : d.getTrajectoryBlocks()) {
            RustCcsds.Table table = rust.table(i);
            same("number of states", (long) b.getTrajectoryStates().size(), table.rows());
            double[][] states = rust.states(i++, Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING);
            for (int k = 0; k < states.length; k++) {
                var state = b.getTrajectoryStates().get(k);
                same("date of state", state.getDate(), table.date(k));
                same("number of elements", (long) state.getElements().length, (long) table.width());
                for (int j = 0; j < table.width(); j++) same("element " + j, state.getElements()[j], table.value(k, j));
                double[] want = new double[9];
                try {
                    PVCoordinates pv = state.toCartesian(body, (double) field(b, "mu"));
                    want = Stream.of(pv.getPosition(), pv.getVelocity(), pv.getAcceleration()).flatMapToDouble(v -> Arrays.stream(v.toArray())).toArray();
                } catch (RuntimeException e) { Arrays.fill(want, Double.NaN); }
                for (int j = 0; j < 9; j++) same("coordinate " + j + " of state of type " + state.getType().name(), want[j], states[k][j]);
            }
        }
        for (var b : d.getCovarianceBlocks()) {
            RustCcsds.Table table = rust.table(i++);
            same("number of covariances", (long) b.getCovariances().size(), table.rows());
            for (int k = 0; k < table.rows(); k++) {
                var c = b.getCovariances().get(k);
                same("date of covariance", c.getDate(), table.date(k));
                int n = c.getMatrix().getRowDimension();
                same("size of covariance", (long) n * (n + 1) / 2, (long) table.width());
                for (int r = 0; r < n; r++) for (int s = 0; s < n; s++) same("covariance", c.getMatrix().getEntry(r, s), table.value(k, Math.max(r, s) * (Math.max(r, s) + 1) / 2 + Math.min(r, s)));
            }
        }
        for (var b : d.getManeuverBlocks()) {
            RustCcsds.Table table = rust.table(i++);
            same("number of manoeuvres", (long) b.getManeuvers().size(), table.rows());
            for (int k = 0; k < table.rows(); k++) {
                OrbitManeuver man = b.getManeuvers().get(k);
                same("date of manoeuvre", man.getDate(), table.date(k));
                int column = 0;
                Set<ManeuverFieldType> seen = EnumSet.noneOf(ManeuverFieldType.class);
                for (ManeuverFieldType type : b.getMetadata().getManComposition()) {
                    if (type.name().startsWith("TIME_") || type == ManeuverFieldType.DEPLOY_ID || !seen.add(type)) continue;
                    same("manoeuvre " + type, value(man, type), table.value(k, column++));
                }
                same("columns of manoeuvre", (long) column, (long) table.width());
            }
        }
    }

    static double value(OrbitManeuver m, ManeuverFieldType type) {
        return switch (type) {
            case MAN_DURA -> m.getDuration();
            case DELTA_MASS -> m.getDeltaMass();
            case ACC_X -> m.getAcceleration().getX(); case ACC_Y -> m.getAcceleration().getY(); case ACC_Z -> m.getAcceleration().getZ();
            case ACC_INTERP -> m.getAccelerationInterpolation() == OnOff.ON ? 1 : 0;
            case ACC_MAG_SIGMA -> m.getAccelerationMagnitudeSigma(); case ACC_DIR_SIGMA -> m.getAccelerationDirectionSigma();
            case DV_X -> m.getDv().getX(); case DV_Y -> m.getDv().getY(); case DV_Z -> m.getDv().getZ();
            case DV_MAG_SIGMA -> m.getDvMagSigma(); case DV_DIR_SIGMA -> m.getDvDirSigma();
            case THR_X -> m.getThrust().getX(); case THR_Y -> m.getThrust().getY(); case THR_Z -> m.getThrust().getZ();
            case THR_EFFIC -> m.getThrustEfficiency();
            case THR_INTERP -> m.getThrustInterpolation() == OnOff.ON ? 1 : 0;
            case THR_ISP -> m.getThrustIsp(); case THR_MAG_SIGMA -> m.getThrustMagnitudeSigma(); case THR_DIR_SIGMA -> m.getThrustDirectionSigma();
            case DEPLOY_DV_X -> m.getDeployDv().getX(); case DEPLOY_DV_Y -> m.getDeployDv().getY(); case DEPLOY_DV_Z -> m.getDeployDv().getZ();
            case DEPLOY_MASS -> m.getDeployMass(); case DEPLOY_DV_SIGMA -> m.getDeployDvSigma(); case DEPLOY_DIR_SIGMA -> m.getDeployDirSigma();
            case DEPLOY_DV_RATIO -> m.getDeployDvRatio(); case DEPLOY_DV_CDA -> m.getDeployDvCda();
            default -> throw new IllegalStateException();
        };
    }

    /** Lets an outer frame that Orekit cannot use alone be another one; that does not change the orientation. */
    /** Replaces the outer frame, and returns what undoes this. */
    static Runnable simplify(AttitudeEndpoints ends) {
        FrameFacade a = ends.getFrameA(), b = ends.getFrameB();
        FrameFacade frame = new FrameFacade(org.orekit.frames.FramesFactory.getEME2000(), CelestialBodyFrame.EME2000, null, null, "EME2000");
        if (ends.getFrameA().asSpacecraftBodyFrame().isPresent()) ends.setFrameB(frame); else ends.setFrameA(frame);
        return () -> { ends.setFrameA(a); ends.setFrameB(b); };
    }

    static void attitudes(Apm m, RustCcsds rust) {
        for (int i = 0; i < m.getSegments().size(); i++) {
            ApmData d = m.getSegments().get(i).getData();
            RustCcsds.Table table = rust.table(i);
            List<Runnable> undo = new ArrayList<>();
            d.getQuaternionBlock().ifPresent(b -> undo.add(simplify(b.getEndpoints())));
            d.getEulerBlock().ifPresent(b -> undo.add(simplify(b.getEndpoints())));
            d.getSpinStabilizedBlock().ifPresent(b -> undo.add(simplify(b.getEndpoints())));
            Attitude a = null;
            try { a = d.getAttitude(null, null); } catch (org.orekit.errors.OrekitException e) { }
            same("number of attitudes", a == null ? 0L : 1L, table.rows());
            for (int j = 0; a != null && j < 10; j++) same("attitude, value " + j, motion(a.getOrientation())[j], table.value(0, j));
            undo.forEach(Runnable::run);
        }
    }

    /** Something without a date has one in Rust that is not a number. */
    static AbsoluteDate date(AbsoluteDate d) { return d == null ? new AbsoluteDate(TimeOffset.NaN) : d; }

    static void attitudes(Aem m, RustCcsds rust) {
        for (int i = 0; i < m.getSegments().size(); i++) {
            List<TimeStampedAngularCoordinates> list = m.getSegments().get(i).getAngularCoordinates();
            RustCcsds.Table table = rust.table(i);
            same("number of attitudes", (long) list.size(), table.rows());
            for (int k = 0; k < Math.min(list.size(), table.rows()); k++) {
                same("date of attitude", date(list.get(k).getDate()), table.date(k));
                double[] want = motion(list.get(k));
                for (int j = 0; j < 10; j++) same("attitude in the file, value " + j, want[j], j < table.width() ? table.value(k, j) : 0.0);
            }
        }
        for (var satellite : m.getSatellites().entrySet()) {
            var segments = satellite.getValue().getSegments();
            // in Orekit the interpolation ends in a NullPointerException
            if (segments.stream().flatMap(s -> s.getAngularCoordinates().stream()).anyMatch(a -> a.getDate() == null)) continue;
            interpolated(satellite.getKey(), segments, s -> s.getMetadata().getEndpoints(), segments.stream().flatMap(s -> {
                var list = s.getAngularCoordinates();
                return (list.isEmpty() ? dates(s.getStart(), s.getStop(), s.getStart()) : dates(list.getFirst().getDate(), list.getLast().getDate(), s.getStart())).stream();
            }).toList(), rust);
        }
    }

    static void tables(Acm m, RustCcsds rust) {
        AcmData d = m.getData();
        int i = 0, motions = d.getAttitudeBlocks().size() + d.getCovarianceBlocks().size();
        for (var b : d.getAttitudeBlocks()) {
            RustCcsds.Table table = rust.table(i++), converted = rust.table(motions++);
            same("number of attitudes", (long) b.getAttitudeStates().size(), table.rows());
            List<TimeStampedAngularCoordinates> list = null;
            try { list = b.getAngularCoordinates(); } catch (RuntimeException e) { }
            same("number of converted attitudes", list == null ? 0L : (long) list.size(), converted.rows());
            for (int k = 0; k < table.rows(); k++) {
                AttitudeState s = b.getAttitudeStates().get(k);
                same("date of attitude", s.getDate(), table.date(k));
                same("number of elements", (long) s.getElements().length, (long) table.width());
                for (int j = 0; j < table.width(); j++) same("element " + j, s.getElements()[j], table.value(k, j));
                for (int j = 0; list != null && j < 10; j++) same("converted attitude, value " + j, motion(list.get(k))[j], j < 7 ? converted.value(k, j) : 0.0);
            }
        }
        for (var b : d.getCovarianceBlocks()) {
            RustCcsds.Table table = rust.table(i++);
            same("number of covariances", (long) b.getCovariances().size(), table.rows());
            for (int k = 0; k < table.rows(); k++) {
                AttitudeCovariance c = b.getCovariances().get(k);
                same("date of covariance", c.getDate(), table.date(k));
                same("size of covariance", (long) c.getMatrix().getRowDimension(), (long) table.width());
                for (int j = 0; j < table.width(); j++) same("covariance", c.getMatrix().getEntry(j, j), table.value(k, j));
            }
        }
        List<AttitudeStateHistory> blocks = d.getAttitudeBlocks();
        if (blocks.isEmpty() || blocks.stream().anyMatch(b -> b.getAttitudeStates().isEmpty())) return;
        interpolated(m.getSatellites().keySet().iterator().next(), blocks, b -> b.getMetadata().getEndpoints(),
            blocks.stream().flatMap(b -> dates(b.getStart(), b.getStop(), b.getStart()).stream()).toList(), rust);
    }

    /** Attitudes between the lines of the segments of a satellite, none of which is empty. */
    static <S extends AttitudeEphemerisFile.AttitudeEphemerisSegment<TimeStampedAngularCoordinates>> void interpolated(String satellite, List<S> segments,
        Function<S, AttitudeEndpoints> ends, List<AbsoluteDate> dates, RustCcsds rust) {
        List<double[]> want = null;
        try {
            List<BoundedAttitudeProvider> providers = new ArrayList<>();
            // as the segments do, but without the change from the outer frame to one that Orekit knows
            for (S s : segments) providers.add(new TabulatedProvider(s.getAngularCoordinates(), s.getInterpolationSamples(),
                s.getAvailableDerivatives(), s.getStart(), s.getStop(), new Raw(ends.apply(s))));
            BoundedAttitudeProvider provider = new AggregateBoundedAttitudeProvider(providers);
            want = dates.stream().map(d -> { try { return motion(provider.getAttitude(null, d, Frame.getRoot()).getOrientation()); } catch (RuntimeException e) { double[] nan = new double[10]; Arrays.fill(nan, Double.NaN); return nan; } }).toList();
        } catch (RuntimeException e) { }
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(80L * dates.size(), 8);
            boolean usable = true;
            try { rust.attitudes(satellite, dates.size(), RustTles.epochs(arena, dates), out); } catch (IllegalArgumentException e) { usable = false; }
            same("attitudes can be interpolated", want != null, usable);
            for (int i = 0; usable && want != null && i < dates.size(); i++) for (int j = 0; j < 10; j++)
                same("interpolated attitude, value " + j, want.get(i)[j], out.getAtIndex(JAVA_DOUBLE, 10L * i + j));
        }
    }

    /** Dates around and between those from a first to a last one, and the start of a segment. */
    static List<AbsoluteDate> dates(AbsoluteDate first, AbsoluteDate last, AbsoluteDate start) {
        // without them Orekit cannot interpolate
        if (first == null || last == null || start == null) return List.of(AbsoluteDate.J2000_EPOCH);
        double span = last.durationFrom(first);
        return Stream.concat(IntStream.rangeClosed(-1, 12).mapToObj(k -> first.shiftedBy(span * k / 11.0)), Stream.of(start)).toList();
    }

    /** Attitudes with respect to the outer frame, whichever that is, inverted where {@link AttitudeEndpoints} does so. */
    record Raw(AttitudeEndpoints ends) implements AttitudeBuilder {
        @Override public Attitude build(Frame frame, PVCoordinatesProvider p, TimeStampedAngularCoordinates raw) {
            return new Attitude(frame, ends.isExternal2SpacecraftBody() ? raw : raw.revert());
        }
        @Override public <T extends CalculusFieldElement<T>> FieldAttitude<T> build(Frame frame, FieldPVCoordinatesProvider<T> p, TimeStampedFieldAngularCoordinates<T> raw) {
            throw new UnsupportedOperationException();
        }
    }

    /** Text of a message by Orekit. */
    static String write(Object message, Style style, double offset) throws IOException {
        StringBuilder out = new StringBuilder();
        int width = switch (message) {
            case Opm m -> OpmWriter.KVN_PADDING_WIDTH;
            case Omm m -> OmmWriter.KVN_PADDING_WIDTH;
            case Oem m -> OemWriter.KVN_PADDING_WIDTH;
            case Ocm m -> OcmWriter.KVN_PADDING_WIDTH;
            case Cdm m -> CdmWriter.KVN_PADDING_WIDTH;
            case Tdm m -> TdmWriter.KVN_PADDING_WIDTH;
            case Aem m -> AemWriter.KVN_PADDING_WIDTH;
            case Apm m -> ApmWriter.KVN_PADDING_WIDTH;
            case Acm m -> AcmWriter.KVN_PADDING_WIDTH;
            default -> 0;
        };
        Generator generator = style.isText() ? new KvnGenerator(out, width, "", offset, style.column())
            : new XmlGenerator(out, XmlGenerator.DEFAULT_INDENT, "", offset, style == Style.XML_WITH_UNITS, XmlGenerator.NDM_XML_V3_SCHEMA_LOCATION);
        WriterBuilder b = writers();
        switch (message) {
            case Opm m -> b.buildOpmWriter().writeMessage(generator, m);
            case Omm m -> b.buildOmmWriter().writeMessage(generator, m);
            case Oem m -> b.buildOemWriter().writeMessage(generator, m);
            case Ocm m -> b.buildOcmWriter().writeMessage(generator, m);
            case Cdm m -> b.buildCdmWriter().writeMessage(generator, m);
            case Tdm m -> b.buildTdmWriter().writeMessage(generator, m);
            case Aem m -> b.buildAemWriter().writeMessage(generator, m);
            case Apm m -> b.buildApmWriter().writeMessage(generator, m);
            case Acm m -> b.buildAcmWriter().writeMessage(generator, m);
            case Ndm m -> b.buildNdmWriter().writeMessage(generator, m);
            default -> throw new IllegalStateException();
        }
        return out.toString();
    }

    /** Whether Orekit would write the present time into a message. */
    static boolean undated(Object message) {
        return message instanceof Ndm n ? n.getConstituents().stream().anyMatch(CcsdsParity::undated) : ((NdmConstituent<?, ?>) message).getHeader().getCreationDate() == null;
    }

    /** Compares the texts that both write in all styles. */
    static String written(Object java, RustCcsds rust) {
        if (undated(java)) return ", without CREATION_DATE";
        if (java instanceof Ndm n && n.getConstituents().stream().anyMatch(Cdm.class::isInstance)) return ", with a CDM that Orekit cannot write";
        double offset = random.nextBoolean() ? 0 : Math.pow(10, random.nextDouble(0, 6));
        Set<String> outcomes = new TreeSet<>();
        for (Style style : Style.values()) if (!style.isText() || !(java instanceof Ndm)) outcomes.add(written(java, rust, style, offset));
        return String.join("", outcomes);
    }

    /** The second angle of an attitude that is NaN, between 0 and NaN: Java's compiler decides its sign (F334), its interpreter always gives a positive one. */
    private static final Pattern EITHER_SIGN = Pattern.compile("([ >]0\\.0(?: |</\\w+>\\s*<[^>]*>))-(90\\.0(?: |</\\w+>\\s*<[^>]*>)NaN)");
    private static final boolean INTERPRETED = System.getProperty("java.vm.info").contains("interpreted");
    static long eitherSign;

    static String positive(String text) {
        if (INTERPRETED || !text.contains("-90.0")) return text;
        return EITHER_SIGN.matcher(text).replaceAll(m -> { eitherSign++; return m.group(1) + m.group(2); });
    }

    static String written(Object java, RustCcsds rust, Style style, double offset) {
        String want = null, got = null, why = null;
        try { want = write(java, style, offset); } catch (IOException | RuntimeException e) { why = e.toString(); }
        try { got = rust.write(style, offset); } catch (IOException e) { why = why == null ? e.getMessage() : why + " / " + e.getMessage(); }
        if (want == null && got == null) return ", refused by both writers";
        if (got == null && why.contains("escaped")) return ", not well-formed if written by Orekit";
        if (want == null || got == null) {
            if (differ++ == 0) first = "written by one only: " + why;
            return ", written by one";
        }
        String[] a = positive(want).split("\n", -1), b = got.split("\n", -1);
        same("number of lines written", (long) a.length, (long) b.length);
        for (int i = 0; i < Math.min(a.length, b.length); i++) same("line written", a[i], b[i]);
        return " and written";
    }

    static void contents(Object java, RustCcsds rust) {
        sections(expected(java), rust.sections());
        switch (java) {
            case Omm m -> sgp4(m, rust);
            case Aem m -> attitudes(m, rust);
            case Apm m -> attitudes(m, rust);
            case Ocm m -> { tables(m, rust); m.getSatellites().keySet().forEach(name -> same("satellite", name, rust.satellite())); }
            case Acm m -> { tables(m, rust); m.getSatellites().keySet().forEach(name -> same("satellite", name, rust.satellite())); }
            case Tdm m -> { for (int i = 0; i < m.getSegments().size(); i++) if (m.getSegments().get(i).getData() == null) same("observations", 0L, rust.table(i) == null ? null : rust.table(i).rows()); else observations(m.getSegments().get(i).getData(), rust.table(i)); }
            case Oem m -> segments(m, rust);
            case Ndm m -> {
                List<RustCcsds> parts = rust.messages();
                same("messages", m.getConstituents().stream().map(c -> c.getClass().getSimpleName().toUpperCase()).toList(), parts.stream().map(p -> p.kind().name()).toList());
                for (int i = 0; i < Math.min(parts.size(), m.getConstituents().size()); i++) contents(m.getConstituents().get(i), parts.get(i));
            }
            default -> { }
        }
    }

    static void segments(Oem m, RustCcsds rust) {
        EphemerisFileParity.compared = EphemerisFileParity.differ = 0;
        try (Arena arena = Arena.ofConfined(); RustEphemerisFile file = rust.ephemeris()) { EphemerisFileParity.read(arena, m, file); }
        if (EphemerisFileParity.differ > 0 && differ == 0) first = EphemerisFileParity.first;
        compared += EphemerisFileParity.compared;
        differ += EphemerisFileParity.differ;
    }

    /** Compares one file; returns what happened to it. */
    static String compare(Input f) {
        Object java = null;
        String refused = null;
        try { java = java(f); } catch (RuntimeException e) { if (System.getProperty("trace") != null && !(e instanceof org.orekit.errors.OrekitException)) e.printStackTrace(); refused = String.valueOf(e.getMessage()).lines().findFirst().orElse("") + (e instanceof org.orekit.errors.OrekitException ? "" : " (" + e.getClass().getSimpleName() + ")"); }
        try (RustCcsds rust = rust(f)) {
            if (java == null) {
                if (differ++ == 0) first = "only Orekit refuses it: " + refused;
                return "only Orekit refuses it: " + refused;
            }
            contents(java, rust);
            return "read by both" + written(java, rust);
        } catch (IOException e) {
            if (java == null) return "refused by both: " + e.getMessage();
            if (STRICTER.stream().noneMatch(e.getMessage()::contains) && differ++ == 0) {
                first = "only Rust refuses it: " + e.getMessage();
                if (System.getProperty("trace") != null) System.out.println(f.name + ":\n" + new String(f.text, StandardCharsets.UTF_8));
            }
            return "only Rust refuses it: " + e.getMessage();
        }
    }

    static List<Input> files() throws IOException {
        Path resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources/ccsds");
        List<Input> files = new ArrayList<>();
        for (var from : Map.of("odm/opm", Kind.OPM, "odm/omm", Kind.OMM, "cdm", Kind.CDM, "tdm", Kind.TDM, "adm/aem", Kind.AEM, "adm/apm", Kind.APM, "odm/ocm", Kind.OCM, "adm/acm", Kind.ACM, "ndm", Kind.NDM).entrySet()) {
            try (var list = Files.walk(resources.resolve(from.getKey()))) {
                for (Path p : list.filter(Files::isRegularFile).toList()) files.add(new Input(from.getValue(), p.getFileName().toString(), Files.readAllBytes(p)));
            }
        }
        files.sort(Comparator.comparing(Input::kind).thenComparing(Input::name));
        return files;
    }

    /** Examples in XML of all kinds that can be in an NDM. */
    static List<Input> xml() throws IOException {
        List<Input> xml = new ArrayList<>(files());
        for (EphemerisFileParity.Input f : EphemerisFileParity.files()) if (f.format() == RustEphemerisFile.Format.OEM) xml.add(new Input(Kind.OEM, f.name(), f.text()));
        xml.removeIf(f -> f.kind == Kind.NDM || f.text.length > 200_000 || !new String(f.text, StandardCharsets.UTF_8).startsWith("<?xml"));
        return xml;
    }

    static <T> T one(List<T> of) { return of.get(random.nextInt(of.size())); }

    /** An attitude at one date in any of the forms that a message can have, each in its own direction, and with torques. */
    static Input attitude() {
        boolean old = random.nextBoolean();
        StringBuilder s = new StringBuilder("CCSDS_APM_VERS = " + (old ? "1.0" : "2.0") + "\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nOBJECT_NAME = A\nOBJECT_ID = 2100-017F\nTIME_SYSTEM = TAI\nEPOCH = 2021-12-31T00:00:00\n");
        java.util.function.BiConsumer<String, List<String>> numbers = (unit, keys) -> keys.forEach(k -> s.append(k + " = " + random.nextDouble(-1, 1) * (unit.startsWith("deg") ? 170 : 1) + (unit.isEmpty() ? "" : " [" + unit + "]") + "\n"));
        java.util.function.BiConsumer<String, String> frames = (block, prefix) -> {
            boolean outward = random.nextBoolean();
            if (!old) s.append(block + "_START\n");
            s.append((old ? prefix : "REF") + "_FRAME_A = " + (outward ? "SC_BODY_1" : "EME2000") + "\n" + (old ? prefix : "REF") + "_FRAME_B = " + (outward ? "EME2000" : "SC_BODY_1") + "\n");
            if (old) s.append(prefix + "_DIR = " + one(List.of("A2B", "B2A")) + "\n");
        };
        int forms = random.nextInt(1, 16);
        if ((forms & 1) != 0) {
            frames.accept("QUAT", "Q");
            numbers.accept("", List.of("Q1", "Q2", "Q3", "QC"));
            if (random.nextBoolean()) numbers.accept(old ? "" : "1/s", List.of("Q1_DOT", "Q2_DOT", "Q3_DOT", "QC_DOT"));
            if (!old) s.append("QUAT_STOP\n");
        }
        if ((forms & 2) != 0) {
            frames.accept("EULER", "EULER");
            String order = one(List.of("XYZ", "XZY", "YXZ", "YZX", "ZXY", "ZYX", "XYX", "XZX", "YXY", "YZY", "ZXZ", "ZYZ"));
            s.append("EULER_ROT_SEQ = " + (old ? order.replace('X', '1').replace('Y', '2').replace('Z', '3') : order) + "\n");
            if (old) s.append("RATE_FRAME = EULER_FRAME_" + one(List.of("A", "B")) + "\n");
            List<String> axes = order.chars().mapToObj(Character::toString).toList(), three = List.of("ANGLE_1", "ANGLE_2", "ANGLE_3");
            if (random.nextInt(4) > 0) numbers.accept("deg", old ? axes.stream().map(x -> x + "_ANGLE").toList() : three);
            if (random.nextInt(3) > 0) numbers.accept("deg/s", old ? axes.stream().map(x -> x + "_RATE").toList() : three.stream().map(x -> x + "_DOT").toList());
            if (!old) s.append("EULER_STOP\n");
        }
        if ((forms & 4) != 0 && !old) {
            frames.accept("ANGVEL", "");
            s.append("ANGVEL_FRAME = " + one(List.of("SC_BODY_1", "EME2000")) + "\n");
            numbers.accept("deg/s", List.of("ANGVEL_X", "ANGVEL_Y", "ANGVEL_Z"));
            s.append("ANGVEL_STOP\n");
        }
        if ((forms & 8) != 0) {
            frames.accept("SPIN", "SPIN");
            numbers.accept("deg", List.of("SPIN_ALPHA", "SPIN_DELTA", "SPIN_ANGLE"));
            numbers.accept("deg/s", List.of("SPIN_ANGLE_VEL"));
            int more = random.nextInt(4);
            if ((more & 1) != 0) { s.append("NUTATION = " + random.nextDouble(80) + " [deg]\nNUTATION_PER = " + random.nextDouble(1, 80) + " [s]\n"); numbers.accept("deg", List.of("NUTATION_PHASE")); }
            if (more >= 2 && !old) { numbers.accept("deg", List.of("MOMENTUM_ALPHA", "MOMENTUM_DELTA")); numbers.accept("deg/s", List.of("NUTATION_VEL")); }
            if (!old) s.append("SPIN_STOP\n");
        }
        for (int i = random.nextInt(3); i > 0; i--) {
            // one after another only with a comment in between
            s.append(old ? "COMMENT another\n" : "MAN_START\n");
            s.append("MAN_EPOCH_START = 2021-12-31T00:" + random.nextInt(10, 60) + ":00\nMAN_DURATION = 30 [s]\nMAN_REF_FRAME = SC_BODY_1\n");
            // names of either version
            numbers.accept("N*m", random.nextInt(4) > 0 != old ? List.of("MAN_TOR_X", "MAN_TOR_Y", "MAN_TOR_Z") : List.of("MAN_TOR_1", "MAN_TOR_2", "MAN_TOR_3"));
            if (!old) s.append("MAN_STOP\n");
        }
        return new Input(Kind.APM, "made up", s.toString().getBytes(StandardCharsets.UTF_8));
    }

    static final String[] TYPES = {
        "QUATERNION", "QUATERNION/DERIVATIVE", "QUATERNION/RATE", "QUATERNION/ANGVEL", "EULER_ANGLE", "EULER_ANGLE/DERIVATIVE", "EULER_ANGLE/ANGVEL", "SPIN", "SPIN/NUTATION", "SPIN/NUTATION_MOM"
    };

    /** An attitude ephemeris with an unusual combination of properties: a slow or fast tumble, or values without any order. */
    static Input attitudes(String type) {
        boolean old = random.nextBoolean(), outward = random.nextBoolean(), wild = random.nextInt(4) == 0;
        int rows = random.nextInt(2, 30), quaternion = type.startsWith("QUATERNION") ? 4 : 0;
        int columns = switch (type) { case "EULER_ANGLE" -> 3; case "QUATERNION", "SPIN" -> 4; case "QUATERNION/DERIVATIVE" -> 8; case "EULER_ANGLE/DERIVATIVE", "EULER_ANGLE/ANGVEL" -> 6; default -> 7; };
        StringBuilder s = new StringBuilder("CCSDS_AEM_VERS = " + (old ? "1.0" : "2.0") + "\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nOBJECT_NAME = A\nOBJECT_ID = 2100-017F\n");
        s.append(outward ? "REF_FRAME_A = SC_BODY_1\nREF_FRAME_B = EME2000\n" : "REF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\n");
        if (old) s.append("ATTITUDE_DIR = " + one(List.of("A2B", "B2A")) + "\nQUATERNION_TYPE = " + one(List.of("FIRST", "LAST")) + "\n");
        s.append("TIME_SYSTEM = TAI\nSTART_TIME = 2021-12-31T00:00:00\nSTOP_TIME = 2022-01-01T00:00:00\nATTITUDE_TYPE = " + type + "\nEULER_ROT_SEQ = ");
        s.append(one(List.of("XYZ", "XZY", "YXZ", "YZX", "ZXY", "ZYX", "XYX", "XZX", "YXY", "YZY", "ZXZ", "ZYZ")));
        s.append("\nRATE_FRAME = REF_FRAME_" + one(List.of("A", "B")) + "\nANGVEL_FRAME = SC_BODY_1\nINTERPOLATION_METHOD = HERMITE\nINTERPOLATION_DEGREE = " + random.nextInt(Math.min(rows, 9)) + "\nMETA_STOP\nDATA_START\n");
        double[] start = random.doubles(columns, -1, 1).toArray(), rate = random.doubles(columns, -1, 1).toArray();
        double time = 0, speed = Math.pow(10, random.nextDouble(-4, 1));
        for (int i = 0; i < rows; i++) {
            time += random.nextDouble(1, 30);
            s.append(String.format("2021-12-31T00:%02d:%09.6f", (int) time / 60, time % 60));
            for (int j = 0; j < columns; j++) {
                double angle = random.nextInt(5) == 0 && wild ? 90 * random.nextInt(-2, 3) : 100 * start[j] + speed * time * rate[j];
                double v = j < quaternion || columns == 8 ? Math.cos(j + start[j] + speed / 50 * time * rate[j]) : angle;
                s.append(' ').append(wild && random.nextBoolean() ? (float) v : v);
            }
            s.append('\n');
        }
        return new Input(Kind.AEM, "made-up", s.append("DATA_STOP\n").toString().getBytes(StandardCharsets.UTF_8));
    }

    /** Segments of attitudes with and without META_STOP and DATA_START, which Orekit joins with those before them. */
    static Input joined() {
        StringBuilder s = new StringBuilder("CCSDS_AEM_VERS = " + one(List.of("1.0", "2.0")) + "\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\n");
        int day = 0;
        for (int n = random.nextInt(2, 6), i = 0; i < n; i++) {
            String type = random.nextInt(4) == 0 ? "EULER_ANGLE" : "QUATERNION";
            int metadata = s.length();
            s.append("META_START\nOBJECT_NAME = A").append(i).append("\nOBJECT_ID = 2100-017").append((char) ('A' + i)).append("\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nATTITUDE_DIR = A2B\nTIME_SYSTEM = TAI\n");
            s.append("START_TIME = 2021-12-01T00:00:00\nSTOP_TIME = 2022-01-01T00:00:00\nATTITUDE_TYPE = ").append(type).append("\nQUATERNION_TYPE = LAST\nEULER_ROT_SEQ = XYZ\n");
            // data are only read without DATA_START if META_STOP is missing too
            int kind = i == 0 ? 0 : random.nextInt(5);
            // and metadata without an end are not checked
            boolean unfinished = kind > 1 && random.nextInt(3) == 0;
            if (unfinished) {
                String all = s.substring(metadata);
                s.setLength(metadata);
                all.lines().filter(l -> l.equals("META_START") || random.nextInt(4) != 0).forEach(l -> s.append(l).append("\n"));
            }
            if (kind < 2) s.append("META_STOP\n");
            if (kind == 0 || kind == 4) s.append("DATA_START\n");
            // comments are refused after the first attitude
            for (int rows = random.nextInt(4), k = kind == 1 || unfinished && random.nextInt(3) > 0 ? -1 : rows; k >= 0; k--) {
                if (random.nextInt(k == rows ? 3 : 30) == 0) s.append("COMMENT number ").append(random.nextInt(100)).append("\n");
                if (k > 0) s.append(String.format("2021-12-%02dT00:00:%02d", 1 + day / 60, day++ % 60)).append(random.doubles(type.equals("QUATERNION") ? 4 : 3, 0.1, 1).mapToObj(v -> " " + v).collect(Collectors.joining())).append("\n");
            }
            String late = "2021-12-20T00:00:00" + (type.equals("QUATERNION") ? " 0.1 0.2 0.3 0.4\n" : " 0.1 0.2 0.3\n");
            // without metadata, which end with the data, Orekit fails at an attitude
            boolean twice = random.nextInt(20) == 0;
            if (twice) s.append(late).append("DATA_START\n");
            s.append("DATA_STOP\n");
            if (twice && random.nextInt(3) > 0) s.append(late);
            if (random.nextInt(20) == 0) s.append("COMMENT after the data\n");
        }
        return new Input(Kind.AEM, "made-up", s.toString().getBytes(StandardCharsets.UTF_8));
    }

    private static final Pattern NUMBER = Pattern.compile("(?<![\\w.:+-])-?\\d+\\.\\d+(?:[eE][-+]?\\d+)?(?![\\w.:-])");
    private static final Pattern WHOLE = Pattern.compile("(?<== )-?\\d+(?= *\\[)");
    private static final Pattern FRACTION = Pattern.compile("(?<=T\\d\\d:\\d\\d:\\d\\d)(?:\\.\\d+)?");
    private static final Pattern SECONDS = Pattern.compile("(?<=T\\d\\d:\\d\\d:)\\d\\d(?:\\.\\d+)?");

    /** Other numbers of about the same size and other fractions of seconds, with any count of digits: the examples have few. */
    static byte[] renumbered(byte[] text) {
        StringBuilder out = new StringBuilder();
        for (String line : new String(text, StandardCharsets.UTF_8).split("(?<=\n)")) {
            if (!line.contains("_VERS") && !line.startsWith("<?xml")) {
                line = WHOLE.matcher(line).replaceAll(m -> m.group() + ".0");
                line = NUMBER.matcher(line).replaceAll(m -> {
                    if (random.nextInt(500) == 0) return "NaN";
                    double v = Double.parseDouble(m.group()) * random.nextDouble(0.999, 1.001);
                    return random.nextBoolean() ? Double.toString(v) : String.format("%." + random.nextInt(3, 17) + "e", v);
                });
                line = FRACTION.matcher(line).replaceAll(m -> random.nextInt(4) == 0 ? "" : "." + String.format("%018d", random.nextLong(1_000_000_000_000_000_000L)).substring(0, random.nextInt(1, 19)));
                // where the zero before the seconds ends
                line = SECONDS.matcher(line).replaceAll(m -> random.nextInt(8) == 0 ? one(List.of("10", "00", "00.000001", "00.0000000000000005", "00.000000000000002")) : m.group());
            }
            out.append(line);
        }
        return out.toString().getBytes(StandardCharsets.UTF_8);
    }

    private static final List<String> FRAMES = List.of("EME2000", "J2000", "GCRF", "GRC", "GTOD", "ICRF", "ITRF", "MCI", "TDR", "TEME", "TOD", "FIXED_EARTH", "WGS84", "TOD_EARTH", "TOD EARTH", "ITRF88", "ITRF1988", "ITRF89", "ITRF97",
        "ITRF1997", "ITRF00", "ITRF2000", "ITRF-2005", "ITRF2008", "ITRF08", "ITRF2014", "ITRF+2014", "ITRF2020", "ITRF20", "ITRF87", "ITRF2010", "ITRF99", "ITRF 2014", "EQW_INERTIAL", "LVLH_ROTATING", "LVLH_INERTIAL", "LVLH", "NSW_ROTATING", "NSW_INERTIAL",
        "NTW_ROTATING", "NTW_INERTIAL", "PQW_INERTIAL", "RSW_ROTATING", "RSW_INERTIAL", "RSW", "RIC", "RTN", "QSW", "TNW_ROTATING", "TNW_INERTIAL", "TNW", "SEZ_ROTATING", "SEZ_INERTIAL", "VNC_ROTATING", "VNC_INERTIAL", "TNW ROTATING",
        "ACC_1", "ACTUATOR_2", "AST", "CSS_3A", "DSS1", "ESA_1", "GYRO_FRAME_1", "GYRO_FRAME", "GYRO_1", "GYRO", "IMU_FRAME_2", "INSTRUMENT_A", "MTA_1", "RW_4", "SA_1", "SC_BODY", "SC_BODY_1", "SC BODY 1", "SENSOR_1", "STARTRACKER_1", "TAM_1", "TAM", "sc_body_1", "PLANET");
    private static final List<String> CENTERS = List.of("SUN", "MERCURY", "VENUS", "EARTH", "MOON", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE", "PLUTO", "SOLAR SYSTEM BARYCENTER", "SOLAR_SYSTEM_BARYCENTER", "SSB", "EARTH MOON BARYCENTER",
        "EARTH-MOON BARYCENTER", "EARTH BARYCENTER", "EARTH-MOON_BARYCENTER", "EMB", "CERES", "Earth", "earth moon barycenter");
    private static final Pattern FRAME = Pattern.compile("((?:FRAME|FRAME_A|FRAME_B|REF_FRAME_[AB]) *(?:= *|>))([^<\\r\\n]+)"), EQUIPMENT = Pattern.compile("ACC|ACTUATOR|AST|CSS|DSS|ESA|GYRO|IMU|INSTRUMENT|MTA|RW|SA|SC|SENSOR|STARTRACKER|TAM"), CENTER = Pattern.compile("(CENTER_NAME *(?:= *|>))([^<\\r\\n]+)"),
        ATTRIBUTE = Pattern.compile("(units|name|id|parameter)(=)\"([^\"]*)\""), CONTENT = Pattern.compile("(?<=>)[^<>&]+(?=</)");

    /** An example with other names of frames and centers, and with things that are allowed but unusual in a file of its kind. */
    static byte[] rewritten(byte[] file) {
        String text = new String(file, StandardCharsets.UTF_8);
        boolean xml = text.startsWith("<?xml");
        // what makes most files unreadable is only in some, and alone
        int odd = random.nextInt(16), equipment = FRAMES.indexOf("ACC_1");
        if (random.nextInt(4) > 0) text = FRAME.matcher(text).replaceAll(m -> {
            boolean own = EQUIPMENT.matcher(m.group(2)).lookingAt();
            return Matcher.quoteReplacement(random.nextInt(3) == 0 ? m.group() : m.group(1) + one(odd == 0 ? FRAMES : own ? FRAMES.subList(equipment, FRAMES.size() - 2) : FRAMES.subList(0, equipment)));
        });
        if (random.nextInt(3) == 0) text = CENTER.matcher(text).replaceAll(m -> Matcher.quoteReplacement(m.group(1) + one(CENTERS)));
        int many = one(List.of(3, 10, 40));
        if (xml) {
            if (random.nextInt(3) > 0) text = CONTENT.matcher(text).replaceAll(m -> {
                String c = m.group();
                if (random.nextInt(many) > 0) return Matcher.quoteReplacement(c);
                int at = random.nextInt(c.length()), code = c.codePointAt(at);
                return Matcher.quoteReplacement(switch (random.nextInt(5)) {
                    case 0 -> "<![CDATA[" + c + "]]>";
                    case 1 -> c.substring(0, at) + "&#" + code + ";" + c.substring(at + 1);
                    case 2 -> c.substring(0, at) + "&#x" + Integer.toHexString(code) + ";" + c.substring(at + 1);
                    case 3 -> c.substring(0, at) + "<!-- - in between -->" + c.substring(at);
                    default -> c + (Character.isDigit(c.charAt(c.length() - 1)) ? " " : one(List.of(" &quot;a&quot;", " &apos;b&apos;", "&amp;", " &lt;c&gt;", " \u00e9", "\t")));
                });
            });
            if (random.nextInt(4) == 0) text = ATTRIBUTE.matcher(text).replaceAll(m -> Matcher.quoteReplacement(m.group(1) + (random.nextBoolean() ? " = " : "=") + (random.nextInt(8) > 0 ? "'" + m.group(3) + "'" : "\"" + one(List.of("\t", "\n", " ", "&#32;", "&#x20;")) + m.group(3) + "\"")));
            text = text.lines().map(l -> l + (l.endsWith(">") && random.nextInt(4 * many) == 0 ? one(List.of("<!-- a comment -->", "<!---->", "<?a line?>", "<!-- a - b -->", odd == 1 ? "<!-- a -- b -->" : odd == 2 ? "<!-- a - b--->" : odd == 3 ? "<COMMENT></COMMENT>" : odd == 4 ? "<COMMENT/>" : "")) : "")).collect(Collectors.joining("\n", "", "\n"));
        } else text = text.lines().map(l -> random.nextInt(many) > 0 ? l : switch (random.nextInt(8)) {
            case 0 -> l + one(List.of(" ", "\t", " \t ", "\u00a0", "\u000b", "\f"));
            case 1 -> "  " + l;
            case 2 -> l.replaceFirst(" *= *", one(List.of("=", "  =  ", "\t=\t")));
            case 3 -> odd == 1 ? "COMMENT\n" + l : l;
            case 4 -> odd < 4 ? l + "\nCOMMENT  in  between _ " : l;
            case 5 -> l + "\n\n";
            case 6 -> odd == 5 && l.startsWith("ORIGINATOR") ? l + "\nMESSAGE_FOR = X\nMESSAGE_ID = Y" : l;
            default -> l.replaceFirst(" \\[", one(List.of("[", "  [", "\t[")));
        }).collect(Collectors.joining("\n", "", "\n"));
        if (odd == 6) text = text.replaceFirst(xml ? "(</ORIGINATOR>)" : "(ORIGINATOR *=.*)", xml ? "$1<MESSAGE_FOR>X</MESSAGE_FOR>" : "$1\nMESSAGE_FOR = X");
        if (odd == 7) text = text.replaceFirst(xml ? "<ORIGINATOR>.*</ORIGINATOR>" : "(?m)^ORIGINATOR *=.*\\R", "");
        if (odd == 8 && xml) text = text.replaceFirst("\\?>", "?>" + one(List.of("<!DOCTYPE a>", "\n<!DOCTYPE\t ndm  >", "<!-- - --><!DOCTYPE \u00e9:b-1>", "<!DOCTYPE a><!DOCTYPE a>", "<!DOCTYPE>", "<!DOCTYPEa>",
            "<!DOCTYPE 1>", "<!doctype a>", "<!DOCTYPE a SYSTEM 'b'>", "<!DOCTYPE a PUBLIC 'b' 'c'>", "<!DOCTYPE a b>")));
        if (random.nextInt(4) == 0) text = text.replace("\n", one(List.of("\r", "\r\n")));
        return text.getBytes(StandardCharsets.UTF_8);
    }

    /** The same attitudes in XML. */
    static Input inXml(Input message) {
        List<String> lines = new String(message.text, StandardCharsets.UTF_8).lines().toList();
        Map<String, String> meta = new LinkedHashMap<>();
        for (String l : lines) if (l.contains(" = ")) meta.put(l.substring(0, l.indexOf(" = ")), l.substring(l.indexOf(" = ") + 3));
        StringBuilder s = new StringBuilder("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<aem id=\"CCSDS_AEM_VERS\" version=\"" + meta.remove("CCSDS_AEM_VERS") + "\">\n<header>\n");
        BiConsumer<String, String> put = (key, value) -> s.append("<%s>%s</%s>\n".formatted(key, value, key));
        for (String key : List.of("CREATION_DATE", "ORIGINATOR")) put.accept(key, meta.remove(key));
        s.append("</header>\n<body>\n<segment>\n<metadata>\n");
        meta.forEach(put);
        s.append("</metadata>\n<data>\n");
        String type = meta.get("ATTITUDE_TYPE"), sequence = meta.get("EULER_ROT_SEQ");
        List<String> quaternion = "FIRST".equals(meta.get("QUATERNION_TYPE")) ? List.of("QC", "Q1", "Q2", "Q3") : List.of("Q1", "Q2", "Q3", "QC"), spin = List.of("SPIN_ALPHA", "SPIN_DELTA", "SPIN_ANGLE", "SPIN_ANGLE_VEL");
        List<String> angles = List.of("ANGLE_1", "ANGLE_2", "ANGLE_3"), velocity = List.of("ANGVEL_X", "ANGVEL_Y", "ANGVEL_Z");
        List<List<String>> groups = switch (type) {
            case "QUATERNION" -> List.of(List.of("quaternionEphemeris"), quaternion);
            case "QUATERNION/DERIVATIVE" -> List.of(List.of("quaternionDerivative"), quaternion, quaternion.stream().map(q -> q + "_DOT").toList());
            case "QUATERNION/RATE" -> List.of(List.of("quaternionEulerRate"), quaternion, sequence.chars().mapToObj(c -> (char) c + "_RATE").toList());
            case "QUATERNION/ANGVEL" -> List.of(List.of("quaternionAngVel"), quaternion, velocity);
            case "EULER_ANGLE" -> List.of(List.of("eulerAngle"), angles);
            case "EULER_ANGLE/DERIVATIVE" -> List.of(List.of("eulerAngleDerivative"), angles, angles.stream().map(q -> q + "_DOT").toList());
            case "EULER_ANGLE/ANGVEL" -> List.of(List.of("eulerAngleAngVel"), angles, velocity);
            case "SPIN" -> List.of(List.of("spin"), spin);
            case "SPIN/NUTATION" -> List.of(List.of("spinNutation"), spin, List.of("NUTATION", "NUTATION_PER", "NUTATION_PHASE"));
            default -> List.of(List.of("spinNutationMom"), spin, List.of("MOMENTUM_ALPHA", "MOMENTUM_DELTA", "NUTATION_VEL"));
        };
        for (String l : lines) if (l.startsWith("20")) {
            String[] words = l.split(" ");
            String outer = groups.getFirst().getFirst();
            s.append("<attitudeState>\n<" + outer + ">\n");
            put.accept("EPOCH", words[0]);
            int n = 1;
            for (List<String> group : groups.subList(1, groups.size())) {
                String inner = group.contains("QC") ? "quaternion" : group.contains("QC_DOT") ? "quaternionRate" : group.getFirst().endsWith("_RATE") ? "rotationRates" : group == velocity && type.startsWith("Q") ? "angVel" : "";
                if (!inner.isEmpty()) s.append("<" + inner + ">\n");
                for (int k = 0; k < group.size(); k++, n++) {
                    if (inner.equals("rotationRates")) s.append("<rotation%d rate=\"%s\">%s</rotation%d>\n".formatted(k + 1, group.get(k), words[n], k + 1)); else put.accept(group.get(k), words[n]);
                }
                if (!inner.isEmpty()) s.append("</" + inner + ">\n");
            }
            s.append("</" + outer + ">\n</attitudeState>\n");
        }
        return new Input(Kind.AEM, "made-up in XML", s.append("</data>\n</segment>\n</body>\n</aem>\n").toString().getBytes(StandardCharsets.UTF_8));
    }

    private static final Pattern ENTRY = Pattern.compile("^\\s*(?:([A-Z][A-Z0-9_]*)\\s*=.*|<([A-Z][A-Z0-9_]*)(?: [^>]*)?>[^<]*</\\2>\\s*)$");
    /** Other words for the values of some keys; those of the other keys with a fixed choice are in the examples. */
    private static final Map<Pattern, List<String>> WORDS = new LinkedHashMap<>();
    static {
        BiConsumer<String, Object[]> words = (key, values) -> WORDS.put(Pattern.compile("(?<=^\\s{0,20}(?:" + key + ")\\s{0,20}=\\s{0,20})[^\\s\\[].*|(?<=<(?:" + key + ")>)[^<]*"), Arrays.stream(values).flatMap(v -> v instanceof Enum<?> e ? Stream.of(e.name(), e.toString()) : Stream.of(v.toString())).distinct().toList());
        words.accept("OPS_STATUS", org.orekit.files.ccsds.ndm.odm.ocm.OpsStatus.values());
        words.accept("ORBIT_CATEGORY", org.orekit.files.ccsds.ndm.odm.ocm.OrbitCategory.values());
        words.accept("OBJECT_TYPE", org.orekit.files.ccsds.ndm.odm.ocm.ObjectType.values());
        words.accept("MAN_BASIS", org.orekit.files.ccsds.ndm.odm.ocm.ManBasis.values());
        words.accept("DC_TYPE", org.orekit.files.ccsds.definitions.DutyCycleType.values());
        words.accept("SHADOW_MODEL", org.orekit.files.ccsds.ndm.odm.ocm.ShadowModel.values());
        words.accept("AD_METHOD", org.orekit.files.ccsds.definitions.AdMethodType.values());
        words.accept("SCREEN_TYPE", org.orekit.files.ccsds.ndm.cdm.ScreenType.values());
        words.accept("SCREEN_VOLUME_SHAPE", org.orekit.files.ccsds.ndm.cdm.ScreenVolumeShape.values());
        words.accept("SCREEN_VOLUME_FRAME", org.orekit.files.ccsds.ndm.cdm.ScreenVolumeFrame.values());
        words.accept("COVARIANCE_METHOD", org.orekit.files.ccsds.ndm.cdm.CovarianceMethod.values());
        words.accept("ALT_COV_TYPE", org.orekit.files.ccsds.ndm.cdm.AltCovarianceType.values());
        words.accept("MANEUVERABLE", new String[] {"YES", "NO", "N/A", "yes", "Yes", "no", "n/a"});
        words.accept("SOLAR_RAD_PRESSURE|EARTH_TIDES|INTRACK_THRUST|OBS_BEFORE_NEXT_MESSAGE|CORRECTIONS_APPLIED", new String[] {"YES", "NO", "yes", "no", "Yes"});
        words.accept("QUATERNION_TYPE", new String[] {"FIRST", "LAST", "first", "MIDDLE"});
        words.accept("ATTITUDE_DIR|EULER_DIR|Q_DIR", new String[] {"A2B", "B2A", "a2b"});
        words.accept("RATE_FRAME", new String[] {"REF_FRAME_A", "REF_FRAME_B", "EULER_FRAME_A", "EULER_FRAME_B"});
        words.accept("[A-Z_]*(?:ALBEDO|THERMAL|GM|NUM_BIAS|RATE_BIAS|REENTRY)[A-Z_]*|BUS_MODEL|ORB_AVERAGING|EVENT", new String[] {"YES", "NO", "TRUE", "FALSE", "true", "false", "yes", "no", "1.5", "2 "});
        words.accept("TRAJ_UNITS|COV_UNITS|MAN_UNITS", new String[] {"[]", "[n/a]", "[ ]", "[km,km,km,km/s,km/s,km/s]", "[m,m,m,m/s,m/s,m/s]", "[n/a,km]", "[km**2, 1/s]"});
        words.accept("TIMETAG_REF", org.orekit.files.ccsds.ndm.tdm.TimetagReference.values());
        words.accept("INTEGRATION_REF", org.orekit.files.ccsds.ndm.tdm.IntegrationReference.values());
        words.accept("RANGE_MODE", org.orekit.files.ccsds.ndm.tdm.RangeMode.values());
        words.accept("RANGE_UNITS", org.orekit.files.ccsds.ndm.tdm.RangeUnits.values());
        words.accept("ANGLE_TYPE", org.orekit.files.ccsds.ndm.tdm.AngleType.values());
        words.accept("DATA_QUALITY", org.orekit.files.ccsds.ndm.tdm.DataQuality.values());
        words.accept("MODE", org.orekit.files.ccsds.ndm.tdm.TrackingMode.values());
        words.accept("INTERPOLATION|INTERPOLATION_METHOD", org.orekit.files.ccsds.ndm.odm.oem.InterpolationMethod.values());
        words.accept("OD_METHOD", new String[] {"BWLS : OREKIT", "SF:ODTK", "ANOTHER: TOOL", "ANOTHER", "A : B : C", "BWLS :", ": OREKIT", "bwls: orekit"});
        words.accept("OCM_DATA_ELEMENTS|ACM_DATA_ELEMENTS|MAN_COMPOSITION|MAN_PURPOSE|EPHEMERIS_NAME|SOLVE_STATES|MAN_ID|SENSORS_USED", new String[] {"A", "A,B", "A, B,", "A,,B", ",A", "A , B", "TIME_ABSOLUTE,THR_X,THR_Y,THR_Z", ",", "NONE"});
    }
    /** Entries that belong together, behind one that is in the same block. */
    static final Map<Kind, List<List<String>>> TOGETHER = Map.of(
        Kind.CDM, List.of(List.of("MISS_DISTANCE", "SCREEN_TYPE = SHAPE", "SCREEN_VOLUME_SHAPE = SPHERE", "SCREEN_VOLUME_RADIUS = 5000.5"), List.of("MISS_DISTANCE", "SCREEN_TYPE = PC", "SCREEN_PC_THRESHOLD = 1.5E-06"),
            List.of("MISS_DISTANCE", "SCREEN_TYPE = PC_MAX", "SCREEN_PC_THRESHOLD = 2.0E-06"), List.of("MISS_DISTANCE", "SCREEN_TYPE = PC", "PC_CONCEPT = x"), List.of("MISS_DISTANCE", "SCREEN_TYPE = SHAPE", "SCREEN_VOLUME_SHAPE = BOX"),
            List.of("MISS_DISTANCE", "SCREEN_TYPE = SHAPE", "SCREEN_VOLUME_SHAPE = SPHERE")),
        Kind.OCM, List.of(List.of("TRAJ_TYPE", "ORB_REVNUM = 12", "ORB_REVNUM_BASIS = 1"), List.of("TRAJ_TYPE", "ORB_REVNUM_BASIS = 0"), List.of("TRAJ_TYPE", "ORB_REVNUM = 7"), List.of("TRAJ_TYPE", "INTERPOLATION = HERMITE", "INTERPOLATION_DEGREE = 3"),
            List.of("TRAJ_TYPE", "INTERPOLATION = HERMITE", "INTERPOLATION_DEGREE = 5"), List.of("TRAJ_TYPE", "INTERPOLATION = LAGRANGE", "INTERPOLATION_DEGREE = 3"),
            List.of("DC_TYPE", "DC_TYPE = TIME_AND_ANGLE", "DC_REF_DIR = 1.0 0.0 NaN", "DC_BODY_FRAME = SENSOR_3", "DC_BODY_TRIGGER = 0.7 0.0 0.7", "DC_PA_START_ANGLE = 25.0", "DC_PA_STOP_ANGLE = 35.0"),
            List.of("DC_TYPE", "DC_TYPE = TIME", "DC_REF_DIR = 1.0 0.5 0.0", "DC_PA_START_ANGLE = 25.0"), List.of("OD_METHOD", "SEDR = 0.375"),
            List.of("COV_REF_FRAME", "COV_REF_FRAME = SC_BODY_1", "COV_FRAME_EPOCH = 1998-12-18T14:28:15.1172"), List.of("OEB_PARENT_FRAME", "OEB_PARENT_FRAME = RTN", "OEB_PARENT_FRAME_EPOCH = 1998-12-18T14:28:15.1172"),
            List.of("OEB_PARENT_FRAME", "OEB_PARENT_FRAME = SC_BODY_1", "OEB_PARENT_FRAME_EPOCH = 1998-12-18T14:28:15.1172")),
        Kind.OMM, List.of(List.of("MEAN_ELEMENT_THEORY", "MEAN_ELEMENT_THEORY = SDP4"), List.of("MEAN_ELEMENT_THEORY", "MEAN_ELEMENT_THEORY = DSST"), List.of("ECCENTRICITY", "TRUE_ANOMALY = 41.5"), List.of("ECCENTRICITY", "MEAN_MOTION = 13.5"), List.of("ECCENTRICITY", "SEMI_MAJOR_AXIS = 7000.5"),
            List.of("EPHEMERIS_TYPE", "EPHEMERIS_TYPE = 3"), List.of("EPHEMERIS_TYPE", "EPHEMERIS_TYPE = 2"), List.of("EPHEMERIS_TYPE", "EPHEMERIS_TYPE = 4", "BTERM = 0.01", "AGOM = 0.02"), List.of("BSTAR", "MEAN_MOTION_DDOT = 0.123456789"),
            List.of("BSTAR", "MEAN_MOTION_DDOT = 3.1E-7"),
            List.of("BSTAR", "MEAN_MOTION_DDOT = 2.5E-9"), List.of("BSTAR", "MEAN_MOTION_DDOT = 0.7"), List.of("BSTAR", "MEAN_MOTION_DDOT = 0.0123"), List.of("BSTAR", "MEAN_MOTION_DDOT = 1.7E-5"), List.of("NORAD_CAT_ID", "NORAD_CAT_ID = 0", "ELEMENT_SET_NO = 0", "REV_AT_EPOCH = 0"), List.of("NORAD_CAT_ID", "ELEMENT_SET_NO = -1")),
        Kind.OPM, List.of(List.of("Z_DOT", "X_DDOT = 0.001", "Y_DDOT = -0.002", "Z_DDOT = 0.003"), List.of("Z_DOT", "Z_DDOT = 0.003"), List.of("Z_DOT", "X_DDOT = 0.001", "Y_DDOT = NaN", "Z_DDOT = NaN"),
            List.of("ECCENTRICITY", "TRUE_ANOMALY = 41.5"), List.of("ECCENTRICITY", "MEAN_ANOMALY = 42.5"), List.of("ECCENTRICITY", "MEAN_ANOMALY = 42.5", "TRUE_ANOMALY = 41.5")));

    /** Entries of which a message may have none. */
    static final Map<Kind, List<String>> LACKING = Map.of(Kind.APM, List.of("Q_?\\w+", "EULER\\w+|[XYZ]_ANGLE"), Kind.CDM, List.of("ALT_COV_TYPE", "C[XYZ]_[XYZ]"), Kind.OEM, List.of("OBJECT_ID", "OBJECT_\\w+"));

    /** All entries of the examples by kind, format and block. */
    static final Map<String, List<String>> ENTRIES = new HashMap<>();
    static final Map<String, List<List<String>>> BLOCKS = new HashMap<>();

    /** For each line that is an entry the block that it is in, and null for others. */
    static List<String> blocks(List<String> lines) {
        List<String> found = new ArrayList<>();
        Deque<String> open = new ArrayDeque<>(List.of(""));
        for (String l : lines) {
            String w = l.trim();
            if (w.endsWith("_START")) open.push(w.substring(0, w.length() - 6));
            else if ((w.endsWith("_STOP") || w.startsWith("</")) && open.size() > 1) open.pop();
            else if (w.matches("<[a-zA-Z]\\w*( [^>]*[^/])?>")) open.push(w.substring(1).split("[ >]")[0]);
            found.add(ENTRY.matcher(l).matches() ? open.peek() : null);
        }
        return found;
    }

    static String key(String line) { Matcher m = ENTRY.matcher(line); return !m.matches() ? "" : m.group(1) == null ? m.group(2) : m.group(1); }

    static String place(Kind kind, List<String> lines, String block) { return kind + (lines.getFirst().startsWith("<?xml") ? " xml " : " ") + block; }

    static void collect(List<Input> files) {
        for (Input f : files) {
            List<String> lines = new String(f.text, StandardCharsets.UTF_8).lines().toList(), blocks = blocks(lines);
            if (lines.isEmpty()) continue;
            for (int i = 0; i < lines.size(); i++) {
                if (blocks.get(i) != null) ENTRIES.computeIfAbsent(place(f.kind, lines, blocks.get(i)), k -> new ArrayList<>()).add(lines.get(i));
                int end = end(lines, i);
                if (end > i && end < i + 60) BLOCKS.computeIfAbsent(place(f.kind, lines, ""), k -> new ArrayList<>()).add(lines.subList(i, end + 1));
            }
        }
    }

    /** The last line of the block that starts in a line, or the line itself. */
    static int end(List<String> lines, int start) {
        String w = lines.get(start).trim();
        String last = w.endsWith("_START") ? w.substring(0, w.length() - 5) + "STOP" : w.matches("<[a-zA-Z]\\w*( [^>]*[^/])?>") ? "</" + w.substring(1).split("[ >]")[0] + ">" : null;
        for (int i = start; last != null && i < lines.size(); i++) if (lines.get(i).trim().equals(last)) return i;
        return start;
    }

    /** Puts entries that belong together behind the first of them, which is in line {@code anchor}, or in the place of those that are near. */
    static void together(List<String> lines, int anchor, List<String> all) {
        for (String entry : all.subList(1, all.size())) {
            String key = key(entry), now = lines.getFirst().startsWith("<?xml") ? "<" + key + ">" + entry.substring(entry.indexOf('=') + 2) + "</" + key + ">" : entry;
            int same = -1;
            for (int i = Math.max(0, anchor - 12); i < Math.min(lines.size(), anchor + 40); i++) if (key(lines.get(i)).equals(key)) same = i;
            if (same >= 0) lines.set(same, now); else lines.add(anchor + 1, now);
        }
    }

    /** A message whose blocks have no lines with data, and lack some entries. */
    static byte[] emptied(byte[] file) {
        String text = new String(file, StandardCharsets.UTF_8);
        if (text.contains("</")) return withoutContent(text).getBytes(StandardCharsets.UTF_8);
        int missing = random.nextInt(1, 60);
        return text.lines().filter(l -> l.contains("=") ? random.nextInt(60) >= missing / 10 : l.strip().matches("[A-Z]+_(START|STOP)|COMMENT.*|")).collect(Collectors.joining("\n", "", "\n")).getBytes(StandardCharsets.UTF_8);
    }

    /** A message in XML where one or two of the elements that have others have nothing or only blanks instead: then they are read like a value. */
    static String withoutContent(String text) {
        List<String> lines = new ArrayList<>(text.lines().toList());
        for (int k = random.nextInt(1, 3); k > 0; k--) {
            int[] starts = IntStream.range(0, lines.size()).filter(i -> lines.get(i).strip().matches("<\\w+( [^<>]*)?(?<!/)>")).toArray();
            if (starts.length == 0) break;
            int start = starts[random.nextInt(starts.length)];
            String end = "</" + lines.get(start).strip().replaceAll("[<>]| .*", "") + ">";
            int stop = IntStream.range(start, lines.size()).filter(i -> lines.get(i).strip().equals(end)).findFirst().orElse(-1);
            if (stop < 0) continue;
            lines.subList(start + 1, stop).clear();
            switch (random.nextInt(4)) {
                case 0 -> lines.set(start, lines.get(start) + lines.remove(start + 1).strip());
                case 1 -> lines.add(start + 1, "<COMMENT>nothing else</COMMENT>");
                default -> { }
            }
        }
        return String.join("\n", lines) + "\n";
    }

    /**
     * A message in which some lines that start or end a block come twice, the second time perhaps a few lines away; in XML a whole segment
     * comes twice, the second time without some entries. In a CDM, both objects may have parameters defined by the user,
     * and in an OCM, metadata of a trajectory or a covariance may come after its first lines.
     */
    static byte[] repeated(byte[] file) {
        List<String> lines = new ArrayList<>(new String(file, StandardCharsets.UTF_8).lines().toList());
        int start = IntStream.range(0, lines.size()).filter(i -> lines.get(i).strip().equals("<segment>")).findFirst().orElse(-1);
        int end = IntStream.range(0, lines.size()).filter(i -> lines.get(i).strip().equals("</segment>")).findFirst().orElse(-1);
        if (start >= 0 && end > start) {
            List<String> again = new ArrayList<>(lines.subList(start, end + 1));
            boolean dates = random.nextBoolean();
            again.removeIf(l -> l.contains("</") && !l.strip().startsWith("</") && (dates && key(l).equals("EPOCH") || random.nextInt(60) == 0));
            lines.addAll(end + 1, again);
        }
        int[] objects = IntStream.range(0, lines.size()).filter(i -> lines.get(i).matches("OBJECT *=.*")).toArray();
        if (objects.length > 1) {
            if (random.nextBoolean()) lines.add("USER_DEFINED_OF_THE_SECOND = 2");
            if (random.nextBoolean()) lines.add(objects[1], "USER_DEFINED_OF_THE_FIRST = 1");
        }
        int[] tables = IntStream.range(0, lines.size()).filter(i -> lines.get(i).strip().matches("(TRAJ|COV)_STOP")).toArray();
        if (tables.length > 0 && random.nextBoolean()) {
            int at = tables[random.nextInt(tables.length)];
            lines.add(at, lines.get(at).contains("COV") ? one(List.of("COV_UNITS = [km]", "COV_CONFIDENCE = 3"))
                : one(List.of("ORB_REVNUM = 7", "ORB_REVNUM_BASIS = 1", "TRAJ_UNITS = [km]", "TRAJ_UNITS = [km,km,km,km/s,km/s,km/s]", "ORB_AVERAGING = OTHER")));
            if (random.nextBoolean()) return (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8);
        }
        for (int n = random.nextInt(1, 4); n > 0; n--) {
            int[] marks = IntStream.range(0, lines.size()).filter(i -> lines.get(i).strip().matches("[A-Z]+_(START|STOP)")).toArray();
            if (marks.length == 0) break;
            int at = marks[random.nextInt(marks.length)], to = random.nextBoolean() ? at + 1 : Math.clamp(at + random.nextInt(-8, 9), 1, lines.size());
            lines.add(to, lines.get(at));
        }
        return (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8);
    }

    /** An example with entries and blocks of others of its kind, without some of its own, and with other choices. */
    static byte[] mixed(Kind kind, byte[] file) {
        List<String> lines = new ArrayList<>(new String(file, StandardCharsets.UTF_8).lines().toList());
        for (int n = random.nextInt(1, 5); n > 0; n--) {
            List<String> blocks = blocks(lines);
            int[] entries = IntStream.range(0, lines.size()).filter(i -> blocks.get(i) != null).toArray();
            if (entries.length == 0) break;
            int at = entries[random.nextInt(entries.length)];
            List<List<String>> others = BLOCKS.get(place(kind, lines, ""));
            int[] starts = IntStream.range(0, lines.size()).filter(i -> end(lines, i) > i && end(lines, i) < i + 60).toArray();
            switch (random.nextInt(others == null || starts.length == 0 ? 9 : 11)) {
                case 0 -> { if (random.nextInt(3) == 0) lines.remove(at); }
                case 1, 2 -> {
                    List<String> like = ENTRIES.get(place(kind, lines, blocks.get(at)));
                    // no example has a block that lost its first line
                    if (like == null) break;
                    String other = one(like);
                    // in the place of an entry with the same key, if there is one near
                    int same = at;
                    for (int i = at; i < Math.min(lines.size(), at + 40); i++) if (key(lines.get(i)).equals(key(other))) { same = i; break; }
                    if (key(lines.get(same)).equals(key(other))) lines.set(same, other); else lines.add(at + 1, other);
                }
                case 3 -> {
                    lines.add(at + 1, lines.getFirst().startsWith("<?xml") ? "<COMMENT>here</COMMENT>" : "COMMENT here");
                    // often behind the first entry of the block, or behind one that is now the first
                    if (random.nextBoolean()) for (int i = at - 1; i >= 0 && blocks.get(at).equals(blocks.get(i)); i--) lines.remove(i);
                }
                case 4 -> {
                    var together = TOGETHER.get(kind);
                    if (together == null) break;
                    List<String> all = one(together);
                    int[] anchors = Arrays.stream(entries).filter(i -> key(lines.get(i)).equals(all.getFirst())).toArray();
                    if (anchors.length == 0) break;
                    int anchor = anchors[random.nextInt(anchors.length)];
                    together(lines, anchor, all);
                }
                case 5 -> {
                    // without the units of some entries, or with one that is not a number among several
                    for (int i : entries) {
                        // a frame that is not one of a spacecraft
                        if (key(lines.get(i)).equals("DC_BODY_FRAME") && random.nextBoolean()) lines.set(i, lines.get(i).replaceFirst("SENSOR_\\d+", one(List.of("TNW_INERTIAL", "GCRF", "X"))));
                        if (random.nextInt(4) == 0) lines.set(i, lines.get(i).replaceAll("(?<=\\d) *\\[[^\\]]*\\]$| units *= *[\"'][^\"']*[\"']", ""));
                        if (random.nextInt(6) == 0) lines.set(i, lines.get(i).replaceFirst("(?<=[ >])-?\\d\\S*(?= +-?\\d\\S* +-?\\d)", "NaN"));
                    }
                }
                case 6 -> {
                    // an entry without a value, sometimes in a message that ends soon
                    String l = lines.get(at);
                    lines.set(at, l.startsWith("<") || l.trim().startsWith("<") ? l.replaceFirst(">[^<]*<", "><") : l.replaceFirst("=.*", "= "));
                    if (random.nextInt(4) == 0) lines.subList(random.nextInt(at, lines.size()) + 1, lines.size()).clear();
                }
                case 9 -> {
                    int start = starts[random.nextInt(starts.length)], end = end(lines, start);
                    if (random.nextInt(3) == 0) lines.subList(start, end + 1).clear(); else {
                        // twice, the second time with other last digits
                        List<String> again = new ArrayList<>(lines.subList(start, end + 1));
                        if (random.nextBoolean()) again.replaceAll(l -> l.contains("=") || l.contains("</") ? l : l.replaceAll("(?<= -?\\d{1,9}\\.\\d{0,12})\\d(?=( |$))", String.valueOf(random.nextInt(10))));
                        lines.addAll(end + 1, again);
                    }
                }
                case 10 -> {
                    int start = starts[random.nextInt(starts.length)], end = end(lines, start);
                    List<String> other = one(others);
                    if (other.getFirst().trim().equals(lines.get(start).trim())) lines.subList(start, end + 1).clear(); else start = end + 1;
                    lines.addAll(start, other);
                }
                default -> {
                    for (int i : entries) for (var words : WORDS.entrySet()) if (random.nextInt(3) == 0 && lines.get(i).contains("_") | lines.get(i).contains("MODE") | lines.get(i).contains("ABLE")) {
                        Matcher m = words.getKey().matcher(lines.get(i));
                        if (m.find()) lines.set(i, lines.get(i).substring(0, m.start()) + one(words.getValue()) + lines.get(i).substring(m.end()));
                    }
                }
            }
        }
        return (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8);
    }

    /** A trajectory with elements of some type and covariances of the same type, and manoeuvres. */
    static Input orbits(OrbitElementsType type) {
        int n = type.getUnits().size();
        StringBuilder s = new StringBuilder("CCSDS_OCM_VERS = 3.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = " + one(List.of("UTC", "TAI", "TDB"))
            + "\nEPOCH_TZERO = 2016-12-31T23:59:50.25\nMETA_STOP\nTRAJ_START\nTRAJ_REF_FRAME = TOD\nTRAJ_TYPE = " + type.name() + "\n");
        // units like the usual ones, sometimes with a rounding error in the factor
        Supplier<String> units = () -> random.nextBoolean() ? "" : type.getUnits().stream().map(u -> {
            int k = random.nextInt(3, 200);
            return u.getName().equals("n/a") ? "n/a" : random.nextInt(30) > 0 ? u.getName() : random.nextBoolean() ? u.getName() + "/" + k + "*" + k : u.getName().replaceFirst("^km", one(List.of("1000m", "1000*m")));
        }).collect(Collectors.joining(",", "_UNITS = [", "]\n"));
        String given = units.get();
        if (!given.isEmpty()) s.append("TRAJ").append(given);
        for (int i = 0; i < 20; i++) {
            s.append(random.nextBoolean() ? String.valueOf(random.nextDouble(-1e3, 1e3)) : "2016-12-31T23:59:" + random.nextDouble(10, 60));
            double e = random.nextDouble(0, 1.3);
            for (int j = 0; j < n; j++) {
                double v = switch (type.getUnits().get(j).getName()) {
                    case "km" -> j == 0 && e > 1 && type.name().startsWith("KEP") ? -random.nextDouble(7000, 42000) : random.nextDouble(7000, 42000);
                    case "n/a" -> j == 1 && type.name().startsWith("KEP") ? e : j == 6 ? random.nextInt(5) == 0 ? -1 : 1 : random.nextDouble(-0.75, 0.75);
                    case "km/s" -> random.nextDouble(-8, 8);
                    default -> random.nextDouble(-200, 200);
                };
                s.append(' ').append(v);
            }
            s.append('\n');
        }
        for (Ordering ordering : Ordering.values()) {
            // a date for the frame of a box that nobody names
            s.append(ordering == Ordering.LTM ? "TRAJ_STOP\nPHYS_START\nOEB_PARENT_FRAME_EPOCH = 2017-01-01T00:00:00\nPHYS_STOP\n" : "").append("COV_START\nCOV_TYPE = " + type.name() + "\nCOV_ORDERING = " + ordering + "\n");
            given = units.get();
            if (!given.isEmpty()) s.append("COV").append(given);
            int values = ordering == Ordering.LTM || ordering == Ordering.UTM ? n * (n + 1) / 2 : n * n;
            for (int i = 0; i < 3; i++) s.append(10 * i).append(random.doubles(values, -1, 1).mapToObj(v -> " " + v).collect(Collectors.joining())).append('\n');
            s.append("COV_STOP\n");
        }
        s.append("MAN_START\nMAN_ID = M\nMAN_DEVICE_ID = THR_01\nMAN_REF_FRAME = RSW_ROTATING\nMAN_COMPOSITION = TIME_ABSOLUTE,MAN_DURA,DV_X,DV_Y,DV_Z\nMAN_UNITS = [s,km/s,km/s,km/s]\n");
        // where the zero before the seconds ends
        for (String seconds : List.of("00", "09.999999999999998", "10", "10.000000000000002", "" + random.nextDouble(10, 60)))
            s.append("2017-01-01T00:00:" + seconds + " " + random.nextDouble(100) + random.doubles(3, -1, 1).mapToObj(v -> " " + v).collect(Collectors.joining()) + "\n");
        s.append("MAN_STOP\n");
        return new Input(Kind.OCM, "made-up", s.toString().getBytes(StandardCharsets.UTF_8));
    }

    /** Attitudes with elements and rates of some type, covariances and an attitude determination, all with made-up numbers. */
    static Input attitudes(AttitudeElementsType type, RateElementsType rate) {
        int n = type.getUnits().size(), m = rate.getUnits().size();
        StringBuilder s = new StringBuilder("CCSDS_ACM_VERS = 2.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\n" + one(List.of("OBJECT_NAME = A\n", "OBJECT_NAME = A\n", "INTERNATIONAL_DESIGNATOR = 2021-001A\n", "OBJECT_DESIGNATOR = 22444\n", "")) + "TIME_SYSTEM = " + one(List.of("UTC", "TAI", "TDB"))
            + "\nEPOCH_TZERO = 2016-12-31T23:59:50.25\nMETA_STOP\n");
        // sometimes all blocks begin at the same date
        boolean together = random.nextInt(4) == 0;
        for (int block = random.nextInt(1, 4), from = random.nextInt(50); block > 0; block--, from += together ? 0 : random.nextInt(-20, 40)) {
            s.append("ATT_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = " + one(List.of("SC_BODY_1", "GYRO_2", "ELSEWHERE")) + "\nEULER_ROT_SEQ = " + one(List.of("XYZ", "ZXY", "YXZ", "ZYX", "XYX", "ZXZ", "ZYZ"))
                + "\nNUMBER_STATES = " + (n + m) + "\nATT_TYPE = " + type.name() + "\nRATE_TYPE = " + rate.name() + "\n");
            for (int i = 0; i < 12; i++) {
                s.append(together && i == 0 ? from : random.nextInt(8) == 0 ? from + 10 * random.nextInt(12) : from + 10 * i + random.nextDouble());
                double[] e = random.doubles(n, -180, 180).toArray();
                if (n == 4) for (int j = 0; j < 4; j++) e[j] /= 200;
                if (n == 9) {
                    // a rotation that is rounded or, sometimes, spoilt or mirrored
                    double[][] r = new Rotation(e[0], e[1], e[2], e[3], true).getMatrix();
                    double error = random.nextInt(3) == 0 ? Math.pow(10, random.nextDouble(-7, -0.5)) : 0;
                    for (int j = 0; j < 9; j++) e[j] = r[j % 3][j / 3] + error * random.nextDouble(-1, 1);
                    if (random.nextInt(40) == 0) for (int j = 0; j < 9; j++) e[j] = -e[j];
                    for (int j = 0; j < 9 && random.nextBoolean(); j++) e[j] = (float) e[j];
                }
                for (double v : e) s.append(' ').append(v);
                for (int j = 0; j < m; j++) s.append(' ').append(random.nextDouble(-3, 3));
                s.append('\n');
            }
            s.append("ATT_STOP\n");
        }
        for (AttitudeCovarianceType c : AttitudeCovarianceType.values()) {
            s.append("COV_START\nCOV_TYPE = " + c.name() + "\n");
            for (int i = 0; i < 3; i++) s.append(10 * i).append(random.doubles(c.getUnits().size(), 0, 1e-3).mapToObj(v -> " " + v).collect(Collectors.joining())).append('\n');
            s.append("COV_STOP\n");
        }
        s.append("AD_START\nATTITUDE_STATES = QUATERNION\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\n");
        for (String key : List.of("SIGMA_U", "SIGMA_V", "RATE_PROCESS_NOISE_STDDEV")) if (random.nextInt(4) > 0) s.append(key + " = " + random.nextDouble(1e-5) + "\n");
        s.append("SENSOR_START\nSENSOR_NUMBER = 1\nSENSOR_USED = AST1\nNUMBER_SENSOR_NOISE_COVARIANCE = 2\nSENSOR_NOISE_STDDEV = " + random.nextDouble() + " " + random.nextDouble()
            + "\nSENSOR_FREQUENCY = " + random.nextDouble(20) + "\nSENSOR_STOP\nAD_STOP\n");
        return new Input(Kind.ACM, "made-up", s.toString().getBytes(StandardCharsets.UTF_8));
    }

    /** Some of the examples in XML within one message. */
    static Input several(List<Input> files) {
        StringBuilder s = new StringBuilder((other.nextInt(9) == 0 ? "\uFEFF" : "") + "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<ndm>\n");
        if (other.nextInt(9) == 0) s.append("<COMMENT>some<OBJECT_NAME>x</OBJECT_NAME>more</COMMENT>\n");
        for (int i = random.nextInt(3); i > 0; i--) s.append("<COMMENT>made_up  ").append(i).append("</COMMENT>\n");
        for (int i = random.nextInt(4); i > 0; i--) {
            String text = new String(one(files).text, StandardCharsets.UTF_8);
            s.append(text.substring(text.indexOf("?>") + 2)).append('\n');
            // the outer element may not end right after one of the same name
            if (other.nextInt(5) == 0) s.append(other.nextBoolean() ? "<ndm></ndm>\n" : "<ndm>\n<ndm> x </ndm><COMMENT/></ndm>\n");
        }
        return new Input(Kind.NDM, "made-up", s.append(random.nextInt(9) == 0 ? "<COMMENT>late</COMMENT>\n</ndm>" : "</ndm>\n").toString().getBytes(StandardCharsets.UTF_8));
    }

    static int madeUp(String what, int n, Supplier<Input> input) { return madeUp(what, n, false, input); }

    /** Only in damaged messages may Orekit lose or make up data. */
    static int madeUp(String what, int n, boolean damaged, Supplier<Input> input) {
        compared = differ = 0;
        Map<String, Integer> outcomes = new TreeMap<>();
        for (int i = 0; i < n; i++) {
            Input f = input.get();
            String outcome = compare(f);
            if (System.getProperty("show") != null && outcome.contains(System.getProperty("show"))) System.out.println("--- " + f.name + ": " + outcome + "\n" + new String(f.text, StandardCharsets.UTF_8));
            if (outcome.startsWith("only Rust") && !damaged && !outcome.contains("is not supported") && differ++ == 0) first = outcome;
            outcomes.merge(damaged ? reason(outcome) : outcome.replaceAll("line \\d+: ", ""), 1, Integer::sum);
        }
        System.out.printf("%s made-up %s: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", what, outcomes, compared, differ, differ == 0 ? "" : "; first: " + first);
        return differ == 0 ? 0 : 1;
    }

    static String reason(String outcome) {
        return outcome.replaceAll("(?s): .*", "") + (outcome.startsWith("only") ? STRICTER.stream().filter(outcome::contains).findFirst().map(r -> " (" + r + ")").orElse("") : "");
    }

    /** The examples, with NaN for one of their numbers at a time. */
    static int notNumbers(List<Input> files) {
        List<Input> changed = new ArrayList<>();
        var number = java.util.regex.Pattern.compile("(?:= *|>)([-+]?\\d+(?:\\.\\d*)?(?:[eE][-+]?\\d+)?)(?= *(?:\\[.*\\] *)?(?:\\R|</))");
        for (Input f : files) {
            String text = new String(f.text, StandardCharsets.UTF_8);
            number.matcher(text).results().limit(150).forEach(m -> changed.add(new Input(f.kind, f.name, (text.substring(0, m.start(1)) + "NaN" + text.substring(m.end(1))).getBytes(StandardCharsets.UTF_8))));
        }
        var next = changed.iterator();
        return madeUp("copies with NaN for a number", changed.size(), true, next::next);
    }

    /** The examples, with a number in one of their units or before it that does not fit in 32 bits, or without a number for the time of one line of a table. */
    static int odd(List<Input> files) {
        List<Input> changed = new ArrayList<>();
        var place = java.util.regex.Pattern.compile("(?m)(?<unit>(?<=\\[|units=\")[^\\]\"\\n]+(?=\\]|\"))|(?<=^|Line>)(?<time>-?\\d+(\\.\\d*)?)(?= +[-\\d.A-Z])");
        for (Input f : files) {
            String text = new String(f.text, StandardCharsets.UTF_8);
            for (var m : place.matcher(text).results().limit(150).toList()) for (int k = m.group("unit") == null ? 2 : 0; k < 4; k++) {
                String unit = m.group();
                // units of a list are apart by commas
                int from = unit.lastIndexOf(',') + 1;
                String of = unit.substring(from), other = k > 1 ? "NaN" : unit.substring(0, from) + switch (random.nextInt(6)) {
                    case 0 -> "4294967297" + of;
                    case 1 -> "4294967297*" + of;
                    case 2 -> of + "**4294967297";
                    case 3 -> of.replaceFirst("(\\*\\*|\\^)(\\d)", "$1429496729" + "$2").replace("4294967292", "4294967298");
                    case 4 -> "99999999999999" + of;
                    default -> "8589934594" + of;
                };
                changed.add(new Input(f.kind, f.name, (text.substring(0, m.start()) + other + text.substring(m.end())).getBytes(StandardCharsets.UTF_8)));
                if (k == 2) break;
            }
        }
        var next = changed.iterator();
        problems.clear();
        int failed = madeUp("copies with large numbers in units, or no numbers for times", changed.size(), true, next::next);
        System.out.println("     problems: " + problems);
        return failed;
    }

    /**
     * Examples with a change at one entry, for each key that there is: without it, without its value, with a comment behind it, that where it is the first of its block, without the others or before them, without its value
     * in metadata that do not end, and with each other word that it can have. Then those with entries that belong together.
     */
    static int singly(List<Input> files, int part) {
        List<Input> changed = new ArrayList<>(), belonging = new ArrayList<>();
        Set<String> seen = new HashSet<>();
        for (Input f : files) {
            List<String> lines = new String(f.text, StandardCharsets.UTF_8).lines().toList(), blocks = blocks(lines);
            for (List<String> all : TOGETHER.getOrDefault(f.kind, List.of())) for (int at = 0; at < lines.size(); at++) {
                if (!key(lines.get(at)).equals(all.getFirst())) continue;
                List<String> x = new ArrayList<>(lines);
                together(x, at, all);
                belonging.add(new Input(f.kind, f.name, String.join("\n", x).getBytes(StandardCharsets.UTF_8)));
                break;
            }
            for (String lacking : LACKING.getOrDefault(f.kind, List.of())) {
                List<String> x = lines.stream().filter(l -> !key(l).matches(lacking)).toList();
                if (x.size() < lines.size()) belonging.add(new Input(f.kind, f.name, String.join("\n", x).getBytes(StandardCharsets.UTF_8)));
            }
            for (int at = 0; at < lines.size(); at++) {
                String block = blocks.get(at), l = lines.get(at);
                if (block == null || key(l).isEmpty() || !seen.add(place(f.kind, lines, block) + " " + key(l))) continue;
                for (var words : WORDS.entrySet()) {
                    Matcher m = words.getKey().matcher(l);
                    if (m.find()) for (String word : words.getValue()) {
                        List<String> x = new ArrayList<>(lines);
                        x.set(at, l.substring(0, m.start()) + word + l.substring(m.end()));
                        changed.add(new Input(f.kind, f.name, String.join("\n", x).getBytes(StandardCharsets.UTF_8)));
                    }
                }
                // the last value of the user counts
                if (l.contains("USER_DEFINED")) {
                    List<String> x = new ArrayList<>(lines);
                    x.add(at + 1, l.trim().startsWith("<") ? l.replaceFirst(">[^<]*<", ">other<") : l.replaceFirst("=.*", "= other"));
                    changed.add(new Input(f.kind, f.name, String.join("\n", x).getBytes(StandardCharsets.UTF_8)));
                }
                if (f.kind == Kind.TDM) for (String between : List.of("_", "\t", "_ _", "  ", "\u000b")) {
                    List<String> x = new ArrayList<>(lines);
                    x.set(at, l.replaceFirst("(=\\s*\\d\\S+)\\s+(\\S+)\\s*$", "$1" + between + "$2"));
                    if (!x.get(at).equals(l)) changed.add(new Input(f.kind, f.name, String.join("\n", x).getBytes(StandardCharsets.UTF_8)));
                }
                for (int change = 0; change < (block.equals("META") ? 6 : 5); change++) {
                    List<String> x = new ArrayList<>(lines);
                    if (change == 0) x.remove(at);
                    else if (change == 1 || change == 5) x.set(at, l.trim().startsWith("<") ? l.replaceFirst(">[^<]*<", "><") : l.replaceFirst("=.*", "= "));
                    else x.add(at + 1, lines.getFirst().startsWith("<?xml") ? "<COMMENT>here</COMMENT>" : "COMMENT here");
                    if (change == 5) x.remove(x.subList(at, x.size()).indexOf("META_STOP") + at);
                    if (change == 4) {
                        int start = at;
                        while (start > 0 && block.equals(blocks.get(start - 1))) start--;
                        Collections.rotate(x.subList(start, at + 2), 2);
                    }
                    if (change == 3) for (int i = at - 1; i >= 0 && block.equals(blocks.get(i)); i--) x.remove(i);
                    changed.add(new Input(f.kind, f.name, String.join("\n", x).getBytes(StandardCharsets.UTF_8)));
                }
            }
        }
        List<Input> some = Stream.concat(belonging.stream(), IntStream.range(0, changed.size()).filter(i -> i % part == 0).mapToObj(changed::get)).toList();
        var next = some.iterator();
        return madeUp("copies with a change at one entry", some.size(), true, next::next);
    }

    /** The examples in text that are not long, cut after each of their lines. */
    static int cut(List<Input> files) {
        List<Input> parts = new ArrayList<>();
        for (Input f : files) {
            List<String> lines = new String(f.text, StandardCharsets.UTF_8).lines().toList();
            if (lines.isEmpty() || lines.getFirst().startsWith("<") || lines.size() > 150) continue;
            for (int i = 1; i < lines.size(); i++) parts.add(new Input(f.kind, f.name, (String.join("\n", lines.subList(0, i)) + "\n").getBytes(StandardCharsets.UTF_8)));
        }
        var next = parts.iterator();
        return madeUp("copies cut after one of their lines", parts.size(), true, next::next);
    }

    private static final Pattern BLOCK = Pattern.compile("<([A-Za-z]\\w*)(?: [^>]*)?>\\s*<[A-Za-z]");

    /** XML messages in which each of the blocks is empty once, but for a blank, or comes again like this after itself or before each of the others. Such a block is read as if it were a value. */
    static int blanks(List<Input> xml) {
        List<Input> changed = new ArrayList<>();
        for (Input f : xml) {
            String text = new String(f.text, StandardCharsets.UTF_8);
            Map<String, Integer> starts = new TreeMap<>();
            for (Matcher m = BLOCK.matcher(text); m.find(); m.region(m.start() + 1, text.length())) starts.putIfAbsent(m.group(1), m.start());
            for (String name : starts.keySet()) {
                String blank = "<" + name + "> </" + name + ">", end = "</" + name + ">";
                int start = text.indexOf("<" + name), stop = text.indexOf(end, start);
                if (start < 0 || stop < 0) continue;
                stop += end.length();
                for (String t : List.of(text.substring(0, start) + blank + text.substring(stop), text.substring(0, stop) + blank + text.substring(stop))) changed.add(new Input(f.kind, f.name, t.getBytes(StandardCharsets.UTF_8)));
                for (int at : starts.values()) changed.add(new Input(f.kind, f.name, (text.substring(0, at) + blank + text.substring(at)).getBytes(StandardCharsets.UTF_8)));
            }
        }
        var next = changed.iterator();
        return madeUp("copies with blocks of blanks", changed.size(), true, next::next);
    }

    static void start() throws Exception {
        Path data = Setup.orekitData();
        GroundParity.frames();
        ctx = new RustContext(data);
    }

    public static void main(String[] args) throws Exception {
        start();
        // dates in UT1 and GMST
        ctx = new RustContext(Setup.orekitData(), true);
        data = MessageTimesParity.exact();
        int copies = args.length > 0 ? Integer.parseInt(args[0]) : 60, mixed = args.length > 0 ? 2 * copies : 24;
        List<Input> files = files();
        if (args.length > 2) files.removeIf(f -> !f.kind.name().equals(args[2]));
        int failed = 0, read = 0;
        List<Input> readable = new ArrayList<>();
        for (Input f : files) {
            compared = differ = 0;
            String outcome = compare(f);
            if (outcome.startsWith("read by both")) { read++; readable.add(f); }
            // the examples have nothing that Orekit loses
            if (outcome.startsWith("only Rust") && !outcome.contains("is not supported") && differ++ == 0) first = outcome;
            if (differ > 0) failed++;
            System.out.printf("%s %s: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", f.name, outcome, compared, differ, differ == 0 ? "" : "; first: " + first);
        }
        collect(files);
        failed += notNumbers(files);
        failed += odd(files);
        failed += singly(readable, args.length > 0 ? 1 : 3);
        failed += cut(files);
        String only = args.length > 2 ? args[2] : "";
        if (only.isEmpty() || only.equals("AEM")) for (String type : TYPES) failed += madeUp("attitudes of type " + type, 5 * copies, () -> attitudes(type));
        if (only.isEmpty() || only.equals("AEM")) for (String type : TYPES) failed += madeUp("attitudes in XML of type " + type, copies, () -> inXml(attitudes(type)));
        if (only.isEmpty() || only.equals("AEM")) failed += madeUp("attitudes without DATA_START", 20 * copies, true, CcsdsParity::joined);
        if (only.isEmpty() || only.equals("APM")) failed += madeUp("attitudes in many forms", 20 * copies, CcsdsParity::attitude);
        if (only.isEmpty() || only.equals("OCM")) for (OrbitElementsType type : OrbitElementsType.values()) failed += madeUp("orbits of type " + type.name(), copies, () -> orbits(type));
        if (only.isEmpty() || only.equals("ACM")) for (AttitudeElementsType type : AttitudeElementsType.values()) for (RateElementsType rate : RateElementsType.values())
            failed += madeUp("attitudes of type " + type.name() + " and " + rate.name(), copies, () -> attitudes(type, rate));
        if (only.isEmpty() || only.equals("NDM")) {
            List<Input> xml = xml();
            failed += madeUp("messages with several others", 5 * copies, () -> several(xml));
            failed += blanks(xml);
        }
        for (Kind kind : Kind.values()) for (String change : List.of("damaged", "renumbered", "rewritten", "mixed", "repeated", "emptied")) {
            compared = differ = 0;
            int shown = 0;
            Map<String, Integer> outcomes = new TreeMap<>();
            for (Input f : change.equals("rewritten") || change.equals("mixed") ? readable : files) for (int i = 0; f.kind == kind && i < (change.equals("rewritten") ? copies + 2 >> 1 : change.equals("mixed") ? mixed : copies); i++) {
                Input d = new Input(f.kind, f.name, switch (change) { case "damaged" -> EphemerisFileParity.damaged(f.text, random, 400); case "renumbered" -> renumbered(f.text); case "mixed" -> mixed(f.kind, f.text); case "repeated" -> repeated(f.text); case "emptied" -> emptied(f.text); default -> rewritten(f.text); });
                long before = differ;
                if (args.length > 1) differ = 0;
                String outcome = compare(d);
                if (args.length > 1 && differ > 0 && shown++ < Integer.parseInt(args[1])) System.out.println("--- " + f.name + ": " + outcome + (outcome.startsWith("only") ? "" : ", first: " + first) + "\n" + new String(d.text, StandardCharsets.UTF_8));
                if (args.length > 1) differ += before;
                if (args.length > 3 && outcome.contains(args[3])) System.out.println("--- " + f.name + ": " + outcome + "\n" + new String(d.text, StandardCharsets.UTF_8));
                outcomes.merge(reason(outcome), 1, Integer::sum);
            }
            if (differ > 0) failed++;
            System.out.printf("%s %s %s: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", change, kind, outcomes, compared, differ, differ == 0 ? "" : "; first: " + first);
        }
        if (eitherSign > 0) System.out.println(eitherSign + " angles of attitudes that are NaN, whose sign depends on Java's compiler, were compared without it");
        System.out.println(failed == 0 && read > 0 ? "ALL BIT-IDENTICAL in " + read + " files" : failed + " TESTS FAILED");
        System.exit(failed == 0 && read > 0 ? 0 : 1);
    }
}
