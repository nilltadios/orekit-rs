package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.regex.Pattern;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.Rotation;
import org.orekit.attitudes.*;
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
import org.orekit.frames.Frame;
import org.orekit.propagation.analytical.tle.TLEPropagator;
import org.orekit.rust.RustCcsds.Kind;
import org.orekit.rust.RustCcsds.Section;
import org.orekit.rust.RustCcsds.Style;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares CCSDS messages with Orekit, bit for bit: every value read, what is computed from them, the
 * messages written, and which files are refused. It uses the files of Orekit's own tests, copies of them that are damaged or
 * have other numbers, and made-up attitudes and orbits. Arguments: copies of each file, differing copies to print, one kind
 * of message, and a part of the outcomes whose copies are printed.
 */
public final class CcsdsParity {
    static final double MU = Constants.EIGEN5C_EARTH_MU, MASS = 1234.5;
    /** Reasons why only Rust refuses a file: Orekit drops or invents data there, or the feature is not ported. */
    static final List<String> STRICTER = List.of("is not supported", "incomplete manoeuvre", "message without data", "would be lost", "MISS_DISTANCE is missing", "the last segment is incomplete", "data without metadata", "segment without attitudes", "attitude without EPOCH", "incomplete attitude", "end of data without start", "message without EPOCH",
        "user-defined parameters in more than one object", "MAN_BEGIN_TIME is missing", "moments of inertia would be made up", "has to be XML", "needs all of");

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
    static SplittableRandom random = Seeds.random(11);
    static long compared, differ;
    static String first = "";

    static Object java(Input f) {
        DataSource source = new DataSource(f.name, () -> new ByteArrayInputStream(f.text));
        ParserBuilder builder = new ParserBuilder().withMu(MU).withDefaultMass(MASS);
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

    static RustCcsds rust(Input f) throws IOException { return new RustCcsds(ctx, f.kind, f.text, MU, MASS); }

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
                    e.block("metadata", s.getMetadata(), MetadataKey.class, TdmMetadataKey.class);
                    e.add("data", s.getData().getComments(), Map.of(), (a, b) -> false);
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
                    e.add("data", d.getComments(), Map.of("EPOCH", String.valueOf(CcsdsKeys.show(d.getEpoch()))), (a, b) -> false);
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
        List<AbsoluteDate> dates = IntStream.range(0, 20).mapToObj(i -> m.getDate().shiftedBy(3000.0 * (i - 5))).toList();
        List<PVCoordinates> states = null;
        try {
            TLEPropagator p = TLEPropagator.selectExtrapolator(m.generateTLE(), GroundParity.teme);
            states = dates.stream().map(d -> { try { return p.getPVCoordinates(d); } catch (RuntimeException e) { return new PVCoordinates(org.hipparchus.geometry.euclidean.threed.Vector3D.NaN, org.hipparchus.geometry.euclidean.threed.Vector3D.NaN); } }).toList();
        } catch (RuntimeException e) { }
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(48L * dates.size(), 8);
            boolean usable = true;
            try { rust.sgp4(dates.size(), RustTles.epochs(arena, dates), out); } catch (IllegalArgumentException e) { usable = false; }
            same("SGP4 can be used", states != null, usable);
            for (int i = 0; usable && states != null && i < dates.size(); i++) for (int k = 0; k < 6; k++)
                same("SGP4 state", (k < 3 ? states.get(i).getPosition() : states.get(i).getVelocity()).toArray()[k % 3], out.getAtIndex(JAVA_DOUBLE, 6L * i + k));
        }
    }

    static void observations(ObservationsBlock want, RustCcsds.Table have) {
        List<Observation> list = want.getObservations();
        same("number of observations", (long) list.size(), have.rows());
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
        int i = 0;
        for (var b : d.getTrajectoryBlocks()) {
            RustCcsds.Table table = rust.table(i);
            same("number of states", (long) b.getTrajectoryStates().size(), table.rows());
            double[][] states = rust.states(i++);
            for (int k = 0; k < states.length; k++) {
                var state = b.getTrajectoryStates().get(k);
                same("date of state", state.getDate(), table.date(k));
                same("number of elements", (long) state.getElements().length, (long) table.width());
                for (int j = 0; j < table.width(); j++) same("element " + j, state.getElements()[j], table.value(k, j));
                if (state.getType() == OrbitElementsType.GEODETIC) continue;
                double[] want = new double[9];
                try {
                    PVCoordinates pv = state.toCartesian(null, (double) field(b, "mu"));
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

    static void attitudes(Aem m, RustCcsds rust) {
        for (int i = 0; i < m.getSegments().size(); i++) {
            List<TimeStampedAngularCoordinates> list = m.getSegments().get(i).getAngularCoordinates();
            RustCcsds.Table table = rust.table(i);
            same("number of attitudes", (long) list.size(), table.rows());
            for (int k = 0; k < list.size(); k++) {
                same("date of attitude", list.get(k).getDate(), table.date(k));
                double[] want = motion(list.get(k));
                for (int j = 0; j < 10; j++) same("attitude in the file, value " + j, want[j], j < table.width() ? table.value(k, j) : 0.0);
            }
        }
        for (var satellite : m.getSatellites().entrySet()) {
            var segments = satellite.getValue().getSegments();
            interpolated(satellite.getKey(), segments, s -> s.getMetadata().getEndpoints(), segments.stream().flatMap(s -> dates(
                s.getAngularCoordinates().getFirst().getDate(), s.getAngularCoordinates().getLast().getDate(), s.getStart()).stream()).toList(), rust);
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
        Generator generator = style == Style.TEXT ? new KvnGenerator(out, width, "", offset, 0)
            : new XmlGenerator(out, XmlGenerator.DEFAULT_INDENT, "", offset, style == Style.XML_WITH_UNITS, XmlGenerator.NDM_XML_V3_SCHEMA_LOCATION);
        WriterBuilder b = new WriterBuilder();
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
        for (Style style : Style.values()) if (style != Style.TEXT || !(java instanceof Ndm)) outcomes.add(written(java, rust, style, offset));
        return String.join("", outcomes);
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
        String[] a = want.split("\n", -1), b = got.split("\n", -1);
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
            case Ocm m -> tables(m, rust);
            case Acm m -> tables(m, rust);
            case Tdm m -> { for (int i = 0; i < m.getSegments().size(); i++) observations(m.getSegments().get(i).getData(), rust.table(i)); }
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
            if (STRICTER.stream().noneMatch(e.getMessage()::contains) && differ++ == 0) first = "only Rust refuses it: " + e.getMessage();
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
                line = SECONDS.matcher(line).replaceAll(m -> random.nextInt(8) == 0 ? "10" : m.group());
            }
            out.append(line);
        }
        return out.toString().getBytes(StandardCharsets.UTF_8);
    }

    /** A trajectory with elements of some type and covariances of the same type, and manoeuvres. */
    static Input orbits(OrbitElementsType type) {
        int n = type.getUnits().size();
        StringBuilder s = new StringBuilder("CCSDS_OCM_VERS = 3.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = " + one(List.of("UTC", "TAI", "TDB"))
            + "\nEPOCH_TZERO = 2016-12-31T23:59:50.25\nMETA_STOP\nTRAJ_START\nTRAJ_REF_FRAME = TOD\nTRAJ_TYPE = " + type.name() + "\n");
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
        StringBuilder s = new StringBuilder("CCSDS_ACM_VERS = 2.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nOBJECT_NAME = A\nTIME_SYSTEM = " + one(List.of("UTC", "TAI", "TDB"))
            + "\nEPOCH_TZERO = 2016-12-31T23:59:50.25\nMETA_STOP\n");
        for (int block = random.nextInt(1, 4), from = random.nextInt(50); block > 0; block--, from += random.nextInt(-20, 40)) {
            s.append("ATT_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = " + one(List.of("SC_BODY_1", "GYRO_2", "ELSEWHERE")) + "\nEULER_ROT_SEQ = " + one(List.of("XYZ", "ZXY", "YXZ", "ZYX", "XYX", "ZXZ", "ZYZ"))
                + "\nNUMBER_STATES = " + (n + m) + "\nATT_TYPE = " + type.name() + "\nRATE_TYPE = " + rate.name() + "\n");
            for (int i = 0; i < 12; i++) {
                s.append(random.nextInt(8) == 0 ? from + 10 * random.nextInt(12) : from + 10 * i + random.nextDouble());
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
        StringBuilder s = new StringBuilder("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<ndm>\n");
        for (int i = random.nextInt(3); i > 0; i--) s.append("<COMMENT>made_up  ").append(i).append("</COMMENT>\n");
        for (int i = random.nextInt(4); i > 0; i--) {
            String text = new String(one(files).text, StandardCharsets.UTF_8);
            s.append(text.substring(text.indexOf("?>") + 2)).append('\n');
        }
        return new Input(Kind.NDM, "made-up", s.append(random.nextInt(9) == 0 ? "<COMMENT>late</COMMENT>\n</ndm>" : "</ndm>\n").toString().getBytes(StandardCharsets.UTF_8));
    }

    static int madeUp(String what, int n, Supplier<Input> input) { return madeUp(what, n, false, input); }

    /** Only in damaged messages may Orekit lose or make up data. */
    static int madeUp(String what, int n, boolean damaged, Supplier<Input> input) {
        compared = differ = 0;
        Map<String, Integer> outcomes = new TreeMap<>();
        for (int i = 0; i < n; i++) {
            String outcome = compare(input.get());
            if (outcome.startsWith("only Rust") && !damaged && !outcome.contains("is not supported") && differ++ == 0) first = outcome;
            outcomes.merge(outcome.replaceAll("line \\d+: ", ""), 1, Integer::sum);
        }
        System.out.printf("%s made-up %s: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", what, outcomes, compared, differ, differ == 0 ? "" : "; first: " + first);
        return differ == 0 ? 0 : 1;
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

    static void start() throws Exception {
        Path data = Setup.orekitData();
        GroundParity.frames();
        ctx = new RustContext(data);
    }

    public static void main(String[] args) throws Exception {
        start();
        int copies = args.length > 0 ? Integer.parseInt(args[0]) : 60;
        List<Input> files = files();
        if (args.length > 2) files.removeIf(f -> !f.kind.name().equals(args[2]));
        int failed = 0, read = 0;
        for (Input f : files) {
            compared = differ = 0;
            String outcome = compare(f);
            if (outcome.startsWith("read by both")) read++;
            // the examples have nothing that Orekit loses
            if (outcome.startsWith("only Rust") && !outcome.contains("is not supported") && differ++ == 0) first = outcome;
            if (differ > 0) failed++;
            System.out.printf("%s %s: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", f.name, outcome, compared, differ, differ == 0 ? "" : "; first: " + first);
        }
        failed += notNumbers(files);
        String only = args.length > 2 ? args[2] : "";
        if (only.isEmpty() || only.equals("AEM")) for (String type : TYPES) failed += madeUp("attitudes of type " + type, 5 * copies, () -> attitudes(type));
        if (only.isEmpty() || only.equals("OCM")) for (OrbitElementsType type : OrbitElementsType.values()) failed += madeUp("orbits of type " + type.name(), copies, () -> orbits(type));
        if (only.isEmpty() || only.equals("ACM")) for (AttitudeElementsType type : AttitudeElementsType.values()) for (RateElementsType rate : RateElementsType.values())
            failed += madeUp("attitudes of type " + type.name() + " and " + rate.name(), copies, () -> attitudes(type, rate));
        if (only.isEmpty() || only.equals("NDM")) {
            List<Input> xml = xml();
            failed += madeUp("messages with several others", 5 * copies, () -> several(xml));
        }
        for (Kind kind : Kind.values()) for (String change : List.of("damaged", "renumbered")) {
            compared = differ = 0;
            int shown = 0;
            Map<String, Integer> outcomes = new TreeMap<>();
            for (Input f : files) for (int i = 0; f.kind == kind && i < copies; i++) {
                Input d = new Input(f.kind, f.name, change.equals("damaged") ? EphemerisFileParity.damaged(f.text, random, 400) : renumbered(f.text));
                long before = differ;
                if (args.length > 1) differ = 0;
                String outcome = compare(d);
                if (args.length > 1 && differ > 0 && shown++ < Integer.parseInt(args[1])) System.out.println("--- " + f.name + ": " + outcome + (outcome.startsWith("only") ? "" : ", first: " + first) + "\n" + new String(d.text, StandardCharsets.UTF_8));
                if (args.length > 1) differ += before;
                if (args.length > 3 && outcome.contains(args[3])) System.out.println("--- " + f.name + ": " + outcome + "\n" + new String(d.text, StandardCharsets.UTF_8));
                outcomes.merge(outcome.replaceAll("(?s): .*", "") + (outcome.startsWith("only") ? STRICTER.stream().filter(outcome::contains).findFirst().map(r -> " (" + r + ")").orElse("") : ""), 1, Integer::sum);
            }
            if (differ > 0) failed++;
            System.out.printf("%s %s %s: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", change, kind, outcomes, compared, differ, differ == 0 ? "" : "; first: " + first);
        }
        System.out.println(failed == 0 && read > 0 ? "ALL BIT-IDENTICAL in " + read + " files" : failed + " TESTS FAILED");
        System.exit(failed == 0 && read > 0 ? 0 : 1);
    }
}
