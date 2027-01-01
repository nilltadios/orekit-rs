package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.stream.*;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.data.DataSource;
import org.orekit.files.ccsds.ndm.ParserBuilder;
import org.orekit.files.ccsds.ndm.odm.ocm.*;
import org.orekit.frames.FramesFactory;
import org.orekit.propagation.BoundedPropagator;
import org.orekit.rust.CcsdsFramesParity.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustCcsds.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static org.orekit.rust.CcsdsFramesParity.*;

/**
 * Compares orbits between the lines of an OCM with those of Orekit's propagators, for whole satellites and for single trajectories, in frames of a tree: examples, and made-up messages
 * as text and XML with several trajectories of all kinds of elements, degrees of interpolation, frames and orders of lines.
 */
public final class OcmStatesParity {
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING;
    static final List<OrbitElementsType> CONVERTED = Arrays.stream(OrbitElementsType.values()).filter(t -> t.name().matches("CARTP.*|KEPL.*|EQUI.*|GEOD.*")).toList();
    static int geodetic;

    static <T> T one(List<T> of) { return of.get(r.nextInt(of.size())); }

    /** Key and value, as text or in XML. */
    static String line(boolean xml, String key, Object value) { return xml ? "<" + key + ">" + value + "</" + key + ">\n" : key + " = " + value + "\n"; }

    static String message() {
        boolean xml = r.nextBoolean();
        AbsoluteDate zero = date();
        StringBuilder s = new StringBuilder(xml ? "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<ocm id=\"CCSDS_OCM_VERS\" version=\"3.0\">\n<header>\n" : "CCSDS_OCM_VERS = 3.0\n");
        s.append(line(xml, "CREATION_DATE", "2021-04-13T08:41:42")).append(line(xml, "ORIGINATOR", "X")).append(xml ? "</header>\n<body>\n<segment>\n<metadata>\n" : "META_START\n");
        for (String key : List.of("OBJECT_NAME", "INTERNATIONAL_DESIGNATOR", "OBJECT_DESIGNATOR")) if (r.nextBoolean()) s.append(line(xml, key, "S " + key.length()));
        s.append(line(xml, "TIME_SYSTEM", "UTC")).append(line(xml, "EPOCH_TZERO", zero.getComponents(TimeScalesFactory.getUTC()).toStringWithoutUtcOffset())).append(xml ? "</metadata>\n<data>\n" : "META_STOP\n");
        double start = r.nextInt(3) == 0 ? 0 : r.nextDouble(-1e4, 1e4);
        // the ellipsoid of the last trajectory is that of all
        OrbitElementsType same = r.nextInt(3) == 0 ? one(CONVERTED) : null;
        for (int k = r.nextInt(1, 5); k > 0; k--) {
            OrbitElementsType type = same != null ? same : one(CONVERTED);
            s.append(xml ? "<traj>\n" : "TRAJ_START\n").append(line(xml, "TRAJ_ID", "T" + k));
            int degree = r.nextInt(3) == 0 ? 3 : r.nextInt(0, 8), n = r.nextInt(12) == 0 ? r.nextInt(1, 4) : r.nextInt(degree + 1, degree + 15);
            if (degree != 3 || r.nextBoolean()) s.append(line(xml, "INTERPOLATION", one(List.of("HERMITE", "LAGRANGE", "LINEAR")))).append(line(xml, "INTERPOLATION_DEGREE", degree));
            if (r.nextInt(4) > 0) s.append(line(xml, "CENTER_NAME", r.nextInt(8) == 0 ? one(List.of("MOON", "MARS", "SUN", "NOWHERE")) : "EARTH"));
            if (r.nextInt(4) > 0) s.append(line(xml, "TRAJ_REF_FRAME", one(List.of("EME2000", "GCRF", "ICRF", "TEME", "TOD", "ITRF2014", "ITRF", "MOD", "GTOD", "ITRF-97", "NONE"))));
            s.append(line(xml, "TRAJ_TYPE", type.name()));
            double step = one(List.of(60.0, 600.0, r.nextDouble(1, 1000))), radius = r.nextDouble(6.8e3, 4.2e4), e = r.nextInt(5) == 0 && type.name().startsWith("KEPL") ? r.nextDouble(1.01, 2) : r.nextDouble(0, 0.7);
            double[] first = r.doubles(12, -1, 1).toArray();
            double rate = Math.sqrt(MU / Math.pow(radius * 1e3, 3));
            List<String> lines = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                double t = start + i * step, angle = first[5] * 180 + (r.nextInt(6) == 0 ? 0 : Math.toDegrees(rate * i * step)), a = Math.toRadians(angle);
                double[] state = switch (type) {
                    case KEPLERIAN, KEPLERIANMEAN -> new double[] {e > 1 ? -radius : radius, e, 90 + 80 * first[0], 180 * first[1], 180 * first[2], e > 1 ? 40 * first[5] + i * 0.1 : angle};
                    case EQUINOCTIAL, EQUINOCTIALMOD -> new double[] {radius, 0.6 * first[0], 0.6 * first[1], angle, first[2], first[3], r.nextInt(300) == 0 ? -1 : 1};
                    case GEODETIC -> new double[] {angle, (r.nextInt(5) == 0 ? 180 : 85) * Math.sin(a), 20 * first[1], 180 * first[2] + i, radius - 6300, 7 + first[3]};
                    default -> Arrays.copyOf(new double[] {radius * Math.cos(a), radius * Math.sin(a) * 0.6, radius * Math.sin(a) * 0.8, -radius * rate * Math.sin(a), radius * rate * Math.cos(a) * 0.6, radius * rate * Math.cos(a) * 0.8,
                        first[6] * 1e-3, first[7] * 1e-3, first[8] * 1e-3}, type.getUnits().size());
                };
                lines.add((r.nextInt(4) == 0 ? zero.shiftedBy(t).getComponents(TimeScalesFactory.getUTC()).toStringWithoutUtcOffset() : String.valueOf(t)) + Arrays.stream(state).mapToObj(v -> " " + v).collect(Collectors.joining()));
            }
            start += (n - 1) * step + (r.nextInt(3) == 0 ? r.nextDouble(-2, 2) * step : 0);
            if (r.nextInt(10) == 0) Collections.swap(lines, r.nextInt(n), r.nextInt(n));
            if (r.nextInt(30) == 0) lines.add(lines.get(r.nextInt(n)));
            if (r.nextInt(12) == 0) start -= r.nextDouble(4) * step * n;
            lines.forEach(l -> s.append(xml ? "<trajLine>" + l + "</trajLine>\n" : l + "\n"));
            s.append(xml ? "</traj>\n" : "TRAJ_STOP\n");
        }
        if (r.nextInt(4) == 0) s.append(xml ? "<pert>\n" : "PERT_START\n").append(line(xml, "GM", "300000")).append(xml ? "</pert>\n" : "PERT_STOP\n");
        return s + (xml ? "</data>\n</segment>\n</body>\n</ocm>\n" : "");
    }

    /** Orekit takes the ellipsoid of the last trajectory for all, and has none if that is not in geodetic coordinates. */
    static boolean without(List<TrajectoryStateHistory> blocks) {
        return blocks.getLast().getMetadata().getTrajType() != OrbitElementsType.GEODETIC && blocks.stream().anyMatch(b -> b.getMetadata().getTrajType() == OrbitElementsType.GEODETIC);
    }

    static TrajectoryStateHistory whole(TrajectoryStateHistory b) {
        return new TrajectoryStateHistory(b.getMetadata(), b.getTrajectoryStates(), new OneAxisEllipsoid(RADIUS, FLATTENING, FramesFactory.getGCRF()), b.getMu());
    }

    static boolean compare(CcsdsParity.Input f, List<Known> known) {
        Ocm java;
        try {
            java = new ParserBuilder(exact).withMu(MU).withEquatorialRadius(RADIUS).withFlattening(FLATTENING).buildOcmParser().parseMessage(new DataSource(f.name(), () -> new ByteArrayInputStream(f.text())));
        } catch (RuntimeException e) { return false; }
        try (RustCcsds rust = CcsdsParity.rust(f); Trees t = Trees.make(known)) {
            List<TrajectoryStateHistory> all = java.getData().getTrajectoryBlocks();
            if (all.isEmpty() || all.stream().anyMatch(b -> b.getTrajectoryStates().isEmpty())) return true;
            boolean without = without(all);
            if (without) geodetic++;
            List<TrajectoryStateHistory> blocks = without ? all.stream().map(OcmStatesParity::whole).toList() : all;
            String where = f.name() + "\n" + (System.getProperty("trace") == null ? "" : new String(f.text(), StandardCharsets.UTF_8));
            List<AbsoluteDate> every = new ArrayList<>();
            for (int i = 0; i < blocks.size(); i++) {
                TrajectoryStateHistory b = blocks.get(i);
                int k = i;
                List<AbsoluteDate> dates = new ArrayList<>(within(b.getStart(), b.getStop()));
                dates.add(b.getTrajectoryStates().get(r.nextInt(b.getTrajectoryStates().size())).getDate());
                every.addAll(dates);
                ephemeris(t, b::getPropagator, true, dates, where, (target, what) -> t.names().states(rust, true, k, b.getMu(), RADIUS, FLATTENING, target, what, dates));
            }
            String id = java.getSatellites().keySet().iterator().next();
            Callable<BoundedPropagator> satellite = () -> new OcmSatelliteEphemeris(id, java.getSatellites().get(id).getMu(), blocks).getPropagator();
            ephemeris(t, satellite, false, every, where, (target, what) -> t.names().states(rust, false, 0, MU, RADIUS, FLATTENING, target, what, every));
            answers.add(id, rust.satellite(), where);
            return true;
        } catch (IOException e) { return false; }
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1500, read = 0, examples = 0;
        CcsdsParity.start();
        prepare(Setup.orekitData());
        List<Known> known = new ArrayList<>(world.earth());
        known.addAll(world.bodies());
        for (CcsdsParity.Input f : CcsdsParity.files()) if (f.kind() == Kind.OCM && compare(f, known)) examples++;
        for (int i = 0; i < n; i++) if (compare(new CcsdsParity.Input(Kind.OCM, "message " + i, message().getBytes(StandardCharsets.UTF_8)), known)) read++;
        System.out.printf("%s OCM read by both: %d examples and %,d of %,d made-up ones; in %,d of them only with an ellipsoid that Orekit forgets%n", read > n * 3 / 4 ? "PASS" : "FAIL", examples, read, n, geodetic);
        answers.report();
        System.out.println(RustErrors.compared());
        RustErrors.OTHER.values().forEach(System.out::println);
        STATES.forEach((name, table) -> table.compare("orbits from an OCM, " + name));
        boolean good = BodyFramesParity.failures == 0 && read > n * 3 / 4;
        System.out.println(good ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(good ? 0 : 1);
    }
}
