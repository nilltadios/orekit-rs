package org.orekit.rust;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.estimation.measurements.*;
import org.orekit.frames.*;
import org.orekit.models.earth.displacement.*;
import org.orekit.rust.RustDisplacement.Move;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Something that moves a station, for Orekit and for Rust; for comparisons of measurements with such stations. */
record Moving(StationDisplacement java, Move rust) {
    private static final IERSConventions IERS = IERSConventions.IERS_2010;
    private static EOPHistory turning;
    private static RustEphemeris bodies;
    private static RustDisplacement.Ocean ocean;
    private static OceanLoading[] sites;

    /** Reads what tides need, for dates in between. Without a call of this only plates and earthquakes move stations. */
    static void open(Path data, OneAxisEllipsoid earth, AbsoluteDate from, AbsoluteDate to) throws IOException {
        close();
        bodies = new RustEphemeris(Setup.ephemeris(data), EnumSet.of(RustEphemeris.Body.SUN, RustEphemeris.Body.MOON), from, to);
        Path file = Path.of(System.getProperty("orekit.repo"), "src/test/resources/oso-blq/hardisp.blq");
        ocean = new RustDisplacement.Ocean(file);
        sites = new OceanLoadingCoefficientsBlqParser().parse(new DataSource(file.toFile())).stream().map(s -> new OceanLoading(earth, s)).toArray(OceanLoading[]::new);
    }

    static void close() {
        if (bodies != null) { bodies.close(); ocean.close(); }
        bodies = null;
    }

    /** Orekit reads the files again for each call. */
    private static synchronized EOPHistory turning() {
        if (turning == null) turning = FramesFactory.getEOPHistory(IERS, true);
        return turning;
    }

    private static Vector3D vector(SplittableRandom r, double size) { return new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5).scalarMultiply(size); }

    /** What moves a station around some date, much faster than real plates: up to three things, or none; or null for one of Orekit's class that never moves. */
    static List<Moving> some(SplittableRandom r, GeodeticPoint station, AbsoluteDate date) {
        if (r.nextBoolean()) return null;
        return Stream.generate(() -> one(r, station, date)).limit(r.nextInt(4)).toList();
    }

    private static Moving one(SplittableRandom r, GeodeticPoint station, AbsoluteDate date) {
        switch (r.nextInt(bodies == null ? 2 : 4)) {
            case 0 -> {
                AbsoluteDate since = date.shiftedBy(1e5 * (r.nextDouble() - 0.5));
                Vector3D velocity = vector(r, 1e-3);
                return new Moving(new TectonicsDisplacement(since, velocity), Move.plate(since, velocity));
            }
            case 1 -> {
                List<PsdCorrection> motions = new ArrayList<>();
                for (int i = r.nextInt(5); i > 0; i--) motions.add(new PsdCorrection(PsdCorrection.Axis.values()[r.nextInt(3)], PsdCorrection.TimeEvolution.values()[r.nextInt(2)],
                    date.shiftedBy(1e5 * (r.nextDouble() - 0.8)), 20 * r.nextDouble() - 10, 1e5 * r.nextDouble()));
                boolean onlyLast = r.nextBoolean();
                TimeSpanMap<List<PsdCorrection>> map = new TimeSpanMap<>(null);
                for (AbsoluteDate d : motions.stream().map(PsdCorrection::getEarthquakeDate).sorted().toList())
                    map.addValidAfter(motions.stream().filter(m -> onlyLast ? m.getEarthquakeDate().equals(d) : m.getEarthquakeDate().isBeforeOrEqualTo(d)).toList(), d, false);
                return new Moving(new PostSeismicDeformation(station, map), Move.earthquakes(motions, onlyLast, station));
            }
            case 2 -> {
                double radius = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, sun = Constants.JPL_SSD_SUN_EARTH_PLUS_MOON_MASS_RATIO, moon = Constants.JPL_SSD_EARTH_MOON_MASS_RATIO;
                boolean remove = r.nextBoolean();
                return new Moving(new TidalDisplacement(radius, sun, moon, CelestialBodyFactory.getSun(), CelestialBodyFactory.getMoon(), IERS, remove), Move.tides(bodies, radius, sun, moon, remove));
            }
            default -> {
                int site = r.nextInt(sites.length);
                return new Moving(sites[site], Move.ocean(ocean, site));
            }
        }
    }

    /** A station that is moved, or the one that never is if {@code moves} is null. */
    static GroundStation station(OneAxisEllipsoid earth, GeodeticPoint point, String name, List<Moving> moves) {
        TopocentricFrame frame = new TopocentricFrame(earth, point, name);
        return moves == null ? new GroundStation(frame) : new EarthBasedStation(frame, turning(), moves.stream().map(Moving::java).toArray(StationDisplacement[]::new));
    }

    static List<Move> rust(List<Moving> moves) { return moves == null ? null : moves.stream().map(Moving::rust).toList(); }
}
