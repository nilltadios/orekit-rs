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
    static synchronized EOPHistory turning() {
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
            case 2 -> { return tides(r.nextBoolean()); }
            default -> {
                int site = r.nextInt(sites.length);
                return new Moving(sites[site], Move.ocean(ocean, site));
            }
        }
    }

    static Moving tides(boolean remove) {
        double radius = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS, sun = Constants.JPL_SSD_SUN_EARTH_PLUS_MOON_MASS_RATIO, moon = Constants.JPL_SSD_EARTH_MOON_MASS_RATIO;
        return new Moving(new TidalDisplacement(radius, sun, moon, CelestialBodyFactory.getSun(), CelestialBodyFactory.getMoon(), IERS, remove), Move.tides(bodies, radius, sun, moon, remove));
    }

    /** Within two days of the first or the last date for which the orientation of the Earth is known. */
    static AbsoluteDate edge(SplittableRandom r) { return (r.nextBoolean() ? turning().getStartDate() : turning().getEndDate()).shiftedBy(4 * 86400 * (r.nextDouble() - 0.5)); }

    /** The same without tides, for dates that {@link #open} has no bodies for. */
    static List<Moving> withoutTides(List<Moving> moves) { return moves == null ? null : moves.stream().filter(m -> !(m.java instanceof TidalDisplacement)).toList(); }

    /**
     * Turns the Earth of a station, or not at all, by up to half a turn and with rates of up to a tenth of its own, and chooses some of the six drivers. Gives the same for Rust, and null for a station without such drivers.
     * @param first the number of the first one
     * @param taken what must not be chosen, because another station of the measurement has chosen it already; gets what is chosen here
     */
    static RustMeasurements.EarthShift shift(SplittableRandom r, GroundStation s, AbsoluteDate date, int first, List<Integer> chosen, Set<String> taken) {
        if (!(s instanceof EarthBasedStation)) return null;
        var all = s.getParametersDrivers().subList(6, 12);
        boolean still = r.nextInt(4) == 0;
        for (int k = 0; k < 6; k++) {
            var d = all.get(k);
            // that of a drift does not matter
            d.setReferenceDate(date.shiftedBy(1e5 * (r.nextDouble() - 0.5)));
            double size = k % 2 == 0 ? r.nextInt(20) == 0 ? Math.PI - r.nextInt(2) * 1e-6 * r.nextDouble() : Math.pow(10, -9 * r.nextDouble()) : Math.pow(10, -5 - 9 * r.nextDouble());
            d.setValue(still || r.nextInt(4) == 0 ? 0 : r.nextBoolean() ? size : -size);
            d.setSelected(!taken.contains(d.getName()) && r.nextInt(3) == 0);
            if (d.isSelected()) { chosen.add(first + k); taken.add(d.getName()); }
        }
        return rust(s);
    }

    /** As the drivers of a station have it now, or null. */
    static RustMeasurements.EarthShift rust(GroundStation s) {
        if (!(s instanceof EarthBasedStation)) return null;
        var d = s.getParametersDrivers().subList(6, 12);
        var three = IntStream.range(0, 3).mapToObj(k -> new RustMeasurements.Drift(d.get(2 * k).getReferenceDate(), d.get(2 * k).getValue(), d.get(2 * k + 1).getValue())).toList();
        return new RustMeasurements.EarthShift(three.get(0), three.get(1), three.get(2));
    }

    /** A station that is moved, or the one that never is if {@code moves} is null. */
    static GroundStation station(OneAxisEllipsoid earth, GeodeticPoint point, String name, List<Moving> moves) {
        TopocentricFrame frame = new TopocentricFrame(earth, point, name);
        return moves == null ? new GroundStation(frame) : new EarthBasedStation(frame, turning(), moves.stream().map(Moving::java).toArray(StationDisplacement[]::new));
    }

    static List<Move> rust(List<Moving> moves) { return moves == null ? null : moves.stream().map(Moving::rust).toList(); }
}
