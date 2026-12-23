package org.orekit.rust;

import java.nio.file.*;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.frames.*;
import org.orekit.models.earth.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares frames of two bodies, of stations and of the magnetic field with Orekit, bit for bit. */
public final class LocalFramesParity {
    static final Vector3D[] ZERO = {Vector3D.ZERO, Vector3D.ZERO, Vector3D.ZERO};

    /** A frame on both sides. */
    record Pair(Frame orekit, BodyFrame rust) { }

    /** {@code L1Frame} and {@code L2Frame} interpolate; the original of the interpolated change is exact. */
    static Pair pair(Axes axes, Center primary, Center secondary) throws Exception {
        CelestialBody a = BodyFramesParity.body(primary), b = BodyFramesParity.body(secondary);
        Frame usual = switch (axes) { case L1 -> new L1Frame(a, b); case L2 -> new L2Frame(a, b); default -> new CR3BPRotatingFrame(b.getGM() / (b.getGM() + a.getGM()), a, b); };
        return new Pair(new Frame(usual.getParent(), ExactEarth.peel(usual), "exact " + axes), new BodyFrame(primary, axes, secondary));
    }

    static Pair station(SplittableRandom r, Center c) {
        double radius = c == Center.EARTH ? Constants.WGS84_EARTH_EQUATORIAL_RADIUS : 2e6, flattening = c == Center.EARTH ? Constants.WGS84_EARTH_FLATTENING : 0.005;
        GeodeticPoint p = ShapesParity.point(r);
        var shape = new OneAxisEllipsoid(radius, flattening, BodyFramesParity.body(c).getBodyOrientedFrame());
        return new Pair(new TopocentricFrame(shape, p, "station"), new BodyFrame(c, radius, flattening, p.getLatitude(), p.getLongitude(), p.getAltitude()));
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        Path data = Setup.orekitData();
        SplittableRandom r = new SplittableRandom(23);
        TimeScale tdb = TimeScalesFactory.getTDB();
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, tdb), to = new AbsoluteDate(2030, 1, 1, tdb);

        List<Pair> usual = new ArrayList<>(), special = new ArrayList<>();
        for (Center c : Center.values()) for (Axes a : List.of(Axes.ICRF, Axes.EQUATOR, Axes.FIXED)) { BodyFrame f = new BodyFrame(c, a); usual.add(new Pair(BodyFramesParity.frame(f), f)); }
        Center[][] two = {{Center.SUN, Center.EARTH_MOON}, {Center.SUN, Center.EARTH}, {Center.SUN, Center.JUPITER}, {Center.SUN, Center.MERCURY}, {Center.EARTH, Center.MOON}, {Center.SUN, Center.PLUTO}, {Center.SUN, Center.URANUS}};
        for (Center[] c : two) for (Axes a : List.of(Axes.L1, Axes.L2, Axes.ROTATING)) special.add(pair(a, c[0], c[1]));
        // the other way round there are no Lagrange points as in Orekit, but every orientation of the orbit to the equator
        for (Center c : Center.values()) if (c != Center.SUN && c != Center.SOLAR_SYSTEM_BARYCENTER) special.add(pair(Axes.ROTATING, c, Center.SUN));
        CelestialBody earth = CelestialBodyFactory.getEarth(), moon = CelestialBodyFactory.getMoon();
        special.add(new Pair(new CR3BPRotatingFrame(0.0123, earth, moon), new BodyFrame(Center.EARTH, Axes.ROTATING, Center.MOON, 0.0123, new double[5])));
        int moving = special.size();
        for (Center c : List.of(Center.EARTH, Center.MOON, Center.MARS, Center.EARTH, Center.MOON, Center.SATURN)) for (int i = 0; i < 4; i++) special.add(station(r, c));

        BodyFramesParity.Table[] changes = new BodyFramesParity.Table[6];
        for (int i = 0; i < 6; i++) changes[i] = new BodyFramesParity.Table();
        try (RustEphemeris rust = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), from, to)) {
            for (int cluster = 0; cluster < 7; cluster++) {
                AbsoluteDate middle = cluster == 0 ? AbsoluteDate.J2000_EPOCH : from.shiftedBy((0.05 + 0.15 * (cluster - 1)) * 35 * 365.25 * 86400);
                for (int i = 0; i < n; i++) {
                    AbsoluteDate date = i % 10 == 0 ? middle : middle.shiftedBy((r.nextDouble() - 0.5) * 40 * 86400);
                    int k = i % special.size();
                    Pair a = special.get(k), b = usual.get(r.nextInt(usual.size()));
                    if (i % 3 == 0) b = special.get(r.nextInt(special.size())); else if (i % 3 == 1) b = usual.get(3 * a.rust.center().ordinal() + r.nextInt(3));
                    if (r.nextBoolean()) { Pair c = a; a = b; b = c; }
                    for (Detail d : Detail.values()) {
                        var t = changes[(k < moving ? 0 : 3) + d.ordinal()];
                        t.dates().add(date);
                        t.orekit().add(BodyFramesParity.transform(d, a.orekit, b.orekit, date));
                        t.rust().add(RustBodyFrames.transforms(rust, d, a.rust, b.rust, List.of(date))[0]);
                    }
                }
            }
            for (int i = 0; i < 6; i++) changes[i].compare((i < 3 ? "frames of two bodies, " : "stations on bodies, ") + Detail.values()[i % 3]);
        }

        Path earthFiles = Path.of(System.getProperty("orekit.repo"), "src/test/resources/earth");
        DataProvidersManager files = new DataProvidersManager();
        files.addProvider(new DirectoryCrawler(earthFiles.toFile()));
        try (RustContext context = new RustContext(data); var models = new RustMagneticField.Models(earthFiles.resolve("IGRF.COF")); var field = models.in(2012.5)) {
            Frame gcrf = FramesFactory.getGCRF(), itrf = new Frame(gcrf, new ExactEarth(false, true), "exact ITRF");
            var shape = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
            var stations = new BodyFramesParity.Table();
            var magnetic = new BodyFramesParity.Table();
            GeoMagneticField orekit = new LazyLoadedGeoMagneticFields(files).getIGRF(2012.5);
            for (int i = 0; i < 2 * n; i++) {
                AbsoluteDate date = new AbsoluteDate(2012, 1, 1, tdb).shiftedBy(3e7 * r.nextDouble());
                GeodeticPoint p = ShapesParity.point(r);
                var pv = new TopocentricFrame(shape, p, "station").getPVCoordinates(date, gcrf);
                stations.dates().add(date);
                stations.orekit().add(BodyFramesParity.join(pv.getPosition(), pv.getVelocity(), pv.getPosition(), pv.getVelocity(), pv.getAcceleration()));
                stations.rust().add(RustBodyFrames.station(context, shape.getEquatorialRadius(), shape.getFlattening(), p.getLatitude(), p.getLongitude(), p.getAltitude(), List.of(date))[0]);

                Reference reference = Reference.values()[i % 6];
                var frame = new LocalMagneticFieldFrame(gcrf, orekit, LocalMagneticFieldFrame.LOFBuilderVector.valueOf(reference.name()), itrf);
                Vector3D x = new Vector3D(6.5e6 + 3e7 * r.nextDouble() * r.nextDouble(), ShapesParity.unit(r)), v = new Vector3D(7000, ShapesParity.unit(r), 10, x.normalize().orthogonal());
                magnetic.dates().add(date);
                Vector3D a = i % 2 == 0 ? Vector3D.ZERO : new Vector3D(-3.986e14 / x.getNorm2Sq() / x.getNorm(), x);
                var pva = new PVCoordinates(x, v, a);
                Transform t = frame.transformFromInertial(date, pva);
                magnetic.orekit().add(BodyFramesParity.join(t.getRotation(), t.getRotationRate(), t.getRotationAcceleration(), t.getTranslation(), t.getVelocity(), t.getAcceleration()));
                magnetic.rust().add(RustBodyFrames.magneticFrames(context, field, reference, List.of(date), BodyFramesParity.join(x, v, a))[0]);
            }
            stations.compare("stations on the Earth in GCRF, with acceleration");
            magnetic.compare("frames along the magnetic field");
        }
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(BodyFramesParity.failures == 0 ? 0 : 1);
    }
}
