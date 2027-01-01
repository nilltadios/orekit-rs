package org.orekit.rust;

import java.util.*;
import java.util.function.IntFunction;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.rust.RustBodyFrames.Detail;
import org.orekit.rust.RustEarthFrames.Name;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Times changes between frames of a tree in both languages, one thread, frames of the Earth without interpolation. */
public final class FrameTreeBench {
    static void report(String what, RustFrameTree tree, FrameTreeParity.Pair from, FrameTreeParity.Pair to, List<AbsoluteDate> dates) throws Throwable {
        int n = dates.size();
        for (Detail detail : Detail.values()) {
            IntFunction<Rotation> one = switch (detail) {
                case STATIC -> i -> from.orekit().getStaticTransformTo(to.orekit(), dates.get(i)).getRotation();
                case KINEMATIC -> i -> from.orekit().getKinematicTransformTo(to.orekit(), dates.get(i)).getRotation();
                case FULL -> i -> from.orekit().getTransformTo(to.orekit(), dates.get(i)).getRotation();
            };
            double[] sink = new double[n];
            double[][][] out = new double[1][][];
            double[] t = TleBench.inTurn(() -> TleBench.seconds(() -> { for (int i = 0; i < n; i++) sink[i] = one.apply(i).getQ0(); }),
                () -> TleBench.seconds(() -> out[0] = tree.transforms(detail, from.rust(), to.rust(), dates)));
            double java = t[0], rust = t[1];
            for (int i = 0; i < n; i++) if (sink[i] != out[0][i][0]) throw new IllegalStateException(what + ": results differ at " + i);
            System.out.printf("%-44s %-9s Java %8.3f, Rust %7.3f us (%.1fx)%n", what, detail, java / n * 1e6, rust / n * 1e6, java / rust);
        }
    }

    public static void main(String[] args) throws Throwable {
        var data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 1, 1, TimeScalesFactory.getUTC());
        List<AbsoluteDate> dates = new ArrayList<>();
        for (int i = 0; i < 2000; i++) dates.add(start.shiftedBy(60.0 * i));
        Frame gcrf = FramesFactory.getGCRF();
        IERSConventions c = IERSConventions.IERS_2010;
        try (var world = new FrameTreeParity.World(data, start.shiftedBy(-86400), start.shiftedBy(5 * 86400)); var tree = new RustFrameTree(world.context(c, false))) {
            var parts = new EarthFramesParity.Exact(c, false, FramesFactory.getEOPHistory(c, true));
            var root = new FrameTreeParity.Pair(gcrf, RustFrameTree.GCRF);
            var itrf = new FrameTreeParity.Pair(world.exact(FramesFactory.getITRF(c, true), parts), tree.earth(world.context(c, false), Name.ITRF.ordinal()));
            var point = new GeodeticPoint(0.7, 0.3, 100);
            double radius = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, flattening = Constants.WGS84_EARTH_FLATTENING;
            var station = new FrameTreeParity.Pair(new TopocentricFrame(new OneAxisEllipsoid(radius, flattening, itrf.orekit()), point, "station"), tree.station(itrf.rust(), radius, flattening, point, "station"));
            var orbit = new CartesianOrbit(new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(0, 5300, 5300)), gcrf, start, Constants.EIGEN5C_EARTH_MU);
            var satellite = new FrameTreeParity.Pair(new LocalOrbitalFrame(gcrf, LOFType.LVLH_CCSDS, orbit, "satellite"), tree.atOrbit(RustFrameTree.GCRF, LOFType.LVLH_CCSDS, RustFrameTree.GCRF, orbit, "satellite"));
            Transform mounting = new Transform(start, new Transform(start, new Vector3D(1, 2, 3)), new Transform(start, new Rotation(new Vector3D(1, 2, 3), 0.5, RotationConvention.FRAME_TRANSFORM)));
            FrameTreeParity.Pair camera = satellite;
            for (int i = 0; i < 5; i++) camera = new FrameTreeParity.Pair(new Frame(camera.orekit(), mounting, "part " + i), tree.fixed(camera.rust(), mounting, "part " + i, false));
            report("GCRF to ITRF", tree, root, itrf, dates);
            report("GCRF to a station", tree, root, station, dates);
            report("local orbital frame to GCRF", tree, satellite, root, dates);
            report("5 fixed frames below it to a station", tree, camera, station, dates);
            report("5 fixed frames alone", tree, camera, satellite, dates);
        }
    }
}
