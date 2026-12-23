package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.geometry.partitioning.*;
import org.hipparchus.geometry.spherical.oned.ArcsSet;
import org.hipparchus.geometry.spherical.twod.*;
import org.orekit.bodies.*;
import org.orekit.models.earth.tessellation.Tile;
import org.orekit.orbits.KeplerianOrbit;

import static java.lang.foreign.ValueLayout.*;

/** Tiles and points that cover zones on the ground: the counterpart of {@code EllipsoidTessellator}, with regions on the sphere like {@code SphericalPolygonsSet}. */
public final class RustTessellation {
    /** The order matches the Rust side. */
    public enum Operation { UNION, INTERSECTION, DIFFERENCE, COMPLEMENT }
    /** Thrown where Orekit throws: 1 for a zone with a point where tiles have no direction, 2 for one with too many parts, 3 for one that cannot be resolved. */
    public static final class Refused extends RuntimeException {
        public final int status;
        Refused(int status) { super(List.of("no direction at a point of the zone", "too many parts", "the zone cannot be resolved").get(status - 1)); this.status = status; }
    }

    private static final MethodHandle TAKE = Native.bind("orekit_rs_numbers_take", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS));
    private static final MethodHandle REGION = Native.bind("orekit_rs_sphere_region", FunctionDescriptor.of(ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle LOOK = Native.bind("orekit_rs_sphere_look", FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle AZIMUTH = Native.bind("orekit_rs_aiming_azimuth", FunctionDescriptor.of(ADDRESS, JAVA_DOUBLE));
    private static final MethodHandle DIVERTED = Native.bind("orekit_rs_aiming_diverted", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle TRACK = Native.bind("orekit_rs_aiming_track", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT));
    private static final MethodHandle DIRECTIONS = Native.bind("orekit_rs_aiming_directions", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_aiming_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle TESSELLATE = Native.bind("orekit_rs_tessellate",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));

    private static final MethodHandle POINTS = Native.bind("orekit_rs_tile_points", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    private final MemorySegment body = Arena.ofAuto().allocate(16, 8);
    private final Aiming aiming;
    private final int quantization;

    /** @param quantization steps of the mesh for each tile */
    public RustTessellation(OneAxisEllipsoid ellipsoid, Aiming aiming, int quantization) {
        body.copyFrom(shape(ellipsoid));
        this.aiming = aiming;
        this.quantization = quantization;
    }

    private static MemorySegment shape(OneAxisEllipsoid e) { return MemorySegment.ofArray(new double[] {e.getEquatorialRadius(), e.getFlattening()}); }

    /** Where tiles point: the counterpart of {@code TileAiming}. */
    public static final class Aiming implements AutoCloseable {
        private final MemorySegment handle;
        private Aiming(MemorySegment handle) { this.handle = handle; }

        /** The counterpart of {@code ConstantAzimuthAiming}. */
        public static Aiming azimuth(double azimuth) {
            try { return new Aiming((MemorySegment) AZIMUTH.invokeExact(azimuth)); } catch (Throwable t) { throw new IllegalStateException(t); }
        }
        /** The counterpart of {@code DivertedSingularityAiming}, given the center of a cap around the zone, for example {@code zone.getEnclosingCap().getCenter()}. */
        public static Aiming diverted(S2Point center) {
            try (Arena arena = Arena.ofConfined()) {
                S2Point p = center.negate();
                return new Aiming((MemorySegment) DIVERTED.invokeExact(arena.allocateFrom(JAVA_DOUBLE, p.getTheta(), p.getPhi(), p.getVector().getX(), p.getVector().getY(), p.getVector().getZ())));
            } catch (Throwable t) { throw new IllegalStateException(t); }
        }
        /** The counterpart of {@code AlongTrackAiming} for an orbit in GCRF and an ellipsoid in ITRF, without interpolation of the frames. */
        public static Aiming alongTrack(RustContext context, OneAxisEllipsoid ellipsoid, KeplerianOrbit orbit, boolean ascending) {
            try (Arena arena = Arena.ofConfined()) {
                var type = orbit.getCachedPositionAngleType();
                MemorySegment date = RustTles.epochs(arena, List.of(orbit.getDate())), elements = arena.allocateFrom(JAVA_DOUBLE, orbit.getA(), orbit.getE(), orbit.getI(), orbit.getPeriapsisArgument(),
                    orbit.getRightAscensionOfAscendingNode(), orbit.getAnomaly(type));
                MemorySegment shape = arena.allocate(16, 8).copyFrom(shape(ellipsoid));
                MemorySegment handle = (MemorySegment) TRACK.invokeExact(context.handle, shape, date, elements, RustElements.id(type), orbit.getMu(), ascending ? 1 : 0);
                if (handle.address() == 0) throw new IllegalArgumentException("no complete half track");
                return new Aiming(handle);
            } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
        }

        /** Unit vectors along the tiles at some points. */
        public List<Vector3D> directions(OneAxisEllipsoid ellipsoid, List<GeodeticPoint> points) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment in = arena.allocate(24L * points.size(), 8), out = arena.allocate(24L * points.size(), 8), shape = arena.allocate(16, 8).copyFrom(shape(ellipsoid));
                for (int i = 0; i < points.size(); i++) {
                    GeodeticPoint g = points.get(i);
                    MemorySegment.copy(new double[] {g.getLatitude(), g.getLongitude(), g.getAltitude()}, 0, in, JAVA_DOUBLE, 24L * i, 3);
                }
                DIRECTIONS.invokeExact(handle, shape, (long) points.size(), in, out);
                double[] v = out.toArray(JAVA_DOUBLE);
                return IntStream.range(0, points.size()).mapToObj(i -> new Vector3D(v[3 * i], v[3 * i + 1], v[3 * i + 2])).toList();
            } catch (Throwable t) { throw new IllegalStateException(t); }
        }
        @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
    }

    /** One list of tiles for each separate part of the zone, in the order in which they are found. */
    public List<List<Tile>> tessellate(SphericalPolygonsSet zone, double width, double length, double widthOverlap, double lengthOverlap, boolean truncateLastWidth, boolean truncateLastLength) {
        return cover(zone, width, length, widthOverlap, lengthOverlap, (truncateLastWidth ? 1 : 0) + (truncateLastLength ? 2 : 0), false).stream()
            .map(l -> IntStream.range(0, l.size() / 4).mapToObj(i -> new Tile(l.get(4 * i), l.get(4 * i + 1), l.get(4 * i + 2), l.get(4 * i + 3))).toList()).toList();
    }

    /** Points inside the zone at these distances, one list for each separate part of it. */
    public List<List<GeodeticPoint>> sample(SphericalPolygonsSet zone, double width, double length) { return cover(zone, width, length, 0, 0, 0, true); }

    private List<List<GeodeticPoint>> cover(SphericalPolygonsSet zone, double width, double length, double widthOverlap, double lengthOverlap, int truncate, boolean sampled) {
        double[] tree = numbers(zone), found;
        int lists;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment counts = arena.allocate(16, 8);
            var out = (MemorySegment) TESSELLATE.invokeExact(aiming.handle, body, quantization, zone.getTolerance(), (long) tree.length, arena.allocateFrom(JAVA_DOUBLE, tree),
                arena.allocateFrom(JAVA_DOUBLE, width, length), arena.allocateFrom(JAVA_DOUBLE, widthOverlap, lengthOverlap), truncate, sampled ? 1 : 0, counts, counts.asSlice(8));
            long n = counts.get(JAVA_LONG, 8);
            if (n < 0) throw new Refused((int) -n);
            lists = (int) counts.get(JAVA_LONG, 0);
            found = take(out, n);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
        List<List<GeodeticPoint>> all = new ArrayList<>();
        for (int i = 0, k = lists; i < lists; i++) {
            List<GeodeticPoint> points = new ArrayList<>();
            for (int j = 0; j < found[i]; j++, k += 3) points.add(new GeodeticPoint(found[k], found[k + 1], found[k + 2]));
            all.add(points);
        }
        return all;
    }

    /** Points at some shares {along, across} of the way over a tile: the counterpart of {@code Tile.getInterpolatedPoint}. */
    public static List<GeodeticPoint> interpolate(Tile tile, double[]... shares) {
        try (Arena arena = Arena.ofConfined()) {
            double[] corners = Arrays.stream(tile.getVertices()).flatMapToDouble(g -> DoubleStream.of(g.getLatitude(), g.getLongitude(), g.getAltitude())).toArray();
            MemorySegment out = arena.allocate(24L * shares.length, 8);
            POINTS.invokeExact(arena.allocateFrom(JAVA_DOUBLE, corners), (long) shares.length, arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(shares).flatMapToDouble(Arrays::stream).toArray()), out);
            double[] p = out.toArray(JAVA_DOUBLE);
            return IntStream.range(0, shares.length).mapToObj(i -> new GeodeticPoint(p[3 * i], p[3 * i + 1], p[3 * i + 2])).toList();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static double[] take(MemorySegment numbers, long n) throws Throwable {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8 * n, 8);
            TAKE.invokeExact(numbers, out);
            return out.toArray(JAVA_DOUBLE);
        }
    }

    /** The tree of a region as the Rust side takes it: each cell before those it is cut into, first that outside the circle, then that inside. */
    public static double[] numbers(SphericalPolygonsSet region) {
        DoubleStream.Builder to = DoubleStream.builder();
        write(region.getTree(false), to);
        return to.build().toArray();
    }

    private static void write(BSPTree<Sphere2D, S2Point, Circle, SubCircle> node, DoubleStream.Builder to) {
        SubCircle cut = node.getCut();
        if (cut == null) { to.add(0).add(node.getAttribute() instanceof Boolean inside ? inside ? 1 : 0 : -1); return; }
        Circle c = cut.getHyperplane();
        to.add(1);
        for (Vector3D v : List.of(c.getPole(), c.getXAxis(), c.getYAxis())) to.add(v.getX()).add(v.getY()).add(v.getZ());
        List<double[]> arcs = new ArrayList<>();
        for (double[] a : (ArcsSet) cut.getRemainingRegion()) arcs.add(a);
        to.add(arcs.size());
        for (double[] a : arcs) to.add(a[0]).add(a[1]);
        write(node.getPlus(), to);
        write(node.getMinus(), to);
    }

    /** The region from its vertices, counterclockwise, as {@link #numbers}; null if there is none. */
    public static double[] polygon(double tolerance, S2Point... vertices) { return region(0, tolerance, Arrays.stream(vertices).flatMapToDouble(p -> DoubleStream.of(p.getTheta(), p.getPhi())).toArray(), new double[0]); }

    /** Combines two regions given as {@link #numbers}; null if there is no result. */
    public static double[] combine(Operation operation, double tolerance, double[] first, double[] second) { return region(1 + operation.ordinal(), tolerance, first, second); }

    private static double[] region(int operation, double tolerance, double[] first, double[] second) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment n = arena.allocate(8, 8);
            var out = (MemorySegment) REGION.invokeExact(operation, tolerance, (long) first.length, arena.allocateFrom(JAVA_DOUBLE, first), (long) second.length, arena.allocateFrom(JAVA_DOUBLE, second), n);
            return out.address() == 0 ? null : take(out, n.get(JAVA_LONG, 0));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Where points are, null if that is unknown, and a point inside: null if there is none, not numbers if it cannot be found. */
    public record Look(List<Region.Location> places, double[] inside) { }
    public static Look look(double tolerance, double[] region, List<S2Point> points) {
        try (Arena arena = Arena.ofConfined()) {
            int m = points.size();
            MemorySegment places = arena.allocate(4L * m, 4), inside = arena.allocate(40, 8);
            MemorySegment in = arena.allocateFrom(JAVA_DOUBLE, points.stream().flatMapToDouble(p -> DoubleStream.of(p.getTheta(), p.getPhi())).toArray());
            int status = (int) LOOK.invokeExact(tolerance, (long) region.length, arena.allocateFrom(JAVA_DOUBLE, region), (long) m, in, places, inside);
            if (status == 1) throw new IllegalArgumentException("not a region");
            double[] p = inside.toArray(JAVA_DOUBLE);
            var names = new Region.Location[] {Region.Location.INSIDE, Region.Location.OUTSIDE, Region.Location.BOUNDARY, null};
            return new Look(Arrays.stream(places.toArray(JAVA_INT)).mapToObj(i -> names[i]).toList(), status == 0 && Double.isNaN(p[0]) ? null : p);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
