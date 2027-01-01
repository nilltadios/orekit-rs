package org.orekit.rust;

import java.lang.reflect.*;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.geometry.partitioning.*;
import org.hipparchus.geometry.partitioning.Region.Location;
import org.hipparchus.geometry.spherical.twod.*;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.models.earth.tessellation.*;
import org.orekit.orbits.*;
import org.orekit.rust.RustTessellation.*;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.*;
import org.orekit.utils.*;

import static org.orekit.rust.ThreeBodyParity.*;

/** Compares regions on the sphere and tiles that cover them with Orekit, bit for bit. */
public final class TessellationParity {
    /** Orekit and Hipparchus also refuse with exceptions that are not theirs, where part of a region is missing. */
    static double[] orRefusal(Callable<double[]> call) { try { return call.call(); } catch (Exception e) { return new double[] {1}; } }

    /** The point in a direction, as its angles give it: these are what the Rust side gets. */
    static S2Point angles(Vector3D v) { S2Point p = new S2Point(v); return new S2Point(p.getTheta(), p.getPhi()); }

    static S2Point point(SplittableRandom r) { return new S2Point(ShapesParity.unit(r)); }

    /** A point at an angle from another one, in some direction. */
    static S2Point away(S2Point p, double angle, double direction) {
        Vector3D v = p.getVector(), x = v.orthogonal(), y = v.crossProduct(x);
        return angles(new Vector3D(Math.cos(angle), v, Math.sin(angle) * Math.cos(direction), x, Math.sin(angle) * Math.sin(direction), y));
    }

    /** Vertices around a point, counterclockwise, at different distances from it. */
    static S2Point[] star(SplittableRandom r, S2Point center, double size, int n, double irregular) {
        double start = 7 * r.nextDouble();
        return IntStream.range(0, n).mapToObj(i -> away(center, size * (1 - irregular * r.nextDouble()), start + 2 * Math.PI * (i + 0.6 * irregular * r.nextDouble()) / n)).toArray(S2Point[]::new);
    }

    static final double[] SIZES = {1.3, 0.3, 0.05, 1e-3}, TOLERANCES = {1e-10, 1e-10, 1e-8, 1e-12};
    static final RegionFactory<Sphere2D, S2Point, Circle, SubCircle> FACTORY = new RegionFactory<>();

    static SphericalPolygonsSet combine(Operation o, SphericalPolygonsSet a, SphericalPolygonsSet b) {
        // the originals are used up
        var p = a.copySelf();
        var q = b.copySelf();
        return (SphericalPolygonsSet) switch (o) {
            case UNION -> FACTORY.union(p, q);
            case INTERSECTION -> FACTORY.intersection(p, q);
            case DIFFERENCE -> FACTORY.difference(p, q);
            case COMPLEMENT -> FACTORY.getComplement(p);
        };
    }

    /** What Orekit takes as a point inside. */
    static double[] inside(SphericalPolygonsSet region) throws Exception {
        Class<?> c = Class.forName("org.orekit.models.earth.tessellation.InsidePointFinder");
        Constructor<?> make = c.getDeclaredConstructor(SphericalPolygonsSet.class);
        make.setAccessible(true);
        Object finder = make.newInstance(region);
        try {
            Method visit = BSPTree.class.getMethod("visit", BSPTreeVisitor.class), get = c.getDeclaredMethod("getInsidePoint");
            get.setAccessible(true);
            visit.invoke(region.getTree(false), finder);
            S2Point p = (S2Point) get.invoke(finder);
            return p == null ? new double[0] : flat(p.getTheta(), p.getPhi(), p.getVector());
        } catch (InvocationTargetException e) { return new double[] {Double.NaN}; }
    }

    static double number(Location l) { return l == null ? 3 : switch (l) { case INSIDE -> 0; case OUTSIDE -> 1; case BOUNDARY -> 2; }; }

    /** Where points are and a point inside. */
    static Case look(String about, SphericalPolygonsSet region, List<S2Point> points) {
        return new Case(about, orRefusal(() -> flat(points.stream().mapToDouble(p -> { try { return number(region.checkPoint(p)); } catch (RuntimeException e) { return 3; } }).toArray(), inside(region))), orRefusal(() -> {
            Look l = RustTessellation.look(region.getTolerance(), RustTessellation.numbers(region), points);
            return flat(l.places().stream().mapToDouble(TessellationParity::number).toArray(), l.inside() == null ? new double[0] : Double.isNaN(l.inside()[0]) ? new double[] {Double.NaN} : l.inside());
        }));
    }

    static double[] orNull(double[] a) { if (a == null) throw new IllegalStateException(); return a; }

    static void regions(int n, SplittableRandom r) {
        List<Case> polygons = new ArrayList<>(), degenerate = new ArrayList<>(), looks = new ArrayList<>();
        Map<Operation, List<Case>> combined = new EnumMap<>(Operation.class);
        for (int i = 0; i < n; i++) {
            double size = SIZES[i % 4], tolerance = TOLERANCES[i % 4];
            S2Point center = point(r), other = away(center, size * 1.5 * r.nextDouble(), 7 * r.nextDouble());
            double irregular = switch (i % 5) { case 0 -> 0; case 1, 2 -> 0.4; default -> 0.8; };
            S2Point[] v = star(r, center, size, 3 + r.nextInt(8), irregular), w = star(r, other, size, 3 + r.nextInt(8), irregular);
            // vertices on straight edges, shared edges, and holes
            if (i % 7 == 3) v = IntStream.range(0, 2 * v.length).mapToObj(vertices(v)).toArray(S2Point[]::new);
            if (i % 21 == 3) { v = star(r, center, size, 3, irregular); v = new S2Point[] {v[0], v[1], v[2], angles(v[2].getVector().add(v[0].getVector()))}; }
            if (i % 7 == 5) { w = new S2Point[] {v[1], v[0], away(center, 1.2 * size, 7 * r.nextDouble())}; }
            if (i % 7 == 6) w = star(r, center, 0.1 * size, 4, 0);
            if (i % 11 == 10) { S2Point[] u = v.clone(); v = IntStream.range(0, u.length).mapToObj(k -> u[u.length - 1 - k]).toArray(S2Point[]::new); }
            S2Point[] a = v, b = w;
            String about = "size " + size + " " + Arrays.stream(a).map(p -> p.getTheta() + "," + p.getPhi()).toList();
            for (S2Point[] u : List.of(a, b)) polygons.add(new Case(about, orRefusal(() -> RustTessellation.numbers(new SphericalPolygonsSet(tolerance, u))), orRefusal(() -> orNull(RustTessellation.polygon(tolerance, u)))));
            SphericalPolygonsSet p, q;
            try { p = new SphericalPolygonsSet(tolerance, a); q = new SphericalPolygonsSet(tolerance, b); } catch (RuntimeException e) { continue; }
            for (Operation o : Operation.values()) {
                combined.computeIfAbsent(o, k -> new ArrayList<>()).add(new Case(about, orRefusal(() -> RustTessellation.numbers(combine(o, p, q))),
                    orRefusal(() -> orNull(RustTessellation.combine(o, tolerance, RustTessellation.numbers(p), RustTessellation.numbers(q))))));
                List<S2Point> points = new ArrayList<>(List.of(a));
                for (int k = 0; k < 10; k++) points.add(away(center, 2 * size * r.nextDouble(), 7 * r.nextDouble()));
                try { looks.add(look(o + " " + about, combine(o, p, q), points)); } catch (RuntimeException e) { /* counted above */ }
            }
        }
        for (int i = 0; i < n / 10; i++) {
            // a tolerance that is too small, equal vertices next to each other, opposite ones, one or two or none
            S2Point[] v = star(r, point(r), 0.5, 5, 0.3);
            if (i % 5 == 1) v[2] = v[1 + 2 * r.nextInt(2)];
            if (i % 5 == 2) v[2] = new S2Point(v[1].getTheta() + Math.PI, Math.PI - v[1].getPhi());
            if (i % 5 >= 3) v = Arrays.copyOf(v, r.nextInt(3));
            S2Point[] u = v;
            double tolerance = i % 5 == 0 ? 1e-15 * r.nextDouble() : i % 10 == 9 ? 0 : 1e-10;
            degenerate.add(new Case(tolerance + " " + Arrays.stream(u).map(p -> p.getTheta() + "," + p.getPhi()).toList(), orRefusal(() -> RustTessellation.numbers(new SphericalPolygonsSet(tolerance, u))),
                orRefusal(() -> orNull(RustTessellation.polygon(tolerance, u)))));
        }
        compare("regions from vertices", polygons);
        compare("degenerate regions", degenerate);
        combined.forEach((o, cases) -> compare(o.name().toLowerCase(Locale.ROOT), cases));
        compare("places and points inside", looks);
    }

    static GeodeticPoint ground(S2Point p) { return new GeodeticPoint(0.5 * Math.PI - p.getPhi(), p.getTheta(), 0); }

    /** An aiming on both sides. */
    record Both(String name, TileAiming orekit, Aiming rust) { }

    /** Directions that change from place to place, with none at some points. */
    record Swirl(double azimuth, double byLongitude, double byLatitude, List<GeodeticPoint> singular) implements TileAiming {
        @Override public List<GeodeticPoint> getSingularPoints() { return singular; }
        @Override public Vector3D alongTileDirection(Vector3D p, GeodeticPoint g) {
            double a = azimuth + byLongitude * Math.sin(g.getLongitude()) + byLatitude * p.getZ() / 6.4e6;
            return new Vector3D(Math.cos(a), g.getNorth(), Math.sin(a), g.getEast());
        }
    }

    static KeplerianOrbit orbit(SplittableRandom r, AbsoluteDate date) {
        double e = r.nextInt(3) == 0 ? 0.6 * r.nextDouble() : 1e-3 * r.nextDouble();
        return new KeplerianOrbit((6.8e6 + 3e6 * r.nextDouble()) / (1 - e), e, 0.05 + 3 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(),
            PositionAngleType.values()[r.nextInt(3)], FramesFactory.getGCRF(), date.shiftedBy(86400 * r.nextDouble()), Constants.EIGEN5C_EARTH_MU);
    }

    static void directions(List<Both> aimings, OneAxisEllipsoid earth, SplittableRandom r) {
        List<Case> cases = new ArrayList<>();
        for (Both b : aimings) {
            List<GeodeticPoint> points = IntStream.range(0, 200).mapToObj(i -> ground(point(r))).toList();
            List<Vector3D> rust = b.rust.directions(earth, points);
            for (int i = 0; i < points.size(); i++) cases.add(new Case(b.name + " at " + points.get(i), flat(b.orekit.alongTileDirection(earth.transform(points.get(i)), points.get(i))), flat(rust.get(i))));
        }
        compare("directions of tiles", cases);
    }

    /** What to cover and how. */
    record Job(Both aiming, SphericalPolygonsSet zone, int quantization, double width, double length, double widthOverlap, double lengthOverlap, boolean truncateWidth, boolean truncateLength, boolean sampled) { }

    /** The lists without their order, which changes from run to run in Orekit (F176). */
    static double[] sorted(Stream<double[]> lists) { return flat(lists.sorted(Arrays::compare).flatMap(l -> Stream.of((double) l.length, l)).toArray()); }
    static double[] numbers(GeodeticPoint g) { return new double[] {g.getLatitude(), g.getLongitude(), g.getAltitude()}; }
    static double[] numbers(Tile t) { return flat(Arrays.stream(t.getVertices()).map(TessellationParity::numbers).toArray()); }
    static <T> double[] sorted(List<List<T>> lists, java.util.function.Function<T, double[]> f) { return sorted(lists.stream().map(l -> flat(l.stream().map(f).toArray()))); }

    /** Close to a pole Orekit can add nodes without end (F178), so this gives up. */
    static final class Endless extends Error { }
    record Limited(TileAiming aiming, int[] nodes) implements TileAiming {
        @Override public List<GeodeticPoint> getSingularPoints() { return aiming.getSingularPoints(); }
        @Override public Vector3D alongTileDirection(Vector3D p, GeodeticPoint g) { if (nodes[0]-- == 0) throw new Endless(); return aiming.alongTileDirection(p, g); }
    }

    private static final ThreadLocal<RuntimeException> THROWN = new ThreadLocal<>();

    static double[] orekit(OneAxisEllipsoid earth, Job j) {
        THROWN.remove();
        try {
            var t = new EllipsoidTessellator(earth, new Limited(j.aiming.orekit, new int[] {100_000}), j.quantization);
            var zone = (SphericalPolygonsSet) j.zone.copySelf();
            return j.sampled ? sorted(t.sample(zone, j.width, j.length), TessellationParity::numbers)
                : sorted(t.tessellate(zone, j.width, j.length, j.widthOverlap, j.lengthOverlap, j.truncateWidth, j.truncateLength), TessellationParity::numbers);
        } catch (RuntimeException e) { THROWN.set(e); return new double[] {1}; }
    }
    /** Also compares the error with the last one of Orekit on this thread. */
    static double[] rust(OneAxisEllipsoid earth, Job j) {
        try {
            var t = new RustTessellation(earth, j.aiming.rust, j.quantization);
            return j.sampled ? sorted(t.sample(j.zone, j.width, j.length), TessellationParity::numbers)
                : sorted(t.tessellate(j.zone, j.width, j.length, j.widthOverlap, j.lengthOverlap, j.truncateWidth, j.truncateLength), TessellationParity::numbers);
        } catch (RustTessellation.Refused e) { return RustErrors.failed(THROWN.get()); }
    }

    /** Points between the corners of a tile, which need not be flat or on the ground. */
    static void interpolation(int n, SplittableRandom r) {
        List<Case> cases = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            S2Point center = point(r);
            double size = Math.pow(10, -4 * r.nextDouble()), height = i % 2 == 0 ? 0 : 1000;
            GeodeticPoint[] g = Arrays.stream(star(r, center, size, 4, 0.2)).map(p -> new GeodeticPoint(ground(p).getLatitude(), p.getTheta(), height * r.nextDouble())).toArray(GeodeticPoint[]::new);
            Tile t = new Tile(g[0], g[1], g[2], g[3]);
            double[] corner = {0, 1}, any = {1.4 * r.nextDouble() - 0.2, r.nextDouble()}, middle = {0.5, 0.5};
            cases.add(new Case(Arrays.toString(g), flat(numbers(t.getInterpolatedPoint(corner[0], corner[1])), numbers(t.getInterpolatedPoint(any[0], any[1])), numbers(t.getCenter())),
                flat(RustTessellation.interpolate(t, corner, any, middle).stream().map(TessellationParity::numbers).toArray())));
        }
        compare("points on tiles", cases);
    }

    static void tiles(int n, List<Both> aimings, OneAxisEllipsoid earth, SplittableRandom r) {
        List<Job> jobs = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            double size = new double[] {0.02, 0.1, 0.4}[i % 3], tolerance = 1e-10;
            S2Point center = point(r);
            SphericalPolygonsSet zone = new SphericalPolygonsSet(tolerance, star(r, center, size, 3 + r.nextInt(6), i % 4 == 0 ? 0 : 0.7));
            // separate parts, holes, and thin zones
            if (i % 5 > 2) zone = combine(i % 5 == 3 ? Operation.UNION : Operation.DIFFERENCE, zone, new SphericalPolygonsSet(tolerance, star(r, away(center, i % 5 == 3 ? 2 * size * r.nextDouble() : 0, 1), 0.4 * size, 5, 0.3)));
            // small parts so close to each other that their meshes merge
            if (i % 8 == 1 || i % 8 == 2) {
                zone = new SphericalPolygonsSet(tolerance, star(r, center, 0.2 * size, 5, 0.3));
                for (int k = 0; k < 4; k++) zone = combine(Operation.UNION, zone, new SphericalPolygonsSet(tolerance, star(r, away(center, (0.3 + (i % 8 == 1 ? 0.6 : 0.2) * r.nextDouble()) * size, 1.5 * k + r.nextDouble()), 0.2 * size, 4, 0.3)));
            }
            // sometimes hardly wider than the tolerance; Hipparchus finds no cap around these
            double half = i % 14 == 6 || i % 6 == 5 ? 0.1 * size : tolerance * Math.pow(10, 2.5 * r.nextDouble());
            if (i % 7 == 6) zone = new SphericalPolygonsSet(tolerance, away(center, size, 0), away(center, half, 1.5), away(center, size, 3), away(center, half, 4.7));
            Both aiming = aimings.get(r.nextInt(aimings.size()));
            if (i % 6 == 5) { S2Point cap = zone.getEnclosingCap().getCenter(); aiming = new Both("diverted", new DivertedSingularityAiming(zone), i % 12 == 5 ? Aiming.diverted(cap) : Aiming.diverted(zone)); }
            // refused where the user has no direction
            if (aiming.orekit instanceof Swirl swirl && swirl.singular.size() > 2 && i % 4 == 0) {
                GeodeticPoint none = swirl.singular.getLast();
                zone = new SphericalPolygonsSet(tolerance, star(r, new S2Point(none.getLongitude(), 0.5 * Math.PI - none.getLatitude()), size, 6, 0.3));
            }
            double width = 6.4e6 * size * (0.05 + 0.5 * r.nextDouble()), length = 6.4e6 * size * (0.05 + 0.5 * r.nextDouble());
            double w = i % 2 == 0 ? 0 : 0.3 * width * (r.nextDouble() - 0.3), l = i % 2 == 0 ? 0 : 0.3 * length * (r.nextDouble() - 0.3);
            // hardly any overlap: the corners are at the nodes, or next to them
            if (i % 16 == 7) { w = Math.pow(10, -12 * r.nextDouble()); l = Math.pow(10, -12 * r.nextDouble()); }
            jobs.add(new Job(aiming, zone, 1 + r.nextInt(5), width, length, w, l, r.nextBoolean(), r.nextBoolean(), i % 4 == 3));
        }
        long[] changing = new long[2];
        for (boolean sampled : new boolean[] {false, true}) {
            var cases = jobs.parallelStream().filter(j -> j.sampled == sampled).map(j -> {
                double[] orekit;
                try { orekit = orekit(earth, j); } catch (Endless e) { synchronized (changing) { changing[1]++; } return null; }
                double[] rust = rust(earth, j);
                // Orekit can give another result the next time
                boolean varies = false;
                for (int k = 0; k < 40 && !(k > 2 && Arrays.equals(orekit, rust)); k++) { double[] again = orekit(earth, j); if (!Arrays.equals(again, orekit)) varies = true; if (Arrays.equals(again, rust)) orekit = again; }
                if (varies) synchronized (changing) { changing[0]++; }
                return new Case(j.toString(), orekit, rust);
            }).filter(Objects::nonNull).toList();
            compare(sampled ? "points inside zones" : "tiles", cases);
        }
        System.out.printf("     Orekit gives changing results in %d of %d cases, compared with the one equal to that of Rust; %d more need too many nodes and were not compared%n", changing[0], n, changing[1]);
    }

    /** An exception from the directions of the user comes out of the tessellation. */
    static void refusals(OneAxisEllipsoid earth) {
        TileAiming failing = new TileAiming() {
            @Override public List<GeodeticPoint> getSingularPoints() { return List.of(); }
            @Override public Vector3D alongTileDirection(Vector3D p, GeodeticPoint g) { throw new UnsupportedOperationException("nowhere"); }
        };
        SphericalPolygonsSet zone = new SphericalPolygonsSet(1e-10, new S2Point(0, 1), new S2Point(0, 1.1), new S2Point(0.1, 1.1));
        String said = null;
        try (Aiming aiming = Aiming.of(failing)) { new RustTessellation(earth, aiming, 2).tessellate(zone, 1e5, 1e5, 0, 0, false, false); }
        catch (UnsupportedOperationException e) { said = e.getMessage(); }
        BodyFramesParity.report("an exception from directions in Java", 1, "nowhere".equals(said) ? 0 : 1, " got " + said);
    }

    /** The vertices with the middles between them. */
    private static java.util.function.IntFunction<S2Point> vertices(S2Point[] v) {
        return k -> k % 2 == 0 ? v[k / 2] : angles(v[k / 2].getVector().add(v[(k / 2 + 1) % v.length].getVector()));
    }

    public static void main(String[] args) throws Exception {
        java.nio.file.Path data = Setup.orekitData();
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 6000;
        SplittableRandom r = Seeds.random(11);
        regions(n, r.split());
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        try (RustContext context = new RustContext(data)) {
            Frame itrf = EventParity.exact(FramesFactory.getITRF(IERSConventions.IERS_2010, true));
            OneAxisEllipsoid earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
            List<Both> aimings = new ArrayList<>();
            int without = 0;
            for (int i = 0; i < Math.max(6, n / 200); i++) {
                double azimuth = i == 0 ? 0 : 7 * r.nextDouble() - 3;
                S2Point center = point(r);
                KeplerianOrbit orbit = orbit(r, date);
                boolean ascending = r.nextBoolean();
                aimings.add(new Both("azimuth " + azimuth, new ConstantAzimuthAiming(earth, azimuth), Aiming.azimuth(azimuth)));
                AlongTrackAiming track = null;
                Aiming same = null;
                // Orekit breaks if it finds no complete half of the track within three periods (F352)
                try { track = new AlongTrackAiming(earth, orbit, ascending); } catch (NullPointerException e) { without++; }
                try { same = Aiming.alongTrack(context, earth, orbit, ascending); } catch (IllegalArgumentException e) { }
                if (track != null && same != null) aimings.add(new Both("track of " + orbit, track, same));
                else if (track != null || same != null) BodyFramesParity.report("track of " + orbit + " on one side only", 1, 1, "");
                List<GeodeticPoint> none = new ArrayList<>(List.of(GeodeticPoint.NORTH_POLE, GeodeticPoint.SOUTH_POLE));
                for (int k = 0; k < i % 4; k++) none.add(ground(point(r)));
                Swirl swirl = new Swirl(7 * r.nextDouble(), r.nextDouble(), r.nextDouble(), none);
                aimings.add(new Both(swirl.toString(), swirl, Aiming.of(swirl)));
            }
            if (without > 0) System.out.println("     " + without + " orbits without a complete half track within three periods");
            directions(aimings, earth, r.split());
            interpolation(n, r.split());
            refusals(earth);
            tiles(Math.max(60, n / 10), aimings, earth, r.split());
        }
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
    }
}
