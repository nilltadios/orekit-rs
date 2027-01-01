package org.orekit.rust;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.spherical.twod.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.frames.Transform;
import org.orekit.geometry.fov.*;
import org.orekit.geometry.fov.PolygonalFieldOfView.DefiningConeType;
import org.orekit.models.earth.ReferenceEllipsoid;
import org.orekit.propagation.events.VisibilityTrigger;
import org.orekit.rust.RustTessellation.Operation;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.AbsoluteDate;

import static org.orekit.rust.GeometryParity.across;
import static org.orekit.rust.TessellationParity.*;
import static org.orekit.rust.ThreeBodyParity.flat;

/** Compares fields of view bounded by great circles with Orekit, bit for bit: regular polygons, double dihedra, and any regions, also with holes and separate parts; their
 * regions, angles from the boundary, closest directions on it, and footprints. Then the speed. */
public final class FieldOfViewParity {
    static final AbsoluteDate DATE = AbsoluteDate.J2000_EPOCH;

    /** A field of view on both sides, with its rough direction and size, null where a side refuses it, and the region if Orekit can make that. */
    record Seeing(String name, SphericalPolygonsSet zone, PolygonalFieldOfView orekit, RustFieldOfView rust, Vector3D center, double size) { }

    private static final ThreadLocal<Exception> THROWN = new ThreadLocal<>();
    /** What Orekit makes, or nothing if it fails; the exception stays for {@link #orSame}. */
    static <T> T orNull(Callable<T> call) { THROWN.remove(); try { return call.call(); } catch (Exception e) { THROWN.set(e); return null; } }
    /** What Rust makes, or nothing if it fails as Orekit did just before. */
    static <T> T orSame(Callable<T> call) {
        try { return call.call(); } catch (RustTessellation.Refused e) {
            if (RustErrors.failed(THROWN.get())[0] != 1) throw new IllegalStateException("another error");
            return null;
        } catch (Exception e) { throw new IllegalStateException(e); }
    }

    static double size(SplittableRandom r, int i) { return switch (i % 5) { case 0 -> 1.5 * r.nextDouble(); case 1 -> 0.05 * r.nextDouble(); case 2 -> 1e-3 * (1 + r.nextDouble()); default -> 0.6 * r.nextDouble(); }; }

    static Seeing regular(int i, SplittableRandom r) {
        Vector3D center = i % 6 == 0 ? Vector3D.PLUS_K : new Vector3D(1 + r.nextDouble(), ShapesParity.unit(r)), meridian = i % 12 == 0 ? new Vector3D(Math.sin(i), -0.0, Math.cos(i)) : i % 6 == 0 ? Vector3D.PLUS_I : across(center, r);
        double radius = size(r, i), margin = i % 3 == 0 ? 0 : 0.1 * r.nextDouble() - 0.02;
        int n = i % 4 == 0 ? 4 : 3 + r.nextInt(12);
        var cone = DefiningConeType.values()[r.nextInt(2)];
        PolygonalFieldOfView orekit = orNull(() -> new PolygonalFieldOfView(center, cone, meridian, radius, n, margin));
        return new Seeing("polygon " + center + " " + meridian + " " + radius + " " + n + " " + cone, orekit == null ? null : orekit.getZone(), orekit,
            orSame(() -> new RustFieldOfView(center, cone, meridian, radius, n, margin)), center, radius);
    }

    static Seeing dihedra(int i, SplittableRandom r) {
        Vector3D center = i % 6 == 0 ? Vector3D.PLUS_K : new Vector3D(1 + r.nextDouble(), ShapesParity.unit(r));
        // mostly at right angles, as instruments have it
        Vector3D x = i % 6 == 0 ? Vector3D.PLUS_I : across(center, r);
        if (i % 3 != 0) x = x.crossProduct(center);
        Vector3D y = switch (i % 7) { case 5 -> across(center, r); case 6 -> i % 14 == 6 ? x : center; default -> center.crossProduct(x); };
        double a = i % 23 == 0 ? Math.PI / 2 : i % 29 == 0 ? 1.6 : size(r, i), b = i % 4 == 0 ? a : i % 31 == 0 ? -0.1 : size(r, i), margin = i % 3 == 0 ? 0 : 0.1 * r.nextDouble() - 0.02;
        Vector3D first = x;
        return new Seeing("dihedra " + center + " " + first + " " + a + " " + y + " " + b, orNull(() -> dihedra(center, first, a, y, b)), orNull(() -> new DoubleDihedraFieldOfView(center, first, a, y, b, margin)),
            orSame(() -> new RustFieldOfView(center, first, a, y, b, margin)), center, Math.min(1.5, Math.abs(a) + Math.abs(b)));
    }

    /** Stars alone, with holes, islands in holes, several next to each other, all but a star, hemispheres and everything. */
    static Seeing region(int i, SplittableRandom r) {
        double size = i % 4 == 0 ? 1.2 : 0.02 + 0.6 * r.nextDouble(), tolerance = i % 5 == 0 ? 1e-8 : 1e-11;
        S2Point center = i % 10 == 0 ? new S2Point(0, 0) : point(r);
        SphericalPolygonsSet zone;
        try {
            zone = new SphericalPolygonsSet(tolerance, star(r, center, size, 3 + r.nextInt(8), 0.5));
            for (int k = i % 5; k > 0; k--) {
                boolean hole = r.nextBoolean();
                var part = new SphericalPolygonsSet(tolerance, star(r, hole ? center : away(center, 2 * size * r.nextDouble(), 7 * r.nextDouble()), size * (hole ? 0.1 * k + 0.05 : 0.5), 3 + r.nextInt(5), hole ? 0 : 0.4));
                zone = combine(hole || r.nextInt(3) == 0 ? k % 2 == 0 ? Operation.DIFFERENCE : Operation.UNION : Operation.UNION, zone, part);
                if (hole && k == 1) zone = combine(Operation.DIFFERENCE, zone, part);
            }
            if (i % 17 == 0) zone = combine(Operation.COMPLEMENT, zone, zone);
            if (i % 50 == 9) zone = new SphericalPolygonsSet(center.getVector(), tolerance);
            if (i % 100 == 19) zone = new SphericalPolygonsSet(tolerance);
            if (i % 100 == 69) zone = combine(Operation.COMPLEMENT, new SphericalPolygonsSet(tolerance), new SphericalPolygonsSet(tolerance));
        } catch (RuntimeException e) { return null; }
        SphericalPolygonsSet made = zone;
        double margin = i % 3 == 0 ? 0 : 0.1 * r.nextDouble() - 0.02;
        return new Seeing("region " + tolerance + " " + Arrays.toString(RustTessellation.numbers(made)), made, orNull(() -> new PolygonalFieldOfView((SphericalPolygonsSet) made.copySelf(), margin)),
            orSame(() -> new RustFieldOfView(made, margin)), center.getVector(), size);
    }

    static Vector3D sight(int k, Seeing s, SplittableRandom r) {
        double length = 0.5 + r.nextDouble();
        if (k == 0) return new Vector3D(length, s.center);
        if (k == 1) return new Vector3D(-length, s.center);
        if (k < 6) return ShapesParity.unit(r);
        // in a plane of symmetry of some
        if (k == 6) { double t = 7 * r.nextDouble(); return new Vector3D(Math.sin(t), 0, Math.cos(t)); }
        // corners and edges
        if (k < 12) { Vector3D near = orNull(() -> s.orekit.projectToBoundary(ShapesParity.unit(r))); if (near != null) return new Vector3D(length, near); }
        return new Vector3D(length, away(new S2Point(s.center), 1.8 * s.size * r.nextDouble(), 7 * r.nextDouble()).getVector());
    }

    /** The region of a double dihedra, also where Orekit fails to make the field of view of it. */
    static SphericalPolygonsSet dihedra(Vector3D center, Vector3D x, double a, Vector3D y, double b) throws ReflectiveOperationException {
        var make = DoubleDihedraFieldOfView.class.getDeclaredMethod("createPolygon", Vector3D.class, Vector3D.class, double.class, Vector3D.class, double.class);
        make.setAccessible(true);
        return (SphericalPolygonsSet) make.invoke(null, center, x, a, y, b);
    }

    interface Kind { Seeing make(int i, SplittableRandom r); }

    static void compare(String name, int n, SplittableRandom r, Kind kind) {
        List<Case> regions = new ArrayList<>(), offsets = new ArrayList<>(), closest = new ArrayList<>(), footprints = new ArrayList<>();
        int[] lines = new int[8];
        Frame frame = FramesFactory.getGCRF();
        int inside = 0, limb = 0, crashed = 0;
        for (int i = 0; i < n; i++) {
            Seeing s = kind.make(i, r);
            if (s == null) continue;
            regions.add(new Case(s.name, s.zone == null || s.orekit == null && s.rust == null ? new double[] {1} : flat(s.zone.getTolerance(), RustTessellation.numbers(s.zone)), s.rust == null ? new double[] {1} : s.rust.region()));
            // Hipparchus finds no cap around some regions (F239, F256)
            if (s.orekit == null && s.zone != null) crashed++;
            if (s.orekit == null || s.rust == null) { if (s.rust != null) s.rust.close(); continue; }
            Vector3D[] sights = IntStream.range(0, 20).mapToObj(k -> sight(k, s, r)).toArray(Vector3D[]::new);
            double[] radii = r.doubles(20, -0.1, 0.1).map(x -> Math.abs(x) < 0.03 ? 0 : x).toArray();
            var look = s.rust.look(sights, radii);
            for (int k = 0; k < sights.length; k++) {
                Vector3D sight = sights[k];
                double radius = Math.abs(radii[k]);
                var trigger = radii[k] < 0 ? VisibilityTrigger.VISIBLE_AS_SOON_AS_PARTIALLY_IN_FOV : VisibilityTrigger.VISIBLE_ONLY_WHEN_FULLY_IN_FOV;
                offsets.add(new Case(s.name + " towards " + sight, new double[] {s.orekit.offsetFromBoundary(sight, radius, trigger), 0}, new double[] {look.offsets()[k], 0}));
                Vector3D near = orNull(() -> s.orekit.projectToBoundary(sight));
                closest.add(new Case(s.name + " towards " + sight, flat(near == null ? Vector3D.NaN : near), flat(look.closest()[k])));
            }

            OneAxisEllipsoid body = i % 9 == 0 ? new OneAxisEllipsoid(1737400, 0, frame) : ReferenceEllipsoid.getWgs84(frame);
            double height = i % 50 == 49 ? 0.5 : i % 4 == 3 ? 3 + 50 * r.nextDouble() : 1.05 + r.nextDouble();
            Vector3D p = new Vector3D(height * body.getEquatorialRadius(), ShapesParity.unit(r));
            Vector3D towards = i % 3 == 0 ? p.negate() : new Vector3D(-1, p.normalize(), 0.33 * r.nextDouble() * (i % 4), ShapesParity.unit(r));
            Rotation turn = new Rotation(s.center, across(s.center, r), towards, across(towards, r));
            Transform t = new Transform(DATE, new Transform(DATE, turn), new Transform(DATE, p));
            double step = (i % 6 == 0 ? 1 : 0.1) * (0.02 + r.nextDouble()), distance = 1e7 * r.nextDouble();
            if (s.size / step > 100) step = s.size / 100;
            boolean extended = i % 5 == 4;
            double[] orekit, rust;
            RuntimeException thrown = null;
            try {
                var found = s.orekit.getFootprint(t, body, step, extended, distance);
                orekit = flat((double) found.size(), found.stream().mapToDouble(List::size).toArray(), flat(found.stream().flatMap(List::stream).map(TessellationParity::numbers).toArray()));
                // a line with the length 0 looks like a refusal otherwise
                orekit = flat(orekit, 0.0);
                lines[Math.min(7, found.size())]++;
                if (found.size() == 1 && !extended && found.getFirst().stream().allMatch(g -> onLimb(body, p, g))) limb++;
            } catch (RuntimeException e) { if (e instanceof OrekitException) inside++; orekit = new double[] {1}; thrown = e; }
            try { rust = s.rust.footprintNumbers(t.toStaticTransform(), body, step, extended, distance); rust = flat(rust, 0.0); } catch (RustTessellation.Refused e) { rust = RustErrors.failed(thrown); }
            footprints.add(new Case(s.name + " from " + p + " turned by " + t.getRotation().getQ0() + " " + t.getRotation().getQ1() + " " + t.getRotation().getQ2() + " " + t.getRotation().getQ3() + " step " + step, orekit, rust));
            s.rust.close();
        }
        ThreeBodyParity.compare(name + ": regions", regions);
        ThreeBodyParity.compare(name + ": angles from the boundary", offsets);
        ThreeBodyParity.compare(name + ": closest directions on the boundary", closest);
        ThreeBodyParity.compare(name + ": footprints", footprints);
        System.out.printf("     footprints by their number of lines: %s, %d of one line only on the limb, %d from inside the body%s%n", Arrays.toString(lines), limb, inside, crashed == 0 ? "" : "; Hipparchus has no cap for " + crashed + (crashed == 1 ? " region" : " regions"));
    }

    /** Towards the corner of a hexagon where an edge ends just before a whole turn of its circle. */
    static void corner() {
        double radius = 0.5472776214630432;
        var cone = DefiningConeType.OUTSIDE_CONE_TOUCHING_POLYGON_AT_VERTICES;
        var sight = new Vector3D(-0x1.8b6d4c67cadbdp-2, 0x1.54c8eb03cb1b3p-51, 0x1.4475336054942p-1);
        double want = new PolygonalFieldOfView(Vector3D.PLUS_K, cone, Vector3D.PLUS_I, radius, 6, 0).offsetFromBoundary(sight, 0, VisibilityTrigger.VISIBLE_ONLY_WHEN_FULLY_IN_FOV);
        try (var field = new RustFieldOfView(Vector3D.PLUS_K, cone, Vector3D.PLUS_I, radius, 6, 0)) {
            ThreeBodyParity.compare("a corner", List.of(new Case("hexagon", new double[] {want, 0}, new double[] {field.look(new Vector3D[] {sight}, new double[] {0}).offsets()[0], 0})));
        }
    }

    static boolean onLimb(OneAxisEllipsoid body, Vector3D from, GeodeticPoint g) {
        Vector3D q = body.transform(g);
        return Math.abs(Vector3D.angle(q.subtract(from), g.getZenith()) - Math.PI / 2) < 1e-6;
    }

    static void speed(SplittableRandom r) {
        OneAxisEllipsoid body = ReferenceEllipsoid.getWgs84(FramesFactory.getGCRF());
        var orekit = new DoubleDihedraFieldOfView(Vector3D.PLUS_K, Vector3D.PLUS_I, 0.3, Vector3D.PLUS_J, 0.2, 0);
        Vector3D p = new Vector3D(7e6, 1e6, 2e6);
        Transform t = new Transform(DATE, new Transform(DATE, new Rotation(Vector3D.PLUS_K, Vector3D.PLUS_I, p.negate(), Vector3D.PLUS_J)), new Transform(DATE, p));
        double java = Double.MAX_VALUE, rust = Double.MAX_VALUE;
        int points = 0;
        try (var field = new RustFieldOfView(Vector3D.PLUS_K, Vector3D.PLUS_I, 0.3, Vector3D.PLUS_J, 0.2, 0)) {
            for (int k = 0; k < 40; k++) {
                long t0 = System.nanoTime();
                for (int j = 0; j < 50; j++) points = orekit.getFootprint(t, body, 0.01).getFirst().size();
                long t1 = System.nanoTime();
                for (int j = 0; j < 50; j++) if (field.footprint(t.toStaticTransform(), body, 0.01, false, 0).getFirst().size() != points) throw new IllegalStateException();
                java = Math.min(java, (t1 - t0) / 50.0);
                rust = Math.min(rust, (System.nanoTime() - t1) / 50.0);
            }
        }
        System.out.printf("footprint of %d points: Orekit %.1f us, Rust %.1f us (%.1fx)%n", points, java / 1e3, rust / 1e3, java / rust);
    }

    public static void main(String[] args) throws Exception {
        Setup.orekitData();
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 4000;
        SplittableRandom r = Seeds.random(31);
        compare("regular polygons", n, r.split(), FieldOfViewParity::regular);
        compare("double dihedra", n, r.split(), FieldOfViewParity::dihedra);
        compare("any region", n, r.split(), FieldOfViewParity::region);
        corner();
        // the footprints have different lengths otherwise
        if (BodyFramesParity.failures == 0) speed(r);
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
    }
}
