package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.enclosing.EnclosingBall;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.partitioning.BSPTreeVisitor;
import org.hipparchus.geometry.spherical.twod.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.frames.Transform;
import org.orekit.geometry.fov.*;
import org.orekit.models.earth.ReferenceEllipsoid;
import org.orekit.propagation.events.VisibilityTrigger;
import org.orekit.rust.RustEvents.Field;
import org.orekit.rust.RustTessellation.Operation;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.AbsoluteDate;

import static org.orekit.rust.TessellationParity.*;
import static org.orekit.rust.ThreeBodyParity.*;

/** Compares fields of view, their footprints, caps around zones and gravity on reference ellipsoids with Orekit, bit for bit. */
public final class GeometryParity {
    /** A field of view on both sides. */
    record Seeing(String name, SmoothFieldOfView orekit, Field rust, double half) { }

    /** Any direction but that of another one. */
    static Vector3D across(Vector3D v, SplittableRandom r) {
        Vector3D u;
        do { u = ShapesParity.unit(r); } while (u.crossProduct(v).getNorm() < 1e-3);
        return u;
    }

    static Seeing seeing(int i, SplittableRandom r) {
        Vector3D center = i % 6 == 0 ? Vector3D.PLUS_K : new Vector3D(1 + r.nextDouble(), ShapesParity.unit(r)), meridian = i % 6 == 0 ? Vector3D.PLUS_I : across(center, r);
        double margin = i % 3 == 0 ? 0 : 0.1 * r.nextDouble() - 0.02, a = (i % 5 == 0 ? 1.5 : 0.6) * r.nextDouble();
        if (i % 4 == 3) return new Seeing("circle " + center + " " + a, new CircularFieldOfView(center, a, margin), Field.circle(center, a, margin), a);
        // round, almost round, flat
        double b = switch (i % 7) { case 0 -> a; case 1 -> a * (1 - 1e-9 * r.nextDouble()); case 2 -> a * 1e-3; default -> a * r.nextDouble(); };
        double x = r.nextBoolean() ? a : b, y = x == a ? b : a;
        return new Seeing("ellipse " + center + " " + meridian + " " + x + " " + y, new EllipticalFieldOfView(center, meridian, x, y, margin), Field.ellipse(center, meridian, x, y, margin), a);
    }

    /** Directions inside, outside, close to the boundary, and in the planes of the axes. */
    static Vector3D sight(int k, Seeing s, SplittableRandom r) {
        Vector3D x = s.orekit.getX(), y = s.orekit.getY(), z = s.orekit.getZ();
        double size = 0.5 + r.nextDouble();
        if (k == 0) return new Vector3D(size, z);
        if (k == 1) return new Vector3D(-size, z);
        if (k < 6) return new Vector3D(size, z, size * Math.tan(s.half) * (2 * r.nextDouble() - 1), k % 2 == 0 ? x : y);
        if (k < 9) return new Vector3D(size, s.orekit.projectToBoundary(ShapesParity.unit(r)));
        if (k < 12) return ShapesParity.unit(r);
        if (k == 12) return new Vector3D(size, z, 1e-12 * r.nextDouble(), x, size * Math.tan(s.half) * r.nextDouble(), y);
        double t = Math.tan(Math.min(1.4, s.half)) * 1.5 * r.nextDouble(), angle = 7 * r.nextDouble();
        return new Vector3D(size, z, size * t * Math.cos(angle), x, size * t * Math.sin(angle), y);
    }

    static void offsets(int n, SplittableRandom r) {
        List<Case> offsets = new ArrayList<>(), closest = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            Seeing s = seeing(i, r);
            Vector3D[] sights = IntStream.range(0, 24).mapToObj(k -> sight(k, s, r)).toArray(Vector3D[]::new);
            double[] radii = r.doubles(24, -0.1, 0.1).map(x -> Math.abs(x) < 0.03 ? 0 : x).toArray();
            var look = RustGeometry.look(s.rust, sights, radii);
            for (int k = 0; k < sights.length; k++) {
                var trigger = radii[k] < 0 ? VisibilityTrigger.VISIBLE_AS_SOON_AS_PARTIALLY_IN_FOV : VisibilityTrigger.VISIBLE_ONLY_WHEN_FULLY_IN_FOV;
                // a single number would count as a refusal
                offsets.add(new Case(s.name + " towards " + sights[k], new double[] {s.orekit.offsetFromBoundary(sights[k], Math.abs(radii[k]), trigger), 0}, new double[] {look.offsets()[k], 0}));
                closest.add(new Case(s.name + " towards " + sights[k], flat(s.orekit.projectToBoundary(sights[k])), flat(look.closest()[k])));
            }
        }
        offsets.add(new Case("a meridian through the center", ThreeBodyParity.orRefusal(() -> new double[] {new EllipticalFieldOfView(Vector3D.PLUS_K, Vector3D.MINUS_K, 1, 1, 0).getMargin(), 0}),
            TessellationParity.orRefusal(() -> RustGeometry.look(Field.ellipse(Vector3D.PLUS_K, Vector3D.MINUS_K, 1, 1, 0), new Vector3D[] {Vector3D.PLUS_I}, new double[1]).offsets())));
        compare("angles from the boundary of fields of view", offsets);
        compare("closest directions on the boundary", closest);
    }

    static double[] numbers(List<List<GeodeticPoint>> footprint) { return flat(footprint.stream().flatMap(List::stream).map(TessellationParity::numbers).toArray()); }

    static void footprints(int n, SplittableRandom r) {
        List<Case> cases = new ArrayList<>();
        Frame itrf = FramesFactory.getGCRF();
        int[] kinds = new int[3];
        for (int i = 0; i < n; i++) {
            Seeing s = seeing(i, r);
            boolean sphere = i % 9 == 0;
            OneAxisEllipsoid body = sphere ? new OneAxisEllipsoid(1737400, 0, itrf) : ReferenceEllipsoid.getWgs84(itrf);
            // looking about down, to the limb, anywhere, or from inside the body
            double height = i % 50 == 49 ? 0.5 : i % 8 == 7 ? 8 + 50 * r.nextDouble() : 1.05 + r.nextDouble();
            Vector3D p = new Vector3D(height * body.getEquatorialRadius(), ShapesParity.unit(r));
            Vector3D towards = i % 4 == 0 ? p.negate() : new Vector3D(-1, p.normalize(), 0.33 * r.nextDouble() * (i % 4), ShapesParity.unit(r));
            Rotation turn = new Rotation(s.orekit.getZ(), s.orekit.getX(), towards, across(towards, r)).revert();
            Transform t = new Transform(AbsoluteDate.J2000_EPOCH, new Transform(AbsoluteDate.J2000_EPOCH, turn), new Transform(AbsoluteDate.J2000_EPOCH, p.negate())).getInverse().getInverse();
            StaticTransform still = t.toStaticTransform();
            double step = 0.02 + r.nextDouble(), distance = 1e7 * r.nextDouble();
            boolean extended = i % 5 == 4;
            double[] orekit, rust;
            RuntimeException thrown = null;
            try {
                var found = s.orekit.getFootprint(t, body, step, extended, distance);
                kinds[found.isEmpty() ? 0 : 1]++;
                // the length tells an empty list from a refusal
                orekit = flat(0.0, 0.0, numbers(found));
            } catch (OrekitException e) { kinds[2]++; orekit = new double[] {1}; thrown = e; }
            try { rust = flat(0.0, 0.0, RustGeometry.footprintNumbers(s.rust, still, body, step, extended, distance)); } catch (RustTessellation.Refused e) { rust = RustErrors.failed(thrown); }
            cases.add(new Case(s.name + " from " + p, orekit, rust));
        }
        compare("footprints", cases);
        System.out.printf("     %d see nothing, %d something, %d are inside the body%n", kinds[0], kinds[1], kinds[2]);
    }

    static double[] numbers(EnclosingBall<Sphere2D, S2Point> cap) {
        return flat(numbers(cap.getCenter()), cap.getRadius(), (double) cap.getSupportSize(), flat(Arrays.stream(cap.getSupport()).map(GeometryParity::numbers).toArray()));
    }
    static double[] numbers(S2Point p) { return flat(p.getTheta(), p.getPhi(), p.getVector()); }

    /** Hipparchus cannot find a cap where part of a cut is within the region and more than half of the sphere is covered (F239): the same steps on a copy
     * whose boundary has not been looked for. */
    static double[] outsideCap(SphericalPolygonsSet zone) throws Exception {
        Class<?> c = Class.forName("org.hipparchus.geometry.spherical.twod.PropertiesComputer");
        var make = c.getDeclaredConstructor(double.class);
        make.setAccessible(true);
        Object computer = make.newInstance(zone.getTolerance());
        combine(Operation.COMPLEMENT, zone, zone).getTree(true).visit((BSPTreeVisitor<Sphere2D, S2Point, Circle, SubCircle>) computer);
        var found = c.getDeclaredMethod("getConvexCellsInsidePoints");
        found.setAccessible(true);
        S2Point center = S2Point.PLUS_K, touching = null;
        double radius = Double.POSITIVE_INFINITY;
        for (Object v : (List<?>) found.invoke(computer)) {
            S2Point outside = new S2Point((Vector3D) v);
            var near = zone.projectToBoundary(outside);
            if (FastMath.PI - near.getOffset() < radius) { center = outside.negate(); radius = FastMath.PI - near.getOffset(); touching = near.getProjected(); }
        }
        return touching == null ? flat(numbers(center), radius, 0.0) : flat(numbers(center), radius, 1.0, numbers(touching));
    }

    static void caps(int n, SplittableRandom r) {
        Map<String, List<Case>> cases = new LinkedHashMap<>();
        int[] support = new int[5], crashed = new int[1];
        for (int i = 0; i < n; i++) {
            double size = new double[] {1.4, 0.4, 0.05, 2.5, 1e-3}[i % 5], tolerance = i % 5 == 4 ? 1e-12 : 1e-10, irregular = i % 3 == 0 ? 0 : 0.7;
            S2Point center = i % 10 == 0 ? new S2Point(0, 0) : point(r);
            List<SphericalPolygonsSet> parts = new ArrayList<>();
            try {
                for (int k = 0; k < 1 + i % 4; k++) parts.add(new SphericalPolygonsSet(tolerance, star(r, k == 0 ? center : away(center, 1.5 * size * r.nextDouble(), 7 * r.nextDouble()), size * (k == 0 ? 1 : 0.6), 3 + r.nextInt(8), irregular)));
            } catch (RuntimeException e) { continue; }
            Map<String, SphericalPolygonsSet> zones = new LinkedHashMap<>();
            zones.put("polygons", parts.getFirst());
            zones.put("all but polygons", combine(Operation.COMPLEMENT, parts.getFirst(), parts.getFirst()));
            if (i % 40 == 0) {
                zones.put("hemispheres", new SphericalPolygonsSet(center.getVector(), tolerance));
                zones.put("other halves", combine(Operation.COMPLEMENT, zones.get("hemispheres"), zones.get("hemispheres")));
                zones.put("everything or nothing", i % 80 == 0 ? new SphericalPolygonsSet(tolerance) : combine(Operation.COMPLEMENT, new SphericalPolygonsSet(tolerance), new SphericalPolygonsSet(tolerance)));
            }
            try {
                SphericalPolygonsSet union = parts.getFirst(), rest = parts.getFirst();
                for (var p : parts.subList(1, parts.size())) { union = combine(Operation.UNION, union, p); rest = combine(Operation.DIFFERENCE, rest, p); }
                if (parts.size() > 1) { zones.put("unions", union); zones.put("differences", rest); }
            } catch (RuntimeException e) { /* TessellationParity compares these */ }
            zones.forEach((name, zone) -> {
                SphericalPolygonsSet copy = (SphericalPolygonsSet) zone.copySelf();
                double[] orekit = TessellationParity.orRefusal(() -> { try { return numbers(zone.getEnclosingCap()); } catch (NullPointerException e) { crashed[0]++; return outsideCap(copy); } });
                if (orekit.length > 1) support[(int) orekit[6]]++;
                cases.computeIfAbsent(name, k -> new ArrayList<>()).add(new Case(name + " " + zone.getTolerance() + " " + Arrays.toString(RustTessellation.numbers(zone)), orekit, TessellationParity.orRefusal(() -> RustGeometry.capNumbers(zone))));
            });
        }
        cases.forEach((name, list) -> compare("caps around " + name, list));
        System.out.println("     zones by the number of points that touch the edge of the cap: " + Arrays.toString(support) + "; Hipparchus fails for " + crashed[0]);
    }

    static void gravity(int n, SplittableRandom r) {
        List<Case> cases = new ArrayList<>(), zonals = new ArrayList<>();
        Frame frame = FramesFactory.getGCRF();
        List<ReferenceEllipsoid> known = List.of(ReferenceEllipsoid.getWgs84(frame), ReferenceEllipsoid.getGrs80(frame), ReferenceEllipsoid.getIers96(frame), ReferenceEllipsoid.getIers2003(frame), ReferenceEllipsoid.getIers2010(frame));
        List<Case> constants = IntStream.range(0, known.size()).mapToObj(i -> { var e = known.get(i); return new Case("ellipsoid " + i, new double[] {e.getEquatorialRadius(), e.getFlattening(), e.getGM(), e.getSpin()}, RustGeometry.reference(i)); }).toList();
        compare("constants of reference ellipsoids", constants);
        for (int i = 0; i < 5 + n / 20; i++) {
            double size = 1e6 * (1 + 80 * r.nextDouble());
            var e = i < 5 ? known.get(i) : new ReferenceEllipsoid(size, i % 10 == 9 ? 0 : 0.1 * r.nextDouble(), frame, 9.8 * size * size * r.nextDouble(), 4e-4 * r.nextDouble());
            double[] latitudes = r.doubles(100, -1.6, 1.6).toArray();
            latitudes[0] = 0; latitudes[1] = Math.PI / 2; latitudes[2] = -Math.PI / 2; latitudes[3] = 40;
            var rust = RustGeometry.normal(e, latitudes, 20);
            String about = "ellipsoid " + e.getEquatorialRadius() + " " + e.getFlattening() + " " + e.getGM() + " " + e.getSpin();
            cases.add(new Case(about, Arrays.stream(latitudes).map(e::getNormalGravity).toArray(), rust.gravity()));
            zonals.add(new Case(about, IntStream.rangeClosed(1, 20).mapToDouble(e::getC2n0).toArray(), rust.zonals()));
        }
        compare("gravity on reference ellipsoids", cases);
        compare("their zonal coefficients", zonals);
    }

    public static void main(String[] args) throws Exception {
        Setup.orekitData();
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20000;
        SplittableRandom r = Seeds.random(29);
        offsets(n, r.split());
        footprints(n / 4, r.split());
        caps(n / 2, r.split());
        gravity(n / 10, r.split());
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
    }
}
