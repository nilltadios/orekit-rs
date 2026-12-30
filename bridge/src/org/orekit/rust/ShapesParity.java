package org.orekit.rust;

import java.util.*;
import java.util.function.Function;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.euclidean.twod.Vector2D;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

/** Compares geometry on ellipsoids with Orekit, bit for bit. */
public final class ShapesParity {
    static final AbsoluteDate DATE = AbsoluteDate.J2000_EPOCH;
    static long failures;
    static int n;

    /** Numbers of an input row, or of the results. */
    static final class Row {
        final double[] v;
        int at;
        Row(int size) { v = new double[size]; Arrays.fill(v, Double.NaN); }
        Row put(Object... parts) {
            for (Object p : parts) for (double x : switch (p) {
                case Vector3D u -> u.toArray();
                case Vector2D u -> u.toArray();
                case Double x -> new double[] {x};
                case double[] a -> a;
                case GeodeticPoint g -> new double[] {g.getLatitude(), g.getLongitude(), g.getAltitude()};
                case PVCoordinates pv -> new Row(9).put(pv.getPosition(), pv.getVelocity(), pv.getAcceleration()).v;
                case Ellipse e -> new Row(11).put(e.getCenter(), e.getU(), e.getV(), e.getA(), e.getB()).v;
                case Transform t -> Arrays.copyOf(BodyFramesParity.join(t.getRotation(), t.getRotationRate(), t.getRotationAcceleration(), t.getTranslation(), t.getVelocity(), t.getAcceleration()), 19);
                default -> throw new IllegalArgumentException(p.toString());
            }) v[at++] = x;
            return this;
        }
    }

    /** One operation on random input; {@code orekit} gives null, or throws, where there is no result. */
    record Case(double[] input, Object[] want) { }

    static void compare(RustShapes op, SplittableRandom r, Function<Integer, Case> make) {
        double[] in = new double[n * op.inputs], want = new double[n * op.results];
        int none = 0;
        for (int i = 0; i < n; i++) {
            Case c = null;
            // strange numbers that already Hipparchus does not take for an input are drawn again
            while (c == null) try { c = make.apply(i); } catch (RuntimeException e) { if (!Seeds.ODD) throw e; }
            System.arraycopy(c.input, 0, in, i * op.inputs, op.inputs);
            Row row = new Row(op.results);
            if (c.want != null) row.put(c.want); else none++;
            System.arraycopy(row.v, 0, want, i * op.results, op.results);
        }
        double[] got = op.run(in);
        long bad = 0;
        String first = "";
        for (int k = 0; k < want.length; k++) if (Double.doubleToLongBits(want[k]) != Double.doubleToLongBits(got[k]) && bad++ == 0)
            first = " case " + k / op.results + " value " + k % op.results + " java=" + want[k] + " rust=" + got[k];
        // the cases themselves with -Dtell=5
        for (int i = 0, left = Integer.getInteger("tell", 0); i < n && left > 0; i++) {
            double[] w = Arrays.copyOfRange(want, i * op.results, (i + 1) * op.results), g = Arrays.copyOfRange(got, i * op.results, (i + 1) * op.results);
            if (Arrays.equals(w, g)) continue;
            left--;
            System.out.println(op + " case " + i + " of " + Arrays.toString(Arrays.copyOfRange(in, i * op.inputs, (i + 1) * op.inputs)) + "\n  java " + Arrays.toString(w) + "\n  rust " + Arrays.toString(g));
        }
        failures += bad;
        System.out.printf("%-4s %-15s %,9d cases (%,d without a result), %d values differ%s%n", bad == 0 ? "PASS" : "FAIL", op, n, none, bad, first);
    }

    interface Computation { Object[] get(); }

    static Object[] results(Computation f) {
        try {
            Object[] all = f.get();
            for (Object o : all) if (o == null) return null;
            return all;
        } catch (RuntimeException e) { return null; }
    }

    static Vector3D unit(SplittableRandom r) { return Seeds.odd(r, direction(r)); }

    private static Vector3D direction(SplittableRandom r) {
        Vector3D v = new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
        return switch (r.nextInt(12)) { case 0 -> Vector3D.PLUS_K; case 1 -> Vector3D.MINUS_K; case 2 -> new Vector3D(v.getX(), v.getY(), 0).normalize(); case 3 -> Vector3D.MINUS_J;
            case 4 -> new Vector3D(1e-5, v, r.nextBoolean() ? 1 : -1, Vector3D.PLUS_K).normalize();
            // on the antimeridian or next to it
            case 5 -> new Vector3D(-Math.abs(v.getX()), (r.nextInt(3) - 1) * (r.nextBoolean() ? 0.0 : 1e-16), v.getZ()).normalize(); default -> v.normalize(); };
    }

    /** From the center to far away, mostly near the ground. */
    static Vector3D position(SplittableRandom r, double radius) {
        return Seeds.odd(r, new Vector3D(radius * switch (r.nextInt(8)) { case 0 -> r.nextDouble(); case 1 -> 0.02 * r.nextDouble(); case 2 -> 1 + 30 * r.nextDouble(); default -> 1 + 0.2 * r.nextDouble(); }, unit(r)));
    }

    static PVCoordinates state(SplittableRandom r, double radius) {
        Vector3D p = position(r, radius);
        return new PVCoordinates(p, r.nextInt(10) == 0 ? Vector3D.ZERO : new Vector3D(8000 * r.nextDouble(), unit(r)), r.nextInt(5) == 0 ? Vector3D.ZERO : new Vector3D(-10 * r.nextDouble(), p.normalize()));
    }

    static GeodeticPoint point(SplittableRandom r) {
        double lat = switch (r.nextInt(12)) { case 0 -> 0; case 1 -> Math.PI / 2; case 2 -> -Math.PI / 2; case 3 -> 1e-13; default -> (r.nextDouble() - 0.5) * Math.PI; };
        double lon = r.nextInt(10) == 0 ? Math.PI : (r.nextDouble() - 0.5) * 7, h = r.nextInt(4) == 0 ? 0 : 1e6 * r.nextDouble();
        GeodeticPoint p = new GeodeticPoint(Seeds.odd(r, lat), Seeds.odd(r, lon), Seeds.odd(r, h));
        // Orekit has already brought these angles to their ranges, and the port does it again: that must not change them, as it does for what is left of angles beyond 1e15
        return p.getLatitude() == new GeodeticPoint(p.getLatitude(), p.getLongitude(), 0).getLatitude() && p.getLongitude() == new GeodeticPoint(p.getLatitude(), p.getLongitude(), 0).getLongitude() ? p : point(r);
    }

    public static void main(String[] args) throws Throwable {
        n = args.length > 0 ? Integer.parseInt(args[0]) : 60000;
        Setup.orekitData();
        SplittableRandom r = Seeds.random(5);
        Frame body = FramesFactory.getGCRF();
        // the Earth, the Moon, very flat, a sphere and one that is longer than wide
        double[][] shapes = {{Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING}, {1737400, 0.0012}, {7e7, 0.1}, {6.4e6, 0}, {1000, -0.2}};
        OneAxisEllipsoid[] ellipsoids = Arrays.stream(shapes).map(s -> new OneAxisEllipsoid(s[0], s[1], body)).toArray(OneAxisEllipsoid[]::new);
        Transform[] changes = new Transform[20];
        Frame[] frames = new Frame[20];
        for (int i = 0; i < 20; i++) {
            Transform t = new Transform(DATE, new Transform(DATE, new Vector3D(i % 3 == 0 ? 0 : 1e6, unit(r)), new Vector3D(100, unit(r)), new Vector3D(1, unit(r))),
                new Transform(DATE, new Rotation(unit(r), 6 * r.nextDouble(), RotationConvention.VECTOR_OPERATOR), new Vector3D(1e-4, unit(r)), new Vector3D(1e-8, unit(r))));
            frames[i] = i == 0 ? body : new Frame(body, t, "frame " + i);
            changes[i] = frames[i].getTransformTo(body, DATE);
        }

        Function<RustShapes, Row> row = op -> new Row(op.inputs);
        double[] axes = {6.4e6, 6.3e6, 6.2e6};
        java.util.function.Supplier<Ellipsoid> triaxial = () -> switch (r.nextInt(4)) { case 0 -> new Ellipsoid(body, axes[0], axes[1], axes[2]); case 1 -> new Ellipsoid(body, axes[2], axes[0], axes[0]);
            case 2 -> new Ellipsoid(body, axes[0], axes[0], axes[0]); default -> new Ellipsoid(body, 1e6 * (3 + 3 * r.nextDouble()), 1e6 * (3 + 3 * r.nextDouble()), 1e6 * (3 + 3 * r.nextDouble())); };
        compare(RustShapes.INSIDE, r, i -> {
            Ellipsoid e = triaxial.get();
            Vector3D p = i % 5 == 0 ? new Vector3D(e.getA(), Vector3D.PLUS_I) : position(r, 5e6);
            return new Case(row.apply(RustShapes.INSIDE).put(e.getA(), e.getB(), e.getC(), p).v, results(() -> new Object[] {e.isInside(p) ? 1.0 : 0.0}));
        });
        compare(RustShapes.PLANE_SECTION, r, i -> {
            Ellipsoid e = triaxial.get();
            Vector3D p = i % 7 == 0 ? Vector3D.ZERO : position(r, 5e6), normal = i % 100 == 0 ? Vector3D.ZERO : new Vector3D(1 + r.nextDouble(), unit(r));
            return new Case(row.apply(RustShapes.PLANE_SECTION).put(e.getA(), e.getB(), e.getC(), p, normal).v, results(() -> new Object[] {e.getPlaneSection(p, normal)}));
        });
        compare(RustShapes.LIMB, r, i -> {
            Ellipsoid e = triaxial.get();
            Vector3D observer = position(r, 7e6), outside = i % 50 == 0 ? observer.scalarMultiply(2) : position(r, 1e7);
            return new Case(row.apply(RustShapes.LIMB).put(e.getA(), e.getB(), e.getC(), observer, outside).v, results(() -> new Object[] {e.pointOnLimb(observer, outside)}));
        });
        java.util.function.Supplier<Ellipse> ellipse = () -> {
            Vector3D u = unit(r);
            double a = 6.4e6, b = switch (r.nextInt(4)) { case 0 -> 6.35e6; case 1 -> 6.39e6; case 2 -> a; default -> 5e6; };
            return new Ellipse(r.nextBoolean() ? Vector3D.ZERO : position(r, 1e5), u, u.orthogonal(), a, b, body);
        };
        compare(RustShapes.ELLIPSE, r, i -> {
            Ellipse e = ellipse.get();
            double theta = 7 * r.nextDouble(), angle = r.nextInt(5) == 0 ? r.nextInt(8) * Math.PI / 4 : 7 * r.nextDouble(), d = position(r, 6.4e6).getNorm();
            Vector2D p = new Vector2D(i % 9 == 0 ? 0 : d * Math.cos(angle), i % 9 == 1 ? 0 : d * Math.sin(angle));
            return new Case(row.apply(RustShapes.ELLIPSE).put(e, theta, p).v, results(() -> new Object[] {e.pointAt(theta), e.projectToEllipse(p), e.getCenterOfCurvature(p)}));
        });
        compare(RustShapes.ELLIPSE_MOVING, r, i -> {
            Ellipse e = ellipse.get();
            PVCoordinates pv = state(r, 6.4e6);
            return new Case(row.apply(RustShapes.ELLIPSE_MOVING).put(e, pv).v, results(() -> new Object[] {e.projectToEllipse(new TimeStampedPVCoordinates(DATE, pv))}));
        });
        compare(RustShapes.INTERSECTION, r, i -> {
            int k = r.nextInt(5), f = r.nextInt(20);
            double radius = shapes[k][0];
            Vector3D from = position(r, 2 * radius), d = unit(r), target = i % 2 == 0 ? unit(r) : new Vector3D(1.3, d.crossProduct(from.normalize()), 0.1, unit(r));
            Vector3D close = i % 3 == 0 ? position(r, 2 * radius) : from;
            // in the frame of the ellipsoid, a minus zero stays one
            if (i % 100 == 50) { f = 0; from = new Vector3D(-0.5 * radius, -0.0, 0); target = new Vector3D(-1, -0.0, 0.1); close = from.negate(); }
            Vector3D along = new Vector3D(radius * 1.02, target).subtract(from), near = close;
            // a direction so long that its square is infinite becomes zero, which Orekit refuses in the next change of frame only
            if (Double.isInfinite(along.getNorm2Sq())) throw new IllegalArgumentException();
            Line line = Line.fromDirection(from, along, 1e-3);
            Frame frame = frames[f];
            Row in = row.apply(RustShapes.INTERSECTION).put(shapes[k], changes[f], from, along, close);
            return new Case(in.v, results(() -> new Object[] {ellipsoids[k].getCartesianIntersectionPoint(line, near, frame, DATE), ellipsoids[k].getIntersectionPoint(line, near, frame, DATE)}));
        });
        compare(RustShapes.GROUND, r, i -> {
            // the center, also in the frame of the ellipsoid and a minus zero below it, which counts as south
            int k = r.nextInt(5), own = r.nextInt(20), f = i % 1000 == 500 ? 0 : own;
            Vector3D p = i % 1000 == 500 ? new Vector3D(0, 0, -0.0) : i % 500 == 0 ? Vector3D.ZERO : position(r, shapes[k][0]);
            return new Case(row.apply(RustShapes.GROUND).put(shapes[k], changes[f], p).v, results(() -> new Object[] {ellipsoids[k].projectToGround(p, DATE, frames[f])}));
        });
        compare(RustShapes.GROUND_MOVING, r, i -> {
            int k = r.nextInt(5), f = r.nextInt(20);
            PVCoordinates pv = state(r, shapes[k][0]);
            return new Case(row.apply(RustShapes.GROUND_MOVING).put(shapes[k], changes[f], pv).v, results(() -> new Object[] {ellipsoids[k].projectToGround(new TimeStampedPVCoordinates(DATE, pv), frames[f])}));
        });
        compare(RustShapes.LOWEST, r, i -> {
            int k = r.nextInt(5);
            Vector3D p = position(r, 1.2 * shapes[k][0]), q = i % 4 == 0 ? new Vector3D(1, p, 0.5 * shapes[k][0], unit(r)) : position(r, 1.2 * shapes[k][0]);
            return new Case(row.apply(RustShapes.LOWEST).put(shapes[k], p, q).v, results(() -> new Object[] {ellipsoids[k].lowestAltitudeIntermediate(p, q)}));
        });
        compare(RustShapes.AT_ALTITUDE, r, i -> {
            int k = r.nextInt(5), f = r.nextInt(20);
            double h = shapes[k][0] * switch (i % 4) { case 0 -> 0; case 1 -> 5 * r.nextDouble(); default -> 0.2 * r.nextDouble(); };
            Vector3D p = position(r, 1.1 * shapes[k][0]), d = unit(r), close = position(r, 2 * shapes[k][0]);
            Line line = Line.fromDirection(p, d, 1e-3);
            // the sign of what is not a number is not defined in Java
            if (Double.isNaN(line.getAbscissa(close))) throw new IllegalArgumentException();
            return new Case(row.apply(RustShapes.AT_ALTITUDE).put(shapes[k], changes[f], p, d, close, h).v, results(() -> new Object[] {ellipsoids[k].pointAtAltitude(line, h, close, frames[f], DATE)}));
        });
        compare(RustShapes.LOXODROME, r, i -> {
            int k = r.nextInt(5);
            GeodeticPoint p = point(r);
            double azimuth = i % 6 == 0 ? r.nextInt(5) * Math.PI / 2 : i % 6 == 1 ? Math.PI / 2 + 1e-6 * r.nextDouble() : 7 * r.nextDouble() - 0.5, h = i % 5 == 0 ? p.getAltitude() : 1e5 * r.nextDouble();
            double d = i % 50 == 0 ? 1e-10 : shapes[k][0] * (r.nextInt(4) == 0 ? 3 : 0.1) * (r.nextDouble() - 0.3);
            return new Case(row.apply(RustShapes.LOXODROME).put(shapes[k], p, azimuth, h, d).v, results(() -> new Object[] {new Loxodrome(p, azimuth, ellipsoids[k], h).pointAtDistance(d), ellipsoids[k].geodeticToIsometricLatitude(p.getLatitude())}));
        });
        compare(RustShapes.LOXODROME_ARC, r, i -> {
            int k = r.nextInt(5);
            GeodeticPoint p = point(r), q = i % 5 == 0 ? new GeodeticPoint(p.getLatitude() + (r.nextDouble() - 0.5) * 4e-6, 3 * r.nextDouble(), 0) : point(r);
            double h = i % 2 == 0 ? Double.NaN : 1e5 * r.nextDouble(), x = switch (i % 5) { case 0 -> 0; case 1 -> 1; default -> r.nextDouble(); };
            return new Case(row.apply(RustShapes.LOXODROME_ARC).put(shapes[k], p, q, h, x).v, results(() -> {
                var arc = Double.isNaN(h) ? new LoxodromeArc(p, q, ellipsoids[k]) : new LoxodromeArc(p, q, ellipsoids[k], h);
                return new Object[] {arc.getAzimuth(), arc.getDistance(), arc.getAltitude(), arc.calculatePointAlongArc(x)};
            }));
        });
        compare(RustShapes.DIRECTIONS, r, i -> { GeodeticPoint p = point(r); return new Case(new Row(3).put(p).v, results(() -> new Object[] {p.getZenith(), p.getNorth(), p.getEast()})); });
        java.util.function.Supplier<Double> direction = () -> r.nextInt(6) == 0 ? r.nextInt(5) * Math.PI / 2 : 7 * r.nextDouble() - 0.5, height = () -> r.nextInt(6) == 0 ? Math.PI / 2 : 1.6 * r.nextDouble() - 0.03;
        compare(RustShapes.POINT_SEEN, r, i -> {
            int k = r.nextInt(5);
            GeodeticPoint p = point(r);
            var sight = new TrackingCoordinates(direction.get(), height.get(), i % 20 == 0 ? 0 : shapes[k][0] * r.nextDouble());
            return new Case(row.apply(RustShapes.POINT_SEEN).put(shapes[k], p, sight.getAzimuth(), sight.getElevation(), sight.getRange()).v, results(() -> new Object[] {
                new TopocentricFrame(ellipsoids[k], p, "station").pointAtDistance(sight.getAzimuth(), sight.getElevation(), sight.getRange()), TopocentricFrame.getTopocentricPosition(sight)}));
        });
        compare(RustShapes.LIMIT_SEEN, r, i -> {
            int k = r.nextInt(5);
            GeodeticPoint p = point(r);
            double radius = shapes[k][0] * (i % 10 == 0 ? 0.9 : 1.02 + 6 * r.nextDouble() * r.nextDouble()), azimuth = direction.get(), elevation = height.get();
            return new Case(row.apply(RustShapes.LIMIT_SEEN).put(shapes[k], p, radius, azimuth, elevation).v, results(() -> new Object[] {new TopocentricFrame(ellipsoids[k], p, "station").computeLimitVisibilityPoint(radius, azimuth, elevation)}));
        });
        compare(RustShapes.TRACKING, r, i -> {
            int k = r.nextInt(5), f = r.nextInt(20);
            GeodeticPoint p = point(r);
            Vector3D x = position(r, 2 * shapes[k][0]);
            return new Case(row.apply(RustShapes.TRACKING).put(shapes[k], p, changes[f], x).v, results(() -> {
                TrackingCoordinates t = new TopocentricFrame(ellipsoids[k], p, "station").getTrackingCoordinates(x, frames[f], DATE);
                return new Object[] {t.getAzimuth(), t.getElevation(), t.getRange()};
            }));
        });
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
