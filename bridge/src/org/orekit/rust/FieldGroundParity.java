package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.differentiation.UnivariateDerivative2;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.euclidean.twod.FieldVector2D;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares what depends on where a satellite is above a body with Orekit bit for bit, the value and every derivative, for all types of numbers: local orbital frames
 * (LOFType), points and lines above an ellipsoid with its plane sections and its limb (OneAxisEllipsoid, Ellipsoid, FieldEllipse, FieldGeodeticPoint), and what stations see
 * (TopocentricFrame). Then the speed.
 */
public final class FieldGroundParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_ground_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT, JAVA_INT));
    private static final MethodHandle AXES = Native.bind("orekit_rs_field_axes", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle SHAPES = Native.bind("orekit_rs_field_shapes", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle LOOKS = Native.bind("orekit_rs_field_looks", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int NAME = 24, SECTION = 32;

    private final EnvironmentCheck c = new EnvironmentCheck(78);
    private final SplittableRandom r = c.random;

    private static int count(int of, int what) { try { return (int) (long) COUNT.invokeExact(of, what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** What there is, or none; Orekit throws exceptions of several kinds. */
    private static <T extends CalculusFieldElement<T>> void orNothing(Results<T> r, int n, Runnable run) {
        r.orNothing(n, () -> { try { run.run(); } catch (OrekitIllegalArgumentException | OrekitIllegalStateException | OrekitInternalError e) { throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR); } });
    }

    /** A result that Orekit gives as null where there is none. */
    private static <A> A there(A result) {
        if (result == null) throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR);
        return result;
    }

    /** Numbers whose derivatives are a part of them or of a given size; some have none. */
    private void put(FieldKind<?> kind, double[] x, int at, double size, double... values) {
        boolean none = r.nextInt(8) == 0;
        for (int j = 0; j < values.length; j++) {
            x[(at + j) * kind.size] = values[j];
            for (int k = 1; k < kind.size; k++) x[(at + j) * kind.size + k] = none ? 0 : r.nextInt(8) == 0 ? (r.nextBoolean() ? 0.0 : -0.0) : size * c.uniform(-1, 1) * Math.pow(10, c.uniform(-3, 0));
        }
    }

    private void report(String name, int n, double[][] rust, double[][] orekit) {
        c.compare(name, n, c.rows(n, i -> rust[i]), i -> orekit[i]);
        // no result may be compared by exceptions alone
        if (n >= 50) c.expect(name + ": every result was there at least once", IntStream.range(0, orekit[0].length).allMatch(j -> Arrays.stream(orekit).anyMatch(row -> Double.isFinite(row[j]))));
    }

    private static double[][] run(int n, int size, java.util.function.BiConsumer<Arena, MemorySegment> call) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) n * size);
            call.accept(arena, out);
            return RustFrameTree.rows(out, n, size);
        }
    }

    private static MemorySegment rows(Arena arena, double[][] x) {
        MemorySegment all = arena.allocate(JAVA_DOUBLE, (long) x.length * x[0].length);
        for (int i = 0; i < x.length; i++) MemorySegment.copy(x[i], 0, all, JAVA_DOUBLE, 8L * i * x[0].length, x[0].length);
        return all;
    }

    // local orbital frames

    record Flight(double[] x, LOFType from, LOFType to) { }

    private Flight flight(FieldKind<?> kind, int i) {
        PVCoordinates pv = LofParity.state(r, i, i % 3 > 0);
        double[] x = new double[count(0, 0) * kind.size];
        put(kind, x, 0, 1e6, pv.getPosition().toArray()); put(kind, x, 3, 1e3, pv.getVelocity().toArray()); put(kind, x, 6, 1, pv.getAcceleration().toArray());
        // an acceleration of zero with derivatives, or with other signs of zero, and a satellite that stays above a pole or not
        if (i % 9 == 0) for (int j = 6 * kind.size; j < 9 * kind.size; j++) x[j] = 0;
        if (i % 18 == 0) for (int j = 6 * kind.size; j < 9 * kind.size; j++) if (r.nextInt(8) == 0) x[j] = -0.0;
        if (i % 39 == 1 && r.nextBoolean()) for (int j = 0; j < 2 * kind.size; j++) x[j] = r.nextBoolean() ? 0.0 : -0.0;
        LOFType[] all = LOFType.values();
        LOFType from = all[r.nextInt(all.length)];
        return new Flight(x, from, i % 10 == 0 ? from : all[r.nextInt(all.length)]);
    }

    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Flight f) {
        FieldPVCoordinates<T> pv = new Numbers<>(kind, f.x).place();
        FieldAbsoluteDate<T> date = FieldAbsoluteDate.getJ2000Epoch(kind.field);
        Results<T> r = new Results<>(kind);
        orNothing(r, 4, () -> r.rotation(f.from.rotationFromInertial(kind.field, pv)));
        orNothing(r, 4, () -> r.rotation(f.to.rotationFromLOF(kind.field, f.from, pv)));
        orNothing(r, 19, () -> FieldTransformParity.put(r, f.from.transformFromInertial(date, pv)));
        orNothing(r, 19, () -> FieldTransformParity.put(r, f.from.transformToInertial(date, pv)));
        orNothing(r, 19, () -> FieldTransformParity.put(r, f.to.transformFromLOF(f.from, date, pv)));
        return r.row(count(0, 1));
    }

    private static double[][] rust(FieldKind<?> kind, List<Flight> flights) {
        int n = flights.size();
        return run(n, count(0, 1) * kind.size, (arena, out) -> {
            MemorySegment names = arena.allocate(2L * NAME * n);
            for (int i = 0; i < n; i++) {
                byte[] from = flights.get(i).from.name().getBytes(StandardCharsets.UTF_8), to = flights.get(i).to.name().getBytes(StandardCharsets.UTF_8);
                MemorySegment.copy(from, 0, names, JAVA_BYTE, 2L * NAME * i, from.length);
                MemorySegment.copy(to, 0, names, JAVA_BYTE, 2L * NAME * i + NAME, to.length);
            }
            try { AXES.invokeExact(kind.code, (long) n, rows(arena, flights.stream().map(Flight::x).toArray(double[][]::new)), names, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    // ellipsoids

    record Above(double[] x, OneAxisEllipsoid shape, Pair body, AbsoluteDate date) { }

    /** A point above an ellipsoid of size 1, inside it, near its axis or its equator, or at its center. */
    private Vector3D point(double size) {
        double[] close = {0, -0.0, 1e-14, 1e-9, 1e-5, -1e-5};
        double far = r.nextInt(6) == 0 ? c.uniform(0, 1) : r.nextInt(4) == 0 ? 1 : c.uniform(1, 7);
        Vector3D u = new Vector3D(c.uniform(-Math.PI, Math.PI), Math.asin(c.uniform(-1, 1)));
        double[] v = u.toArray();
        switch (r.nextInt(8)) {
            case 0 -> v[2] = close[r.nextInt(close.length)];
            case 1 -> { v[0] = close[r.nextInt(close.length)]; v[1] = close[r.nextInt(close.length)]; v[2] = r.nextBoolean() ? 1 : -1; }
            case 2 -> v[r.nextInt(2)] = r.nextBoolean() ? 0.0 : -0.0;
            default -> { }
        }
        return new Vector3D(size * far, new Vector3D(v));
    }

    private double[] angles() {
        double[] latitudes = {0, 1e-13, Math.PI / 2, -Math.PI / 2, 1.5707, -1e-9}, longitudes = {0, Math.PI, -Math.PI, 1e-12};
        return new double[] {r.nextInt(6) == 0 ? latitudes[r.nextInt(latitudes.length)] : c.uniform(-1.6, 1.6), r.nextInt(6) == 0 ? longitudes[r.nextInt(longitudes.length)] : c.uniform(-7, 7)};
    }

    private Above above(FieldKind<?> kind, List<Pair> bodies, List<OneAxisEllipsoid> shapes) {
        int k = r.nextInt(bodies.size());
        OneAxisEllipsoid shape = shapes.get(k);
        double size = shape.getEquatorialRadius();
        double[] x = new double[count(1, 0) * kind.size];
        Vector3D p = point(size), q = switch (r.nextInt(6)) { case 0 -> new Vector3D(c.uniform(-1, 0.9), p); case 1 -> p.add(point(1e4)); case 2 -> p; default -> point(size); };
        put(kind, x, 0, size / 10, p.toArray()); put(kind, x, 3, size / 10, q.toArray());
        put(kind, x, 6, 1e3, point(3e3).toArray()); put(kind, x, 9, 1, point(3).toArray());
        for (int at : new int[] {12, 15}) { put(kind, x, at, 1, angles()); put(kind, x, at + 2, 1e3, r.nextInt(4) == 0 ? 0 : c.uniform(-1e3, 1e6)); }
        put(kind, x, 18, 1e3, c.uniform(0, 2e6)); put(kind, x, 19, 1, c.uniform(-7, 7)); put(kind, x, 20, 1, r.nextInt(3) == 0 ? 0 : c.uniform(-100, 100));
        return new Above(x, shape, bodies.get(k), AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e8, 1e8)));
    }

    private static <T extends CalculusFieldElement<T>> void put(Results<T> r, FieldGeodeticPoint<T> p) { r.put(p.getLatitude()); r.put(p.getLongitude()); r.put(p.getAltitude()); }
    private static <T extends CalculusFieldElement<T>> void put(Results<T> r, FieldVector2D<T> p) { r.put(p.getX()); r.put(p.getY()); }

    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Above a) {
        Numbers<T> in = new Numbers<>(kind, a.x);
        FieldVector3D<T> p = in.vector(), q = in.vector(), v = in.vector(), w = in.vector();
        FieldGeodeticPoint<T> first = new FieldGeodeticPoint<>(in.next(), in.next(), in.next()), second = new FieldGeodeticPoint<>(in.next(), in.next(), in.next());
        T altitude = in.next(), angle = in.next();
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, in.next());
        Frame frame = FramesFactory.getGCRF(), own = a.shape.getBodyFrame();
        Results<T> r = new Results<>(kind);
        orNothing(r, 3, () -> put(r, a.shape.transform(p, frame, date)));
        orNothing(r, 3, () -> r.vector(a.shape.transform(first)));
        orNothing(r, 3, () -> r.vector(there(a.shape.getCartesianIntersectionPoint(new FieldLine<>(p, q, 1e-10), p, frame, date))));
        orNothing(r, 3, () -> put(r, there(a.shape.getIntersectionPoint(new FieldLine<>(p, q, 1e-10), p, frame, date))));
        for (FieldVector3D<T> u : List.of(first.getZenith(), first.getNorth(), first.getEast())) r.vector(u);
        r.put(a.shape.azimuthBetweenPoints(first, second));
        r.put(a.shape.geodeticToIsometricLatitude(first.getLatitude()));
        orNothing(r, 3, () -> put(r, a.shape.lowestAltitudeIntermediate(p, q)));
        orNothing(r, 3, () -> r.vector(a.shape.pointAtAltitude(new FieldLine<>(p, q, 1e-10), altitude, p, frame, date)));
        r.put(a.shape.getLongitude(p, frame, date));
        FieldGeodeticPoint<UnivariateDerivative2> below = a.shape.transform(new PVCoordinates(p.toVector3D(), v.toVector3D(), w.toVector3D()), own, a.date);
        for (UnivariateDerivative2 d : List.of(below.getLatitude(), below.getLongitude(), below.getAltitude())) for (int k = 0; k < 3; k++) r.put(kind.field.getZero().newInstance(d.getDerivative(k)));
        r.put(a.shape.isInside(p) ? 1 : 0);
        orNothing(r, SECTION, () -> {
            FieldEllipse<T> e = there(a.shape.getPlaneSection(p, q));
            for (FieldVector3D<T> u : List.of(e.getCenter(), e.getU(), e.getV())) r.vector(u);
            r.put(e.getA()); r.put(e.getB());
            FieldVector2D<T> plane = e.toPlane(p);
            put(r, plane); put(r, e.projectToEllipse(plane));
            r.vector(e.toSpace(plane)); r.vector(e.pointAt(angle));
            r.place(e.projectToEllipse(new TimeStampedFieldPVCoordinates<>(date, p, v, w)));
            put(r, e.getCenterOfCurvature(plane));
        });
        orNothing(r, 3, () -> r.vector(a.shape.pointOnLimb(p, q)));
        orNothing(r, 7, () -> { FieldTransform<T> t = TopocentricTransformProvider.getTransform(a.shape, date, first); r.vector(t.getTranslation()); r.rotation(t.getRotation()); });
        return r.row(count(1, 1));
    }

    private static MemorySegment dates(Arena arena, List<AbsoluteDate> dates) {
        MemorySegment all = arena.allocate(JAVA_LONG, 2L * dates.size());
        for (int i = 0; i < dates.size(); i++) FieldCoordinateCases.write(all, 2L * i, dates.get(i));
        return all;
    }

    private static double[][] rust(FieldKind<?> kind, RustFrameTree tree, List<Above> all) {
        int n = all.size();
        return run(n, count(1, 1) * kind.size, (arena, out) -> {
            MemorySegment shapes = arena.allocate(JAVA_DOUBLE, 2L * n), frames = arena.allocate(JAVA_INT, n);
            for (int i = 0; i < n; i++) {
                shapes.setAtIndex(JAVA_DOUBLE, 2L * i, all.get(i).shape.getEquatorialRadius());
                shapes.setAtIndex(JAVA_DOUBLE, 2L * i + 1, all.get(i).shape.getFlattening());
                frames.setAtIndex(JAVA_INT, i, all.get(i).body.rust());
            }
            try { SHAPES.invokeExact(tree.handle, kind.code, (long) n, rows(arena, all.stream().map(Above::x).toArray(double[][]::new)), shapes, frames, dates(arena, all.stream().map(Above::date).toList()), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    // stations

    record Seen(double[] x, Pair station, Pair frame, AbsoluteDate date) { }

    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Seen a) {
        Numbers<T> in = new Numbers<>(kind, a.x);
        FieldPVCoordinates<T> pv = in.place();
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, in.next());
        TopocentricFrame station = (TopocentricFrame) a.station.orekit();
        Frame frame = a.frame.orekit();
        Results<T> r = new Results<>(kind);
        orNothing(r, 3, () -> { FieldTrackingCoordinates<T> t = station.getTrackingCoordinates(pv.getPosition(), frame, date); r.put(t.getAzimuth()); r.put(t.getElevation()); r.put(t.getRange()); });
        orNothing(r, 1, () -> r.put(station.getRangeRate(pv, frame, date)));
        orNothing(r, 3, () -> r.vector(TopocentricFrame.getTopocentricPosition(station.getTrackingCoordinates(pv.getPosition(), frame, date))));
        orNothing(r, 3, () -> r.vector(station.getPosition(date, frame)));
        orNothing(r, 9, () -> r.place(station.getPVCoordinates(date, frame)));
        return r.row(count(2, 1));
    }

    private static double[][] rustLooks(FieldKind<?> kind, RustFrameTree tree, List<Seen> all) {
        int n = all.size();
        return run(n, count(2, 1) * kind.size, (arena, out) -> {
            MemorySegment frames = arena.allocate(JAVA_INT, 2L * n);
            for (int i = 0; i < n; i++) { frames.setAtIndex(JAVA_INT, 2L * i, all.get(i).station.rust()); frames.setAtIndex(JAVA_INT, 2L * i + 1, all.get(i).frame.rust()); }
            try { LOOKS.invokeExact(tree.handle, kind.code, (long) n, rows(arena, all.stream().map(Seen::x).toArray(double[][]::new)), frames, dates(arena, all.stream().map(Seen::date).toList()), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    private <A> void compare(String name, FieldKind<?> kind, List<A> all, java.util.function.Function<List<A>, double[][]> rust, java.util.function.Function<A, double[]> orekit) {
        report(name + ", " + kind.name, all.size(), rust.apply(all), all.stream().parallel().map(orekit).toArray(double[][]::new));
        List<A> few = all.subList(0, Math.min(200, all.size()));
        EnvironmentCheck.speed(name + ", " + kind.name, few.size(), () -> few.forEach(orekit::apply), () -> rust.apply(few));
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("axes", "shapes", "stations");
        FieldGroundParity p = new FieldGroundParity();
        SplittableRandom r = p.r;
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        try (World world = new World(Setup.orekitData(), start, start.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            Pair gcrf = new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF), itrf = world.earth().stream().map(k -> k.in(tree)).filter(k -> k.orekit().getName().contains("ITRF")).findFirst().orElseThrow();
            List<Pair> bodies = new ArrayList<>(), stations = new ArrayList<>();
            List<OneAxisEllipsoid> shapes = new ArrayList<>();
            double[] flattenings = {0, Constants.WGS84_EARTH_FLATTENING, 0.05, -0.02};
            for (int i = 0; i < 24; i++) {
                // turned and moved, turned about z alone, or the frame itself
                Transform turn = new Transform(AbsoluteDate.J2000_EPOCH, new Rotation(i % 4 == 1 ? Vector3D.PLUS_K : new Vector3D(p.c.uniform(-3, 3), p.c.uniform(-1.5, 1.5)), p.c.uniform(-3, 3), RotationConvention.FRAME_TRANSFORM));
                Transform change = i % 3 == 0 ? turn : new Transform(AbsoluteDate.J2000_EPOCH, new Transform(AbsoluteDate.J2000_EPOCH, new Vector3D(p.c.uniform(0, 1e5), new Vector3D(p.c.uniform(-3, 3), p.c.uniform(-1.5, 1.5)))), turn);
                Pair body = i % 6 == 5 ? gcrf : new Pair(new Frame(gcrf.orekit(), change, "body " + i, false), tree.fixed(gcrf.rust(), change, "body " + i, false));
                bodies.add(body);
                shapes.add(new OneAxisEllipsoid(i % 5 == 0 ? 1.7374e6 : Constants.WGS84_EARTH_EQUATORIAL_RADIUS, flattenings[i % 4], body.orekit()));
                double[] angles = p.angles();
                GeodeticPoint point = new GeodeticPoint(angles[0], angles[1], p.c.uniform(-100, 9000));
                Pair below = i % 2 == 0 ? itrf : body;
                OneAxisEllipsoid shape = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, flattenings[i % 4], below.orekit());
                stations.add(new Pair(new TopocentricFrame(shape, point, "station " + i), tree.station(below.rust(), shape.getEquatorialRadius(), shape.getFlattening(), point, "station " + i)));
            }
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) {
                if (parts.contains("axes")) p.compare("local orbital frames", kind, IntStream.range(0, n).mapToObj(i -> p.flight(kind, i)).toList(), a -> rust(kind, a), a -> orekit(kind, a));
                if (parts.contains("shapes")) p.compare("above ellipsoids", kind, IntStream.range(0, n).mapToObj(i -> p.above(kind, bodies, shapes)).toList(), a -> rust(kind, tree, a), a -> orekit(kind, a));
                if (parts.contains("stations")) p.compare("seen from stations", kind, IntStream.range(0, n / 4).mapToObj(i -> {
                    double[] x = new double[count(2, 0) * kind.size];
                    Pair station = stations.get(r.nextInt(stations.size())), frame = switch (r.nextInt(6)) { case 0 -> station; case 1 -> stations.get(r.nextInt(stations.size())); case 2 -> itrf; default -> gcrf; };
                    PVCoordinates pv = LofParity.state(r, i, true);
                    // straight above the station, or at it
                    Vector3D position = i % 7 == 0 ? new Vector3D(0, r.nextBoolean() ? 0.0 : -0.0, r.nextInt(3) * 1e5) : pv.getPosition();
                    p.put(kind, x, 0, 1e6, position.toArray()); p.put(kind, x, 3, 1e3, pv.getVelocity().toArray()); p.put(kind, x, 6, 1, pv.getAcceleration().toArray());
                    p.put(kind, x, 9, 1, r.nextInt(3) == 0 ? 0 : p.c.uniform(-100, 100));
                    return new Seen(x, station, frame, new AbsoluteDate(2010, 1, 1, TimeScalesFactory.getTAI()).shiftedBy(p.c.uniform(0, 3e8)));
                }).toList(), a -> rustLooks(kind, tree, a), a -> orekit(kind, a));
            }
        }
        p.c.finish();
    }
}
