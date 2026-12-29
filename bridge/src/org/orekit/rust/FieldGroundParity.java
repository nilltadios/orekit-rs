package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.lang.reflect.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.geometry.euclidean.twod.FieldVector2D;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.data.DataContext;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.modifiers.*;
import org.orekit.files.ccsds.definitions.*;
import org.orekit.files.ccsds.ndm.adm.AttitudeEndpoints;
import org.orekit.frames.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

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
    private static final MethodHandle MESSAGES = Native.bind("orekit_rs_field_message_attitudes", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle ESTIMATED = Native.bind("orekit_rs_field_estimated_earth", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle APPARENT = Native.bind("orekit_rs_field_apparent", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));
    private static final int NAME = 24, SECTION = 32;

    private final EnvironmentCheck c;
    private final SplittableRandom r;

    private FieldGroundParity(int seed) { c = new EnvironmentCheck(seed); r = c.random; }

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

    // the Earth as it is estimated, and stations that stand on it

    record Turned(double[] x, EarthBasedStation station, OneAxisEllipsoid shape, RustMeasurements.EarthShift shift, int standing, Pair body, Pair to, AbsoluteDate date) { }

    private Turned turned(FieldKind<?> kind, int i, Pair itrf, Pair gcrf, RustFrameTree tree, AbsoluteDate start) {
        double[] x = new double[kind.size];
        put(kind, x, 0, 1, r.nextInt(3) == 0 ? 0 : c.uniform(-100, 100));
        double[] angles = angles();
        var point = new GeodeticPoint(angles[0], angles[1], c.uniform(-100, 9000));
        var shape = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, i % 4 == 0 ? 0 : Constants.WGS84_EARTH_FLATTENING, itrf.orekit());
        var station = (EarthBasedStation) Moving.station(shape, point, "estimated " + i, List.of());
        AbsoluteDate date = start.shiftedBy(c.uniform(0, 3e8));
        var shift = Moving.shift(r, station, date.shiftedBy(c.uniform(-1e5, 1e5)), 0, new ArrayList<>(), new HashSet<>());
        for (ParameterDriver d : List.of(station.getEastOffsetDriver(), station.getNorthOffsetDriver(), station.getZenithOffsetDriver())) d.setValue(i % 5 == 0 ? 0 : c.uniform(-50, 50));
        int standing = tree.station(itrf.rust(), shape.getEquatorialRadius(), shape.getFlattening(), point, "estimated " + kind.code + " " + i);
        return new Turned(x, station, shape, shift, standing, itrf, i % 3 == 0 ? itrf : gcrf, date);
    }

    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Turned a) {
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, kind.read(a.x, 0));
        TransformProvider earth = a.station.getEstimatedEarthFrame().getTransformProvider(), station;
        try {
            var made = EarthBasedStation.class.getDeclaredMethod("getTransformProvider", Frame.class);
            made.setAccessible(true);
            station = (TransformProvider) made.invoke(a.station, a.to.orekit());
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
        Results<T> r = new Results<>(kind);
        orNothing(r, 19, () -> FieldTransformParity.put(r, earth.getTransform(date)));
        orNothing(r, 7, () -> FieldTransformParity.put(r, earth.getStaticTransform(date)));
        orNothing(r, 1, () -> r.put(a.station.getEstimatedUT1().offsetFromTAI(date)));
        orNothing(r, 19, () -> FieldTransformParity.put(r, station.getTransform(date)));
        orNothing(r, 7, () -> FieldTransformParity.put(r, station.getStaticTransform(date)));
        return r.row(53);
    }

    private static double[][] rustTurned(FieldKind<?> kind, RustContext context, RustFrameTree tree, List<Turned> all) {
        int n = all.size();
        return run(n, 53 * kind.size, (arena, out) -> {
            MemorySegment shifts = arena.allocate((long) RustMeasurements.EarthShift.SIZE * n, 8), frames = arena.allocate(JAVA_INT, 3L * n), stations = arena.allocate(JAVA_DOUBLE, 5L * n);
            for (int i = 0; i < n; i++) {
                Turned a = all.get(i);
                a.shift.write(arena, shifts.asSlice((long) RustMeasurements.EarthShift.SIZE * i, RustMeasurements.EarthShift.SIZE));
                MemorySegment.copy(new int[] {a.standing, a.body.rust(), a.to.rust()}, 0, frames, JAVA_INT, 12L * i, 3);
                MemorySegment.copy(new double[] {a.shape.getEquatorialRadius(), a.shape.getFlattening(), a.station.getEastOffsetDriver().getValue(), a.station.getNorthOffsetDriver().getValue(), a.station.getZenithOffsetDriver().getValue()}, 0, stations, JAVA_DOUBLE, 40L * i, 5);
            }
            try { ESTIMATED.invokeExact(context.handle, tree.handle, kind.code, (long) n, rows(arena, all.stream().map(Turned::x).toArray(double[][]::new)), shifts, frames, stations, dates(arena, all.stream().map(Turned::date).toList()), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    // what motion and gravity do to signals

    private double[] signal(FieldKind<?> kind, int i) {
        double[] x = new double[14 * kind.size];
        double speed = i % 4 == 0 ? 1e8 : 3e4;
        put(kind, x, 0, 1e6, LofParity.state(r, i, true).getPosition().toArray());
        put(kind, x, 3, 1e6, LofParity.state(r, i + 1, true).getPosition().toArray());
        put(kind, x, 6, 1, angles()[1], angles()[0]);
        put(kind, x, 8, 1e3, new Vector3D(speed, new Vector3D(c.uniform(-1, 1), c.uniform(-1, 1), c.uniform(-1, 1))).toArray());
        put(kind, x, 11, 1e3, new Vector3D(3e4, new Vector3D(c.uniform(-1, 1), c.uniform(-1, 1), c.uniform(-1, 1))).toArray());
        return x;
    }

    /** One whose bodies are but a barycenter of the solar system with this motion. */
    private static DataContext context(FieldKind<?> kind, Vector3D velocity, FieldVector3D<?> withDerivatives) {
        InvocationHandler barycenter = (proxy, method, a) -> a[0] instanceof AbsoluteDate d ? new TimeStampedPVCoordinates(d, Vector3D.ZERO, velocity) : moving((FieldAbsoluteDate<?>) a[0], withDerivatives);
        CelestialBody body = proxy(CelestialBody.class, barycenter);
        return proxy(DataContext.class, (p, m, a) -> proxy(CelestialBodies.class, (q, k, b) -> body));
    }

    private static <A> A proxy(Class<A> type, InvocationHandler does) { return type.cast(Proxy.newProxyInstance(type.getClassLoader(), new Class<?>[] {type}, does)); }

    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> TimeStampedFieldPVCoordinates<T> moving(FieldAbsoluteDate<?> date, FieldVector3D<?> velocity) {
        var at = (FieldAbsoluteDate<T>) date;
        var zero = FieldVector3D.getZero(at.getField());
        return new TimeStampedFieldPVCoordinates<>(at, zero, (FieldVector3D<T>) velocity, zero);
    }

    private static final double MU = Constants.EIGEN5C_EARTH_MU;

    private static <T extends CalculusFieldElement<T>> double[] orekitApparent(FieldKind<T> kind, double[] x) {
        Numbers<T> in = new Numbers<>(kind, x);
        Results<T> r = new Results<>(kind);
        var gravity = new ShapiroModel(MU);
        FieldVector3D<T> sender = in.vector(), receiver = in.vector();
        T alpha = in.next(), delta = in.next();
        FieldVector3D<T> observer = in.vector(), barycenter = in.vector();
        Frame frame = FramesFactory.getGCRF();
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH;
        DataContext context = context(kind, barycenter.toVector3D(), barycenter);
        if (alpha instanceof Gradient a) {
            r.put(gravity.computeEquivalentRange(sender, receiver));
            r.put(gravity.computeDelay(sender, receiver));
            Gradient[] angles = {a, (Gradient) delta};
            TimeStampedFieldPVCoordinates<Gradient> moving = moving(new FieldAbsoluteDate<>(a.getField(), date), observer);
            for (Gradient[] seen : new Gradient[][] {AberrationModifier.fieldNaturalToProper(angles, moving, frame, context), AberrationModifier.fieldProperToNatural(angles, moving, frame, context)}) for (Gradient g : seen) r.put(FieldGroundParity.<T>cast(g));
        } else if (kind.size == 1) {
            r.put(kind.field.getZero().newInstance(gravity.computeEquivalentRange(sender.toVector3D(), receiver.toVector3D())));
            r.put(kind.field.getZero().newInstance(gravity.computeDelay(sender.toVector3D(), receiver.toVector3D())));
            double[] angles = {alpha.getReal(), delta.getReal()};
            var satellite = new ObserverSatellite("observer", proxy(ExtendedPositionProvider.class, (p, m, a) -> m.getName().equals("getVelocity") ? observer.toVector3D() : null));
            for (double[] seen : new double[][] {AberrationModifier.naturalToProper(angles, satellite, date, frame, context), AberrationModifier.properToNatural(angles, satellite, date, frame, context)})
                for (double g : seen) r.put(kind.field.getZero().newInstance(g));
        } else {
            r.put(gravity.computeEquivalentRange(sender, receiver));
            r.put(gravity.computeDelay(sender, receiver));
            return r.row(2);
        }
        return r.row(6);
    }

    @SuppressWarnings("unchecked")
    private static <T> T cast(Object x) { return (T) x; }

    /** Orekit turns directions with derivatives by parameters only. */
    private static double[][] rustApparent(FieldKind<?> kind, List<double[]> all, int results) {
        double[][] rows = run(all.size(), 6 * kind.size, (arena, out) -> { try { APPARENT.invokeExact(kind.code, MU, (long) all.size(), rows(arena, all.toArray(double[][]::new)), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); } });
        return Arrays.stream(rows).map(row -> Arrays.copyOf(row, results * kind.size)).toArray(double[][]::new);
    }

    // attitudes of messages, whose frame outside of the satellite is one of the tree or a local orbital one

    record Told(double[] x, Pair to, Pair outer, OrbitRelativeFrame local, boolean intoBody, boolean bodyFirst, AbsoluteDate date) { }

    private Told told(FieldKind<?> kind, int i, List<Pair> frames) {
        double[] x = new double[20 * kind.size];
        PVCoordinates pv = LofParity.state(r, i, i % 3 > 0);
        Rotation q = new Rotation(new Vector3D(c.uniform(-3, 3), c.uniform(-1.5, 1.5)), c.uniform(-3, 3), RotationConvention.VECTOR_OPERATOR);
        put(kind, x, 0, 1, q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3());
        put(kind, x, 4, 1e-3, ManeuverParity.vector(r).toArray()); put(kind, x, 7, 1e-6, ManeuverParity.vector(r).scalarMultiply(1e-3).toArray());
        put(kind, x, 10, 1e6, pv.getPosition().toArray()); put(kind, x, 13, 1e3, pv.getVelocity().toArray()); put(kind, x, 16, 1, pv.getAcceleration().toArray());
        put(kind, x, 19, 1, r.nextInt(3) == 0 ? 0 : c.uniform(-100, 100));
        var locals = OrbitRelativeFrame.values();
        Pair to = frames.get(r.nextInt(frames.size()));
        return new Told(x, to, i % 2 == 0 ? null : i % 14 == 1 ? to : frames.get(r.nextInt(frames.size())), locals[r.nextInt(locals.length)], r.nextBoolean(), r.nextBoolean(), new AbsoluteDate(2010, 1, 1, TimeScalesFactory.getTAI()).shiftedBy(c.uniform(0, 3e8)));
    }

    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Told a) {
        Numbers<T> in = new Numbers<>(kind, a.x);
        FieldAngularCoordinates<T> turn = in.turn();
        FieldPVCoordinates<T> pv = in.place();
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, in.next());
        var ends = new AttitudeEndpoints(new OrekitCcsdsFrameMapper());
        var outer = a.outer == null ? new FrameFacade(null, null, a.local, null, a.local.name()) : new FrameFacade(a.outer.orekit(), null, null, null, a.outer.orekit().getName());
        var body = new FrameFacade(null, null, null, new SpacecraftBodyFrame(SpacecraftBodyFrame.BaseEquipment.SC_BODY, "1"), "SC_BODY_1");
        ends.setFrameA(a.bodyFirst ? body : outer);
        ends.setFrameB(a.bodyFirst ? outer : body);
        ends.setA2b(a.bodyFirst != a.intoBody);
        FieldPVCoordinatesProvider<T> moving = (d, f) -> new TimeStampedFieldPVCoordinates<>(d, pv);
        Results<T> r = new Results<>(kind);
        orNothing(r, 10, () -> r.turn(ends.build(a.to.orekit(), moving, new TimeStampedFieldAngularCoordinates<>(date, turn.getRotation(), turn.getRotationRate(), turn.getRotationAcceleration())).getOrientation()));
        return r.row(10);
    }

    private static double[][] rustTold(FieldKind<?> kind, RustFrameTree tree, List<Told> all) {
        int n = all.size();
        return run(n, 10 * kind.size, (arena, out) -> {
            MemorySegment asked = arena.allocate(JAVA_INT, 3L * n), names = arena.allocate((long) NAME * n);
            for (int i = 0; i < n; i++) {
                Told a = all.get(i);
                MemorySegment.copy(new int[] {a.to.rust(), a.outer == null ? -1 : a.outer.rust(), a.intoBody ? 1 : 0}, 0, asked, JAVA_INT, 12L * i, 3);
                names.setString((long) NAME * i, a.local.name());
            }
            try { MESSAGES.invokeExact(tree.handle, kind.code, (long) n, rows(arena, all.stream().map(Told::x).toArray(double[][]::new)), asked, names, dates(arena, all.stream().map(Told::date).toList()), out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    private <A> void compare(String name, FieldKind<?> kind, List<A> all, java.util.function.Function<List<A>, double[][]> rust, java.util.function.Function<A, double[]> orekit) {
        report(name + ", " + kind.name, all.size(), rust.apply(all), all.stream().parallel().map(orekit).toArray(double[][]::new));
        List<A> few = all.subList(0, Math.min(200, all.size()));
        EnvironmentCheck.speed(name + ", " + kind.name, few.size(), () -> few.forEach(orekit::apply), () -> rust.apply(few));
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("axes", "shapes", "stations", "messages", "estimated", "apparent");
        // the later one has random numbers of its own, so that the other parts keep theirs
        FieldGroundParity p = new FieldGroundParity(78), later = new FieldGroundParity(204);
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
                if (parts.contains("messages")) later.compare("attitudes of messages", kind, IntStream.range(0, n / 2).mapToObj(i -> later.told(kind, i, Stream.concat(Stream.of(gcrf, gcrf, itrf), bodies.stream()).toList())).toList(), a -> rustTold(kind, tree, a), a -> orekit(kind, a));
                if (parts.contains("estimated")) later.compare("the Earth as it is estimated", kind, IntStream.range(0, n / 8).mapToObj(i -> later.turned(kind, i, itrf, gcrf, tree, start)).toList(), a -> rustTurned(kind, world.context(IERSConventions.IERS_2010, false), tree, a), a -> orekit(kind, a));
                if (parts.contains("apparent")) {
                    int results = kind.size == 1 || kind.field instanceof GradientField ? 6 : 2;
                    later.compare("what motion and gravity do to signals", kind, IntStream.range(0, n / 2).mapToObj(i -> later.signal(kind, i)).toList(), a -> rustApparent(kind, a, results), a -> orekitApparent(kind, a));
                }
            }
        }
        p.c.failures += later.c.failures;
        p.c.finish();
    }
}
