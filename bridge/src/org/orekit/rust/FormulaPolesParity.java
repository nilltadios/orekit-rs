package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.lang.reflect.Method;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.Field;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares bodies that turn by any formula of the user, an own IAUPole of Orekit, bit for bit: all frames that are made from such a pole at plain dates, also in trees and below other frames, and the turns
 * at dates with derivatives by any parameters.
 */
public final class FormulaPolesParity {
    private static final MethodHandle SET = Native.bind("orekit_rs_set_formula", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_formula_count", FunctionDescriptor.of(JAVA_LONG));
    private static final MethodHandle RUN = Native.bind("orekit_rs_field_formula", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final int RESULTS = count();

    private static int count() { try { return (int) (long) COUNT.invokeExact(); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** A formula for the pole, the node and the prime meridian, each one of several, with their numbers: the same as in src/ffi/formulas.rs. */
    record Sample(int pole, int node, int meridian, double[] p) implements IAUPole {
        private static final String[] POLES = {"a direction", "a vector of any length", "another direction from a date on", "along the axis of ICRF"},
            NODES = {"usual", "zero", "elsewhere", "along the pole", "nearly zero", "not a number"}, MERIDIANS = {"even", "an arc tangent", "a root of an exponential", "another rate from a date on"};

        static Sample random(SplittableRandom r, AbsoluteDate near) {
            double[] p = new double[16];
            for (int k = 0; k < 8; k++) p[k] = switch (k % 4) { case 0 -> r.nextDouble(-3, 3); case 1 -> r.nextDouble(-2, 2); case 2 -> r.nextDouble(-4000, 4000); default -> r.nextInt(3) == 0 ? 0 : r.nextDouble(-0.1, 0.1); };
            p[8] = near.shiftedBy(86400 * r.nextDouble(-8, 8)).durationFrom(AbsoluteDate.J2000_EPOCH) / CENTURY;
            p[9] = r.nextDouble(-1, 1);
            p[10] = r.nextBoolean() ? 1 : r.nextDouble(-3, 3);
            p[11] = r.nextDouble(-3, 3);
            p[12] = r.nextDouble(-1, 1) * 2.3e5;
            p[13] = r.nextDouble(0.1, 2);
            p[14] = r.nextDouble(-1, 1);
            p[15] = r.nextDouble(-1, 1);
            // those that Orekit refuses are rare, and so are their neighbours
            int pole = r.nextInt(16) == 0 ? 3 : r.nextInt(3), node = new int[] {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 4, 4, 4, 4, 3, 5}[r.nextInt(28)];
            return new Sample(pole, node, r.nextInt(4), p);
        }

        private static final double CENTURY = 36525.0 * 86400.0;

        private static <T extends CalculusFieldElement<T>> T time(FieldAbsoluteDate<T> date) { return date.durationFrom(AbsoluteDate.J2000_EPOCH).divide(CENTURY); }
        private <T extends CalculusFieldElement<T>> T angle(T t, int k) { return t.multiply(p[k + 1]).add(p[k]).add(t.multiply(p[k + 2]).sin().multiply(p[k + 3])); }
        private static <T extends CalculusFieldElement<T>> FieldVector3D<T> direction(T alpha, T delta) {
            FieldSinCos<T> a = alpha.sinCos(), d = delta.sinCos();
            return new FieldVector3D<>(a.cos().multiply(d.cos()), a.sin().multiply(d.cos()), d.sin());
        }
        private boolean early(CalculusFieldElement<?> t) { return t.getReal() < p[8]; }

        @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getPole(FieldAbsoluteDate<T> date) {
            T t = time(date), a = angle(t, 0), d = angle(t, 4), zero = t.getField().getZero();
            return switch (pole) {
                case 0 -> direction(a, d);
                case 1 -> {
                    T x = t.multiply(t).negate().exp().multiply(p[1]), y = t.multiply(t).add(1.0).sqrt().multiply(p[5]);
                    yield new FieldVector3D<>(x, y, x.hypot(y).add(p[4]));
                }
                case 2 -> early(t) ? direction(a, d) : direction(d, a);
                default -> new FieldVector3D<>(zero, zero, a);
            };
        }
        @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getNode(FieldAbsoluteDate<T> date) {
            T t = time(date), zero = t.getField().getZero();
            return switch (node) {
                case 0 -> IAUPole.super.getNode(date);
                case 1 -> new FieldVector3D<>(zero, zero, zero);
                case 2 -> { FieldSinCos<T> sc = angle(t, 0).sinCos(); yield new FieldVector3D<>(sc.sin().negate(), sc.cos(), t.multiply(p[9])); }
                case 3 -> times(getPole(date), p[10]);
                case 5 -> { T x = zero.newInstance(Double.NaN); yield new FieldVector3D<>(x, x, x); }
                default -> times(IAUPole.super.getNode(date), 1e-160);
            };
        }
        private static <T extends CalculusFieldElement<T>> FieldVector3D<T> times(FieldVector3D<T> v, double a) { return new FieldVector3D<>(v.getX().multiply(a), v.getY().multiply(a), v.getZ().multiply(a)); }
        @Override public <T extends CalculusFieldElement<T>> T getPrimeMeridianAngle(FieldAbsoluteDate<T> date) {
            T t = time(date), even = t.multiply(p[12]).add(p[11]);
            return switch (meridian) {
                case 0 -> even;
                case 1 -> { FieldSinCos<T> sc = even.sinCos(); yield sc.sin().atan2(sc.cos().multiply(p[13])); }
                case 2 -> t.multiply(p[14]).exp().add(1.0).sqrt().multiply(p[15]).add(even);
                default -> early(t) ? even : even.multiply(2.0).add(p[13]);
            };
        }

        /** Dates whose numbers have no derivatives, so that each formula is written once. */
        private static FieldAbsoluteDate<Binary64> plain(AbsoluteDate date) { return new FieldAbsoluteDate<>(Binary64Field.getInstance(), date); }
        @Override public Vector3D getPole(AbsoluteDate date) { return getPole(plain(date)).toVector3D(); }
        @Override public Vector3D getNode(AbsoluteDate date) { return node == 0 ? IAUPole.super.getNode(date) : getNode(plain(date)).toVector3D(); }
        @Override public double getPrimeMeridianAngle(AbsoluteDate date) { return getPrimeMeridianAngle(plain(date)).getReal(); }
        @Override public boolean isGcrfAligned() { return false; }

        void give(RustEphemeris ephemeris, Center body) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment s = arena.allocate(16 + 8 * 16, 8);
                s.set(JAVA_INT, 0, pole); s.set(JAVA_INT, 4, node); s.set(JAVA_INT, 8, meridian);
                MemorySegment.copy(p, 0, s, JAVA_DOUBLE, 16, 16);
                if ((int) SET.invokeExact(ephemeris.handle, body.ordinal(), s) != 0) throw new IllegalArgumentException("unknown body");
            } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        }
        @Override public String toString() { return "pole " + POLES[pole] + ", node " + NODES[node] + ", meridian " + MERIDIANS[meridian] + " " + Arrays.toString(p); }
        void count(AlmanacFramesParity.Tally tally) { tally.add("poles: " + POLES[pole]); tally.add("nodes: " + NODES[node]); tally.add("meridians: " + MERIDIANS[meridian]); }
        static void want(AlmanacFramesParity.Tally tally) {
            for (String s : POLES) tally.want("poles: " + s);
            for (String s : NODES) tally.want("nodes: " + s);
            for (String s : MERIDIANS) tally.want("meridians: " + s);
        }
    }

    /** Changes of frame from both sides, or that there are none: Orekit throws an exception where the port has what is not a number. */
    static final class Table {
        long cases, values, refused, bad;
        String first = "";

        void add(String what, double[] orekit, double[] rust) {
            cases++;
            if (orekit == null) {
                refused++;
                // what the port gives then can only be of no use
                if (Double.isNaN(rust[0])) return;
                bad++;
                if (first.isEmpty()) first = "; first: " + what + ": refused by Orekit alone";
                return;
            }
            for (int k = 0; k < orekit.length; k++, values++) if (Double.doubleToLongBits(orekit[k]) != Double.doubleToLongBits(rust[k]) && bad++ == 0) first = "; first: " + what + ", value " + k + ": java=" + orekit[k] + " rust=" + rust[k];
        }

        void report(String name, EnvironmentCheck c) {
            c.failures += bad;
            if (cases == refused) c.failures++;
            System.out.printf("%-4s %s: %,d cases, %,d values, %,d refused by both, %d values differ%s%n", bad == 0 && cases > refused ? "PASS" : "FAIL", name, cases, values, refused, bad, first);
        }
    }

    private static double[] change(Detail d, Frame a, Frame b, AbsoluteDate date) {
        try { return BodyFramesParity.transform(d, a, b, date); } catch (org.hipparchus.exception.MathRuntimeException e) { return null; }
    }

    private static CelestialBody frameless(Center c) { return BodyFramesParity.body(c); }

    private final EnvironmentCheck c = new EnvironmentCheck(156);
    private final FieldTimeParity numbers = new FieldTimeParity();
    private final Center[] bodies = Arrays.stream(Center.values()).filter(b -> b != Center.EARTH_MOON && b != Center.SOLAR_SYSTEM_BARYCENTER).toArray(Center[]::new);

    /** All frames of a body with a formula at plain dates. */
    private void frames(RustEphemeris rust, int n) throws Exception {
        SplittableRandom r = Seeds.random(1551);
        var tally = new AlmanacFramesParity.Tally();
        Map<Axes, Table> tables = new EnumMap<>(Axes.class);
        Table states = new Table();
        Map<Center, CelestialBody> now = new EnumMap<>(Center.class);
        for (int k = 0; k < n; k++) {
            // Orekit reads the ephemeris again for each new hundred days
            AbsoluteDate near = AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * (3000 + 1500.0 * (5L * k / n)));
            Axes axes = Axes.values()[r.nextInt(Axes.values().length)];
            if (axes == Axes.ICRF) axes = Axes.FIXED;
            boolean point = List.of(Axes.L1, Axes.L2, Axes.MOVING_L1, Axes.MOVING_L2).contains(axes);
            // Orekit finds the points of two bodies only from the heavier one
            Center b = point ? r.nextInt(3) == 0 ? Center.EARTH : Center.SUN : bodies[r.nextInt(bodies.length)],
                o = b == Center.SUN ? List.of(Center.JUPITER, Center.EARTH, Center.MARS).get(r.nextInt(3)) : b == Center.EARTH ? Center.MOON : Center.SUN;
            Sample sample = Sample.random(r, near);
            // a pole by polynomials takes the place of a formula, and a formula that of a pole
            boolean series = r.nextInt(10) == 0;
            CelestialBody turned, other = frameless(o);
            if (series) {
                Pole pole = new Pole(MovingFramesParity.series(r, 720, 2), MovingFramesParity.series(r, 170, 1), MovingFramesParity.series(r, 720, 1000), new Series[0]);
                turned = MovingFramesParity.turned(frameless(b), new MovingFramesParity.UserPole(pole));
                RustBodyFrames.setPole(rust, b, pole);
                tally.add("poles by polynomials after formulas");
            } else {
                sample.count(tally);
                turned = MovingFramesParity.turned(frameless(b), sample);
                sample.give(rust, b);
            }
            // bodies keep their formulas, so there are several of them at a time
            now.put(b, turned);
            double ratio = r.nextDouble(0.01, 0.5);
            var ground = new GeodeticPoint(r.nextDouble(-1.5, 1.5), r.nextDouble(-3, 3), r.nextDouble(0, 1e4));
            Frame frame = switch (axes) {
                case EQUATOR -> turned.getInertiallyOrientedFrame();
                case ROTATING -> new CR3BPRotatingFrame(ratio, turned, other);
                case L1, MOVING_L1 -> new L1Frame(turned, other);
                case L2, MOVING_L2 -> new L2Frame(turned, other);
                case STATION -> new TopocentricFrame(new OneAxisEllipsoid(3e6, 0.01, turned.getBodyOrientedFrame()), ground, "station");
                default -> turned.getBodyOrientedFrame();
            };
            BodyFrame same = switch (axes) {
                case STATION -> new BodyFrame(b, 3e6, 0.01, ground.getLatitude(), ground.getLongitude(), ground.getAltitude());
                case ROTATING -> new BodyFrame(b, Axes.ROTATING, o, ratio, new double[5]);
                // Orekit's frames at these points move by interpolation
                case L1, L2 -> new BodyFrame(b, axes == Axes.L1 ? Axes.MOVING_L1 : Axes.MOVING_L2, o);
                case MOVING_L1, MOVING_L2 -> new BodyFrame(b, axes, o);
                default -> new BodyFrame(b, axes);
            };
            // seen from the body itself, or from others
            boolean own = r.nextInt(3) > 0;
            Center third = bodies[r.nextInt(bodies.length)];
            Frame from = own ? turned.getIcrfAlignedFrame() : r.nextBoolean() ? FramesFactory.getGCRF() : now.getOrDefault(third, frameless(third)).getBodyOrientedFrame();
            BodyFrame there = own ? new BodyFrame(b, Axes.ICRF) : from == FramesFactory.getGCRF() ? new BodyFrame(Center.EARTH, Axes.ICRF) : new BodyFrame(third, Axes.FIXED);
            Table t = tables.computeIfAbsent(same.axes(), a -> new Table());
            List<AbsoluteDate> dates = new ArrayList<>();
            for (int i = 0; i < 4; i++) dates.add(near.shiftedBy(i == 3 ? 10 * r.nextDouble() : 86400 * r.nextDouble(-8, 8)));
            boolean back = r.nextBoolean(), moving = same.axes() == Axes.MOVING_L1 || same.axes() == Axes.MOVING_L2;
            for (Detail d : Detail.values()) {
                // each kind of change begins its grid of dates anew, on both sides
                Frame seen = !moving ? frame : same.axes() == Axes.MOVING_L1 ? new L1Frame(turned, other) : new L2Frame(turned, other);
                double[][] got = RustBodyFrames.transforms(rust, d, back ? same : there, back ? there : same, dates);
                for (int i = 0; i < got.length; i++) t.add("case " + k + " " + b + " " + same.axes() + " " + sample, change(d, back ? seen : from, back ? from : seen, dates.get(i)), got[i]);
            }
            if (moving) continue;
            double[][] got = RustBodyFrames.states(rust, o, same, dates);
            for (int i = 0; i < got.length; i++) {
                AbsoluteDate date = dates.get(i);
                double[] want;
                try {
                    PVCoordinates pv = other.getPVCoordinates(date, frame);
                    want = BodyFramesParity.join(pv.getPosition(), pv.getVelocity(), pv.getAcceleration(), other.getPosition(date, frame), other.getVelocity(date, frame));
                } catch (org.hipparchus.exception.MathRuntimeException e) { want = null; }
                states.add("case " + k + " " + sample, want, got[i]);
            }
        }
        tables.forEach((a, t) -> t.report("frames of bodies with a formula, " + a, c));
        states.report("other bodies in these frames", c);
        Sample.want(tally);
        tally.want("poles by polynomials after formulas");
        tally.report();
    }

    /** The same frames in a tree, with others below and above. */
    private void trees(RustContext context, RustEphemeris rust, int n) throws Exception {
        SplittableRandom r = Seeds.random(1552);
        Table table = new Table();
        for (int k = 0; k < n; k++) {
            AbsoluteDate near = AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * (3000 + 1500.0 * (5L * k / n)));
            Center b = bodies[r.nextInt(bodies.length)];
            Sample sample = Sample.random(r, near);
            CelestialBody turned = MovingFramesParity.turned(frameless(b), sample);
            sample.give(rust, b);
            try (RustFrameTree tree = new RustFrameTree(context)) {
                List<FrameTreeParity.Pair> all = new ArrayList<>(List.of(new FrameTreeParity.Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF),
                    new FrameTreeParity.Pair(turned.getInertiallyOrientedFrame(), tree.body(rust, new BodyFrame(b, Axes.EQUATOR))), new FrameTreeParity.Pair(turned.getBodyOrientedFrame(), tree.body(rust, new BodyFrame(b, Axes.FIXED)))));
                for (int i = 0; i < 5; i++) all.add(FrameTreeParity.hang(r, tree, all.get(r.nextInt(all.size())), near, "frame " + i));
                var point = new GeodeticPoint(r.nextDouble(-1.5, 1.5), r.nextDouble(-3, 3), 10);
                all.add(new FrameTreeParity.Pair(new TopocentricFrame(new OneAxisEllipsoid(3e6, 0.01, turned.getBodyOrientedFrame()), point, "station"), tree.station(all.get(2).rust(), 3e6, 0.01, point, "station")));
                for (int i = 0; i < 8; i++) {
                    FrameTreeParity.Pair from = all.get(r.nextInt(all.size())), to = all.get(r.nextInt(all.size()));
                    List<AbsoluteDate> dates = List.of(near.shiftedBy(86400 * r.nextDouble(-8, 8)));
                    for (Detail d : Detail.values()) table.add("tree " + k + " " + b + " " + sample, change(d, from.orekit(), to.orekit(), dates.get(0)), tree.transforms(d, from.rust(), to.rust(), dates)[0]);
                }
            }
        }
        table.report("trees with frames of bodies with a formula", c);
    }

    private static <T extends CalculusFieldElement<T>> void orNothing(FieldCoordinateCases.Results<T> r, int n, Runnable run) { r.orNothing(n, run); }

    /** What Orekit makes of the formula at a date with derivatives, from the providers of the two frames of the body. */
    private static <T extends CalculusFieldElement<T>> double[] turns(FieldKind<T> kind, CelestialBody turned, Sample sample, Method rotation, FieldAbsoluteDate<T> date) {
        var r = new FieldCoordinateCases.Results<>(kind);
        TransformProvider equator = turned.getInertiallyOrientedFrame().getTransformProvider(), fixed = turned.getBodyOrientedFrame().getTransformProvider();
        FieldVector3D<T> pole = sample.getPole(date), node = sample.getNode(date);
        // as the provider replaces it
        if (node.getNorm2Sq().getReal() < Precision.SAFE_MIN) node = FieldVector3D.crossProduct(Vector3D.PLUS_K, pole);
        r.vector(pole);
        r.vector(node);
        r.put(sample.getPrimeMeridianAngle(date));
        orNothing(r, 4, () -> r.rotation(rotation(rotation, equator, date)));
        orNothing(r, 7, () -> { FieldKinematicTransform<T> t = equator.getKinematicTransform(date); r.rotation(t.getRotation()); r.vector(t.getRotationRate()); });
        // as the provider makes it, and as it is after the change of the origin
        orNothing(r, 10, () -> {
            FieldAngularCoordinates<T> d = new FieldAngularCoordinates<>(rotation(rotation, equator, date.toFUD2Field()));
            r.turn(new FieldAngularCoordinates<>(rotation(rotation, equator, date), d.getRotationRate(), d.getRotationAcceleration()));
        });
        orNothing(r, 10, () -> r.turn(equator.getTransform(date).getAngular()));
        r.turn(fixed.getTransform(date).getAngular());
        return r.row(RESULTS);
    }

    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> FieldRotation<T> rotation(Method m, TransformProvider provider, FieldAbsoluteDate<T> date) {
        try { return (FieldRotation<T>) m.invoke(provider, date); }
        catch (java.lang.reflect.InvocationTargetException e) { throw (RuntimeException) e.getCause(); } catch (IllegalAccessException e) { throw new IllegalStateException(e); }
    }

    private <T extends CalculusFieldElement<T>> void derivatives(FieldKind<T> kind, RustEphemeris rust, int n) throws Exception {
        SplittableRandom r = Seeds.random(1553 + kind.code);
        CelestialBody plain = frameless(Center.MARS);
        Method rotation = plain.getInertiallyOrientedFrame().getTransformProvider().getClass().getDeclaredMethod("getRotation", FieldAbsoluteDate.class);
        rotation.setAccessible(true);
        final int each = 5;
        MemorySegment out = c.allocate((long) n * RESULTS * kind.size);
        List<double[]> want = new ArrayList<>();
        int refused = 0;
        for (int k = 0; k < n / each; k++) {
            // near one date, since the translation of these frames reads the ephemeris
            AbsoluteDate near = AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * (3000 + 3000.0 * (3L * k * each / n)));
            Sample sample = Sample.random(r, near);
            // some that Orekit refuses for each kind of numbers
            if (k % 10 == 9) sample = new Sample(sample.pole, 3, sample.meridian, sample.p);
            CelestialBody turned = MovingFramesParity.turned(plain, sample);
            sample.give(rust, Center.MARS);
            MemorySegment dates = c.allocate(2L * each);
            double[][] shifts = new double[each][];
            for (int i = 0; i < each; i++) {
                AbsoluteDate date = near.shiftedBy(86400 * r.nextDouble(-8, 8));
                FieldCoordinateCases.write(dates, 2L * i, date);
                shifts[i] = numbers.numbers(kind.size, 1, 1e3);
                // a shift that is not a number, or is too long, is no date
                if (!(Math.abs(shifts[i][0]) < 1e5)) shifts[i][0] = 0;
                double[] row = turns(kind, turned, sample, rotation, new FieldAbsoluteDate<>(kind.field, date).shiftedBy(kind.read(shifts[i], 0)));
                if (Double.isNaN(row[7 * kind.size])) refused++; else if (Double.isNaN(row[0])) throw new IllegalStateException("a pole that is no number");
                want.add(row);
            }
            MemorySegment xs = c.rows(each, i -> shifts[i]);
            try {
                if ((int) RUN.invokeExact(kind.code, rust.handle, Center.MARS.ordinal(), (long) each, dates, xs, out.asSlice(8L * k * each * RESULTS * kind.size)) != 0) throw new IllegalStateException("no formula");
            } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        }
        c.compare("turns by a formula, " + kind.name, want.size(), out, want::get);
        c.expect("     of these " + want.size() + " dates Orekit refuses " + refused, refused > 0 && refused < want.size() / 2);
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? 10 * Integer.parseInt(args[0]) : 6_000;
        var p = new FormulaPolesParity();
        TimeScale tdb = TimeScalesFactory.getTDB();
        try (RustContext context = new RustContext(Setup.orekitData());
             RustEphemeris rust = new RustEphemeris(Setup.ephemeris(Setup.orekitData()), EnumSet.allOf(RustEphemeris.Body.class), new AbsoluteDate(1995, 1, 1, tdb), new AbsoluteDate(2035, 1, 1, tdb))) {
            p.frames(rust, n);
            p.trees(context, rust, n / 6);
            for (FieldKind<?> kind : FieldKind.all()) p.derivatives(kind, rust, n / 3);
        }
        // of kinds of cases that never occur
        p.c.failures += ForceParity.failures;
        p.c.finish();
    }
}
