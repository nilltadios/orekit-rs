package org.orekit.rust;

import java.lang.reflect.*;
import java.nio.file.Path;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares interpolated changes of frame, moving Lagrange points and bodies turned by poles of the user with Orekit, bit for bit. */
public final class MovingFramesParity {
    static final TimeScale TDB = TimeScalesFactory.getTDB();

    /** A pole written with the same operations as in Rust. */
    record UserPole(Pole p) implements IAUPole {
        static double angle(Series s, AbsoluteDate date) {
            double seconds = date.offsetFrom(AbsoluteDate.J2000_EPOCH, TDB), t = seconds / s.unit(), u = seconds / s.waveUnit();
            double sum = t * (t * s.terms()[2] + s.terms()[1]) + s.terms()[0];
            for (Wave w : s.waves()) {
                SinCos sc = FastMath.sinCos(FastMath.toRadians(u * w.rate() + w.start()));
                sum = sum + sc.sin() * w.sine() + sc.cos() * w.cosine();
            }
            return FastMath.toRadians(sum);
        }
        static <T extends CalculusFieldElement<T>> T angle(Series s, FieldAbsoluteDate<T> date) {
            T seconds = date.offsetFrom(new FieldAbsoluteDate<>(date.getField(), AbsoluteDate.J2000_EPOCH), TDB), t = seconds.divide(s.unit()), u = seconds.divide(s.waveUnit());
            T sum = t.multiply(t.multiply(s.terms()[2]).add(s.terms()[1])).add(s.terms()[0]);
            for (Wave w : s.waves()) {
                FieldSinCos<T> sc = FastMath.sinCos(FastMath.toRadians(u.multiply(w.rate()).add(w.start())));
                sum = sum.add(sc.sin().multiply(w.sine())).add(sc.cos().multiply(w.cosine()));
            }
            return FastMath.toRadians(sum);
        }
        @Override public Vector3D getPole(AbsoluteDate d) { return new Vector3D(angle(p.alpha(), d), angle(p.delta(), d)); }
        @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getPole(FieldAbsoluteDate<T> d) { return new FieldVector3D<>(angle(p.alpha(), d), angle(p.delta(), d)); }
        @Override public Vector3D getNode(AbsoluteDate d) { return p.node().length == 0 ? IAUPole.super.getNode(d) : new Vector3D(angle(p.node()[0], d), angle(p.node()[1], d)); }
        @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getNode(FieldAbsoluteDate<T> d) {
            return p.node().length == 0 ? IAUPole.super.getNode(d) : new FieldVector3D<>(angle(p.node()[0], d), angle(p.node()[1], d));
        }
        @Override public double getPrimeMeridianAngle(AbsoluteDate d) { return angle(p.meridian(), d); }
        @Override public <T extends CalculusFieldElement<T>> T getPrimeMeridianAngle(FieldAbsoluteDate<T> d) { return angle(p.meridian(), d); }
        @Override public boolean isGcrfAligned() { return false; }
    }

    static Object field(Object of, String name) throws Exception { Field f = of.getClass().getDeclaredField(name); f.setAccessible(true); return f.get(of); }

    /** A body as the loader of Orekit makes it, but with another pole. */
    static CelestialBody turned(CelestialBody b, IAUPole pole) throws Exception {
        Constructor<?> c = b.getClass().getDeclaredConstructors()[0];
        c.setAccessible(true);
        return (CelestialBody) c.newInstance(b.getName(), "", null, field(b, "rawPVProvider"), b.getGM(), field(b, "scale"), pole, field(b, "definingFrameAlignedWithIcrf"));
    }

    static Series still(double degrees) { return new Series(new double[] {degrees, 0, 0}, 86400, 86400); }

    static Series series(SplittableRandom r, double size, double rate) {
        Wave[] waves = new Wave[r.nextInt(4)];
        for (int i = 0; i < waves.length; i++) waves[i] = new Wave(360 * r.nextDouble(), 400 * (r.nextDouble() - 0.5), r.nextInt(3) * r.nextDouble(), r.nextInt(2) * r.nextDouble());
        double century = 36525.0 * 86400;
        return new Series(new double[] {size * (r.nextDouble() - 0.5), rate * (r.nextDouble() - 0.5), r.nextInt(2) * 1e-9 * r.nextDouble()}, r.nextBoolean() ? century : 86400, r.nextBoolean() ? century : 86400, waves);
    }

    static Series[] towards(Vector3D u) { return new Series[] {still(FastMath.toDegrees(u.getAlpha())), still(FastMath.toDegrees(u.getDelta()))}; }

    static void add(BodyFramesParity.Table[] tables, RustEphemeris rust, Frame a, BodyFrame ra, Frame b, BodyFrame rb, AbsoluteDate date) {
        for (Detail d : Detail.values()) {
            var t = tables[d.ordinal()];
            t.dates().add(date);
            t.orekit().add(BodyFramesParity.transform(d, a, b, date));
            t.rust().add(RustBodyFrames.transforms(rust, d, ra, rb, List.of(date))[0]);
        }
    }

    static BodyFramesParity.Table[] tables() { return new BodyFramesParity.Table[] {new BodyFramesParity.Table(), new BodyFramesParity.Table(), new BodyFramesParity.Table()}; }

    static void compare(BodyFramesParity.Table[] tables, String name) { for (Detail d : Detail.values()) tables[d.ordinal()].compare(name + ", " + d); }

    /** Dates that stay, step a little, jump within a series, or go to another one. */
    static List<AbsoluteDate> walk(SplittableRandom r, AbsoluteDate start, int n, double step, double gap, double limit) {
        List<AbsoluteDate> dates = new ArrayList<>();
        AbsoluteDate d = start;
        while (dates.size() < n) {
            dates.add(d);
            AbsoluteDate next = switch (r.nextInt(16)) {
                case 0 -> d;
                case 1 -> dates.get(r.nextInt(dates.size()));
                case 2, 3 -> d.shiftedBy(step * (r.nextInt(9) - 4));
                case 4 -> d.shiftedBy(gap * 3 * (r.nextDouble() - 0.5));
                case 5 -> d.shiftedBy(gap * 20 * (r.nextDouble() - 0.5));
                case 6 -> d.shiftedBy(1e-17 * step * r.nextInt(1000));
                default -> d.shiftedBy(step * 3 * (r.nextDouble() - 0.4));
            };
            if (FastMath.abs(next.durationFrom(start)) < limit) d = next;
        }
        return dates;
    }

    /** A frame that does not turn, with an origin that moves with the cube of time. */
    static TransformProvider moving() {
        return new TransformProvider() {
            @Override public Transform getTransform(AbsoluteDate date) {
                double t = date.durationFrom(AbsoluteDate.J2000_EPOCH);
                Vector3D path = new Vector3D(1e-12, -2e-13, 3e-13);
                return new Transform(date, new PVCoordinates(path.scalarMultiply(t * t * t), path.scalarMultiply(3.0 * t * t), path.scalarMultiply(6.0 * t)));
            }
            @Override public <T extends CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> date) { throw new UnsupportedOperationException(); }
        };
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        Path data = Setup.orekitData();
        SplittableRandom r = Seeds.random(31);
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, TDB), to = new AbsoluteDate(2030, 1, 1, TDB);

        try (RustContext context = new RustContext(data)) {
            Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
            TransformProvider cirf = ExactEarth.peel(itrf.getParent().getParent()), earth = new ExactEarth(false), path = moving();
            long last = 0;
            for (boolean shifting : new boolean[] {false, true}) {
                var table = new BodyFramesParity.Table();
                for (int k = 0; k < n / 15; k++) {
                    int kind = k % 3;
                    boolean fixed = kind == 1;
                    CartesianDerivativesFilter c = CartesianDerivativesFilter.values()[r.nextInt(3)];
                    AngularDerivativesFilter a = AngularDerivativesFilter.values()[r.nextInt(3)];
                    int points = 2 + r.nextInt(7), slots = 1 + r.nextInt(5);
                    // k = 0 is how Orekit makes its own frame
                    if (k == 0) { c = CartesianDerivativesFilter.USE_PVA; a = AngularDerivativesFilter.USE_R; points = 6; slots = 100; }
                    double step = k == 0 ? 3600 : fixed ? 60 + 3000 * r.nextDouble() : 600 + 8000 * r.nextDouble(), span = k == 0 ? Constants.JULIAN_YEAR : step * (points + 0.01 + 60 * r.nextDouble()),
                        gap = k == 0 ? 30 * 86400 : step * 30 * r.nextDouble();
                    TransformProvider raw = kind == 2 ? path : fixed ? earth : cirf, provider = shifting ? new ShiftingTransformProvider(raw, c, a, points, step, slots, span, gap)
                        : new InterpolatingTransformProvider(raw, c, a, points, step, slots, span, gap);
                    var dates = walk(r, from.shiftedBy(2e8 + 6e8 * r.nextDouble()), 60, step, FastMath.max(gap, 10 * step), 1e7);
                    for (AbsoluteDate d : dates) {
                        // slots are thrown away by the milliseconds in which they were made; the clock of the computer can also be set back
                        while (System.currentTimeMillis() <= last) Thread.onSpinWait();
                        Transform t = provider.getTransform(d);
                        last = System.currentTimeMillis();
                        table.orekit().add(BodyFramesParity.join(t.getRotation(), t.getRotationRate(), t.getRotationAcceleration(), t.getTranslation(), t.getVelocity(), t.getAcceleration()));
                    }
                    table.dates().addAll(dates);
                    Collections.addAll(table.rust(), RustBodyFrames.interpolated(context, kind, shifting, points, new int[] {c.getMaxOrder() + 1, a.getMaxOrder() + 1}, new double[] {step, slots, span, gap}, dates));
                }
                table.compare(shifting ? "ShiftingTransformProvider" : "InterpolatingTransformProvider");
            }
        }

        try (RustEphemeris rust = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), from, to)) {
            Center[][] two = {{Center.SUN, Center.EARTH_MOON}, {Center.SUN, Center.EARTH}, {Center.SUN, Center.JUPITER}, {Center.EARTH, Center.MOON}, {Center.SUN, Center.MARS}};
            var points = tables();
            for (int k = 0; k < 20; k++) {
                Center[] c = two[k % two.length];
                CelestialBody a = BodyFramesParity.body(c[0]), b = BodyFramesParity.body(c[1]);
                Axes axes = k % 4 < 2 ? Axes.MOVING_L1 : Axes.MOVING_L2;
                BodyFrame moving = new BodyFrame(c[0], axes, c[1]), other = k % 5 == 0 ? new BodyFrame(c[0], axes == Axes.MOVING_L1 ? Axes.MOVING_L2 : Axes.MOVING_L1, c[1])
                    : new BodyFrame(Center.values()[r.nextInt(13)], Axes.values()[r.nextInt(3)]);
                var dates = walk(r, from.shiftedBy(86400 * (400 + 1000.0 * k * 0.6)), n / 20, 3600, 5 * 86400, 25 * 86400);
                for (Detail d : Detail.values()) {
                    // each kind of change asks for its dates anew, on both sides
                    Frame frame = axes == Axes.MOVING_L1 ? new L1Frame(a, b) : new L2Frame(a, b);
                    Frame second = k % 5 == 0 ? axes == Axes.MOVING_L1 ? new L2Frame(a, b) : new L1Frame(a, b) : BodyFramesParity.frame(other);
                    boolean turn = k % 3 == 0;
                    for (AbsoluteDate date : dates) points[d.ordinal()].orekit().add(BodyFramesParity.transform(d, turn ? second : frame, turn ? frame : second, date));
                    points[d.ordinal()].dates().addAll(dates);
                    Collections.addAll(points[d.ordinal()].rust(), RustBodyFrames.transforms(rust, d, turn ? other : moving, turn ? moving : other, dates));
                }
            }
            compare(points, "moving Lagrange points");

            var given = tables();
            var steep = tables();
            Center[] bodies = Arrays.stream(Center.values()).filter(c -> c != Center.EARTH_MOON && c != Center.SOLAR_SYSTEM_BARYCENTER).toArray(Center[]::new);
            int near = 0, exact = 0;
            for (int k = 0; k < n; k++) {
                AbsoluteDate date = from.shiftedBy(86400 * (1000 + 2000.0 * (5 * k / n)) + 86400 * 20 * r.nextDouble());
                Center c = bodies[r.nextInt(bodies.length)];
                CelestialBody body = BodyFramesParity.body(c);
                Series[] node = r.nextBoolean() ? new Series[0] : new Series[] {series(r, 360, 3), series(r, 60, 1)};
                Pole pole = new Pole(series(r, 720, 2), series(r, 170, 1), series(r, 720, 1000), node);
                CelestialBody turned = turned(body, new UserPole(pole));
                RustBodyFrames.setPole(rust, c, pole);
                BodyFrame a = new BodyFrame(c, r.nextBoolean() ? Axes.EQUATOR : Axes.FIXED), b = new BodyFrame(c, Axes.ICRF);
                add(given, rust, a.axes() == Axes.FIXED ? turned.getBodyOrientedFrame() : turned.getInertiallyOrientedFrame(), a, turned.getIcrfAlignedFrame(), b, date);

                // the orbit of another body, whose momentum points along the axis x of the equator, or almost
                Center o = c == Center.SUN ? Center.JUPITER : c == Center.EARTH ? Center.MOON : Center.SUN;
                CelestialBody other = BodyFramesParity.body(o);
                Vector3D h = other.getPVCoordinates(date, body.getIcrfAlignedFrame()).getMomentum().normalize();
                double off = switch (k % 4) { case 0 -> 0; case 1 -> FastMath.pow(10, -16 * r.nextDouble()); case 2 -> 0.05 * r.nextDouble(); default -> 1e-15 * r.nextDouble(); };
                Vector3D x = new Vector3D(r.nextBoolean() ? 1 : -1, new Vector3D(1, h, off, ShapesParity.unit(r)).normalize());
                Vector3D z = new Rotation(x, 7 * r.nextDouble(), RotationConvention.VECTOR_OPERATOR).applyTo(x.orthogonal());
                pole = new Pole(towards(z)[0], towards(z)[1], still(0), towards(x));
                turned = turned(body, new UserPole(pole));
                RustBodyFrames.setPole(rust, c, pole);
                Frame rotating = new CR3BPRotatingFrame(0.1, turned, other);
                add(steep, rust, turned.getInertiallyOrientedFrame(), new BodyFrame(c, Axes.EQUATOR), rotating, new BodyFrame(c, Axes.ROTATING, o, 0.1, new double[5]), date);
                Vector3D row = turned.getInertiallyOrientedFrame().getStaticTransformTo(rotating, date).getRotation().applyInverseTo(Vector3D.PLUS_K);
                if (FastMath.abs(row.getX()) > 0.999) near++;
                if (row.getY() * row.getY() + row.getZ() * row.getZ() <= 1e-30) exact++;
            }
            compare(given, "poles of the user");
            compare(steep, "orbits across the equator");
            System.out.printf("     %d of these with an angle near 90 degrees, of which %d without the two others%n", near, exact);
        }
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(BodyFramesParity.failures == 0 ? 0 : 1);
    }
}
