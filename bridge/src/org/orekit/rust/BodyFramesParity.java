package org.orekit.rust;

import java.util.*;
import java.util.function.IntFunction;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.bodies.JPLEphemeridesLoader.EphemerisType;
import org.orekit.data.DataContext;
import org.orekit.frames.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

/** Compares the frames of the Sun, the Moon and the planets with Orekit, bit for bit. */
public final class BodyFramesParity {
    static long failures;

    /** Counts the values whose bits differ; the sign of zero counts too. */
    static void compare(String name, List<AbsoluteDate> dates, IntFunction<double[]> orekit, double[][] rust) {
        long bad = 0;
        String first = "";
        for (int i = 0; i < rust.length; i++) {
            double[] want = orekit.apply(i);
            for (int j = 0; j < want.length; j++) {
                if (Double.doubleToLongBits(want[j]) != Double.doubleToLongBits(rust[i][j]) && bad++ == 0)
                    first = " " + dates.get(i) + " value " + j + " java=" + want[j] + " rust=" + rust[i][j];
            }
        }
        report(name, rust.length, bad, first);
    }

    static void report(String name, long cases, long bad, String first) {
        failures += bad;
        System.out.printf("%-4s %-44s %,9d cases, %d values differ%s%n", bad == 0 ? "PASS" : "FAIL", name, cases, bad, first);
    }

    static double[] join(Object... parts) {
        double[] out = new double[19];
        int k = 0;
        for (Object p : parts) {
            double[] v = switch (p) {
                case Rotation q -> new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()};
                case Vector3D u -> u.toArray();
                case Double x -> new double[] {x};
                default -> throw new IllegalArgumentException();
            };
            System.arraycopy(v, 0, out, k, v.length);
            k += v.length;
        }
        return Arrays.copyOf(out, k);
    }

    static Frame frame(BodyFrame f) {
        CelestialBody b = body(f.center());
        return switch (f.axes()) { case ICRF -> b.getIcrfAlignedFrame(); case EQUATOR -> b.getInertiallyOrientedFrame(); default -> b.getBodyOrientedFrame(); };
    }

    static CelestialBody body(Center c) {
        return CelestialBodyFactory.getBody(switch (c) { case EARTH_MOON -> CelestialBodyFactory.EARTH_MOON; case SOLAR_SYSTEM_BARYCENTER -> CelestialBodyFactory.SOLAR_SYSTEM_BARYCENTER;
            default -> c.name().charAt(0) + c.name().substring(1).toLowerCase(); });
    }

    static double[] transform(Detail detail, Frame from, Frame to, AbsoluteDate date) {
        switch (detail) {
            case STATIC:
                StaticTransform s = from.getStaticTransformTo(to, date);
                return join(s.getRotation(), Vector3D.ZERO, Vector3D.ZERO, s.getTranslation(), Vector3D.ZERO, Vector3D.ZERO);
            case KINEMATIC:
                KinematicTransform k = from.getKinematicTransformTo(to, date);
                return join(k.getRotation(), k.getRotationRate(), Vector3D.ZERO, k.getTranslation(), k.getVelocity(), Vector3D.ZERO);
            default:
                Transform t = from.getTransformTo(to, date);
                return join(t.getRotation(), t.getRotationRate(), t.getRotationAcceleration(), t.getTranslation(), t.getVelocity(), t.getAcceleration());
        }
    }

    /** All rows of a comparison that is made of many small ones. */
    record Table(List<AbsoluteDate> dates, List<double[]> orekit, List<double[]> rust) {
        Table() { this(new ArrayList<>(), new ArrayList<>(), new ArrayList<>()); }
        void compare(String name) { BodyFramesParity.compare(name, dates, orekit::get, rust.toArray(double[][]::new)); }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 4000;
        var data = Setup.orekitData();
        TimeScale tdb = TimeScalesFactory.getTDB(), utc = TimeScalesFactory.getUTC();
        SplittableRandom r = Seeds.random(11);

        List<AbsoluteDate> far = new ArrayList<>(List.of(AbsoluteDate.J2000_EPOCH, new AbsoluteDate(2000, 1, 1, 12, 0, 0.0, tdb), new AbsoluteDate(2016, 12, 31, 23, 59, 60.5, utc),
            new AbsoluteDate(1960, 1, 1, utc), new AbsoluteDate(1961, 1, 1, utc), new AbsoluteDate(1972, 1, 1, utc)));
        while (far.size() < 5 * n) far.add(AbsoluteDate.J2000_EPOCH.shiftedBy((r.nextDouble() - 0.5) * (r.nextBoolean() ? 1e10 : 1e6)));
        for (Center c : Center.values()) {
            EphemerisType type = EphemerisType.valueOf(c.name());
            IAUPole pole = PredefinedIAUPoles.getIAUPole(type, DataContext.getDefault().getTimeScales());
            compare("pole of " + c, far, i -> join(pole.getPole(far.get(i)), pole.getNode(far.get(i)), pole.getPrimeMeridianAngle(far.get(i))), RustBodyFrames.poles(c, far));
        }
        try (RustContext context = new RustContext(data)) {
            var moon = new AnalyticalLunarPositionProvider();
            compare("analytical Moon", far, i -> join(moon.getPosition(far.get(i), FramesFactory.getEME2000()), moon.getPosition(far.get(i), FramesFactory.getGCRF())),
                RustBodyFrames.analytical(context, false, far));
            var sun = new AnalyticalSolarPositionProvider();
            compare("analytical Sun", far, i -> join(sun.getPosition(far.get(i), FramesFactory.getEME2000()), sun.getPosition(far.get(i), FramesFactory.getGCRF())),
                RustBodyFrames.analytical(context, true, far));
        }

        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, tdb), to = new AbsoluteDate(2030, 1, 1, tdb);
        List<AbsoluteDate> days = new ArrayList<>();
        for (int i = 0; i < n; i++) days.add(from.shiftedBy((i % 4 + 1) * 6 * 365.25 * 86400 + (i % 10 < 4 ? 86400.0 * r.nextInt(40) : r.nextDouble() * 40 * 86400)));
        JPLLibration libration = new JPLEphemeridesLoader("lnxp.*\\.440", EphemerisType.LIBRATION).loadLibration();
        days.sort(null);
        compare("libration of the Moon", days, i -> join(libration.getLibration(days.get(i))), RustBodyFrames.libration(Setup.ephemeris(data), days));

        try (RustEphemeris rust = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), from, to)) {
            long bad = 0;
            String first = "";
            for (Center c : Center.values()) {
                double want = body(c).getGM(), got = RustBodyFrames.gm(rust, c);
                if (!MathParity.identical(want, got) && bad++ == 0) first = " " + c + " java=" + want + " rust=" + got;
            }
            report("gravitational coefficients", 13, bad, first);
            List<BodyFrame> frames = new ArrayList<>();
            for (Center c : Center.values()) for (Axes a : List.of(Axes.ICRF, Axes.EQUATOR, Axes.FIXED)) frames.add(new BodyFrame(c, a));
            Table[] changes = {new Table(), new Table(), new Table()};
            Table states = new Table();
            // dates in clusters, because Orekit reads its file again for each new hundred days
            for (int cluster = 0; cluster < 7; cluster++) {
                AbsoluteDate middle = cluster == 0 ? new AbsoluteDate(2000, 1, 1, 12, 0, 0.0, tdb) : from.shiftedBy((0.05 + 0.15 * (cluster - 1)) * 35 * 365.25 * 86400);
                for (int i = 0; i < n; i++) {
                    List<AbsoluteDate> date = List.of(switch (i % 10) { case 0 -> middle; case 1 -> middle.shiftedBy(86400.0 * r.nextInt(20)); default -> middle.shiftedBy((r.nextDouble() - 0.5) * 40 * 86400); });
                    // often two frames of one body or of the Earth, whose changes are not dominated by the large distances
                    int a = r.nextInt(39), b = switch (i % 4) { case 0 -> a - a % 3 + r.nextInt(3); case 1 -> 33 + r.nextInt(3); default -> r.nextInt(39); };
                    if (r.nextBoolean()) { int c = a; a = b; b = c; }
                    BodyFrame source = frames.get(a), target = frames.get(b);
                    for (Detail d : Detail.values()) {
                        Table t = changes[d.ordinal()];
                        t.dates.add(date.get(0));
                        t.orekit.add(transform(d, frame(source), frame(target), date.get(0)));
                        t.rust.add(RustBodyFrames.transforms(rust, d, source, target, date)[0]);
                    }
                    CelestialBody body = body(source.center());
                    PVCoordinates pv = body.getPVCoordinates(date.get(0), frame(target));
                    states.dates.add(date.get(0));
                    states.orekit.add(join(pv.getPosition(), pv.getVelocity(), pv.getAcceleration(), body.getPosition(date.get(0), frame(target)), body.getVelocity(date.get(0), frame(target))));
                    states.rust.add(RustBodyFrames.states(rust, source.center(), target, date)[0]);
                }
            }
            for (Detail d : Detail.values()) changes[d.ordinal()].compare("changes of frame, " + d);
            states.compare("bodies in the frames of others");
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
