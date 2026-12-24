package org.orekit.rust;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.DataContext;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.LocalFramesParity.Pair;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares tides by the IERS conventions of 1996 and 2003, by the caller's own Love numbers, raised by any bodies and on any body, bit for bit with Orekit. */
public final class OtherTidesParity {
    static final double AE = TidesParity.AE, MU = TidesParity.MU;
    static final IERSConventions[] ALL = IERSConventions.values();

    static CelestialBody[] bodies(List<Center> centers) { return centers.stream().map(BodyFramesParity::body).toArray(CelestialBody[]::new); }

    /** Orekit's solid tides, always for the exact date. */
    static NormalizedSphericalHarmonicsProvider solid(Frame frame, UT1Scale ut1, double ae, double mu, RustTides.Solid s) throws Exception {
        TideSystem system = s.zeroTide() ? TideSystem.ZERO_TIDE : TideSystem.TIDE_FREE;
        return TidesParity.field(s.love() != null ? new SolidTides(frame, ae, mu, system, s.love(), 600, 1, bodies(s.raisedBy()))
            : new SolidTides(frame, ae, mu, system, s.poleTide(), 600, 1, s.conventions(), ut1, bodies(s.raisedBy())));
    }

    static NormalizedSphericalHarmonicsProvider ocean(Frame frame, UT1Scale ut1, double ae, double mu, RustTides.Ocean o) throws Exception {
        return TidesParity.field(new OceanTides(frame, ae, mu, o.poleTide(), 600, 1, o.degree(), o.order(), o.conventions(), ut1, DataContext.getDefault().getGravityFields()));
    }

    /** Love numbers for the degrees below {@code size}, also for the degrees 0 and 1, which must not count. */
    static LoveNumbers love(SplittableRandom r, int size) {
        double[][][] all = new double[3][size][];
        for (double[][] of : all) for (int n = 0; n < size; n++) { of[n] = new double[n + 1]; for (int m = 0; m <= n; m++) of[n][m] = r.nextInt(6) == 0 ? 0 : r.nextDouble() - 0.4; }
        return new LoveNumbers(all[0], all[1], all[2]);
    }

    /** Up to five different bodies in any order, without the one that has the tides. */
    static List<Center> raisers(SplittableRandom r, Center without) {
        List<Center> all = new ArrayList<>(List.of(Center.values())), some = new ArrayList<>();
        all.remove(without);
        for (int i = r.nextInt(5); i >= 0; i--) some.add(all.remove(r.nextInt(all.size())));
        return some;
    }

    static double[] both(double[] a, double[] b) { return DoubleStream.concat(Arrays.stream(a), Arrays.stream(b)).toArray(); }

    static void coefficients(String name, RustContext ctx, RustEphemeris planets, BodyFrame on, RustTides tides, List<NormalizedSphericalHarmonicsProvider> orekit, List<AbsoluteDate> dates) {
        try (tides) {
            double[][] got = tides.coefficients(ctx, planets, on, dates);
            double[][] want = dates.parallelStream().map(d -> orekit.stream().map(o -> TidesParity.coefficients(o, d)).reduce(new double[0], OtherTidesParity::both)).toArray(double[][]::new);
            long bad = 0, total = 0;
            for (int i = 0; i < got.length; i++) {
                if (got[i].length != want[i].length) throw new IllegalStateException(got[i].length + " coefficients instead of " + want[i].length);
                for (int k = 0; k < got[i].length; k++) { total++; if (!MathParity.same(want[i][k], got[i][k]) || Double.isNaN(got[i][k])) bad++; }
            }
            TidesParity.report(bad, "%s: %d dates, %,d coefficients, %,d differ", name, dates.size(), total, bad);
        }
    }

    static List<ForceModel> attraction(Frame frame, List<NormalizedSphericalHarmonicsProvider> fields) { return fields.stream().map(f -> (ForceModel) new HolmesFeatherstoneAttractionModel(frame, f)).toList(); }

    /** A satellite near a body, in a frame that turns with it or not or is centered elsewhere, with the tides of that body. */
    static FreeMotionParity.Trip trip(SplittableRandom r, RustEphemeris planets, RustTides tides, Center c, BodyFrame fixed, List<NormalizedSphericalHarmonicsProvider> fields, double radius, List<Center> raisers, int i, AbsoluteDate start) throws Exception {
        double gm = BodyFramesParity.body(c).getGM();
        // force models remember who uses them: every propagation needs its own
        List<ForceModel> others = attraction(BodyFramesParity.frame(fixed), fields);
        // some motions are given from another center than that of the body
        boolean elsewhere = i % 4 == 3;
        Axes axes = elsewhere ? Axes.ICRF : Axes.values()[i % 3];
        Pair frame = FreeMotionParity.frame(!elsewhere ? c : c == Center.EARTH || c == Center.MOON ? Center.EARTH_MOON : Center.SOLAR_SYSTEM_BARYCENTER, axes, c);
        List<Pull> pulls = new ArrayList<>();
        if (elsewhere) pulls.add(Pull.of(Kind.ABSOLUTE, c, gm));
        for (Center b : raisers) if (b != Center.SOLAR_SYSTEM_BARYCENTER && b != Center.EARTH_MOON) pulls.add(Pull.of(Kind.THIRD, b, BodyFramesParity.body(b).getGM()));
        if (axes == Axes.FIXED) pulls.add(Pull.inertial(new BodyFrame(c, Axes.EQUATOR)));
        var orbit = new KeplerianOrbit(radius * (1.2 + 2 * r.nextDouble()), 0.1 * r.nextDouble(), Math.PI * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), PositionAngleType.MEAN,
            BodyFramesParity.body(c).getInertiallyOrientedFrame(), start, gm);
        PVCoordinates pv = orbit.getPVCoordinates(frame.orekit());
        double span = (i % 4 == 0 ? -1 : 1) * r.nextDouble() * 4 * orbit.getKeplerianPeriod();
        return new FreeMotionParity.Trip(frame, new Motion(frame.rust(), elsewhere || i % 5 == 0 ? Double.NaN : gm, null, pulls, tides, fixed), others, null, FreeMotionParity.settings(planets, 1e-3, 1000),
            new RustPropagation.Job(start, pv, 100, FreeMotionParity.tolerances(0.1, 1e-4, 0), start.shiftedBy(span)));
    }

    /** Orbits around the Earth with the tides of older conventions. */
    static void orbits(RustContext ctx, RustEphemeris planets, TidesParity.Exact exact, byte[] file, IERSConventions c) throws Exception {
        int n = 24;
        AbsoluteDate date = new AbsoluteDate(2003, 3, 1, TimeScalesFactory.getUTC());
        var main = GravityFieldFactory.getConstantNormalizedProvider(8, 8, date);
        double ae = main.getAe(), mu = main.getMu();
        var s = new RustTides.Solid(true, true, c, null, List.of(Center.SUN, Center.MOON, Center.VENUS));
        var o = new RustTides.Ocean(file, RustTides.Format.COEFFICIENTS, new byte[0], 8, 8, true, c);
        var java = List.of(solid(exact.itrf, exact.ut1, ae, mu, s), ocean(exact.itrf, exact.ut1, ae, mu, o));
        SplittableRandom r = new SplittableRandom(c.ordinal());
        List<RustPropagation.Job> jobs = new ArrayList<>();
        List<CartesianOrbit> orbits = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            CartesianOrbit orbit = PropagationParity.orbit(r, date.shiftedBy(r.nextDouble() * 1e6), mu);
            orbits.add(orbit);
            jobs.add(new RustPropagation.Job(orbit.getDate(), orbit.getPVCoordinates(), 500, FreeMotionParity.tolerances(0.1, 1e-4, 0), orbit.getDate().shiftedBy((i % 3 == 0 ? -1 : 1) * r.nextDouble() * 86400)));
        }
        double[][] want = new double[n][];
        IntStream.range(0, n).parallel().forEach(i -> {
            NumericalPropagator p = PropagationParity.java(orbits.get(i), jobs.get(i).tolerances(), exact.itrf, main, attraction(exact.itrf, java).toArray(ForceModel[]::new));
            want[i] = PropagationParity.values(p.propagate(jobs.get(i).end()).getPVCoordinates());
        });
        long bad = 0;
        double effect = 0;
        try (RustGravity g = new RustGravity(main, date); RustTides tides = new RustTides(ae, mu, s, o)) {
            var got = RustPropagation.run(ctx, TidesParity.settings(g, planets, false, mu, tides), jobs, List.of());
            var newer = RustPropagation.run(ctx, TidesParity.settings(g, planets, false, mu, null), jobs, List.of());
            for (int i = 0; i < n; i++) for (int j = 0; j < 6; j++) {
                if (want[i][j] != got.last()[i][j]) bad++;
                if (j < 3) effect = Math.max(effect, Math.abs(newer.last()[i][j] - got.last()[i][j]));
            }
        }
        TidesParity.report(bad, "%d orbits with tides of %s, which move them by up to %.1f m: %d of %d values differ", n, c, effect, bad, 6 * n);
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 400;
        var data = Setup.orekitData();
        byte[] file = java.nio.file.Files.readAllBytes(data.resolve("fes2004_Cnm-Snm.dat"));
        UTCScale utc = TimeScalesFactory.getUTC();
        TimeScale tdb = TimeScalesFactory.getTDB();
        AbsoluteDate from = new AbsoluteDate(1990, 5, 1, tdb), to = new AbsoluteDate(2032, 1, 1, tdb);
        SplittableRandom r = new SplittableRandom(3);
        List<AbsoluteDate> dates = TidesParity.dates(n);
        // around the start of the years for which the 2003 conventions give a pole, some of them before 1900
        List<AbsoluteDate> years = new ArrayList<>();
        for (int y = 1897; y < 2004; y++) {
            AbsoluteDate d = new AbsoluteDate(y, 1, 1, utc);
            years.addAll(List.of(d, d.shiftedBy(1e-9), d.shiftedBy(-1e-9), d.shiftedBy(r.nextDouble() * 3e7)));
        }
        List<Center> usual = List.of(Center.SUN, Center.MOON);
        try (var planets = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), from, to)) {
            for (boolean eopTides : new boolean[] {false, true}) try (RustContext ctx = new RustContext(data, eopTides)) {
                TidesParity.Exact exact = new TidesParity.Exact(eopTides);
                String with = eopTides ? ", tides in the Earth orientation too" : "";
                for (IERSConventions c : ALL) {
                    for (boolean on : new boolean[] {true, false}) {
                        var s = new RustTides.Solid(on, on, c, null, on ? usual : raisers(r, Center.EARTH));
                        coefficients("solid tides, " + c + ", raised by " + s.raisedBy() + (on ? ", zero-tide field, pole tide" : "") + with, ctx, planets, null, new RustTides(AE, MU, s, null), List.of(solid(exact.itrf, exact.ut1, AE, MU, s)), dates);
                    }
                    var none = new RustTides.Solid(true, true, c, null, List.of());
                    coefficients("motion of the pole, " + c + with, ctx, planets, null, new RustTides(AE, MU, none, null), List.of(solid(exact.itrf, exact.ut1, AE, MU, none)), years);
                    var o = new RustTides.Ocean(file, RustTides.Format.COEFFICIENTS, new byte[0], 8, 6, true, c);
                    coefficients("ocean tides 8x6, " + c + with, ctx, planets, null, new RustTides(AE, MU, null, o), List.of(ocean(exact.itrf, exact.ut1, AE, MU, o)), dates);
                    var s = new RustTides.Solid(true, true, ALL[(c.ordinal() + 1) % 3], null, usual);
                    coefficients("solid tides " + s.conventions() + " with ocean tides " + c + with, ctx, planets, null, new RustTides(AE, MU, s, o), List.of(solid(exact.itrf, exact.ut1, AE, MU, s), ocean(exact.itrf, exact.ut1, AE, MU, o)), dates);
                }
            }
            try (RustContext ctx = new RustContext(data, false)) {
                TidesParity.Exact exact = new TidesParity.Exact(false);
                for (int size = 2; size <= 5; size++) {
                    var s = new RustTides.Solid(love(r, size), raisers(r, Center.EARTH));
                    coefficients("own Love numbers up to degree " + (size - 1) + " on the Earth", ctx, planets, null, new RustTides(AE, MU, s, null), List.of(solid(exact.itrf, exact.ut1, AE, MU, s)), dates);
                }
                for (Center c : List.of(Center.MOON, Center.MARS, Center.VENUS, Center.JUPITER, Center.SUN, Center.EARTH)) {
                    BodyFrame fixed = new BodyFrame(c, Axes.FIXED);
                    Frame frame = BodyFramesParity.frame(fixed);
                    double gm = BodyFramesParity.body(c).getGM(), radius = FastMath.pow(gm, 1.0 / 3) * 87;
                    List<Center> raisers = raisers(r, c);
                    var own = new RustTides.Solid(love(r, 3 + r.nextInt(3)), raisers);
                    var o = new RustTides.Ocean(file, RustTides.Format.COEFFICIENTS, new byte[0], 5, 5, true, ALL[r.nextInt(3)]);
                    var java = List.of(solid(frame, exact.ut1, radius, gm, own), ocean(frame, exact.ut1, radius, gm, o));
                    coefficients("own Love numbers and ocean tides on " + c + ", raised by " + raisers, ctx, planets, fixed, new RustTides(radius, gm, own, o), java, dates);
                    var iers = new RustTides.Solid(true, true, ALL[r.nextInt(3)], null, raisers);
                    coefficients("solid tides " + iers.conventions() + " on " + c, ctx, planets, fixed, new RustTides(radius, gm, iers, null), List.of(solid(frame, exact.ut1, radius, gm, iers)), dates);
                    boolean ocean = c.ordinal() % 2 == 0;
                    var forces = java.subList(0, ocean ? 2 : 1);
                    try (RustTides tides = new RustTides(radius, gm, own, ocean ? o : null)) {
                        for (Partials mode : Partials.values()) {
                            List<Callable<Case>> cases = new ArrayList<>();
                            for (int i = 0; i < n / 20; i++) {
                                AbsoluteDate start = from.shiftedBy((1 + 38 * r.nextDouble()) * 365.25 * 86400);
                                var t = trip(r, planets, tides, c, fixed, forces, radius, raisers, i, start);
                                List<AbsoluteDate> wanted = FreeMotionParity.dates(r, start, t.job().end().durationFrom(start), 3);
                                int[] parameters = mode == Partials.PARAMETERS && i % 5 != 0 ? new int[] {0} : new int[0];
                                cases.add(() -> FreeMotionParity.follow(ctx, t, wanted, mode, parameters));
                            }
                            ThreeBodyParity.compare("satellites near " + c + " with its tides, partials " + mode, FreeMotionParity.run(cases));
                        }
                        if (c == Center.MOON) {
                            List<Callable<Case>> shots = new ArrayList<>();
                            for (int i = 0; i < 12; i++) {
                                var t = trip(r, planets, tides, c, fixed, forces, radius, raisers, i, from.shiftedBy((1 + 38 * r.nextDouble()) * 365.25 * 86400));
                                SplittableRandom split = r.split();
                                int k = i;
                                shots.add(() -> FreeMotionParity.shooting(ctx, split, t, 1 + k % 3, k));
                            }
                            ThreeBodyParity.compare("multiple shooting near the Moon with its tides", FreeMotionParity.run(shots));
                        }
                    }
                }
                for (IERSConventions c : List.of(IERSConventions.IERS_1996, IERSConventions.IERS_2003)) orbits(ctx, planets, exact, file, c);
            }
            for (int size : new int[] {1, 6}) {
                boolean refused = false, java = false;
                LoveNumbers love = love(r, size);
                try { new RustTides(AE, MU, new RustTides.Solid(love, usual), null).close(); } catch (IllegalArgumentException e) { refused = true; }
                try { TidesParity.coefficients(solid(FramesFactory.getGCRF(), null, AE, MU, new RustTides.Solid(love, usual)), dates.get(0)); } catch (ArrayIndexOutOfBoundsException e) { java = true; }
                TidesParity.report(refused && java ? 0 : 1, "Love numbers for %d degrees are refused, as in Orekit", size);
            }
        }
        long failures = TidesParity.failures + BodyFramesParity.failures;
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
