package org.orekit.rust;

import java.util.Arrays;
import java.util.EnumSet;
import java.util.List;
import java.util.SplittableRandom;
import java.util.function.IntFunction;
import java.util.function.Supplier;
import java.util.stream.IntStream;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.optim.nonlinear.vector.leastsquares.LevenbergMarquardtOptimizer;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.frames.Frame;
import org.orekit.frames.FramesFactory;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.orbits.Orbit;
import org.orekit.propagation.analytical.tle.TLE;
import org.orekit.propagation.analytical.tle.TLEPropagator;
import org.orekit.propagation.conversion.osc2mean.DSSTTheory;
import org.orekit.propagation.conversion.osc2mean.LeastSquaresConverter;
import org.orekit.propagation.conversion.osc2mean.MeanTheory;
import org.orekit.propagation.conversion.osc2mean.TLETheory;
import org.orekit.rust.RustConversion.Mean;
import org.orekit.rust.RustConversion.Place;
import org.orekit.time.AbsoluteDate;
import org.orekit.time.TimeScalesFactory;
import org.orekit.time.UTCScale;
import org.orekit.utils.Constants;
import org.orekit.utils.PVCoordinates;

/** Checks mean elements by least squares with SGP4 and DSST; {@code ConversionParity} has the other theories. Arguments: number of orbits, titles. */
public final class LeastSquaresMeanParity {
    static final Frame GCRF = FramesFactory.getGCRF(), TEME = FramesFactory.getTEME();

    interface Ours { Mean find(Place osculating, double threshold, int most); }

    /** Orekit interpolates between GCRF and TEME, and the last digits depend on what it was asked before, also by other threads: so both begin with one answer. */
    static final class Steady extends TLETheory {
        Orbit first;

        Steady(TLE template) { super(template, TEME); }

        @Override public Orbit preprocessing(Orbit osculating) { return first == null ? first = super.preprocessing(osculating) : first; }
    }

    /** One orbit with both. */
    static double[][] both(SplittableRandom random, Orbit orbit, Supplier<MeanTheory> theories, Ours ours) {
        SplittableRandom r = random.split();
        double threshold = Math.pow(10, -8 * r.nextDouble());
        int most = r.nextInt(10) == 0 ? 1 + r.nextInt(4) : 100;
        MeanTheory theory = theories.get();
        double[] want = InterpolationParity.tried(8, () -> {
            var c = new LeastSquaresConverter(theory, new LevenbergMarquardtOptimizer(), threshold, most);
            return ConversionParity.array(c.convertToMean(orbit), c.getRMS(), c.getIterationsNb());
        });
        Orbit first = theory.preprocessing(orbit);
        Mean m = ours.find(new Place(orbit.getDate(), first.getPVCoordinates(), orbit.getMu()), threshold, most);
        if (m == null) return new double[][] {want, r.doubles(8).map(x -> Double.NaN).toArray()};
        return new double[][] {want, ConversionParity.array(theory.postprocessing(orbit, new CartesianOrbit(m.state(), first.getFrame(), orbit.getDate(), first.getMu())), m.rms(), m.iterations())};
    }

    static Orbit as(SplittableRandom r, Orbit o) { return o.getI() > 3.1 || !(o.getE() < 1) ? new CartesianOrbit(o) : InterpolationParity.TYPES[r.nextInt(4)].convertType(o); }

    static boolean compared;

    static void compare(String title, List<String> what, IntStream cases, IntFunction<double[][]> one) {
        compared = true;
        var count = new InterpolationParity.Count();
        double[][][] all = cases.parallel().mapToObj(one).toArray(double[][][]::new);
        for (int i = 0; i < all.length; i++) count.compare(i + " " + what.get(i), all[i][0], all[i][1]);
        count.report("mean elements by least squares, " + title);
    }

    static void tles(RustContext ctx, int n, int kind, UTCScale utc) {
        SplittableRandom r = new SplittableRandom(60 + kind);
        Orbit[] orbits = new Orbit[n];
        double[] bStar = new double[n];
        TLE[] templates = new TLE[n];
        SplittableRandom[] randoms = new SplittableRandom[n];
        for (int i = 0; i < n; i++) {
            TLE t = Satellites.random(kind, r, utc);
            // the model takes smaller eccentricities for 1e-6
            if (kind == 3 && i % 5 == 0) t = new TLE(1, 'U', 2000, 1, "A", 0, 1, t.getDate(), t.getMeanMotion(), 0, 0, 1e-7 * r.nextInt(30), t.getI(), t.getPerigeeArgument(), t.getRaan(), t.getMeanAnomaly(), 1, t.getBStar(), utc);
            PVCoordinates p;
            try { p = TLEPropagator.selectExtrapolator(t, TEME).getInitialState().getPVCoordinates(); } catch (RuntimeException e) { i--; continue; }
            double error = r.nextInt(3) == 0 || kind == 3 && i % 5 == 0 ? 0 : Math.pow(10, 5 * r.nextDouble());
            Orbit exact = new CartesianOrbit(ConversionParity.moved(r, new CartesianOrbit(p, TEME, t.getDate(), TLEPropagator.getMU()), error).getPVCoordinates(), TEME, t.getDate(), r.nextBoolean() ? TLEPropagator.getMU() : Constants.WGS84_EARTH_MU);
            Orbit o = r.nextBoolean() ? exact : new CartesianOrbit(exact.getPVCoordinates(GCRF), GCRF, t.getDate(), exact.getMu());
            orbits[i] = as(r, o);
            // Orekit's own template has no drag
            templates[i] = r.nextInt(3) == 0 ? new TLE(TLETheory.TMP_L1, TLETheory.TMP_L2, utc) : Satellites.random(kind, r, utc);
            // so much drag that what cancels leaves more than the last digits
            if (r.nextInt(3) == 0) templates[i] = new TLE(1, 'U', 2000, 1, "A", 0, 1, t.getDate(), t.getMeanMotion(), 0, 0, t.getE(), t.getI(), 0, 0, 0, 1, (r.nextBoolean() ? 1 : -1) * Math.pow(10, 2 * r.nextDouble()), utc);
            bStar[i] = templates[i].getBStar();
            randoms[i] = r.split();
        }
        compare("two-line elements, " + Satellites.KINDS[kind], IntStream.range(0, n).mapToObj(i -> orbits[i] + ", B* " + bStar[i]).toList(), IntStream.range(0, n), i ->
            both(randoms[i], orbits[i], () -> new Steady(templates[i]), (p, threshold, most) -> RustConversion.mean(ctx, bStar[i], p, threshold, most)));
    }

    static void dsst(RustContext ctx, int n, String name, MeanElementsParity.World world) {
        SplittableRandom r = new SplittableRandom(name.hashCode());
        var set = world.settings(name);
        List<RustMeanElements.Job> jobs = r.ints(n, 0, 2).mapToObj(k -> {
            var m = MeanElementsParity.random(r, world.date().shiftedBy(1e6 * r.nextDouble()));
            return MeanElementsParity.job(r, m, 1, new double[2][7], name);
        }).toList();
        List<Orbit> orbits = jobs.stream().map(j -> as(r, new CartesianOrbit(ConversionParity.moved(r, MeanElementsParity.orbit(j.start()), r.nextInt(3) == 0 ? 1e4 : 0).getOrbit()))).toList();
        SplittableRandom[] randoms = IntStream.range(0, n).mapToObj(i -> r.split()).toArray(SplittableRandom[]::new);
        compare("DSST, " + name, orbits.stream().map(Object::toString).toList(), IntStream.range(0, n), i ->
            both(randoms[i], orbits.get(i), () -> new DSSTTheory(world.models(name, jobs.get(i)), new FrameAlignedProvider(GCRF), jobs.get(i).start().mass()),
                (p, threshold, most) -> RustConversion.mean(ctx, set, jobs.get(i), p, threshold, most)));
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 400;
        String titles = String.join(" ", Arrays.asList(args).subList(Math.min(1, args.length), args.length));
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            Frame body = new Frame(GCRF, new ExactEarth(false), "exact ITRF");
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, body);
            for (int kind = 1; kind < Satellites.KINDS.length; kind++) if (titles.isEmpty() || titles.contains("SGP4")) tles(ctx, n, kind, TimeScalesFactory.getUTC());
            var world = new MeanElementsParity.World(date, body, earth, planets, null, new HarrisPriester(CelestialBodyFactory.getSun(), earth), null);
            for (String name : List.of("zonal 2", "zonal 6", "J2 squared", "tesseral 4x4", "Moon", "planets", "sunlight", "Harris-Priester drag", "all 6x6"))
                if (titles.isEmpty() || Arrays.asList(titles.split(",")).contains(name)) dsst(ctx, name.equals("all 6x6") || name.contains("light") || name.contains("drag") ? Math.max(1, n / 4) : n, name, world);
        }
        if (!compared) throw new IllegalArgumentException("no title is one of " + titles);
        System.out.println(InterpolationParity.failures == 0 ? "ALL BIT-IDENTICAL" : InterpolationParity.failures + " VALUES DIFFER");
        System.exit(InterpolationParity.failures == 0 ? 0 : 1);
    }
}
