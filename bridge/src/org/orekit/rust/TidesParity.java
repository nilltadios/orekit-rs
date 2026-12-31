package org.orekit.rust;

import java.io.File;
import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.forces.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares the changes of the gravity field by solid and ocean tides, and numerical propagations with them, bit for bit.
 * Orekit is given exact frames and the tides of its own SolidTides and OceanTides without their cache.
 */
public final class TidesParity {
    static final double AE = 6378136.46, MU = 3.986004415e14;
    static final IERSConventions IERS = IERSConventions.IERS_2010;
    static long failures = 0;

    /** Orekit's tides and what they need, with exact Earth orientation. */
    static final class Exact {
        final Frame itrf;
        final UT1Scale ut1;

        Exact(boolean eopTides) throws Exception {
            itrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(eopTides), "exact ITRF");
            EOPHistory h = FramesFactory.getEOPHistory(IERS, !eopTides);
            ut1 = new UT1Scale(eopTides ? h.getEOPHistoryWithoutCachedTidalCorrection() : h, TimeScalesFactory.getUTC()) { };
        }

        NormalizedSphericalHarmonicsProvider solid(double ae, double mu, RustTides.Solid s) throws Exception {
            return field(new SolidTides(itrf, ae, mu, s.zeroTide() ? TideSystem.ZERO_TIDE : TideSystem.TIDE_FREE, s.poleTide(), 600, 1, IERS, ut1,
                CelestialBodyFactory.getSun(), CelestialBodyFactory.getMoon()));
        }

        NormalizedSphericalHarmonicsProvider ocean(double ae, double mu, int degree, int order, boolean pole, GravityFields source) throws Exception {
            return field(new OceanTides(itrf, ae, mu, pole, 600, 1, degree, order, IERS, ut1, source));
        }
    }

    /** The tide field inside one of Orekit's force models. */
    static NormalizedSphericalHarmonicsProvider field(ForceModelModifier tides) throws Exception {
        Field f = HolmesFeatherstoneAttractionModel.class.getDeclaredField("provider");
        f.setAccessible(true);
        var provider = (NormalizedSphericalHarmonicsProvider) f.get(tides.getUnderlyingModel());
        if (provider instanceof CachedNormalizedSphericalHarmonicsProvider) throw new IllegalStateException("this field is interpolated");
        return provider;
    }

    /** Ocean tides given as water heights: a file cut to degree 7 from Orekit's own tests. */
    static GravityFields heights(Path folder, OceanLoadDeformationCoefficients load) {
        DataProvidersManager manager = new DataProvidersManager();
        manager.addProvider(new DirectoryCrawler(new File(folder.toString())));
        AstronomicalAmplitudeReader amplitudes = new AstronomicalAmplitudeReader("hf-fes2004.dat", 5, 2, 3, 1.0);
        manager.feed(amplitudes.getSupportedNames(), amplitudes);
        LazyLoadedGravityFields fields = new LazyLoadedGravityFields(manager, TimeScalesFactory.getTT());
        fields.addOceanTidesReader(new FESCHatEpsilonReader("fes2004-7x7.dat", 0.01, FastMath.toRadians(1.0), load, amplitudes.getAstronomicalAmplitudesMap()));
        return fields;
    }

    static double[] coefficients(NormalizedSphericalHarmonicsProvider field, AbsoluteDate date) {
        List<Double> v = new ArrayList<>();
        var h = field.onDate(date);
        int degree = field.getMaxDegree();
        for (int m = Math.min(degree, field.getMaxOrder()); m >= 0; m--) for (int n = Math.max(2, m); n <= degree; n++) { v.add(h.getNormalizedCnm(n, m)); v.add(h.getNormalizedSnm(n, m)); }
        return v.stream().mapToDouble(d -> d).toArray();
    }

    static void compare(String name, NormalizedSphericalHarmonicsProvider want, RustTides tides, RustContext ctx, RustEphemeris planets, List<AbsoluteDate> dates) {
        try (tides) {
            double[][] got = tides.coefficients(ctx, planets, dates);
            double[][] java = dates.parallelStream().map(d -> coefficients(want, d)).toArray(double[][]::new);
            long bad = 0, total = 0;
            for (int i = 0; i < got.length; i++) {
                if (got[i].length != java[i].length) throw new IllegalStateException(got[i].length + " coefficients instead of " + java[i].length);
                for (int k = 0; k < got[i].length; k++) { total++; if (!MathParity.same(java[i][k], got[i][k]) || Double.isNaN(got[i][k])) bad++; }
            }
            report(bad, "%s: %d dates, %,d coefficients, %,d differ", name, dates.size(), total, bad);
        }
    }

    static void report(long bad, String format, Object... args) {
        failures += bad;
        System.out.println((bad == 0 ? "PASS " : "FAIL ") + String.format(format, args));
    }

    static List<AbsoluteDate> dates(int n) {
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate change = new AbsoluteDate(2010, 1, 1, TimeScalesFactory.getTT()), leap = new AbsoluteDate(2017, 1, 1, utc);
        // around the change of mean pole model and a leap second, then before and after the Earth orientation data
        List<AbsoluteDate> all = new ArrayList<>(List.of(change, change.shiftedBy(1e-9), change.shiftedBy(-1e-9), leap.shiftedBy(-1.5), leap.shiftedBy(-0.5), leap, leap.shiftedBy(0.5),
            AbsoluteDate.J2000_EPOCH, new AbsoluteDate(1990, 6, 1, utc), new AbsoluteDate(2031, 6, 1, utc)));
        SplittableRandom r = Seeds.random(5);
        while (all.size() < n) all.add(new AbsoluteDate(1992, 1, 1, utc).shiftedBy(r.nextDouble() * 35 * Constants.JULIAN_YEAR));
        return all;
    }

    static void propagations(RustContext ctx, Path data, byte[] file, Exact exact, int many) throws Exception {
        int sats = 32 * many / 2000;
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var main = GravityFieldFactory.getConstantNormalizedProvider(8, 8, date);
        double ae = main.getAe(), mu = main.getMu();
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, exact.itrf);
        RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400));
        RustTides.Solid solid = new RustTides.Solid(true, true);
        for (String name : new String[] {"solid tides", "ocean tides 12x12", "ocean tides 50x20", "solid and ocean tides 20x20, Moon, Sun, relativity", "solid and ocean tides 8x8, drag", "solid and ocean tides 8x8, integrating equinoctial elements"}) {
            boolean more = name.contains("Moon"), drag = name.contains("drag"), hasSolid = name.contains("solid");
            OrbitParamsType set = name.contains("equinoctial") ? OrbitParamsType.EQUINOCTIAL : OrbitParamsType.CARTESIAN;
            int[] size = name.contains("ocean") ? Arrays.stream(name.replaceAll(".*tides (\\d+x\\d+).*", "$1").split("x")).mapToInt(Integer::parseInt).toArray() : null;
            var javaSolid = hasSolid ? exact.solid(ae, mu, solid) : null;
            var javaOcean = size == null ? null : exact.ocean(ae, mu, size[0], size[1], true, DataContext.getDefault().getGravityFields());
            SplittableRandom r = Seeds.random(name.length());
            List<RustPropagation.Job> jobs = new ArrayList<>();
            List<CartesianOrbit> orbits = new ArrayList<>();
            List<List<AbsoluteDate>> dates = new ArrayList<>();
            for (int i = 0; i < sats; i++) {
                CartesianOrbit o = PropagationParity.orbit(r, date.shiftedBy(r.nextDouble() * 1e6), mu);
                double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 2 == 0 ? 0.01 : 10).getTolerances(o, set, PositionAngleType.ECCENTRIC);
                double span = (i % 3 == 0 ? -1 : 1) * r.nextDouble() * 86400;
                orbits.add(o);
                jobs.add(new RustPropagation.Job(o.getDate(), o.getPVCoordinates(), 500, tol, o.getDate().shiftedBy(span), 0, 0, drag ? 1 + 5 * r.nextDouble() : 0, 2.2));
                dates.add(r.doubles(40).sorted().mapToObj(x -> o.getDate().shiftedBy(x * span)).toList());
            }
            double[][][] want = new double[sats][][];
            IntStream.range(0, sats).parallel().forEach(i -> {
                RustPropagation.Job j = jobs.get(i);
                NumericalPropagator p = PropagationParity.java(orbits.get(i), j.tolerances(), exact.itrf, main, more ? PropagationParity.extra(mu) : new ForceModel[0]);
                p.setOrbitParamsType(set);
                p.setPositionAngleType(PositionAngleType.ECCENTRIC);
                if (drag) p.addForceModel(new DragForce(new HarrisPriester(CelestialBodyFactory.getSun(), earth), new IsotropicDragBuilder(j.dragArea()).addDragCoeff(j.dragCoefficient()).build()));
                if (javaSolid != null) p.addForceModel(new HolmesFeatherstoneAttractionModel(exact.itrf, javaSolid));
                if (javaOcean != null) p.addForceModel(new HolmesFeatherstoneAttractionModel(exact.itrf, javaOcean));
                EphemerisGenerator generator = p.getEphemerisGenerator();
                want[i] = new double[41][];
                want[i][40] = PropagationParity.values(p.propagate(j.end()).getPVCoordinates());
                var ephemeris = generator.getGeneratedEphemeris();
                for (int k = 0; k < 40; k++) want[i][k] = PropagationParity.values(ephemeris.propagate(dates.get(i).get(k)).getPVCoordinates());
            });
            long[] bad = new long[2];
            double effect = 0;
            try (RustGravity g = new RustGravity(main, date);
                 RustTides tides = new RustTides(ae, mu, hasSolid ? solid : null, size == null ? null : new RustTides.Ocean(file, size[0], size[1], true))) {
                RustPropagation.Settings settings = settings(g, planets, more, mu, tides).integrating(set, PositionAngleType.ECCENTRIC, false);
                var batch = RustPropagation.run(ctx, settings, jobs, List.of());
                var without = RustPropagation.run(ctx, settings(g, planets, more, mu, null).integrating(set, PositionAngleType.ECCENTRIC, false), jobs, List.of());
                for (int i = 0; i < sats; i++) {
                    var one = RustPropagation.run(ctx, settings, List.of(jobs.get(i)), dates.get(i));
                    for (int j = 0; j < 6; j++) {
                        if (!MathParity.same(want[i][40][j], batch.last()[i][j]) || !MathParity.same(want[i][40][j], one.last()[0][j])) bad[0]++;
                        for (int k = 0; k < 40; k++) if (!MathParity.same(want[i][k][j], one.sampled()[0][k][j])) bad[1]++;
                    }
                    for (int j = 0; j < 3; j++) effect = Math.max(effect, Math.abs(without.last()[i][j] - batch.last()[i][j]));
                }
                report(bad[0] + bad[1], "gravity 8x8, %s: %d satellites forward and backward, %,d force evaluations, tides move them by up to %.1f m; %,d final and %,d of %,d intermediate values differ",
                    name, sats, batch.evaluations(), effect, bad[0], bad[1], 240 * sats);
            }
        }
        planets.close();
    }

    /** Heights for all degrees and orders of some waves. */
    static byte[] madeUp(byte[] heights, int degree, int order, int waves) {
        SplittableRandom r = Seeds.random(14);
        StringBuilder all = new StringBuilder("made up\n");
        List<String> names = new String(heights, StandardCharsets.UTF_8).lines().filter(l -> l.matches(" *\\d+\\.\\d+ .*")).map(l -> l.trim().split("\\s+", 3)).map(f -> f[0] + " " + f[1]).distinct().toList();
        for (String wave : names.reversed().subList(0, waves)) for (int n = 1; n <= degree; n++) for (int m = 0; m <= Math.min(n, order); m++)
            all.append(String.format("%s %d %d 0.0 0.0 0.0 0.0 %.4f %.3f %.4f %.3f%n", wave, n, m, r.nextDouble(3), r.nextDouble(360), r.nextDouble(3), r.nextDouble(360)));
        return all.toString().getBytes(StandardCharsets.UTF_8);
    }

    /** The lines of a file with ocean tides up to degree 8, with some of its waves, or with more that repeat others at a period close by. */
    static List<String> waves(List<String> lines, int waves) {
        List<String> all = new ArrayList<>(lines.subList(0, 4));
        Map<String, List<String>> each = new LinkedHashMap<>();
        for (String l : lines.subList(4, lines.size())) {
            String[] f = l.trim().split("\\s+");
            if (Integer.parseInt(f[2]) <= 8) each.computeIfAbsent(l.substring(0, 8), k -> new ArrayList<>()).add(l);
        }
        // the last ones have terms of all orders
        List<String> names = new ArrayList<>(each.keySet()).reversed();
        for (int k = 0; k < waves; k++) {
            String name = names.get(k % names.size());
            for (String l : each.get(name)) all.add(k < names.size() ? l : name.substring(0, 5) + (char) (name.charAt(5) == '4' ? '3' : '4') + name.substring(6) + l.substring(8));
        }
        return all;
    }

    static RustPropagation.Settings settings(RustGravity g, RustEphemeris planets, boolean more, double mu, RustTides tides) {
        return new RustPropagation.Settings(g, planets, more ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), more, null, 4, mu,
            Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 1000, false, 8, tides);
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData(), tests = Path.of(System.getProperty("orekit.repo")).resolve("src/test/resources/tides");
        byte[] file = Files.readAllBytes(data.resolve("fes2004_Cnm-Snm.dat")), heights = Files.readAllBytes(tests.resolve("fes2004-7x7.dat")), amplitudes = Files.readAllBytes(tests.resolve("hf-fes2004.dat"));
        List<AbsoluteDate> dates = dates(args.length > 0 ? Integer.parseInt(args[0]) : 2000), fewer = dates.subList(0, dates.size() * 3 / 20);
        AbsoluteDate start = new AbsoluteDate(1990, 5, 1, TimeScalesFactory.getUTC());
        RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), start, start.shiftedBy(42 * Constants.JULIAN_YEAR));
        GravityFields fields = DataContext.getDefault().getGravityFields();
        for (boolean eopTides : new boolean[] {false, true}) try (RustContext ctx = new RustContext(data, eopTides)) {
            Exact exact = new Exact(eopTides);
            String with = eopTides ? ", tides in the Earth orientation too" : "";
            for (RustTides.Solid s : List.of(new RustTides.Solid(true, true), new RustTides.Solid(false, false)))
                compare("solid tides, " + (s.zeroTide() ? "zero-tide field, pole tide" : "tide-free field, no pole tide") + with, exact.solid(AE, MU, s), new RustTides(AE, MU, s, null), ctx, planets, eopTides ? fewer : dates);
            for (int[] n : eopTides ? new int[][] {{8, 8}} : new int[][] {{2, 0}, {3, 2}, {8, 8}, {30, 4}, {50, 50}, {51, 51}, {100, 100}}) for (boolean pole : new boolean[] {true, false})
                compare("ocean tides " + n[0] + "x" + n[1] + (pole ? ", pole tide" : ", no pole tide") + with, exact.ocean(AE, MU, n[0], n[1], pole, fields), new RustTides(AE, MU, null, new RustTides.Ocean(file, n[0], n[1], pole)), ctx, null, fewer);
            if (!eopTides) {
                compare("ocean tides 6x6 from heights, IERS load", exact.ocean(AE, MU, 6, 6, true, heights(tests, OceanLoadDeformationCoefficients.IERS_2010)),
                    new RustTides(AE, MU, null, new RustTides.Ocean(heights, RustTides.Format.HEIGHTS_IERS_LOAD, amplitudes, 6, 6, true)), ctx, null, fewer);
                compare("ocean tides 7x5 from heights, Gegout load", exact.ocean(AE, MU, 7, 5, true, heights(tests, OceanLoadDeformationCoefficients.GEGOUT)),
                    new RustTides(AE, MU, null, new RustTides.Ocean(heights, RustTides.Format.HEIGHTS_GEGOUT_LOAD, amplitudes, 7, 5, true)), ctx, null, fewer);
                // the order in which Orekit adds the waves depends on their number, which changes at three quarters of a power of two
                for (int waves : new int[] {5, 11, 12, 13, 23, 24, 25}) {
                    Path other = Files.createTempDirectory("tides");
                    Files.write(other.resolve("fes2004_Cnm-Snm.dat"), waves(new String(file, StandardCharsets.UTF_8).lines().toList(), waves));
                    DataProvidersManager manager = new DataProvidersManager();
                    manager.addProvider(new DirectoryCrawler(other.toFile()));
                    compare("ocean tides 8x8 with " + waves + " waves", exact.ocean(AE, MU, 8, 8, true, new LazyLoadedGravityFields(manager, TimeScalesFactory.getTT())),
                        new RustTides(AE, MU, null, new RustTides.Ocean(Files.readAllBytes(other.resolve("fes2004_Cnm-Snm.dat")), 8, 8, true)), ctx, null, fewer);
                    Files.delete(other.resolve("fes2004_Cnm-Snm.dat"));
                    Files.delete(other);
                }
                // without the amplitudes of some waves
                Path folder = Files.createTempDirectory("tides");
                List<String> kept = Files.readAllLines(tests.resolve("hf-fes2004.dat")).stream().filter(l -> !l.matches(".* (057\\.555|075\\.555|145\\.555|165\\.555|255\\.555|273\\.555) .*")).toList();
                Files.write(folder.resolve("hf-fes2004.dat"), kept);
                Files.write(folder.resolve("fes2004-7x7.dat"), heights);
                compare("ocean tides 6x6 from heights, few amplitudes", exact.ocean(AE, MU, 6, 6, true, heights(folder, OceanLoadDeformationCoefficients.IERS_2010)),
                    new RustTides(AE, MU, null, new RustTides.Ocean(heights, RustTides.Format.HEIGHTS_IERS_LOAD, Files.readAllBytes(folder.resolve("hf-fes2004.dat")), 6, 6, true)), ctx, null, fewer);
                // made-up heights, also where the retrograde part does not count, up to the last degree of a table, and with another sign for minus
                Files.write(folder.resolve("hf-fes2004.dat"), kept.stream().map(l -> l.replaceFirst(" -\\.", " \u2212.")).toList());
                for (int[] size : new int[][] {{12, 12, 14}, {250, 2, 3}}) {
                    byte[] made = madeUp(heights, size[0], size[1], size[2]);
                    Files.write(folder.resolve("fes2004-7x7.dat"), made);
                    compare("ocean tides " + size[0] + "x" + size[1] + " from made-up heights, Gegout load", exact.ocean(AE, MU, size[0], size[1], true, heights(folder, OceanLoadDeformationCoefficients.GEGOUT)),
                        new RustTides(AE, MU, null, new RustTides.Ocean(made, RustTides.Format.HEIGHTS_GEGOUT_LOAD, Files.readAllBytes(folder.resolve("hf-fes2004.dat")), size[0], size[1], true)), ctx, null, fewer.subList(0, 100));
                }
                for (String name : new String[] {"hf-fes2004.dat", "fes2004-7x7.dat"}) Files.delete(folder.resolve(name));
                Files.delete(folder);
            }
            if (!eopTides) propagations(ctx, data, file, exact, dates.size());
        }
        planets.close();
        for (int[] n : new int[][] {{101, 5}, {4, 5}}) {
            boolean refused = false;
            try { new RustTides(AE, MU, null, new RustTides.Ocean(file, n[0], n[1], true)).close(); } catch (IllegalArgumentException e) { refused = true; }
            boolean java = false;
            try { fields.getOceanTidesWaves(n[0], n[1]); } catch (org.orekit.errors.OrekitException e) { java = true; }
            report(refused && java ? 0 : 1, "ocean tides %dx%d are refused, as in Orekit", n[0], n[1]);
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
