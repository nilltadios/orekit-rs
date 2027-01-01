package org.orekit.rust;

import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.integration.gauss.GaussIntegratorFactory;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.hipparchus.util.FastMath;
import org.hipparchus.util.MathUtils;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.*;
import org.orekit.forces.drag.DragSensitive;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.radiation.RadiationSensitive;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
import org.orekit.orbits.*;
import org.orekit.propagation.sampling.OrekitStepInterpolator;
import org.orekit.propagation.*;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.propagation.semianalytical.dsst.utilities.AuxiliaryElements;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares rates of mean elements and their propagation with Orekit's DSST, bit for bit. */
public final class MeanElementsParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double RATE = Constants.WGS84_EARTH_ANGULAR_VELOCITY, MU = Constants.EIGEN5C_EARTH_MU;

    static EquinoctialOrbit orbit(Mean m) { return orbit(m, MU); }

    static EquinoctialOrbit orbit(Mean m, double mu) {
        double[] e = m.elements();
        return new EquinoctialOrbit(e[0], e[1], e[2], e[3], e[4], e[5], PositionAngleType.MEAN, GCRF, m.date(), mu);
    }

    /** The attraction for the orbit, which is that of a Newtonian attraction among the forces. */
    static double attraction(List<DSSTForceModel> models) {
        return models.stream().filter(m -> m instanceof DSSTNewtonianAttraction).mapToDouble(m -> m.getParametersDrivers().getFirst().getValue()).findFirst().orElse(MU);
    }

    static double[] elements(Orbit o) { return new double[] {o.getA(), o.getEquinoctialEx(), o.getEquinoctialEy(), o.getHx(), o.getHy(), o.getLM()}; }

    /** Half of them close to a resonance with the Earth. */
    static Mean random(SplittableRandom r, AbsoluteDate date) {
        double a = 6.7e6 + 3e6 * r.nextDouble(), e = r.nextDouble() < 0.5 ? 0.02 * r.nextDouble() : 0.8 * r.nextDouble();
        if (r.nextBoolean()) {
            double turns = List.of(1, 2, 3, 4, 12, 13, 14, 15).get(r.nextInt(8)) + 0.02 * (r.nextDouble() - 0.5);
            a = Math.cbrt(MU / Math.pow(turns * RATE, 2));
        }
        a = Math.max(a, 6.6e6 / (1 - e));
        double i = 0.98 * Math.PI * r.nextDouble();
        return new Mean(date, elements(new EquinoctialOrbit(new KeplerianOrbit(a, e, i, 6 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), PositionAngleType.MEAN, GCRF, date, MU))), 100 + 900 * r.nextDouble());
    }

    static double[] orekit(List<DSSTForceModel> models, Mean first, Mean at) {
        double[] sum = new double[6];
        try {
            var start = new SpacecraftState(orbit(first)).withMass(first.mass());
            var state = new SpacecraftState(orbit(at)).withMass(at.mass());
            for (var m : models) {
                m.init(start, at.date());
                m.registerAttitudeProvider(new FrameAlignedProvider(GCRF));
                m.initializeShortPeriodTerms(new AuxiliaryElements(start.getOrbit(), 1), PropagationType.MEAN, m.getParameters());
                double[] rates = m.getMeanElementRate(state, new AuxiliaryElements(state.getOrbit(), 1), m.getParameters());
                for (int i = 0; i < 6; i++) sum[i] += rates[i];
            }
            return sum;
        } catch (RuntimeException e) {
            Arrays.fill(sum, Double.NaN);
            return sum;
        }
    }

    /** What the forces depend on. */
    record World(AbsoluteDate date, Frame body, OneAxisEllipsoid earth, RustEphemeris planets, RustWeather weather, Atmosphere harris, Atmosphere msis) {
        static World of(AbsoluteDate date, OneAxisEllipsoid earth, RustEphemeris planets, RustWeather weather) {
            var sun = CelestialBodyFactory.getSun();
            return new World(date, earth.getBodyFrame(), earth, planets, weather, new HarrisPriester(sun, earth), new NRLMSISE00(new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES), sun, earth));
        }

        static boolean has(String name, String part) { return name.startsWith("all") || name.startsWith(part); }

        static UnnormalizedSphericalHarmonicsProvider field(String name, AbsoluteDate date) {
            int degree = name.matches("(zonal|tesseral|all) .*") ? Integer.parseInt(name.replaceAll("\\D*(\\d+).*", "$1")) : 2;
            var field = GravityFieldFactory.getConstantUnnormalizedProvider(degree, has(name, "tesseral") ? degree : 0, date);
            if (!name.contains("other attraction")) return field;
            // the orbit is about a slightly heavier or lighter Earth
            var harmonics = field.onDate(date);
            double[][] c = new double[degree + 1][], s = new double[degree + 1][];
            for (int n = 0; n <= degree; n++) {
                int orders = Math.min(n, field.getMaxOrder()) + 1;
                c[n] = new double[orders];
                s[n] = new double[orders];
                for (int m = 0; m < orders; m++) { c[n][m] = harmonics.getUnnormalizedCnm(n, m); s[n][m] = harmonics.getUnnormalizedSnm(n, m); }
            }
            return GravityFieldFactory.getUnnormalizedProvider(field.getAe(), field.getMu() * (1 - 3e-7), field.getTideSystem(), c, s);
        }

        static Set<RustEphemeris.Body> bodies(String name) {
            var bodies = EnumSet.noneOf(RustEphemeris.Body.class);
            if (has(name, "Moon")) bodies.add(RustEphemeris.Body.MOON);
            if (has(name, "Sun")) bodies.add(RustEphemeris.Body.SUN);
            if (name.contains("planets")) bodies.addAll(EnumSet.of(RustEphemeris.Body.MERCURY, RustEphemeris.Body.VENUS, RustEphemeris.Body.MARS, RustEphemeris.Body.JUPITER, RustEphemeris.Body.SATURN, RustEphemeris.Body.URANUS, RustEphemeris.Body.NEPTUNE));
            return bodies;
        }

        /** With the own values of the job if it has some. */
        List<DSSTForceModel> models(String name, Job job) {
            var field = field(name, date);
            var bodies = bodies(name);
            Values v = job.values();
            List<DSSTForceModel> list = new ArrayList<>();
            if (has(name, "zonal")) list.add(set(new DSSTZonal(body, field), DSSTNewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT, v == null ? Double.NaN : v.central()[Values.ZONAL]));
            if (has(name, "tesseral")) list.add(set(new DSSTTesseral(body, RATE, field), DSSTNewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT, v == null ? Double.NaN : v.central()[Values.TESSERAL]));
            if (has(name, "J2")) list.add(new DSSTJ2SquaredClosedForm(new ZeisModel(), field));
            for (var b : RustEphemeris.Body.values()) if (bodies.contains(b)) {
                CelestialBody known = CelestialBodyFactory.getBody(b.name().charAt(0) + b.name().substring(1).toLowerCase());
                double[] own = v == null ? null : v.bodies().get(b);
                list.add(own == null ? new DSSTThirdBody(known, MU) : new DSSTThirdBody(Double.isNaN(own[0]) ? known : new AllParametersParity.Heavier(known, own[0]).body(), or(own[1], MU)));
            }
            if (job.area() != 0) list.add(set(new DSSTSolarRadiationPressure(job.reflection(), job.area(), CelestialBodyFactory.getSun(), earth, v == null ? MU : or(v.central()[Values.SUNLIGHT], MU)),
                RadiationSensitive.GLOBAL_RADIATION_FACTOR, v == null ? Double.NaN : v.light()));
            if (job.dragArea() != 0) list.add(set(new DSSTAtmosphericDrag(name.startsWith("NRL") ? msis : harris, job.dragCoefficient(), job.dragArea(), v == null ? MU : or(v.central()[Values.DRAG], MU)),
                DragSensitive.GLOBAL_DRAG_FACTOR, v == null ? Double.NaN : v.drag()));
            if (v != null && !Double.isNaN(v.central()[Values.NEWTONIAN])) list.add(new DSSTNewtonianAttraction(v.central()[Values.NEWTONIAN]));
            return list;
        }

        private static double or(double own, double usual) { return Double.isNaN(own) ? usual : own; }

        private static DSSTForceModel set(DSSTForceModel m, String name, double value) {
            if (!Double.isNaN(value)) m.getParametersDrivers().stream().filter(d -> d.getName().equals(name)).findFirst().orElseThrow().setValue(value);
            return m;
        }

        Settings settings(String name) {
            var field = field(name, date);
            return new Settings(MU, has(name, "zonal") ? field : null, has(name, "tesseral") ? field : null, has(name, "J2") ? field : null, date, RATE, planets, bodies(name), name.startsWith("NRL") ? weather : null, 4,
                Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 100, 86400 * 5, PropagationType.MEAN, PropagationType.MEAN);
        }
    }

    static Job job(SplittableRandom r, Mean m, double span, double[][] tolerances, String name) {
        boolean all = name.startsWith("all"), light = all || name.equals("sunlight"), drag = all || name.contains("drag");
        Job job = new Job(m, m.date().shiftedBy(span), tolerances, light ? 1 + 20 * r.nextDouble() : 0, 1.3, drag ? 1 + 5 * r.nextDouble() : 0, 2.2);
        return name.contains("own values") ? job.with(values(r, name)) : job;
    }

    /** Values that differ from force to force, some of them the usual ones. */
    static Values values(SplittableRandom r, String name) {
        DoubleUnaryOperator some = usual -> r.nextInt(3) == 0 ? Double.NaN : usual * (1 + 2e-4 * (r.nextDouble() - 0.5));
        DoubleSupplier factor = () -> r.nextInt(3) == 0 ? Double.NaN : 0.1 + 2 * r.nextDouble();
        double[] central = IntStream.range(0, 5).mapToDouble(k -> some.applyAsDouble(MU)).toArray();
        Map<RustEphemeris.Body, double[]> bodies = new EnumMap<>(RustEphemeris.Body.class);
        for (var b : World.bodies(name)) if (r.nextInt(4) != 0)
            bodies.put(b, new double[] {some.applyAsDouble(CelestialBodyFactory.getBody(b.name().charAt(0) + b.name().substring(1).toLowerCase()).getGM()), some.applyAsDouble(MU)});
        return new Values(central, bodies, factor.getAsDouble(), factor.getAsDouble(), false, List.of());
    }

    /** Between mean and osculating elements, both ways. */
    static long conversions(RustContext ctx, Settings set, String name, Function<Job, List<DSSTForceModel>> models, List<Job> jobs) {
        long bad = 0, failed = 0;
        int shown = 0;
        for (var to : List.of(PropagationType.OSCULATING, PropagationType.MEAN)) {
            double[][] got = RustMeanElements.convert(ctx, set, to, jobs), want = new double[jobs.size()][];
            IntStream.range(0, want.length).parallel().forEach(i -> {
                Job j = jobs.get(i);
                var state = new SpacecraftState(orbit(j.start())).withMass(j.start().mass());
                var law = new FrameAlignedProvider(GCRF);
                try {
                    want[i] = elements((to == PropagationType.MEAN ? DSSTPropagator.computeMeanState(state, law, models.apply(j)) : DSSTPropagator.computeOsculatingState(state, law, models.apply(j))).getOrbit());
                } catch (RuntimeException e) { Arrays.fill(want[i] = new double[6], Double.NaN); }
            });
            for (int i = 0; i < want.length; i++) {
                boolean same = true;
                for (int k = 0; k < 6; k++) if (!MathParity.same(want[i][k], got[i][k])) { bad++; same = false; }
                if (Double.isNaN(want[i][0])) failed++;
                if (!same && shown++ < 2) System.out.println("  " + Arrays.toString(jobs.get(i).start().elements()) + "\n  java " + Arrays.toString(want[i]) + "\n  rust " + Arrays.toString(got[i]));
            }
        }
        System.out.printf("%-4s osculating elements with %s: %,d orbits (%,d refused), %,d values differ%n", bad == 0 ? "PASS" : "FAIL", name, 2 * jobs.size(), failed, bad);
        return bad;
    }

    /** At how many dates of a step the short-period terms are computed: mostly 3 as usual, but also from 2 to 7, or some for each span of time. */
    static int grid(SplittableRandom r) { return switch (r.nextInt(3)) { case 0 -> 0; case 1 -> 2 + r.nextInt(6); default -> -r.nextInt(20_000, 200_000); }; }

    static void set(DSSTPropagator p, int grid) { if (grid > 0) p.setInterpolationGridToFixedNumberOfPoints(grid); else if (grid < 0) p.setInterpolationGridToMaxTimeGap(-grid); }

    /** Up to 60 days, forwards and backwards, from mean and osculating elements and to them. */
    static long propagations(RustContext ctx, Settings set, String name, Function<Job, List<DSSTForceModel>> models, int n, SplittableRandom r, AbsoluteDate date) {
        long bad = 0, failed = 0;
        for (var given : PropagationType.values()) for (var wanted : PropagationType.values()) {
            Settings s = set.elements(given, wanted).grid(grid(Seeds.random(name.hashCode() + given.ordinal())));
            List<Job> jobs = new ArrayList<>();
            List<List<AbsoluteDate>> dates = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                Mean m = random(r, date.shiftedBy(1e6 * r.nextDouble()));
                double span = (r.nextInt(3) == 0 ? -1 : 1) * 60 * 86400 * r.nextDouble();
                double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : 10).getTolerances(orbit(m), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
                jobs.add(job(r, m, span, tolerances, name));
                dates.add(DoubleStream.concat(DoubleStream.of(0), r.doubles(19).sorted()).mapToObj(x -> m.date().shiftedBy(x * span)).toList());
            }
            double[][][] want = new double[n][21][6];
            IntStream.range(0, n).parallel().forEach(i -> {
                Job j = jobs.get(i);
                try {
                    var p = new DSSTPropagator(new DormandPrince853Integrator(s.minStep(), s.maxStep(), j.tolerances()[0], j.tolerances()[1]), wanted);
                    for (var m : models.apply(j)) p.addForceModel(m);
                    set(p, s.grid());
                    p.setInitialState(new SpacecraftState(orbit(j.start())).withMass(j.start().mass()), given);
                    double[][] seen = new double[20][];
                    boolean[] back = {false};
                    p.setStepHandler(step -> {
                        AbsoluteDate from = step.getPreviousState().getDate(), to = step.getCurrentState().getDate();
                        if (to.isAfter(from) != j.end().isAfter(j.start().date())) { back[0] = true; return; }
                        for (int k = 0; k < 20; k++) if (dates.get(i).get(k).isBetweenOrEqualTo(from, to)) seen[k] = elements(step.getInterpolatedState(dates.get(i).get(k)).getOrbit());
                    });
                    var generator = p.getEphemerisGenerator();
                    want[i][20] = elements(p.propagate(j.end()).getOrbit());
                    // after a tiny step back at the end, the ephemeris has wrong short-period terms (F358)
                    if (back[0]) { System.arraycopy(seen, 0, want[i], 0, 20); return; }
                    var ephemeris = generator.getGeneratedEphemeris();
                    for (int k = 0; k < 20; k++) want[i][k] = elements(ephemeris.propagate(dates.get(i).get(k)).getOrbit());
                } catch (RuntimeException e) { for (double[] w : want[i]) Arrays.fill(w, Double.NaN); }
            });
            for (int i = 0; i < n; i++) {
                Result got = RustMeanElements.propagate(ctx, s, List.of(jobs.get(i)), dates.get(i));
                int first = -1;
                for (int k = 0; k <= 20; k++) for (int c = 0; c < 6; c++) if (!MathParity.same(want[i][k][c], (k == 20 ? got.last()[0] : got.sampled()[0][k])[c])) { bad++; if (first < 0) first = k; }
                if (Double.isNaN(want[i][20][0])) failed++;
                if (first >= 0) System.out.println("  from " + given + " to " + wanted + ", output " + first + "\n  java " + Arrays.toString(want[i][first]) + "\n  rust " + Arrays.toString(first == 20 ? got.last()[0] : got.sampled()[0][first]));
            }
        }
        System.out.printf("%-4s propagation with %s: %,d orbits (%,d refused), %,d values differ%n", bad == 0 ? "PASS" : "FAIL", name, 4 * n, failed, bad);
        return bad;
    }

    /**
     * Mean orbits of satellites close to a point of the quadrature for drag, of those where it shows that Orekit rounds the time to this point to attoseconds. It can only
     * show after the first turn: the longitude has fewer digits then than what is left of it without whole turns, from which the time is computed.
     */
    static List<Mean> rounded(SplittableRandom r, AbsoluteDate date, int count) {
        var points = new GaussIntegratorFactory().legendre(48);
        List<Mean> all = new ArrayList<>();
        while (all.size() < count) {
            Mean m = random(r, date.shiftedBy(1e6 * r.nextDouble()));
            var x = new AuxiliaryElements(orbit(m), 1);
            double a = x.getSma(), e = x.getEcc(), top = 7378137;
            if (a * (1 - e) >= top || a * (1 + e) <= top) continue;
            double half = FastMath.acos((a * (1 - e * e) / top - 1) / e), from = FastMath.atan2(x.getH(), x.getK()) - half, size = half;
            double l = points.getPoint(r.nextInt(48)) * size + (from + size);
            double eccentric = l + 2 * FastMath.atan((x.getH() * FastMath.cos(l) - x.getK() * FastMath.sin(l)) / (x.getB() + 1 + x.getK() * FastMath.cos(l) + x.getH() * FastMath.sin(l)));
            double there = eccentric - x.getK() * FastMath.sin(eccentric) + x.getH() * FastMath.cos(eccentric), n = x.getMeanMotion();
            for (int k = 0; k < 20_000; k++) {
                double here = there - n * (2 * r.nextDouble() - 1) + 2 * Math.PI * r.nextInt(1, 4), dt = (there - MathUtils.normalizeAngle(here, Math.PI)) / n;
                if (here + dt * n == here + new TimeOffset(dt).toDouble() * n) continue;
                m.elements()[5] = here;
                all.add(m);
                break;
            }
        }
        return all;
    }

    /** Rates of {@code n} orbits, and fewer conversions and propagations. */
    static long all(RustContext ctx, Settings set, String name, Function<Job, List<DSSTForceModel>> models, int usual, AbsoluteDate date) {
        SplittableRandom r = Seeds.random(name.hashCode());
        List<Job> jobs = new ArrayList<>();
        List<Mean> at = new ArrayList<>();
        for (int i = 0; i < usual; i++) {
            Mean f = random(r, date.shiftedBy(1e6 * r.nextDouble()));
            // a circle, for which roots of the equations for the Earth's shadow are equal
            if (i % 10 == 7) f.elements()[1] = f.elements()[2] = 0;
            double[] e = f.elements().clone();
            // so far away that a resonance becomes another one, now and then
            double far = i % 20 == 0 ? 0.4 : 1e-3;
            for (int k = 0; k < 6; k++) e[k] = k == 5 ? 6 * r.nextDouble() + (i % 4 == 3 ? 40 : 0) : e[k] * (1 + far * (r.nextDouble() - 0.5));
            jobs.add(job(r, f, 1, new double[2][7], name));
            at.add(new Mean(f.date().shiftedBy(1e6 * r.nextDouble()), e, f.mass()));
        }
        SplittableRandom close = Seeds.random(name.hashCode() + 1);
        if (name.contains("drag")) for (Mean m : rounded(close, date, 60)) {
            jobs.add(job(close, m, 1, new double[2][7], name));
            at.add(m);
        }
        int n = jobs.size();
        double[][] got = RustMeanElements.rates(ctx, set, jobs, at), want = new double[n][];
        IntStream.range(0, n).parallel().forEach(i -> want[i] = orekit(models.apply(jobs.get(i)), jobs.get(i).start(), at.get(i)));
        long bad = 0, none = 0, zero = 0;
        int shown = 0;
        for (int i = 0; i < n; i++) {
            boolean same = true;
            for (int k = 0; k < 6; k++) if (!MathParity.same(want[i][k], got[i][k])) { bad++; same = false; }
            if (Double.isNaN(want[i][0])) none++;
            if (want[i][1] == 0) zero++;
            if (!same && shown++ < 2) System.out.println("  " + Arrays.toString(at.get(i).elements()) + "\n  java " + Arrays.toString(want[i]) + "\n  rust " + Arrays.toString(got[i]));
        }
        System.out.printf("%-4s rates by %s: %,d orbits (%,d refused, %,d without effect), %,d values differ%n", bad == 0 ? "PASS" : "FAIL", name, n, none, zero, bad);
        bad += conversions(ctx, set, name, models, jobs.subList(0, usual / 4));
        return bad + propagations(ctx, set, name, models, Math.max(3, usual / 50), r, date);
    }

    /** Up to an end so close after a step that the last one is as short as a rounding error. */
    static long shortEnds(RustContext ctx, Settings set, String name, Function<Job, List<DSSTForceModel>> models, int n, SplittableRandom r, AbsoluteDate date) {
        long bad = 0, tiny = 0;
        for (int i = 0; i < n; i++) {
            Settings s = set.elements(i % 2 == 0 ? PropagationType.MEAN : PropagationType.OSCULATING, i % 5 == 4 ? PropagationType.MEAN : PropagationType.OSCULATING);
            Mean m = random(r, date.shiftedBy(1e6 * r.nextDouble()));
            double[][] tolerances = ToleranceProvider.getDefaultToleranceProvider(0.1).getTolerances(orbit(m), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN);
            double span = (i % 3 == 0 ? -1 : 1) * 20 * 86400;
            Job job = job(r, m, span, tolerances, name);
            List<Double> steps = new ArrayList<>();
            double[] want;
            try {
                orekit(s, models, job, steps);
                double end = steps.get(r.nextInt(Math.max(1, steps.size() - 1)));
                job = new Job(m, m.date().shiftedBy(end + r.nextInt(1, 4) * Math.copySign(Math.ulp(end), span)), tolerances, job.area(), job.reflection(), job.dragArea(), job.dragCoefficient());
                steps.clear();
                want = elements(orekit(s, models, job, steps));
                if (steps.size() > 1 && Math.abs(steps.getLast() - steps.get(steps.size() - 2)) < 1e-6) tiny++;
            } catch (RuntimeException e) { Arrays.fill(want = new double[6], Double.NaN); }
            double[] got = RustMeanElements.propagate(ctx, s, List.of(job), List.of()).last()[0];
            boolean same = true;
            for (int k = 0; k < 6; k++) if (!MathParity.same(want[k], got[k])) { bad++; same = false; }
            if (!same) System.out.println("  " + Arrays.toString(m.elements()) + "\n  java " + Arrays.toString(want) + "\n  rust " + Arrays.toString(got));
        }
        System.out.printf("%-4s ends just after a step with %s: %,d orbits, %,d with a last step below 1e-6 s, %,d values differ%n", bad == 0 ? "PASS" : "FAIL", name, n, tiny, bad);
        return bad;
    }

    /** The orbit at the end, and the ends of the steps in seconds after the start. */
    static Orbit orekit(Settings s, Function<Job, List<DSSTForceModel>> models, Job j, List<Double> steps) {
        var p = new DSSTPropagator(new DormandPrince853Integrator(s.minStep(), s.maxStep(), j.tolerances()[0], j.tolerances()[1]), s.wanted());
        for (var m : models.apply(j)) p.addForceModel(m);
        p.setInitialState(new SpacecraftState(orbit(j.start())).withMass(j.start().mass()), s.given());
        p.setStepHandler((OrekitStepInterpolator step) -> steps.add(step.getCurrentState().getDate().durationFrom(j.start().date())));
        return p.propagate(j.end()).getOrbit();
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 300;
        // a title has spaces
        String titles = String.join(" ", args).replaceFirst("\\S+ ?", "");
        boolean compared = false;
        var data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame body = new Frame(GCRF, new ExactEarth(false), "exact ITRF");
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        long failures = 0;
        try (RustContext ctx = new RustContext(data);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, body);
            RustWeather weather = new RustWeather(ctx, Setup.weather(data));
            Atmosphere harris = new HarrisPriester(CelestialBodyFactory.getSun(), earth);
            Atmosphere msis = new NRLMSISE00(new CssiSpaceWeatherData(CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES), CelestialBodyFactory.getSun(), earth);
            for (String name : List.of("zonal 2", "zonal 6", "zonal 20", "J2 squared", "Moon", "Sun", "tesseral 4x4", "tesseral 8x8", "tesseral 20x20", "sunlight", "Harris-Priester drag", "NRLMSISE-00 drag", "all 8x8")) {
                if (args.length > 1 && Arrays.stream(titles.split(",")).noneMatch(name::contains)) continue;
                compared = true;
                var world = new World(date, body, earth, planets, weather, harris, msis);
                Function<Job, List<DSSTForceModel>> models = job -> world.models(name, job);
                Settings set = world.settings(name);
                failures += all(ctx, set, name, models, n, date);
                if (Set.of("zonal 6", "tesseral 4x4", "all 8x8").contains(name)) failures += shortEnds(ctx, set, name, models, Math.max(10, n / 15), Seeds.random(5 + name.hashCode()), date);
            }
        }
        if (!compared) throw new IllegalArgumentException("no title is one of " + titles);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
