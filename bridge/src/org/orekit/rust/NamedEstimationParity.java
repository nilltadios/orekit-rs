package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.gnss.AmbiguityDriver;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.propagation.SpacecraftState;
import org.orekit.rust.EstimationParity.*;
import org.orekit.rust.NamedWorld.*;
import org.orekit.rust.RustEstimation.*;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.rust.RustMeasurements.Kind;
import org.orekit.rust.SeveralEstimationParity.*;
import org.orekit.rust.SeveralEstimationParity.Case;
import org.orekit.rust.SeveralEstimationParity.Pair;
import org.orekit.rust.SeveralEstimationParity.Result;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ForceParity.uniform;
import static org.orekit.rust.MeasurementParity.*;

/**
 * Compares the orbits of one to three satellites and the parameters of clocks of any kind, places of stations, ambiguities and delays that are found from measurements with those that Orekit's BatchLSEstimator, KalmanEstimator, UnscentedKalmanEstimator and
 * RtsSmoother find, bit for bit. Rust gets the parameters by their names, some of them in common, with or without reference dates, and only some are looked for.
 */
public final class NamedEstimationParity {
    static OneAxisEllipsoid ground;
    static Scene scene;

    /** What is known of all parameters with one name: the true value, the first guess, the reference value and scale, limits, a reference date or null, and whether to look for them. */
    record Known(double truth, double guess, double reference, double scale, double least, double most, AbsoluteDate date, boolean wanted) { }

    /** One measurement, what it saw, and its limit for outliers. */
    record Look(How how, double[] value, double[] sigma, double[] weight, Outlier outlier) { }

    /** Always the same participants, and the measurements made of them, which draw no random numbers. */
    /** @param phases whether only ambiguities are to be found, and all of them */
    record Setting(long seed, NamedWorld.Plan plan, AbsoluteDate middle, double span, Map<String, Known> known, boolean phases) {
        NamedWorld world(ParametersParity.Kinds kinds, List<Look> looks, boolean truth) {
            var w = new NamedWorld(Seeds.random(seed), kinds, plan, c -> { c.around = middle; c.width = 1.5 * span; c.step = 5; c.gaps = false; });
            for (Look l : looks) {
                Seen s = w.measure(l.how, l.value, l.sigma, l.weight);
                if (l.outlier != null && !truth) EstimationParity.addFilter(s.java(), l.outlier);
            }
            for (var e : w.list()) {
                ParameterDriver d = e.getKey();
                Place at = e.getValue();
                Known k = known.computeIfAbsent(d.getName(), name -> draw(d));
                if (!truth) {
                    w.scale(d, at, k.scale);
                    w.reference(d, at, k.reference);
                    if (k.least > d.getMinValue()) w.least(d, at, k.least);
                    if (k.most < d.getMaxValue()) w.most(d, at, k.most);
                }
                w.set(d, at, truth ? k.truth : k.guess);
                w.select(d, at, k.wanted && !truth);
                // parameters of the same name have the date of one of them, or none
                w.date(d, at, truth && k.date == null ? middle : k.date);
            }
            return w;
        }

        private Known draw(ParameterDriver d) {
            String name = d.getName();
            var r = Seeds.random(31 * seed + name.hashCode());
            boolean angle = EstimationParity.ofEarth(name), offset = name.contains("-offset-") && !angle, ambiguity = name.startsWith("ambiguity"), delay = name.startsWith("zenith") || name.startsWith("content");
            int term = name.endsWith("bias") || name.equals("a0") ? 0 : name.endsWith("drift") ? 1 : name.endsWith("acceleration") ? 2 : 3;
            double truth = ambiguity ? Math.rint(uniform(r, -1e6, 1e6)) : offset ? uniform(r, -50, 50) : angle ? (r.nextBoolean() ? 0 : uniform(r, -1, 1) * (name.contains("drift") ? 1e-10 : 1e-5))
                : !delay && d.getValue() == 0 && r.nextInt(4) > 0 ? uniform(r, -1, 1) * Math.pow(10, -3 - 5 * term) : d.getValue();
            double usual = ambiguity ? 10 : offset ? 1 : angle ? d.getScale() : delay ? 0.1 : Math.pow(10, -7 - 4 * term);
            // a constant offset has no derivatives, so that a fit finds nothing then
            double often = angle ? 0.02 : name.equals("a0") ? 0.02 : ambiguity ? 0.5 : offset ? 0.1 : delay ? 0.3 : List.of(0.4, 0.2, 0.05, 0.03).get(term);
            boolean wanted = phases ? ambiguity : r.nextDouble() < often, limited = wanted && !phases && r.nextInt(6) == 0;
            double guess = wanted && !delay ? truth + 3 * usual * uniform(r, -0.5, 0.5) : truth;
            return new Known(truth, guess, r.nextInt(3) == 0 && !delay ? 0 : guess, r.nextInt(4) == 0 ? d.getScale() : usual, limited ? guess - usual * r.nextDouble() : Double.NEGATIVE_INFINITY, limited ? guess + usual * r.nextDouble() : Double.POSITIVE_INFINITY,
                r.nextInt(4) == 0 ? null : middle.shiftedBy(uniform(r, -1, 1) * span), wanted);
        }
    }

    /** All that a comparison needs, for the filters and for the fit, each with the parameters that Rust has. */
    record Both(Case filters, Case fit, RustNamed first, RustNamed second, Setting setting, List<Look> looks, double error, String wrong) implements AutoCloseable {
        @Override public void close() { first.close(); second.close(); }

        void show() {
            var w = setting.world(new ParametersParity.Kinds(), looks, false);
            for (Craft c : fit.crafts()) System.out.printf("  from %s%n", c.guess().getDate());
            setting.known.forEach((name, k) -> System.out.println("  " + name + " " + k));
            for (var p : w.participants) System.out.println("  " + p.getName() + " with " + switch (p) { case ObservableSatellite s -> s.getClockModel(); case ObserverSatellite s -> s.getClockModel(); case GroundStation s -> s.getClockModel(); default -> null; });
            for (Look l : looks) System.out.printf("  %s sees %s, sigma %s, %s, %s%n", l.how, Arrays.toString(l.value), Arrays.toString(l.sigma), l.outlier, drivers(w).stream().filter(ParameterDriver::isSelected).count());
            System.out.printf("  %s, errors apart: %s%n", fit.method(), fit.separate() != null);
        }
    }

    /** Of L1, L5, and what a wide lane, a narrow lane and a combination without the first effect of the ionosphere have. */
    static final double[] WAVELENGTHS = {0.19, 0.25, 0.7514, 0.10890, 0.006};

    static How how(SplittableRandom r, int n, AbsoluteDate date, int phases) {
        int type = phases > 0 ? List.of(Kind.PHASE.ordinal(), Kind.PHASE.ordinal(), Kind.ONE_WAY_PHASE.ordinal(), 15, n > 1 ? 18 : 15).get(r.nextInt(5)) : n > 1 ? r.nextInt(20) : r.nextInt(16);
        Kind kind = type < 13 ? Kind.values()[type] : null;
        Link link = type < 13 ? null : type == 19 ? Link.RANGE : Link.values()[(type - 13) % 3];
        Way way = type < 13 ? null : type == 19 ? Way.TWO : type > 15 ? Way.ONE : Way.KNOWN;
        int of = r.nextInt(n), from = way == Way.KNOWN ? r.nextInt(2) : r.nextInt(3);
        int second = link == null ? (from + 1 + r.nextInt(2)) % 3 : way == Way.KNOWN ? of : (of + 1 + r.nextInt(n - 1)) % n;
        List<CorrectionParity.Sort> sorts = new ArrayList<>(List.of(CorrectionParity.Sort.values()));
        Collections.shuffle(sorts, new Random(r.nextLong()));
        return new How(kind, link, way, r.nextBoolean(), of, from, second, phases > 0 ? WAVELENGTHS[r.nextInt(phases)] : 0.19, date, sorts.subList(0, r.nextInt(3) > 0 ? 0 : r.nextInt(1, 4)), r.nextLong());
    }

    static double[] sigma(SplittableRandom r, How h) {
        double noise = Math.pow(10, -2 * r.nextDouble()), x = 20 * noise, y = 0.02 * noise, c = Constants.SPEED_OF_LIGHT;
        if (h.link() != null) return new double[] {h.link() == Link.RANGE ? x : h.link() == Link.RANGE_RATE ? y : x / h.wavelength()};
        if (h.kind() == null) return r.nextBoolean() ? new double[] {x, x, x} : new double[] {x, x, x, y, y, y};
        return switch (h.kind()) {
            case AZIMUTH_ELEVATION, RA_DEC -> new double[] {1e-4 * noise, 2e-4 * noise};
            case RANGE_RATE, BISTATIC_RANGE_RATE, ONE_WAY_RANGE_RATE -> new double[] {y};
            case ARRIVAL_TIME -> new double[] {x / c};
            case ARRIVAL_FREQUENCY -> new double[] {y / c * NamedWorld.FREQUENCY};
            case PHASE, ONE_WAY_PHASE -> new double[] {x / h.wavelength()};
            default -> new double[] {x};
        };
    }

    static List<ParameterDriver> drivers(NamedWorld w) { return w.seen().stream().flatMap(s -> s.java().getParametersDrivers().stream()).toList(); }

    static Both make(long seed, int i, AbsoluteDate start, boolean phases, ParametersParity.Kinds kinds) {
        SplittableRandom r = Seeds.random(seed);
        int n = i % 2 == 0 ? 1 : 2 + r.nextInt(2);
        double span = 3600 * (1 + 2 * r.nextDouble()), side = i % 3 == 0 ? 0 : i % 3 == 1 ? -1 : -r.nextDouble();
        AbsoluteDate middle = start.shiftedBy(1e6 * r.nextDouble());
        List<CartesianOrbit> truths = Stream.generate(() -> new CartesianOrbit(PropagationParity.orbit(r, middle, MU))).limit(n).toList();
        CartesianOrbit seen = (CartesianOrbit) truths.getFirst().shiftedBy(span * (side + 0.5));
        var below = ground.transform(seen.getPosition(), GCRF, seen.getDate());
        List<GeodeticPoint> points = Stream.generate(() -> new GeodeticPoint(FastMath.clamp(below.getLatitude() + uniform(r, -0.3, 0.3), -1.5, 1.5), below.getLongitude() + uniform(r, -0.3, 0.3), uniform(r, 0, 3000))).limit(3).toList();
        List<List<Moving>> moves = points.stream().map(p -> Moving.some(r, p, middle)).toList();
        List<CartesianOrbit> others = Stream.generate(() -> new CartesianOrbit(PropagationParity.orbit(r, middle, MU))).limit(2).toList();
        var setting = new Setting(r.nextLong(), new NamedWorld.Plan(ground, n, points, moves, others), middle, span, new HashMap<>(), phases);

        // plans, of which those are left out that Orekit cannot make, with the parameters that they look for
        int count = i % 10 == 9 && !phases ? 4 : (phases ? 25 : 14) * n + r.nextInt(12 * n);
        List<Look> looks = new ArrayList<>();
        NamedWorld who = setting.world(new ParametersParity.Kinds(), List.of(), false);
        double[] when = r.doubles(count).toArray();
        if (i % 5 != 1) Arrays.sort(when);
        for (int k = 0; k < count; k++) {
            AbsoluteDate date = k > 0 && r.nextInt(5) == 0 ? looks.isEmpty() ? middle : looks.getLast().how.date() : middle.shiftedBy(span * (side + when[k]));
            How h = how(r, n, date, !phases ? 0 : i % 4 == 0 ? WAVELENGTHS.length : 2);
            // positions show the orbits, but Orekit fails for them if the clock of the satellite is to be found (F195 in docs/UPSTREAM-FINDINGS.md)
            if (r.nextInt(phases ? 2 : 4) == 0 && who.participants.get(h.of()).getParametersDrivers().stream().noneMatch(ParameterDriver::isSelected)) h = new How(null, null, null, false, h.of(), 0, 0, 0, date, List.of(), 0);
            double[] sigma = Arrays.stream(sigma(r, h)).map(s -> phases ? 1e-3 * s : s).toArray(), weight = r.doubles(sigma.length, 0.1, 3).toArray();
            if (h.kind() == null && h.link() == null) Arrays.fill(weight, weight[0]);
            var look = new Look(h, new double[sigma.length], sigma, weight, r.nextInt(12) > 0 ? null : new Outlier(r.nextInt(6), 0.5 + 3 * r.nextDouble(), r.nextBoolean()));
            var m = setting.world(new ParametersParity.Kinds(), List.of(look), false).seen().getFirst().java();
            // where two different parameters have the same name, Orekit fails or changes only one of them (F278 in docs/UPSTREAM-FINDINGS.md)
            if (!h.shares() && NamedMeasurementParity.confuses(m)) { kinds.count("left out as Orekit confuses parameters", true); continue; }
            var truth = setting.world(new ParametersParity.Kinds(), List.of(look), true).seen().getFirst().java();
            double[] value;
            var states = (h.link() != null && h.way() != Way.KNOWN ? List.of(h.of(), h.second()) : List.of(h.of())).stream().map(s -> new SpacecraftState((CartesianOrbit) truths.get(s).shiftedBy(date.durationFrom(middle)))).toArray(SpacecraftState[]::new);
            try { value = truth.estimateWithoutDerivatives(0, 0, states).getEstimatedValue(); } catch (OrekitException | MathRuntimeException e) { continue; }
            // Orekit refuses these only when it looks for derivatives
            try { var e = setting.world(new ParametersParity.Kinds(), List.of(look), true).seen().getFirst().java(); e.estimate(0, 0, states); } catch (OrekitException | MathRuntimeException | IllegalArgumentException e) { kinds.count("left out as Orekit has no derivatives", true); continue; }
            for (int j = 0; j < value.length; j++) look.value[j] = value[j] + sigma[j] * (r.nextDouble() + r.nextDouble() - 1);
            looks.add(look);
        }
        if (looks.isEmpty()) return null;

        double error = Math.pow(10, (phases ? 1 : 2.5) * r.nextDouble());
        List<Craft> crafts = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            CartesianOrbit at = i % 4 > 1 ? (CartesianOrbit) truths.get(k).shiftedBy(1000 * r.nextDouble()) : truths.get(k);
            PVCoordinates pv = at.getPVCoordinates();
            var guess = new CartesianOrbit(new PVCoordinates(new Vector3D(1, pv.getPosition(), error, SeveralEstimationParity.box(r)), new Vector3D(1, pv.getVelocity(), error / 1000, SeveralEstimationParity.box(r))), GCRF, at.getDate(), MU);
            crafts.add(new Craft(scene, 0, 0, "", false, guess, 100 + 1000 * r.nextDouble(), Math.pow(10, 2 * r.nextDouble()), (r.nextBoolean() ? 0.01 : 1) * (phases ? 1e-4 : 1), new int[0], List.of(), List.of(), List.of(), new int[0]));
        }
        return both(r, i, setting, looks, crafts, error, kinds);
    }

    /** What both sides get, joined as each estimator does it. */
    static Both both(SplittableRandom r, int i, Setting setting, List<Look> looks, List<Craft> crafts, double error, ParametersParity.Kinds kinds) {
        int n = crafts.size();
        AbsoluteDate first = crafts.getFirst().guess().getDate();
        NamedWorld fit = setting.world(kinds, looks, false), filter = setting.world(new ParametersParity.Kinds(), looks, false);
        var joined = new ParameterDriversList();
        for (ParameterDriver d : drivers(fit)) joined.add(d);
        for (var d : joined.getDrivers()) if (d.getReferenceDate() == null) d.setReferenceDate(first);
        joined.filter(true);
        joined.sort();
        List<String> names = joined.getDrivers().stream().map(ParameterDriver::getName).toList();
        if (names.size() > 26) return null;
        // a filter gets only those that are looked for, and gives the others a date when it needs them
        var places = filter.all();
        var chosen = new ParameterDriversList();
        List<ParameterDriver> wanted = drivers(filter).stream().filter(ParameterDriver::isSelected).toList();
        for (ParameterDriver d : wanted) chosen.add(d);
        List<Object> sought = new ArrayList<>();
        List<ParameterDriver> each = wanted.stream().sorted(Comparator.comparing(ParameterDriver::getName)).distinct().toList();
        for (ParameterDriver d : each) sought.addAll(List.of(places.get(d).participant(), places.get(d).place()));
        for (var d : chosen.getDrivers()) if (d.getReferenceDate() == null) d.setReferenceDate(first);
        chosen.sort();
        List<AbsoluteDate> before = new ArrayList<>();
        for (int k = 0; k < looks.size(); k++) {
            before.add(k == 0 ? first : looks.get(k - 1).how.date());
            for (var d : filter.seen().get(k).java().getParametersDrivers()) if (d.getReferenceDate() == null) d.setReferenceDate(before.getLast());
        }
        // written before the lists were made, as they change the drivers only and not what was written
        var one = new RustNamed(fit.code(1, first));
        var two = new RustNamed(filter.code(Stream.of(Stream.of(2, first, each.size()), sought.stream(), before.stream()).flatMap(x -> x).toArray()));
        Told a = fit.compare(one.tell(), names, joined), b = filter.compare(two.tell(), names, chosen);
        String wrong = a.wrong() != null ? "fit: " + a.wrong() : b.wrong() != null ? "filter: " + b.wrong() : null;
        if (wrong != null) return new Both(null, null, one, two, setting, looks, error, wrong);

        double[][] shown = joined.getDrivers().stream().map(d -> new double[] {d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue(), d.getNormalizedValue()}).toArray(double[][]::new);
        BiFunction<NamedWorld, RustNamed, List<Observation>> rust = (w, named) -> IntStream.range(0, looks.size()).mapToObj(k -> {
            Look l = looks.get(k);
            return w.rust(k, named, (w == fit ? a : b).found()[k], names, l.value, l.sigma, l.weight, l.outlier);
        }).toList();
        List<Group> groups = looks.stream().map(l -> {
            boolean pair = l.how.link() != null && l.how.way() != Way.KNOWN;
            return new Group(List.of(new Part(l.how.of(), null, new Pair(l.how.link(), false, l.how.date(), pair ? l.how.second() : l.how.of(), List.of(), 0, l.value, l.sigma, l.weight, null), l.outlier)), false, l.outlier);
        }).toList();
        Function<Boolean, List<ObservedMeasurement<?>>> java = whole -> {
            var w = setting.world(new ParametersParity.Kinds(), looks, false);
            var all = w.seen().stream().<ObservedMeasurement<?>>map(Seen::java).toList();
            var worlds = IntStream.range(0, n).mapToObj(k -> new World((ObservableSatellite) w.participants.get(k), null, null, null, null, null)).toList();
            List<ObservedMeasurement<?>> out = new ArrayList<>();
            for (int k = 0; k < all.size(); k++) {
                var m = all.get(k);
                if (!looks.get(k).how.shares() && !whole) NamedMeasurementParity.leaveLast(m);
                if (whole && groups.get(k).fails()) {
                    m = new Whole(m, worlds);
                    if (looks.get(k).outlier != null) EstimationParity.addFilter(m, looks.get(k).outlier);
                }
                out.add(m);
            }
            return out;
        };
        double[] errors = Arrays.stream(shown).mapToDouble(x -> 3 * x[1]).toArray();
        for (int k = 0; k < errors.length; k++) errors[k] = Math.min(errors[k], 30 * usual(names.get(k)));
        boolean separate = !names.isEmpty() && r.nextInt(3) == 0;
        List<Errors> all = crafts.stream().map(c -> SeveralEstimationParity.errors(r, SeveralEstimationParity.sigma(c, error, separate ? new double[0] : errors), r.nextInt(3) == 0, true)).toList();
        Errors apart = separate ? SeveralEstimationParity.errors(r, errors, r.nextInt(3) == 0, false) : null;
        Method method = r.nextInt(6) == 0 ? Method.GAUSS_NEWTON : Method.LEVENBERG_MARQUARDT;
        Spread spread = r.nextBoolean() ? new Spread(0, 0, 2 * r.nextInt(2) * r.nextDouble()) : new Spread(r.nextBoolean() ? 0.5 : 0.1 + 0.9 * r.nextDouble(), 2, r.nextInt(2) * r.nextDouble());

        kinds.count("one satellite", n == 1);
        kinds.count("several satellites", n > 1);
        kinds.count("nothing but orbits", names.isEmpty());
        kinds.count("parameters joined by name", joined.getDrivers().stream().anyMatch(d -> d.getRawDrivers().size() > 1));
        kinds.count("shared within a measurement", drivers(fit).size() > 0 && fit.seen().stream().anyMatch(s -> NamedMeasurementParity.shares(s.java())));
        for (var s : fit.seen()) for (ParameterDriver d : s.java().getParametersDrivers()) if (d.isSelected()) {
            kinds.count(d instanceof AmbiguityDriver ? "ambiguity" : d.getName().equals("a0") ? "constant offset" : d.getName().contains("-clock-") ? "clock term" : d.getName().contains("-offset-") ? "place of a station or the Earth" : "another");
        }
        return new Both(new Case(crafts, groups, java, rust.apply(filter, two), shown, all, apart, method, i % 4 == 0 ? 1e-3 : 0.1, spread),
            new Case(crafts, groups, java, rust.apply(fit, one), shown, all, apart, method, i % 4 == 0 ? 1e-3 : 0.1, spread), one, two, setting, looks, error, null);
    }

    private static double usual(String name) {
        return name.startsWith("ambiguity") ? 10 : name.contains("-offset-") || name.startsWith("zenith") || name.startsWith("content") ? 1 : EstimationParity.ofEarth(name) ? 1e-6 : name.endsWith("bias") || name.equals("a0") ? 1e-7 : name.endsWith("drift") ? 1e-11 : 1e-15;
    }

    static void open(Path data, AbsoluteDate start) throws Exception {
        ground = earth();
        // the terms of a clock can put a reception years away, where Orekit has the tides too
        Moving.open(data, ground, new AbsoluteDate(1955, 1, 1, TimeScalesFactory.getUTC()), new AbsoluteDate(2045, 1, 1, TimeScalesFactory.getUTC()));
        var planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), start.shiftedBy(-90 * 86400), start.shiftedBy(90 * 86400));
        scene = new Scene("two-body", ground, null, MU, new RustPropagation.Settings(null, planets, Set.of(), false, null, 4, MU, Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 300, false, 1));
    }

    /** The number of cases, and perhaps the only one of them to run. */
    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200, only = args.length > 1 ? Integer.parseInt(args[1]) : -1;
        var kinds = new ParametersParity.Kinds("one satellite", "several satellites", "nothing but orbits", "parameters joined by name", "shared within a measurement", "ambiguity", "constant offset", "clock term", "place of a station or the Earth", "a clock of several",
            "the usual clock", "constant", "polynomial", "more than three terms", "samples", "one after the other", "sum", "difference");
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        long[][] sum = new long[4][4];
        long bad = 0;
        try (RustContext ctx = new RustContext(data)) {
            open(data, start);
            var results = IntStream.range(0, cases).parallel().filter(i -> only < 0 || i == only).mapToObj(i -> {
                for (long seed = 0; ; seed++) {
                    var own = new ParametersParity.Kinds();
                    try (Both b = make(1000L * i + seed, i, start, false, own)) {
                        if (b == null) continue;
                        synchronized (kinds) { kinds.add(own); }
                        if (b.wrong != null) return new Result(new long[][] {{0, 1, 0, 0}, new long[4], new long[4], new long[4]}, 0, "  case " + i + ": " + b.wrong + "\n");
                        if (only >= 0) b.show();
                        return SeveralEstimationParity.compared(ctx, b.filters, b.fit, i);
                    } catch (OrekitException e) { if (seed > 50) throw e; }
                }
            }).toList();
            int iterations = 0;
            Map<Integer, Integer> why = new TreeMap<>();
            for (Result x : results) {
                System.out.print(x.text());
                if (x.iterations() < 0) why.merge(x.iterations(), 1, Integer::sum); else iterations += x.iterations();
                for (int k = 0; k < 4; k++) for (int j = 0; j < 4; j++) sum[k][j] += x.counts()[k][j];
            }
            for (int k = 0; k < 4; k++) System.out.printf("%-4s %s with named parameters: %d cases, %,d values, %,d differ (Orekit throws in %d, %,d values are missing)%n", sum[k][1] == 0 ? "PASS" : "FAIL", SeveralEstimationParity.WAYS[k], results.size(), sum[k][0], sum[k][1], sum[k][3], sum[k][2]);
            System.out.printf("%d iterations of the fits, no result in %s%n", iterations, why);
            bad = Arrays.stream(sum).mapToLong(s -> s[1]).sum();
            Moving.close();
        }
        boolean all = cases < 200 || only >= 0 || kinds.all();
        System.out.println((all ? "PASS" : "FAIL") + " kinds of cases: " + kinds);
        System.out.println(bad == 0 && all ? "ALL BIT-IDENTICAL" : bad + " VALUES DIFFER");
        System.exit(bad == 0 && all ? 0 : 1);
    }
}
