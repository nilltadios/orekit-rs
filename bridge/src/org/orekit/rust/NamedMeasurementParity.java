package org.orekit.rust;

import java.lang.reflect.Field;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.estimation.measurements.*;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.propagation.SpacecraftState;
import org.orekit.rust.NamedWorld.*;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ForceParity.uniform;
import static org.orekit.rust.MeasurementParity.*;

/**
 * Compares measurements of stations and satellites that have any clock models, some of them in common, with Orekit, bit for bit: all parameters with their names and order, the values, and the derivatives by the state and by each parameter that is selected.
 * With these are all kinds of measurements, with corrections or without them.
 */
public final class NamedMeasurementParity {
    private static OneAxisEllipsoid ground;

    /**
     * Orekit has an index for each parameter, but as many as there are names, so most measurements end in an exception if two participants look for the same clock (F278 in docs/UPSTREAM-FINDINGS.md). This leaves only the last one of each name in the list
     * of a measurement, so that they work.
     */
    @SuppressWarnings("unchecked")
    static void leaveLast(ObservedMeasurement<?> m) {
        try {
            Field field = AbstractMeasurement.class.getDeclaredField("supportedParameters");
            field.setAccessible(true);
            var all = (List<ParameterDriver>) field.get(m);
            Set<String> seen = new HashSet<>();
            for (int k = all.size() - 1; k >= 0; k--) if (all.get(k).isSelected() && !seen.add(all.get(k).getName())) all.remove(k);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** Whether two different parameters that are looked for have the same name. */
    static boolean confuses(ObservedMeasurement<?> m) {
        Map<String, ParameterDriver> seen = new HashMap<>();
        return m.getParametersDrivers().stream().filter(ParameterDriver::isSelected).anyMatch(d -> seen.putIfAbsent(d.getName(), d) instanceof ParameterDriver other && other != d);
    }

    static boolean shares(ObservedMeasurement<?> m) {
        List<String> names = m.getParametersDrivers().stream().filter(ParameterDriver::isSelected).map(ParameterDriver::getName).toList();
        return names.stream().distinct().count() < names.size();
    }

    /** What a case adds to the sums. */
    record Done(int values, int bad, int without, int withoutDerivatives, int measurements) { }

    static Done one(RustContext ctx, long seed, int i, ParametersParity.Kinds kinds, boolean show) {
        SplittableRandom r = Seeds.random(seed);
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC()).shiftedBy(1e7 * r.nextDouble());
        List<CartesianOrbit> orbits = IntStream.range(0, 3).mapToObj(k -> orbit(r, r.nextInt(100), date.shiftedBy(uniform(r, -100, 100)))).toList();
        var below = ground.transform(orbits.getFirst().getPosition(), GCRF, orbits.getFirst().getDate());
        boolean above = r.nextInt(4) > 0;
        List<GeodeticPoint> points = Stream.generate(() -> above ? new GeodeticPoint(FastMath.clamp(below.getLatitude() + uniform(r, -0.2, 0.2), -1.5, 1.5), below.getLongitude() + uniform(r, -0.2, 0.2), uniform(r, 0, 3000))
            : new GeodeticPoint(Math.asin(uniform(r, -1, 1)), uniform(r, -3, 3), uniform(r, 0, 3000))).limit(2).toList();
        List<List<Moving>> moves = points.stream().map(p -> Moving.some(r, p, date)).toList();
        NamedWorld w;
        try { w = new NamedWorld(r, kinds, new Plan(ground, 2, points, moves, orbits.subList(2, 3)), c -> c.around = date); } catch (OrekitException e) { return null; }

        // measurements that share some of those who take part
        List<How> how = new ArrayList<>();
        int n = 1 + r.nextInt(4);
        for (int k = 0; k < n; k++) {
            int type = r.nextInt(20);
            Kind kind = type < 13 ? Kind.values()[type] : null;
            Link link = type < 13 ? null : Link.values()[(type - 13) % 3];
            Way way = type < 13 ? null : type > 18 ? Way.TWO : type > 15 ? Way.KNOWN : Way.ONE;
            if (way == Way.TWO) link = Link.RANGE;
            int of = r.nextInt(2), from = way == Way.KNOWN ? 0 : r.nextInt(2);
            List<CorrectionParity.Sort> sorts = new ArrayList<>(List.of(CorrectionParity.Sort.values()));
            Collections.shuffle(sorts, new Random(r.nextLong()));
            how.add(new How(kind, link, way, r.nextBoolean(), of, from, link != null ? 1 - of : 1 - from, r.nextBoolean() ? 0.19 : 0.25, date.shiftedBy(uniform(r, -300, 300)), sorts.subList(0, r.nextInt(3) > 0 ? 0 : r.nextInt(1, 4)), r.nextLong()));
        }
        for (How h : how) {
            int width = h.kind() == Kind.AZIMUTH_ELEVATION || h.kind() == Kind.RA_DEC ? 2 : 1;
            double[] ones = new double[width];
            Arrays.fill(ones, 1);
            w.measure(h, new double[width], ones, ones);
        }
        // parameters that nobody asks for count too; Orekit's estimators give all of the same name one value and a reference date
        boolean joined = r.nextInt(4) > 0;
        double often = List.of(0.0, 0.1, 0.3, 0.6).get(r.nextInt(4));
        Set<String> chosen = new HashSet<>();
        for (var e : w.list()) {
            ParameterDriver d = e.getKey();
            String name = d.getName();
            boolean angle = EstimationParity.ofEarth(name), clock = name.contains("-clock-") || name.equals("a0"), usual = clock && d.getReferenceDate() == null && d.getValue() == 0;
            if (usual && r.nextInt(8) > 0) w.set(d, e.getValue(), w.clocks.term(name.endsWith("bias") ? 0 : name.endsWith("drift") ? 1 : 2));
            if (angle && r.nextBoolean()) w.set(d, e.getValue(), uniform(r, -1, 1) * (name.contains("offset") ? 1e-5 : 1e-10));
            if (name.contains("-offset-") && !angle) w.set(d, e.getValue(), uniform(r, -100, 100));
            if (name.startsWith("ambiguity")) w.set(d, e.getValue(), Math.rint(uniform(r, -1e6, 1e6)));
            // a clock that counts from another century would move the signals to dates without data
            boolean far = d.getReferenceDate() != null && Math.abs(d.getReferenceDate().durationFrom(date)) > 1e6;
            if (far || d.getReferenceDate() == null && (!joined && angle || r.nextInt(12) > 0)) w.date(d, e.getValue(), date.shiftedBy(uniform(r, -1000, 1000)));
            // the shift of the Earth and more numbers than fit into one measurement are for other comparisons
            if (r.nextDouble() < (angle ? often / 6 : name.contains("-offset-") ? often / 2 : often) && chosen.size() < 24) { w.select(d, e.getValue(), true); chosen.add(name); }
        }
        // without a list, those of the same name would be different, which the numbers of an orbit determination never are
        if (!joined) {
            Map<String, Double> last = new HashMap<>();
            for (var e : w.list()) last.put(e.getKey().getName(), e.getKey().getValue());
            for (var e : w.list()) if (chosen.contains(e.getKey().getName())) {
                w.set(e.getKey(), e.getValue(), last.get(e.getKey().getName()));
                w.select(e.getKey(), e.getValue(), true);
            }
        }
        // corrections try values around those of a station, which stay between the limits of its parameters
        if (r.nextInt(3) == 0) {
            Map<String, double[]> limits = new HashMap<>();
            for (var e : w.list()) {
                ParameterDriver d = e.getKey();
                boolean angle = EstimationParity.ofEarth(d.getName());
                if (!angle && !d.getName().contains("-offset-")) continue;
                // the same for all of a name, as an orbit determination has them
                double step = 20 * d.getScale();
                if (!limits.containsKey(d.getName())) limits.put(d.getName(), angle && r.nextBoolean() ? null : new double[] {d.getValue() - step * r.nextDouble(), d.getValue() + step * r.nextDouble()});
                double[] near = limits.get(d.getName());
                if (near == null) continue;
                w.least(d, e.getValue(), near[0]);
                w.most(d, e.getValue(), near[1]);
                kinds.count("limits near the value", true);
            }
        }
        List<ParameterDriver> all = w.seen().stream().flatMap(s -> s.java().getParametersDrivers().stream()).toList();
        ParameterDriversList list = null;
        List<String> names;
        if (joined) {
            list = new ParameterDriversList();
            for (ParameterDriver d : all) list.add(d);
            for (var d : list.getDrivers()) if (d.getReferenceDate() == null) d.setReferenceDate(date);
            list.filter(true);
            list.sort();
            names = list.getDrivers().stream().map(ParameterDriver::getName).toList();
        } else names = all.stream().filter(ParameterDriver::isSelected).map(ParameterDriver::getName).distinct().toList();
        double[] now = names.stream().mapToDouble(name -> all.stream().filter(d -> d.isSelected() && d.getName().equals(name)).findFirst().orElseThrow().getValue()).toArray();
        kinds.count(joined ? "joined by names" : "each by itself");
        kinds.count("nothing selected", names.isEmpty());

        int values = 0, bad = 0, without = 0, withoutDerivatives = 0;
        try (var named = new RustNamed(joined ? w.code(1, date) : w.code(0))) {
            Told told = w.compare(named.tell(), names, list);
            values += all.size();
            if (told.wrong() != null) { if (show) System.out.println("  case " + i + ": " + told.wrong()); return new Done(values, 1, 0, 0, n); }
            List<RustEstimation.Observation> rust = new ArrayList<>();
            List<List<TimeStampedPVCoordinates>> states = new ArrayList<>();
            for (int k = 0; k < n; k++) {
                int width = w.seen().get(k).java().getDimension();
                double[] zero = new double[width], ones = new double[width];
                Arrays.fill(ones, 1);
                rust.add(w.rust(k, named, told.found()[k], names, zero, ones, ones, null));
                How h = how.get(k);
                states.add((h.link() != null && h.way() != Way.KNOWN ? List.of(h.of(), h.second()) : List.of(h.of())).stream().map(o -> orbits.get(o).getPVCoordinates()).toList());
            }
            // orbit determination tries other values than those at first
            if (r.nextBoolean()) for (int q = 0; q < now.length; q++) {
                String name = names.get(q);
                double other = now[q] + uniform(r, -1, 1) * (name.startsWith("ambiguity") || name.contains("-offset-") && !EstimationParity.ofEarth(name) ? 10 : name.startsWith("zenith") || name.startsWith("content") ? 0.1 : name.endsWith("bias") ? 1e-6 : 1e-10);
                for (ParameterDriver d : all) if (d.getName().equals(name)) { d.setValue(other); now[q] = d.getValue(); }
            }
            List<RustNamed.Values> got = RustNamed.observe(ctx, ground, MU, rust, states, now);
            var reasons = new RustErrors.Reasons();
            for (int k = 0; k < n; k++) {
                How h = how.get(k);
                ObservedMeasurement<?> m = w.seen().get(k).java();
                String kind = h.link() != null ? "between satellites " + h.link() + " " + h.way() : h.kind().toString();
                boolean shares = shares(m);
                kinds.count(kind);
                kinds.count("parameters shared within " + (h.shares() ? "one that takes them" : "one that Orekit refuses"), shares);
                kinds.count("with corrections", !h.sorts().isEmpty());
                SpacecraftState[] s = states.get(k).stream().map(p -> new SpacecraftState(new CartesianOrbit(p, GCRF, MU))).toArray(SpacecraftState[]::new);
                int width = m.getDimension();
                double[] alone = null;
                try { alone = m.estimateWithoutDerivatives(0, 0, s).getEstimatedValue(); } catch (OrekitException | MathRuntimeException | NullPointerException e) { without++; reasons.add(k, e); }
                RustNamed.Values v = got.get(k);
                List<double[]> want = new ArrayList<>(), have = new ArrayList<>();
                want.add(alone); have.add(Arrays.copyOf(v.alone(), width));
                // corrections ask for the derivatives by the first one, which there is only if both are the same
                boolean incomparable = shares && !h.shares() && !h.sorts().isEmpty() && confuses(m);
                kinds.count("of the same name with corrections, which Orekit refuses in any case", incomparable);
                if (incomparable) continue;
                if (shares && !h.shares()) leaveLast(m);
                EstimatedMeasurement<?> e = null;
                RuntimeException refused = null;
                try { e = m.estimate(0, 0, s); } catch (OrekitException | MathRuntimeException | NullPointerException x) { withoutDerivatives++; reasons.add(n + k, x); if (alone != null) refused = x; }
                want.add(e == null ? null : e.getEstimatedValue()); have.add(Arrays.copyOf(v.value(), width));
                for (int o = 0; o < s.length; o++) for (int j = 0; j < width; j++) { want.add(e == null ? null : e.getStateDerivatives(o)[j]); have.add(v.byState()[o][j]); }
                List<ParameterDriver> own = m.getParametersDrivers();
                for (int q = 0; q < names.size(); q++) {
                    String name = names.get(q);
                    // an orbit determination takes the last one of each name
                    var d = own.stream().filter(x -> x.isSelected() && x.getName().equals(name)).reduce((x, y) -> y);
                    // there are none for a constant offset
                    want.add(e == null ? null : d.isEmpty() ? new double[width] : derivatives(e, d.get(), width));
                    have.add(Arrays.copyOf(v.byNumber()[q], width));
                    kinds.count("a constant offset that is selected", name.equals("a0") && d.isPresent());
                }
                for (int q = 0; q < want.size(); q++) for (int j = 0; j < have.get(q).length; j++) {
                    double a = want.get(q) == null ? Double.NaN : want.get(q)[j], b = have.get(q)[j];
                    values++;
                    if (MathParity.same(a, b)) continue;
                    if (bad == 0 && show && refused != null) refused.printStackTrace(System.out);
                    if (bad++ == 0 && show) System.out.printf("  case %d, %s%s%s, %s: want %s got %s%n", i, kind, h.twoWay() ? " (two-way)" : "", h.sorts().isEmpty() ? "" : " with " + h.sorts(),
                        (q == 0 ? "value " : q == 1 ? "value with derivatives " : q < want.size() - names.size() ? "by the state " : "by " + names.get(q - want.size() + names.size()) + " ") + j, a, b);
                }
            }
            bad += reasons.compare("case " + i, ctx);
        }
        return new Done(values, bad, without, withoutDerivatives, n);
    }

    private static double[] derivatives(EstimatedMeasurement<?> e, ParameterDriver d, int width) {
        try { return Arrays.copyOf(e.getParameterDerivatives(d), width); } catch (OrekitIllegalArgumentException x) { return new double[width]; }
    }

    /** The number of cases, and perhaps the only one of them to run. */
    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 12000, only = args.length > 1 ? Integer.parseInt(args[1]) : -1;
        var kinds = new ParametersParity.Kinds(Stream.concat(Arrays.stream(Kind.values()).map(Kind::toString), Stream.of("constant", "polynomial", "no terms", "more than three terms", "of a satellite", "samples", "one after the other", "sum", "difference", "parameters in common", "the usual clock", "a clock of several",
            "joined by names", "each by itself", "nothing selected", "limits near the value", "parameters shared within one that takes them", "parameters shared within one that Orekit refuses", "with corrections", "a constant offset that is selected",
            "between satellites RANGE ONE", "between satellites RANGE_RATE ONE", "between satellites PHASE ONE", "between satellites RANGE TWO", "between satellites RANGE KNOWN", "between satellites RANGE_RATE KNOWN", "between satellites PHASE KNOWN")).toArray(String[]::new));
        long[] seeds = Seeds.random(1301).longs(cases).toArray();
        List<Done> done;
        Path data = Setup.orekitData();
        ground = earth();
        try (RustContext ctx = new RustContext(data)) {
            AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
            // some clocks move the signals by years
            Moving.open(data, ground, new AbsoluteDate(1955, 1, 1, TimeScalesFactory.getUTC()), new AbsoluteDate(2045, 1, 1, TimeScalesFactory.getUTC()));
            var shown = new java.util.concurrent.atomic.AtomicInteger();
            done = IntStream.range(0, cases).parallel().filter(i -> only < 0 || i == only).mapToObj(i -> {
                var own = new ParametersParity.Kinds();
                Done d = one(ctx, seeds[i], i, own, shown.get() < 10);
                if (d != null) synchronized (kinds) { kinds.add(own); if (d.bad > 0) shown.incrementAndGet(); }
                return d;
            }).filter(Objects::nonNull).toList();
            Moving.close();
        }
        long bad = done.stream().mapToLong(Done::bad).sum();
        System.out.printf("%s measurements with any clocks, %,d cases with %,d measurements: %,d of %,d values differ (without a value %,d, without derivatives %,d)%n", bad == 0 ? "PASS" : "FAIL", done.size(),
            done.stream().mapToLong(Done::measurements).sum(), bad, done.stream().mapToLong(Done::values).sum(), done.stream().mapToLong(Done::without).sum(), done.stream().mapToLong(Done::withoutDerivatives).sum());
        boolean all = cases < 2000 || only >= 0 || kinds.all();
        System.out.println((all ? "PASS" : "FAIL") + " kinds of cases: " + kinds);
        System.out.println("  " + RustErrors.compared());
        System.out.println(bad == 0 && all ? "ALL BIT-IDENTICAL" : bad + " VALUES DIFFER");
        System.exit(bad == 0 && all ? 0 : 1);
    }
}
