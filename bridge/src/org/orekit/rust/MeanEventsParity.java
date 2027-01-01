package org.orekit.rust;

import java.lang.foreign.Arena;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.hipparchus.util.FastMath;
import org.orekit.attitudes.GroundPointing;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.integration.*;
import org.orekit.propagation.semianalytical.dsst.DSSTPropagator;
import org.orekit.rust.EventParity.*;
import org.orekit.rust.ImpulseParity.Tied;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.rust.RustMeanEvents.Beside;
import org.orekit.time.*;

/**
 * Compares mean elements with event detectors, impulses and other changes of the state, and with other equations beside them, with Orekit's DSST, bit for bit: events, states on the way and at the end.
 * Arguments: number of cases for each set of forces and, if wanted, parts of their names, separated by commas, and last of all, as in kind=footprint, one kind of detectors that all have then, or kind=none. With -Dcase=7 only that case, with Orekit's errors.
 */
public final class MeanEventsParity {
    static final List<String> FORCES = List.of("two bodies", "zonal 4", "J2 squared", "tesseral 4x4", "Moon", "Harris-Priester drag", "all 3x3");
    /** How many additional numbers there are, and with how many the equations change the mean elements too. */
    static final int OWN = 3;

    /** Made up. One of the numbers may grow until it is infinite, steadily or by a rate that is infinite now and then. */
    record Equations(boolean pushes, double growth, double bursts) {
        double[] rates(double[] y) {
            double[] rates = new double[7 + OWN];
            rates[7] = 1e-3 * y[0] * FastMath.sin(y[5]);
            rates[8] = 1e-6 * y[7] - 1e-5 * y[1] * y[8];
            if (growth != 0) rates[8] = growth * y[8];
            if (bursts != 0) rates[8] = FastMath.exp(bursts * FastMath.sin(y[5]));
            rates[9] = y[6] * y[4];
            if (pushes) { rates[0] = 1e-3 * y[2]; rates[1] = 1e-12 * y[9]; rates[5] = 1e-9 * y[4]; rates[6] = -3e-3; }
            return rates;
        }

        static Equations random(SplittableRandom r, boolean pushes, double span) {
            int kind = r.nextInt(6);
            return new Equations(pushes, kind == 0 ? r.nextDouble(700, 3000) / span : 0, kind == 1 ? r.nextDouble(709.8, 740) : 0);
        }
    }

    static double[] state(SpacecraftState s, boolean beside) {
        double[] own = beside ? s.getAdditionalState("own") : new double[0], y = Arrays.copyOf(MeanElementsParity.elements(s.getOrbit()), 7 + own.length);
        y[6] = s.getMass();
        System.arraycopy(own, 0, y, 7, own.length);
        return y;
    }

    record Added(Equations equations) implements AdditionalDerivativesProvider {
        @Override public String getName() { return "own"; }
        @Override public int getDimension() { return OWN; }
        @Override public CombinedDerivatives combinedDerivatives(SpacecraftState s) {
            double[] all = equations.rates(state(s, true));
            return new CombinedDerivatives(Arrays.copyOfRange(all, 7, 7 + OWN), equations.pushes ? Arrays.copyOf(all, 7) : null);
        }
    }

    static final class Count {
        long java, rust;
        long cases, events, changes, stops, failed, refused, endless, beside, bad;
        String first;
        synchronized void bad(String text) { if (bad++ == 0) first = text; if (EventParity.VERBOSE) System.out.println(text); }
    }

    static void one(Tools t, MeanElementsParity.World world, String name, String only, long seed, Count n, String title) throws Exception {
        SplittableRandom r = Seeds.random(seed);
        Mean start = MeanElementsParity.random(r, EventParity.epoch.shiftedBy(43200.25 * r.nextInt(3)));
        double span = (r.nextInt(3) == 0 ? -1 : 1) * (5000 + (r.nextInt(3) == 0 ? 400000 : 90000) * r.nextDouble());
        Job job = MeanElementsParity.job(r, start, span, ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : 10).getTolerances(MeanElementsParity.orbit(start), OrbitParamsType.EQUINOCTIAL, PositionAngleType.MEAN), name);
        var kinds = List.of(PropagationType.MEAN, PropagationType.OSCULATING);
        Settings set = world.settings(name).elements(kinds.get(r.nextInt(2)), kinds.get(r.nextInt(2))).grid(MeanElementsParity.grid(new SplittableRandom(seed ^ 77)));
        List<AbsoluteDate> dates = DoubleStream.concat(DoubleStream.of(0), r.doubles(5).sorted()).mapToObj(x -> start.date().shiftedBy(x * span)).toList();
        var seen = new Satellite(Motion.NUMERICAL, null, new KeplerianOrbit(MeanElementsParity.orbit(start)));
        Motion other = Motion.values()[r.nextInt(2)];
        var others = Stream.generate(() -> EventParity.satellite(r, other, seen, EventParity.epoch)).limit(2).toList();
        ImpulseParity.Laws law = ImpulseParity.law(r, EventParity.gcrf);
        List<String> usual = List.of("node", "apside", "altitude", "date", "dates", "latitude"), all = EventParity.common();
        boolean calm = r.nextInt(4) > 0;
        List<Tied> ties = new ArrayList<>();
        for (int i = r.nextInt(12) == 0 || "none".equals(only) ? 0 : 1 + r.nextInt(3); i > 0; i--) {
            String kind;
            do kind = only != null ? only : r.nextInt(3) > 0 ? usual.get(r.nextInt(usual.size())) : EventParity.pick(new World(r, seen, others, null, null, null, null, null), all); while (kind.equals("later or earlier"));
            ties.add(ImpulseParity.tied(r, EventParity.gcrf, calm ? 4 : 6, seen, others, start.date(), job.end(), kind, seen.orbit()));
            if (r.nextInt(5) == 0) { Tied a = ties.getLast(), b = ImpulseParity.tied(r, EventParity.gcrf, 4, seen, others, start.date(), job.end(), kind, seen.orbit()); ties.add(new Tied(a.kind(), a.asked(), b.effect(), b.how(), b.add(), b.mass(), b.isp(), b.cost(), b.law(), b.size())); }
        }
        boolean beside = r.nextInt(3) == 0, pushes = r.nextBoolean();
        double[] own = r.doubles(OWN).toArray();
        Equations equations = Equations.random(new SplittableRandom(~seed), pushes, span);
        String story = title + " with " + name + ", " + set.given() + " to " + set.wanted() + ", " + span + " s, " + law.rust() + (beside ? ", " + equations : "") + ": "
            + ties.stream().map(x -> x.kind() + " " + x.asked().response() + " -> " + List.of("nothing", "restart", "new state", "impulse").get(x.how())).toList();

        List<Event> log = new ArrayList<>();
        boolean[] stopped = {false};
        double[][] want = new double[7][];
        Throwable error = null, thrown = null;
        long begin = System.nanoTime();
        try {
            var p = new DSSTPropagator(new DormandPrince853Integrator(set.minStep(), set.maxStep(), job.tolerances()[0], job.tolerances()[1]), set.wanted(), new ImpulseParity.Patient(law.java(), new int[1], 60_000));
            for (var m : world.models(name, job)) p.addForceModel(m);
            MeanElementsParity.set(p, set.grid());
            var first = new SpacecraftState(MeanElementsParity.orbit(start)).withMass(start.mass());
            p.setInitialState(beside ? first.addAdditionalData("own", own) : first, set.given());
            if (beside) p.addAdditionalDerivativesProvider(new Added(equations));
            int[] changes = {0};
            for (int i = 0; i < ties.size(); i++) p.addEventDetector(ties.get(i).java(i, log, stopped, changes));
            p.getMultiplexer().add(step -> {
                double from, to;
                // Rust gives the step without these states, so it goes on without an orbit there, and fails later
                try { from = step.getPreviousState().getDate().durationFrom(start.date()); to = step.getCurrentState().getDate().durationFrom(start.date()); }
                catch (RuntimeException e) { throw new org.orekit.errors.OrekitException(org.orekit.errors.OrekitMessages.INTERNAL_ERROR, e.getMessage()); }
                for (int k = 0; k < 6; k++) {
                    double x = dates.get(k).durationFrom(start.date());
                    if (k == 0 ? from == 0 : span > 0 ? x > from && x <= to : x < from && x >= to) want[k] = state(step.getInterpolatedState(dates.get(k)), beside);
                }
            });
            SpacecraftState last = p.propagate(job.end());
            want[6] = state(last, beside);
            if (stopped[0]) log.add(new Event(0, log.getLast().detector(), last.getDate(), Change.STOPPED));
            synchronized (n) { n.changes += changes[0]; if (stopped[0]) n.stops++; }
        } catch (RuntimeException e) {
            if (EventParity.ONE >= 0) e.printStackTrace(System.out);
            error = ImpulseParity.cause(e);
            thrown = e;
        }
        long middle = System.nanoTime();
        String message = error == null ? null : String.valueOf(error.getMessage());
        boolean ground = law.java() instanceof GroundPointing && message != null && message.contains("larger than the maximum");
        synchronized (n) {
            if (error instanceof ImpulseParity.Endless) { n.endless++; return; }
            if (ground || error != null && ImpulseParity.attitude(error)) { n.refused++; return; }
            n.cases++;
            if (beside) n.beside++;
            if (error != null) n.failed++; else n.events += log.size();
        }

        RustMeanEvents.Outcome got;
        try (Arena arena = Arena.ofConfined(); var models = Models.of(t.ctx(), arena, others)) {
            Scene scene = new Scene(t.ctx(), EventParity.earth, t.planets()).with(models.fleet()).with(law.rust());
            got = RustMeanEvents.propagate(scene, set, List.of(job), dates, List.of(ties.stream().map(Tied::rust).toList()), beside ? new Beside((i, date, y) -> equations.rates(y), new double[][] {own}) : null);
        } catch (IllegalArgumentException e) { n.bad(story + "\n  refused by Rust"); return; }
        String otherReason = thrown == null ? null : RustErrors.difference(RustErrors.line(thrown), RustErrors.noted(t.ctx()).get(0));
        synchronized (n) { n.java += middle - begin; n.rust += System.nanoTime() - middle; }
        boolean failed = !got.events().isEmpty() && got.events().getLast().change() == Change.FAILED;
        if (error != null || failed) {
            if (error == null || !failed) n.bad(story + "\n  java: " + (error == null ? "fine" : error) + ", rust: " + (failed ? "failed at " + got.events().getLast().date().durationFrom(start.date()) : "fine"));
            else {
                // what both have met before they failed
                var before = got.events().subList(0, got.events().size() - 1);
                synchronized (n) { n.events += log.size(); }
                if (otherReason != null) n.bad(story + "\n" + otherReason);
                if (!log.equals(before)) n.bad(story + "\n  before the failure:" + EventParity.describe(log, before));
            }
            return;
        }
        if (!log.equals(got.events())) { n.bad(story + EventParity.describe(log, got.events())); return; }
        for (int k = 0; k < 7; k++) {
            double[] rust = EstimationParity.join(k == 6 ? got.result().last()[0] : got.result().sampled()[0][k], k == 6 ? got.last()[0] : got.sampled()[0][k]);
            double[] java = want[k] == null ? ElementsParity.nan(6) : want[k];
            if (want[k] == null) { if (!Double.isNaN(rust[0])) { n.bad(story + "\n  a state after the end"); return; } continue; }
            if (!IntStream.range(0, java.length).allMatch(i -> MathParity.same(java[i], rust[i]))) { n.bad(story + "\n  state " + k + " after " + log.size() + " events\n  java=" + Arrays.toString(java) + "\n  rust=" + Arrays.toString(rust)); return; }
        }
        if (!stopped[0] && !got.ends().getFirst().equals(job.end())) n.bad(story + "\n  ends at another date");
    }

    public static void main(String[] args) throws Exception {
        long bad = run(args);
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " PROPAGATIONS DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }

    /** How many propagations differ. */
    static long run(String... args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 150, only = EventParity.ONE;
        List<String> parts = new ArrayList<>(List.of(String.join(" ", args).replaceFirst("\\S+ ?", "").split(",")));
        String kind = parts.getLast().startsWith("kind=") ? parts.removeLast().substring(5) : null;
        var data = Setup.orekitData();
        EventParity.frames();
        EventParity.epoch = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, TimeScalesFactory.getUTC());
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        long bad = 0;
        boolean compared = false;
        try (RustContext ctx = new RustContext(data); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data),
            EnumSet.allOf(RustEphemeris.Body.class), EventParity.epoch.shiftedBy(-10 * 86400), EventParity.epoch.shiftedBy(10 * 86400))) {
            var t = new Tools(ctx, planets, List.of());
            var world = new MeanElementsParity.World(EventParity.epoch, EventParity.itrf, EventParity.earth, planets, null, new org.orekit.models.earth.atmosphere.HarrisPriester(EventParity.sun, EventParity.earth), null);
            for (String name : FORCES) {
                if (!parts.isEmpty() && parts.stream().noneMatch(name::contains)) continue;
                compared = true;
                Count n = new Count();
                IntStream.range(only < 0 ? 0 : only, only < 0 ? cases : only + 1).parallel().forEach(i -> {
                    try { one(t, world, name, kind, 1_000_003L * name.hashCode() + i, n, "case " + i); }
                    catch (Exception | Error e) { synchronized (n) { if (n.first == null) e.printStackTrace(); } n.bad("case " + i + ": " + e); }
                });
                // impulses that put other terms of the Earth's gravity in resonance: the step before each of them still has the terms of the orbit before it, which the usual cases hardly ever show
                if (name.equals("tesseral 4x4") && kind == null && only < 0) {
                    boolean before = AimParity.on;
                    AimParity.on = true;
                    try { one(t, world, name, null, 1_000_003L * name.hashCode() + 15 + 0x2545F4914F6CDD1DL, n, "resonances that change"); } finally { AimParity.on = before; }
                }
                bad += n.bad;
                System.out.printf("%-4s events with %s: %,d propagations (%,d failed, %,d stopped, %,d with other equations), %,d events, %,d changes of the state; left out %,d for their attitude and %,d without end; Java takes %.1f times as long; %,d differ%n%s", n.bad == 0 ? "PASS" : "FAIL",
                    name, n.cases, n.failed, n.stops, n.beside, n.events, n.changes, n.refused, n.endless, (double) n.java / n.rust, n.bad, n.bad == 0 ? "" : "  first: " + n.first + "\n");
            }
        }
        if (!compared) throw new IllegalArgumentException("no title is one of " + parts);
        return bad;
    }
}
