package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.reflect.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.rust.RustFlights.How;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares changes of the state of analytical propagators with Orekit, bit for bit: resetInitialState, and resetIntermediateState forwards and backwards, several one after
 * the other, also at one date and exactly at the start, with the states and masses before, between and after them.
 * Arguments: cases for each model, a number for other random cases, and the start of the names of the models; -Dcase=7 runs only that case and tells why states are undefined.
 */
public final class StateChangeParity {
    static final double MU = AnalyticalParity.MU, RADIUS = AnalyticalParity.RADIUS;
    static final double[] C = AnalyticalParity.C;
    static final int DATES = 12;
    static Frame gcrf, teme, itrf;
    /** Orekit goes on with states that are not numbers where its search for the elements of a navigation satellite fails, and then looks for events for ever: stops that. */
    static boolean strict = false;
    /** Not in this thread, since the propagator has no events and comes to an end. */
    static final ThreadLocal<Boolean> CALM = ThreadLocal.withInitial(() -> false);
    /** In this thread only while a propagation runs, since a new state at the start alone looks for no events. */
    static final ThreadLocal<Boolean> PATIENT = ThreadLocal.withInitial(() -> false);

    enum Model { KEPLER, BROUWER_LYDDANE, ECKSTEIN_HECHLER, TLE, NAVIGATION, NAVIGATION_EME2000 }

    static final Method RESET = open("resetIntermediateState", SpacecraftState.class, boolean.class), MASS = open("getMass", AbsoluteDate.class);

    static Method open(String name, Class<?>... types) {
        try { Method m = AbstractAnalyticalPropagator.class.getDeclaredMethod(name, types); m.setAccessible(true); return m; } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }
    static Object call(Method m, Object on, Object... with) {
        try { return m.invoke(on, with); }
        catch (InvocationTargetException e) { if (e.getCause() instanceof RuntimeException r) throw r; throw new IllegalStateException(e.getCause()); }
        catch (IllegalAccessException e) { throw new IllegalStateException(e); }
    }

    /** What Orekit throws where it cannot go on. */
    static boolean known(RuntimeException e) { return e instanceof OrekitException || e instanceof OrekitIllegalArgumentException || e instanceof org.hipparchus.exception.MathRuntimeException; }

    /** One satellite on both sides; the Rust one stands alone in its list. */
    record Pair(Model model, AbstractAnalyticalPropagator java, RustFlights rust, AbsoluteDate start) { }

    static Orbit orbit(SplittableRandom r, Model model, AbsoluteDate date) {
        if (model != Model.KEPLER) return AnalyticalParity.orbit(r, model == Model.ECKSTEIN_HECHLER, date);
        double[] k;
        do k = KeplerParity.elements(r); while (k[1] > 0.999 && k[1] < 1.001);
        if (r.nextInt(5) == 0) k[2] = AnalyticalParity.inclination(r);
        if (r.nextInt(8) == 0) { k[0] *= 1 - k[1]; k[1] = 0; if (k[0] < 0) k[0] = 7e6; }
        KeplerianOrbit o = new KeplerianOrbit(k[0], k[1], k[2], k[3], k[4], k[5], PositionAngleType.values()[r.nextInt(3) * (k[1] > 1 ? 0 : 1)], gcrf, date, r.nextBoolean() ? MU : Constants.WGS84_EARTH_MU);
        return dressed(r, o);
    }

    /** The same orbit in other variables. */
    static Orbit dressed(SplittableRandom r, Orbit o) {
        return switch (r.nextInt(5)) {
            case 0 -> OrbitParamsType.CARTESIAN.convertType(o);
            case 1 -> o.getE() < 1 ? OrbitParamsType.CIRCULAR.convertType(o) : o;
            case 2 -> o.getE() < 1 && o.getI() < 3.14 ? OrbitParamsType.EQUINOCTIAL.convertType(o) : o;
            default -> o;
        };
    }

    static AttitudeProvider law(Frame f) { return new FrameAlignedProvider(f); }
    static SpacecraftState state(Orbit o, double mass) { return new SpacecraftState(o, law(o.getFrame()).getAttitude(o, o.getDate(), o.getFrame())).withMass(mass); }

    static Pair pair(RustContext ctx, Model model, SplittableRandom r, GNSSOrbitalElements<?> message, TimeScale utc) {
        return pair(ctx, model, r, message, utc, AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * 300 * r.nextDouble()), false);
    }

    /** From a date, which two-line elements only have if they are {@code near} it. */
    static Pair pair(RustContext ctx, Model model, SplittableRandom r, GNSSOrbitalElements<?> message, TimeScale utc, AbsoluteDate date, boolean near) {
        double mass = r.nextInt(4) == 0 ? 1000 : 1 + 5000 * r.nextDouble(), m2 = r.nextBoolean() ? 0 : Math.pow(10, -15 + 3 * r.nextDouble());
        while (true) {
            Orbit o = orbit(r, model, date);
            try {
                return switch (model) {
                    case KEPLER -> new Pair(model, new KeplerianPropagator(o, law(gcrf), MU, mass), RustFlights.keplerian(List.of(state(o, mass)), MU), date);
                    case BROUWER_LYDDANE -> new Pair(model, new BrouwerLyddanePropagator(o, law(gcrf), mass, RADIUS, MU, C[0], C[1], C[2], C[3], m2),
                        RustFlights.brouwerLyddane(List.of(state(o, mass)), RADIUS, MU, C[0], C[1], C[2], C[3], new double[] {m2}), date);
                    case ECKSTEIN_HECHLER -> new Pair(model, new EcksteinHechlerPropagator(o, law(gcrf), mass, RADIUS, MU, C[0], C[1], C[2], C[3], C[4]),
                        RustFlights.ecksteinHechler(List.of(state(o, mass)), RADIUS, MU, C[0], C[1], C[2], C[3], C[4]), date);
                    case TLE -> {
                        TLE t = near ? Satellites.random(1 + r.nextInt(7), r, utc, date) : Satellites.random(1 + r.nextInt(7), r, utc);
                        try (RustTles tles = new RustTles(ctx, List.of(t))) { yield new Pair(model, TLEPropagator.selectExtrapolator(t, law(teme), mass, teme), RustFlights.of(tles, new double[] {mass}), t.getDate()); }
                    }
                    default -> {
                        boolean other = model == Model.NAVIGATION_EME2000;
                        yield new Pair(model, navigation(message, other ? FramesFactory.getEME2000() : gcrf, mass), RustFlights.of(List.of(message), new double[] {mass}, other), message.getDate());
                    }
                };
            } catch (OrekitException | OrekitIllegalArgumentException e) { if (model.ordinal() > 2) throw e; } // draw another orbit
        }
    }

    @SuppressWarnings("unchecked")
    static <O extends GNSSOrbitalElements<O>> AbstractAnalyticalPropagator navigation(GNSSOrbitalElements<?> m, Frame inertial, double mass) {
        return new org.orekit.propagation.analytical.gnss.GNSSPropagator<>((O) m, inertial, itrf, law(inertial), mass) {
            private boolean flying;
            @Override public SpacecraftState propagate(AbsoluteDate start, AbsoluteDate end) {
                flying = true;
                try { return super.propagate(start, end); } finally { flying = false; }
            }
            @Override public Orbit propagateOrbit(AbsoluteDate date) {
                Orbit o = super.propagateOrbit(date);
                if (strict && !CALM.get() && (flying || !PATIENT.get()) && Double.isNaN(o.getPVCoordinates().getPosition().getX())) throw new OrekitException(OrekitMessages.INTERNAL_ERROR, "no elements for the new state");
                return o;
            }
        };
    }

    /** Position, velocity and mass; NaN where Orekit throws. */
    static double[] seen(AbstractAnalyticalPropagator p, AbsoluteDate d) {
        try {
            double[] s = Arrays.copyOf(KeplerParity.state(p.propagateOrbit(d).getPVCoordinates()), 7);
            s[6] = (double) call(MASS, p, d);
            return s;
        } catch (RuntimeException e) { if (!known(e)) throw e; if (EventParity.ONE >= 0) System.out.println("  " + e); double[] s = new double[7]; Arrays.fill(s, Double.NaN); return s; }
    }

    static final class Count { long cases, changes, refused, states, undefined, bad; String first; }

    static void one(RustContext ctx, Model model, SplittableRandom r, GNSSOrbitalElements<?> message, TimeScale utc, Count n, String name) {
        Pair s = pair(ctx, model, r, message, utc);
        Frame frame = s.java.getFrame();
        List<AbsoluteDate> changed = new ArrayList<>(List.of(s.start));
        StringBuilder story = new StringBuilder();
        try (RustFlights rust = s.rust; Arena arena = Arena.ofConfined()) {
            int changes = r.nextInt(7);
            long refused = 0;
            for (int k = 0; k <= changes; k++) {
                List<AbsoluteDate> dates = new ArrayList<>(changed.subList(Math.max(0, changed.size() - DATES / 2), changed.size()));
                while (dates.size() < DATES) dates.add(date(r, s.start, changed));
                MemorySegment out = arena.allocate(56L * DATES, 8);
                rust.states(ctx, RustTles.epochs(arena, dates), DATES, out, 1);
                for (int j = 0; j < DATES; j++) {
                    double[] want = seen(s.java, dates.get(j)), got = out.asSlice(56L * j, 56).toArray(JAVA_DOUBLE);
                    boolean same = true, nan = Double.isNaN(want[0]);
                    for (int i = 0; i < 7; i++) same &= MathParity.same(want[i], got[i]) || nan && Double.isNaN(got[0]);
                    synchronized (n) {
                        n.states++;
                        if (nan) n.undefined++;
                        if (!same && n.bad++ == 0) n.first = name + story + "\n  after " + dates.get(j).durationFrom(s.start) + " s:\n  java=" + Arrays.toString(want) + "\n  rust=" + Arrays.toString(got);
                    }
                }
                if (k == changes) break;
                AbsoluteDate d = date(r, s.start, changed);
                How how = How.values()[r.nextInt(5) == 0 ? 0 : 1 + r.nextInt(2)];
                SpacecraftState state = state(r, s, d, frame);
                boolean accepted = true;
                try { if (how == How.INITIAL) s.java.resetInitialState(state); else call(RESET, s.java, state, how == How.FORWARD); } catch (RuntimeException e) { if (!known(e)) throw e; accepted = false; }
                var status = rust.reset(ctx, new int[] {0}, new How[] {how}, List.of(state))[0];
                if (!accepted) refused++;
                story.append("\n  ").append(how).append(accepted ? " " : " refused ").append(d.durationFrom(s.start)).append(" s ").append(state.getOrbit().getType()).append(' ').append(told(state));
                if (accepted != (status == RustAnalytical.Status.OK)) synchronized (n) { if (n.bad++ == 0) n.first = name + story + "\n  rust: " + status; }
                if (accepted) changed.add(d);
            }
            synchronized (n) { n.cases++; n.changes += changes; n.refused += refused; }
        }
    }

    static String told(SpacecraftState s) { try { return Arrays.toString(KeplerParity.state(s.getPVCoordinates())); } catch (OrekitException e) { return "without position"; } }

    /** Around the changes, exactly at one of them, or far away. */
    static AbsoluteDate date(SplittableRandom r, AbsoluteDate start, List<AbsoluteDate> changed) {
        AbsoluteDate one = changed.get(r.nextInt(changed.size()));
        return switch (r.nextInt(8)) {
            case 0, 1 -> one;
            case 2 -> one.shiftedBy((r.nextBoolean() ? 1 : -1) * Math.pow(10, -18 + 18 * r.nextDouble()));
            case 3 -> start.shiftedBy(2e6 * (r.nextDouble() - 0.5));
            default -> start.shiftedBy(4e4 * (r.nextDouble() - 0.5));
        };
    }

    /** The state that the satellite has at the date, changed or not, or an unrelated one. */
    static SpacecraftState state(SplittableRandom r, Pair s, AbsoluteDate d, Frame frame) {
        double mass = r.nextInt(3) == 0 ? 1000 : 1 + 3000 * r.nextDouble();
        SpacecraftState now = null;
        try { now = s.java.basicPropagate(d); } catch (RuntimeException e) { if (!known(e)) throw e; }
        if (now == null || s.model.ordinal() < 3 && r.nextInt(3) == 0) return other(r, s, d, frame, mass);
        if (r.nextInt(5) == 0) return now.withMass(mass);
        PVCoordinates pv;
        try { pv = now.getPVCoordinates(); } catch (OrekitException e) { return other(r, s, d, frame, mass); } // an eccentric circular orbit without position
        double size = Math.pow(10, -6 + 8.5 * r.nextDouble());
        double mu = s.model != Model.TLE && r.nextInt(4) == 0 ? Constants.WGS84_EARTH_MU : now.getOrbit().getMu();
        Vector3D v = pv.getVelocity().add(kick(r, size)), p = r.nextInt(3) == 0 ? pv.getPosition().add(kick(r, size)) : pv.getPosition();
        // almost straight up or down, where rounding decides whether the orbit is closed
        if (s.model.ordinal() > 3 && r.nextInt(8) == 0) return state(new CartesianOrbit(new TimeStampedPVCoordinates(d, p, p.scalarMultiply((r.nextDouble() - 0.5) * 3000 / p.getNorm()).add(kick(r, Math.pow(10, -9 + 9 * r.nextDouble())))), frame, mu), mass);
        // sometimes with the acceleration that other forces give
        Vector3D a = r.nextInt(3) > 0 ? Vector3D.ZERO : p.scalarMultiply(-mu / Math.pow(p.getNorm(), 3)).add(kick(r, Math.pow(10, -8 + 6 * r.nextDouble())));
        Orbit o = new CartesianOrbit(new TimeStampedPVCoordinates(d, p, v, a), frame, mu);
        try { o = dressed(r, o.getE() < 1 || r.nextBoolean() ? OrbitParamsType.KEPLERIAN.convertType(o) : o); } catch (RuntimeException e) { if (!known(e)) throw e; }
        return state(o, mass);
    }

    static SpacecraftState other(SplittableRandom r, Pair s, AbsoluteDate d, Frame frame, double mass) {
        Orbit o = orbit(r, s.model, d);
        return state(o.getFrame() == frame ? o : new CartesianOrbit(new TimeStampedPVCoordinates(d, o.getPosition(), o.getVelocity()), frame, o.getMu()), mass);
    }

    static Vector3D kick(SplittableRandom r, double size) { return new Vector3D(size, new Vector3D(6.3 * r.nextDouble(), Math.asin(2 * r.nextDouble() - 1))); }

    /** Four changes of the state and then a day of states every minute, on one thread. */
    static void timing(RustContext ctx, Model model, TimeScale utc) {
        int n = 10, m = 1440, changes = 4;
        double[] best = {1e9, 1e9, 1e9, 1e9};
        for (int turn = 0; turn < 4; turn++) for (int i = 0; i < n; i++) try (Arena arena = Arena.ofConfined()) {
            SplittableRandom r = Seeds.random(i);
            // the orbit of a usual navigation satellite
            Pair s = pair(ctx, model, r, model.ordinal() < 4 ? null : GnssParity.random(0, false), utc);
            List<SpacecraftState> states = new ArrayList<>();
            // of the undisturbed orbit, so that navigation satellites stay near it
            for (int k = 0; k < changes; k++) {
                AbsoluteDate d = s.start.shiftedBy(model.ordinal() < 4 ? 20000.0 * (k + 1) : 0);
                SpacecraftState now = s.java.basicPropagate(d);
                states.add(state(new CartesianOrbit(new TimeStampedPVCoordinates(d, now.getPosition(), now.getVelocity().add(kick(r, 1))), now.getFrame(), now.getOrbit().getMu()), 900));
            }
            MemorySegment dates = RustTles.epochs(arena, IntStream.range(0, m).mapToObj(j -> s.start.shiftedBy(60.0 * j)).toList()), out = arena.allocate(56L * m, 8);
            How[] how = new How[changes];
            Arrays.fill(how, How.FORWARD);
            try (RustFlights rust = s.rust) {
                long t0 = System.nanoTime();
                rust.reset(ctx, new int[changes], how, states);
                long t1 = System.nanoTime();
                rust.states(ctx, dates, m, out, 1);
                long t2 = System.nanoTime();
                for (SpacecraftState x : states) call(RESET, s.java, x, true);
                long t3 = System.nanoTime();
                double sum = 0;
                for (int j = 0; j < m; j++) sum += seen(s.java, s.start.shiftedBy(60.0 * j))[0];
                long t4 = System.nanoTime();
                if (Double.isNaN(sum)) throw new IllegalStateException("no states");
                double[] now = {(t1 - t0) / 1e3 / changes, (t3 - t2) / 1e3 / changes, (t2 - t1) / 1e3 / m, (t4 - t3) / 1e3 / m};
                if (turn > 1) for (int k = 0; k < 4; k++) best[k] = Math.min(best[k], now[k]);
            } catch (OrekitException e) { if (model.ordinal() < 4) throw e; }
        } catch (OrekitException | OrekitIllegalArgumentException e) { } // an orbit that the model does not take
        System.out.printf("INFO %s: a change takes %.1f us, Orekit %.1f us (%.1fx); a state %.3f us, Orekit %.3f us (%.1fx)%n", model, best[0], best[1], best[1] / best[0], best[2], best[3], best[3] / best[2]);
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData();
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0, bad = 0;
        EventParity.frames();
        gcrf = EventParity.gcrf; teme = EventParity.teme; itrf = new Frame(gcrf, new ExactEarth(false), "exact ITRF"); GnssParity.itrf = itrf;
        TimeScale utc = TimeScalesFactory.getUTC();
        try (RustContext ctx = new RustContext(data)) {
            for (Model model : Model.values()) {
                if (args.length > 2 && !model.name().startsWith(args[2])) continue;
                Count n = new Count();
                int own = model.ordinal() < 4 ? cases : Math.max(1, cases / 3);
                // the random messages come from one common source of numbers, first those of the other frame
                if (model == Model.NAVIGATION_EME2000 && args.length > 2 && args[2].length() > 10) IntStream.range(0, own).forEach(i -> GnssParity.random(i % 4 == 0 ? 0 : i % 5, i % 4 != 0 && i % 3 == 0));
                List<GNSSOrbitalElements<?>> messages = IntStream.range(0, own).<GNSSOrbitalElements<?>>mapToObj(i -> model.ordinal() < 4 ? null : i % 4 == 0 ? GnssMatricesParity.edge(Seeds.random(i)) : GnssParity.random(i % 5, i % 3 == 0)).toList();
                IntStream.range(EventParity.ONE < 0 ? 0 : EventParity.ONE, EventParity.ONE < 0 ? own : EventParity.ONE + 1).parallel().forEach(i -> {
                    try { one(ctx, model, Seeds.random(1_000_003L * model.ordinal() + i + 1_000_000_007L * series), messages.get(i), utc, n, "case " + i); }
                    catch (RuntimeException | Error e) { synchronized (n) { if (n.bad++ == 0) { n.first = "case " + i + ": " + e; e.printStackTrace(); } } }
                });
                bad += n.bad;
                System.out.printf("%-4s %s: %,d satellites with %,d changes (%,d refused), %,d states (%,d undefined), %,d differ%n%s", n.bad == 0 ? "PASS" : "FAIL", model, n.cases, n.changes, n.refused, n.states, n.undefined, n.bad,
                    n.bad == 0 ? "" : "  first: " + n.first + "\n");
            }
            if (args.length == 0) for (Model model : Model.values()) timing(ctx, model, utc);
        }
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " STATES DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }
}
