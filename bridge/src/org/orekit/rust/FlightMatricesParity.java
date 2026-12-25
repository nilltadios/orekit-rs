package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.RealMatrix;
import org.hipparchus.util.FastMath;
import org.orekit.attitudes.LofOffset;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.frames.*;
import org.orekit.gnss.SatelliteSystem;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.events.*;
import org.orekit.rust.MatricesParity.Answers;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustFlights.*;
import org.orekit.rust.StateChangeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

/**
 * Compares the matrices along analytical orbits whose state has changed with Orekit's harvesters, bit for bit: after new initial states, new states from a date on or
 * before it, and impulses, several one after the other. Some harvesters are made before the changes, and some matrices come from propagations.
 * Arguments: cases for each model, the start of the names of the models, and a number for other random cases; -Dcase=7 runs only that case.
 */
public final class FlightMatricesParity {
    static final int DATES = 9;
    static final RustEvents.Change FAILED = RustEvents.Change.FAILED;

    /** Orekit needs an attitude that it cannot compute. */
    static final class NoAttitude extends RuntimeException { }

    static final class Count { long changes, impulses, refused, early, stuck; }

    /** What the drivers of a model add to the columns. */
    static int columns(Model model) { return switch (model) { case BROUWER_LYDDANE, TLE -> 7; case NAVIGATION, NAVIGATION_EME2000 -> 6 + RustMatrices.GNSS_PARAMETERS; default -> 6; }; }

    static List<ParameterDriver> drivers(AbstractAnalyticalPropagator p) { return p instanceof ParameterDriversProvider d ? d.getParametersDrivers() : List.of(); }

    static void select(AbstractAnalyticalPropagator p, boolean all) { for (ParameterDriver d : drivers(p)) d.setSelected(all); }

    /** One change on both sides; false if they do not agree whether it is possible. */
    static boolean change(RustContext ctx, SplittableRandom r, Pair s, List<AbsoluteDate> changed, StringBuilder story, Count n) {
        AbsoluteDate d = changed.get(0).shiftedBy(4e4 * (r.nextDouble() - 0.5));
        if (r.nextInt(3) == 0 && s.model() != Model.NAVIGATION_EME2000) return impulse(ctx, r, s, d, changed, story, n);
        How how = How.values()[r.nextInt(3)];
        if (r.nextInt(4) == 0) d = changed.get(r.nextInt(changed.size()));
        SpacecraftState state = StateChangeParity.state(r, s, d, s.java().getFrame());
        boolean accepted = true;
        try { if (how == How.INITIAL) s.java().resetInitialState(state); else StateChangeParity.call(StateChangeParity.RESET, s.java(), state, how == How.FORWARD); }
        catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; accepted = false; }
        var status = s.rust().reset(ctx, new int[] {0}, new How[] {how}, List.of(state))[0];
        story.append("\n  ").append(how).append(accepted ? " " : " refused ").append(d.durationFrom(changed.get(0))).append(" s ").append(StateChangeParity.told(state));
        synchronized (n) { n.changes++; if (!accepted) n.refused++; }
        if (accepted) changed.add(d);
        return accepted == (status == RustAnalytical.Status.OK);
    }

    static boolean impulse(RustContext ctx, SplittableRandom r, Pair s, AbsoluteDate d, List<AbsoluteDate> changed, StringBuilder story, Count n) {
        AbsoluteDate from = changed.getLast(), to = d.shiftedBy(d.isAfter(from) ? 1000 : -1000);
        Vector3D dv = StateChangeParity.kick(r, Math.pow(10, -2 + 3 * r.nextDouble()));
        LofOffset law = new LofOffset(s.java().getFrame(), LOFType.TNW);
        double isp = 50 + 400 * r.nextDouble();
        s.java().clearEventsDetectors();
        s.java().addEventDetector(new ImpulseManeuver(new DateDetector(d).withDetectionSettings(new EventDetectionSettings(600, 1e-9, 100)), law, dv, isp));
        boolean arrived = true;
        try { s.java().propagate(from, to); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) {
            // an early harvester computes its matrices on the way, and where it cannot, Orekit does not get further
            boolean harvester = Stream.iterate((Throwable) e, Objects::nonNull, Throwable::getCause).flatMap(t -> Stream.of(t.getStackTrace())).anyMatch(x -> x.getClassName().contains("MatricesHarvester"));
            if (harvester || ImpulseParity.attitude(ImpulseParity.cause(e))) throw new NoAttitude();
            if (EventParity.ONE >= 0) e.printStackTrace();
            arrived = false;
        }
        s.java().clearEventsDetectors();
        Watch w = new Watch(new Detector(Measure.date(d), 600, 1e-9, 100).with(Response.STOP),
            Effect.impulse(dv, isp, Control3DVectorCostType.TWO_NORM, RustManeuvers.Law.of(new LofOffset(EventParity.gcrf, LOFType.TNW))));
        Flown got = s.rust().run(new Scene(ctx, EventParity.earth, null), List.of(List.of(w)), List.of(from), List.of(to), false, 1);
        story.append("\n  impulse").append(arrived ? " " : " failed ").append(d.durationFrom(changed.get(0))).append(" s ").append(dv);
        synchronized (n) { n.changes++; n.impulses++; if (!arrived) n.refused++; }
        if (arrived) changed.add(d);
        return arrived == (got.events().isEmpty() || got.events().getLast().change() != FAILED);
    }

    /** What to compare for one satellite. */
    record Case(Answers java, RustAnalytical.Status status, double[] rust, List<AbsoluteDate> dates, String story) { }

    static Case one(RustContext ctx, Model model, SplittableRandom r, GNSSOrbitalElements<?> message, TimeScale utc, int columns, String name, Count n) {
        Pair s = StateChangeParity.pair(ctx, model, r, message, utc, EventParity.epoch.shiftedBy(86400 * 5 * r.nextDouble()), true);
        AbstractAnalyticalPropagator p = s.java();
        StringBuilder story = new StringBuilder(name);
        List<AbsoluteDate> changed = new ArrayList<>(List.of(s.start())), dates = new ArrayList<>();
        try (RustFlights rust = s.rust(); Arena arena = Arena.ofConfined()) {
            // with selected parameters Orekit cannot give a navigation satellite another state (finding F268)
            boolean late = model.ordinal() > 3;
            if (!late) select(p, columns > 6);
            // a harvester that is made before the changes gives the same, but for the date it was asked for last
            MatricesHarvester harvester = r.nextBoolean() ? p.setupMatricesComputation("early", null, null) : null;
            boolean early = harvester != null, whole = r.nextInt(4) == 0;
            for (int k = late && message.getOrbit().getE() == STRAIGHT ? 0 : r.nextInt(5); k > 0; k--) {
                boolean same = change(ctx, r, s, changed, story, n);
                // the search for new elements of a navigation satellite may end without any, which only StateChangeParity.strict refuses
                if (late && Double.isNaN(place(rust, ctx, arena, s.start()))) { synchronized (n) { n.stuck++; } return null; }
                if (same) continue;
                // after a new initial state that was refused, a harvester has no model, and Orekit cannot propagate any more
                if (early && !converts(harvester)) { synchronized (n) { n.stuck++; } return null; }
                return new Case(null, null, null, null, story + "\n  only one side can do the last change");
            }
            if (late) select(p, columns > 6);
            if (!early) harvester = p.setupMatricesComputation("stm", null, null); else synchronized (n) { n.early++; }
            AbsoluteDate start = p.getBaseInitialState().getDate(), from = changed.getLast();
            for (int j = 0; j < DATES; j++) dates.add(switch (r.nextInt(5)) { case 0 -> changed.get(r.nextInt(changed.size())); case 1 -> start; default -> start.shiftedBy((r.nextInt(4) == 0 ? 3e6 : 1e5) * (r.nextDouble() - 0.5)); });
            if (early) {
                // it still has the matrix of the date for which it was asked last, so this starts from another one that it can compute
                MatricesHarvester used = harvester;
                AbsoluteDate first = IntStream.rangeClosed(1, 20).mapToObj(k -> start.shiftedBy(1234.5 * k)).filter(d -> computes(p, used, d)).findFirst().orElse(null);
                if (first == null) { synchronized (n) { n.stuck++; } return null; }
                dates.set(0, first);
            }
            Answers java = answers(p, harvester, early ? "early" : "stm", dates, whole ? from : null);
            // a propagation asks at its start and at its end
            List<AbsoluteDate> asked = new ArrayList<>();
            for (AbsoluteDate d : dates) { if (whole) { asked.add(from); from = d; } asked.add(d); }
            MemorySegment out = arena.allocate(48L * columns * asked.size(), 8);
            var status = rust.matrices(ctx, columns, RustTles.epochs(arena, asked), asked.size(), out, 1)[0];
            double[] got = new double[6 * columns * DATES];
            for (int j = 0; j < DATES; j++) MemorySegment.copy(out, ValueLayout.JAVA_DOUBLE, 48L * columns * (whole ? 2 * j + 1 : j), got, 6 * columns * j, 6 * columns);
            return new Case(java, status, got, dates, story + "\n  " + (early ? "early " : "") + (whole ? "whole " : ""));
        } catch (NoAttitude e) { synchronized (n) { n.stuck++; } return null; }
    }

    static final double STRAIGHT = Math.nextDown(1.0);

    /** A navigation satellite on an orbit that is almost a straight line. For every second one, the eccentricity that Orekit first finds from its state is above 1 by rounding, which it refuses. */
    static GNSSOrbitalElements<?> straight(int i, long series, org.orekit.frames.Frame inertial) {
        SplittableRandom r = new SplittableRandom(i + 7919 * series);
        while (true) {
            GNSSDate toe = new GNSSDate(2253, 432000 + 14400 * r.nextInt(12), SatelliteSystem.GPS);
            KeplerianOrbit o = new KeplerianOrbit(1e7 + 2e7 * r.nextDouble(), STRAIGHT, 0.01 + 3 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), PositionAngleType.MEAN, FramesFactory.getGCRF(), toe.getDate(), 3.986005e14);
            var m = new GPSLegacyNavigationMessage(DataContext.getDefault().getTimeScales(), "LNAV", 1, toe, o, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, toe, toe, 1, 1, 2, 0, 4, 0, 0);
            if (i % 2 == 0) return m;
            Orbit now = StateChangeParity.navigation(m, inertial, 1000).propagateOrbit(toe.getDate());
            PVCoordinates pv = now.getPVCoordinates(GnssParity.itrf.getFrozenFrame(inertial, toe.getDate(), "stopped"));
            double p = pv.getPosition().getNorm(), ratio = p * pv.getVelocity().getNorm2Sq() / now.getMu(), a = p / (2 - ratio);
            if (FastMath.hypot(ratio - 1, Vector3D.dotProduct(pv.getPosition(), pv.getVelocity()) / FastMath.sqrt(now.getMu() * a)) > 1) return m;
        }
    }

    static double place(RustFlights rust, RustContext ctx, Arena arena, AbsoluteDate date) {
        MemorySegment out = arena.allocate(56, 8);
        rust.states(ctx, RustTles.epochs(arena, List.of(date)), 1, out, 1);
        return out.get(ValueLayout.JAVA_DOUBLE, 0);
    }

    static boolean converts(MatricesHarvester h) {
        try { ((AbstractAnalyticalMatricesHarvester) h).getGradientConverter().getPropagator(); return true; }
        catch (OrekitException | OrekitIllegalArgumentException | MathIllegalArgumentException e) { return false; }
    }

    /** Whether a harvester has a matrix for a date, or finds out here that it has no model. */
    static boolean computes(AbstractAnalyticalPropagator p, MatricesHarvester h, AbsoluteDate d) {
        try { matrix(p, h, d); return true; }
        catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return !converts(h); }
    }

    static double[] matrix(AbstractAnalyticalPropagator p, MatricesHarvester h, AbsoluteDate d) {
        Orbit start = p.getBaseInitialState().getOrbit();
        @SuppressWarnings("unchecked") var provider = (AdditionalDataProvider<double[]>) h;
        return provider.getAdditionalData(new SpacecraftState(new CartesianOrbit(new TimeStampedPVCoordinates(d, start.getPVCoordinates()), start.getFrame(), start.getMu())));
    }

    /** Where the column of each selected parameter is: Orekit sorts them by name. */
    static int[] places(AbstractAnalyticalPropagator p) {
        List<String> names = drivers(p).stream().filter(ParameterDriver::isSelected).map(ParameterDriver::getName).toList(), sorted = names.stream().sorted().toList();
        return names.stream().mapToInt(sorted::indexOf).toArray();
    }

    /** Like {@link Answers#of}, for any harvester; by propagations from the date {@code from} on unless it is null. */
    static Answers answers(AbstractAnalyticalPropagator p, MatricesHarvester harvester, String name, List<AbsoluteDate> dates, AbsoluteDate from) {
        RustAnalytical.Status status = RustAnalytical.Status.OK;
        try { ((AbstractAnalyticalMatricesHarvester) harvester).getGradientConverter().getPropagator(); }
        catch (OrekitException | OrekitIllegalArgumentException e) { status = AnalyticalParity.reason(e); }
        catch (MathIllegalArgumentException e) { if (e.getSpecifier() != LocalizedCoreFormats.SINGULAR_MATRIX) throw e; status = RustAnalytical.Status.SINGULAR; }
        double[][] all = new double[dates.size()][];
        if (status != RustAnalytical.Status.OK) return new Answers(status, all);
        Orbit start = p.getBaseInitialState().getOrbit();
        for (int j = 0; j < all.length; j++) {
            try {
                SpacecraftState s;
                double[] stm;
                if (from == null) {
                    s = new SpacecraftState(new CartesianOrbit(new TimeStampedPVCoordinates(dates.get(j), start.getPVCoordinates()), start.getFrame(), start.getMu()));
                    @SuppressWarnings("unchecked") var provider = (AdditionalDataProvider<double[]>) harvester;
                    stm = provider.getAdditionalData(s);
                } else {
                    try { s = p.propagate(from, dates.get(j)); from = dates.get(j); }
                    // where the satellite has no state there is no propagation
                    catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { Arrays.fill(all, j, all.length, Answers.NOT_ASKED); break; }
                    stm = s.getAdditionalState(name);
                }
                RealMatrix b = harvester.getParametersJacobian(s);
                int width = 6 + (b == null ? 0 : b.getColumnDimension());
                int[] place = places(p);
                double[] m = new double[6 * width];
                for (int k = 0; k < 6; k++) for (int l = 0; l < width; l++) m[width * k + l] = l >= 6 ? b.getEntry(k, place[l - 6]) : stm[6 * k + l];
                all[j] = m;
            } catch (OrekitException | OrekitIllegalArgumentException | MathIllegalArgumentException e) { }
            catch (MathIllegalStateException e) { Arrays.fill(all, j, all.length, Answers.NOT_ASKED); break; }
        }
        return new Answers(status, all);
    }

    /** Matrices at 288 dates of a day after two changes of the state, on one thread. */
    static void timing(RustContext ctx, Model model, TimeScale utc) {
        int m = 288;
        double[] best = {1e9, 1e9};
        for (int turn = 0; turn < 30; turn++) try (Arena arena = Arena.ofConfined()) {
            Pair s = StateChangeParity.pair(ctx, model, new SplittableRandom(turn % 5), model.ordinal() < 4 ? null : ImpulseParity.near(turn % 5, 0), utc, EventParity.epoch, true);
            List<SpacecraftState> states = new ArrayList<>();
            for (int k = 0; k < 2; k++) {
                SpacecraftState now = s.java().basicPropagate(s.start().shiftedBy(model.ordinal() < 4 ? 20000.0 * (k + 1) : 0));
                states.add(StateChangeParity.state(new CartesianOrbit(new TimeStampedPVCoordinates(now.getDate(), now.getPosition(), now.getVelocity().add(StateChangeParity.kick(new SplittableRandom(k), 1))), now.getFrame(), now.getOrbit().getMu()), 900));
            }
            try (RustFlights rust = s.rust()) {
                rust.reset(ctx, new int[2], new How[] {How.FORWARD, How.FORWARD}, states);
                for (SpacecraftState x : states) StateChangeParity.call(StateChangeParity.RESET, s.java(), x, true);
                List<AbsoluteDate> dates = IntStream.range(0, m).mapToObj(j -> s.start().shiftedBy(300.0 * j + 1)).toList();
                MemorySegment epochs = RustTles.epochs(arena, dates), out = arena.allocate(288L * m, 8);
                long t0 = System.nanoTime();
                rust.matrices(ctx, 6, epochs, m, out, 1);
                long t1 = System.nanoTime();
                Answers java = answers(s.java(), s.java().setupMatricesComputation("stm", null, null), "stm", dates, null);
                long t2 = System.nanoTime();
                if (java.status() == RustAnalytical.Status.OK && turn > 9) { best[0] = Math.min(best[0], (t1 - t0) / 1e3 / m); best[1] = Math.min(best[1], (t2 - t1) / 1e3 / m); }
            }
        } catch (OrekitException | OrekitIllegalArgumentException e) { } // an orbit that the model does not take
        System.out.printf("INFO %s: a matrix %.2f us, Orekit %.2f us (%.1fx)%n", model, best[0], best[1], best[1] / best[0]);
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData();
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        long series = args.length > 2 ? Long.parseLong(args[2]) : 0, bad = 0;
        EventParity.frames();
        StateChangeParity.strict = true;
        StateChangeParity.gcrf = EventParity.gcrf; StateChangeParity.teme = EventParity.teme; StateChangeParity.itrf = GnssParity.itrf = EventParity.itrf;
        TimeScale utc = TimeScalesFactory.getUTC();
        EventParity.epoch = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, utc);
        try (RustContext ctx = new RustContext(data); Arena arena = Arena.ofShared()) {
            for (Model model : Model.values()) for (int columns : IntStream.of(6, columns(model)).distinct().toArray()) {
                if (args.length > 1 && !model.name().startsWith(args[1])) continue;
                int own = model.ordinal() < 4 ? cases : Math.max(1, cases / 5);
                Count n = new Count();
                var messages = IntStream.range(0, own).mapToObj(i -> model.ordinal() < 4 ? null : i % 16 == 5 ? straight(i / 16, series, model == Model.NAVIGATION ? EventParity.gcrf : FramesFactory.getEME2000()) : ImpulseParity.near(i, series)).toList();
                List<Case> all = IntStream.range(EventParity.ONE < 0 ? 0 : EventParity.ONE, EventParity.ONE < 0 ? own : EventParity.ONE + 1).parallel()
                    .mapToObj(i -> one(ctx, model, new SplittableRandom(1_000_003L * (10 * model.ordinal() + columns) + i + 1_000_000_007L * series), messages.get(i), utc, columns, "case " + i, n)).filter(Objects::nonNull).toList();
                List<Case> apart = all.stream().filter(c -> c.java == null).toList(), done = all.stream().filter(c -> c.java != null).toList();
                if (!apart.isEmpty()) System.out.println("FAIL " + apart.size() + " changes, first: " + apart.getFirst().story);
                bad += apart.size();
                MemorySegment out = arena.allocate(48L * columns * DATES * done.size(), 8);
                for (int i = 0; i < done.size(); i++) MemorySegment.copy(done.get(i).rust, 0, out, ValueLayout.JAVA_DOUBLE, 48L * columns * DATES * i, 6 * columns * DATES);
                System.out.printf("INFO %s: %,d satellites, %,d changes, %,d by impulses, %,d refused; %,d harvesters made before the changes; left out %,d without elements or attitude or with a harvester that has no model%n", model, all.size(), n.changes, n.impulses, n.refused, n.early, n.stuck);
                bad += MatricesParity.compare(model + (columns > 6 ? " with parameters" : ""), columns, done.stream().map(Case::java).toList(), done.stream().map(Case::status).toArray(RustAnalytical.Status[]::new), out,
                    (i, j) -> done.get(i).story + "after " + done.get(i).dates.get(j).durationFrom(done.get(i).dates.get(0)) + " s from the first");
            }
            if (args.length == 0) for (Model model : Model.values()) timing(ctx, model, utc);
        }
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " MATRICES DIFFER");
        System.exit(bad == 0 ? 0 : 1);
    }
}
