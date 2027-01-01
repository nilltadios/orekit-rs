package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.Precision;
import org.orekit.attitudes.*;
import org.orekit.control.heuristics.lambert.*;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.Frame;
import org.orekit.frames.LOFType;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.AbstractAnalyticalPropagator;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.RustControl.*;
import org.orekit.rust.RustEvents.*;
import org.orekit.rust.RustFlights.*;
import org.orekit.rust.RustManeuvers.Law;
import org.orekit.rust.StateChangeParity.Model;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares {@code LambertDifferentialCorrector} with the port, bit for bit: with forces, burns, impulses (also those whose size depends on the state) and events that may stop the satellite,
 * without a central body, and on analytical models.
 * Arguments: number of transfers, the start of a part (numerical, free, analytical), and a number for other random cases; -Dcase=7 runs only that case.
 */
public final class LambertCorrectionParity {
    static long failures = 0;

    /** What became of the transfers of one kind. */
    static final class Count {
        int cases, found, corrected, missed, stopped, failed, left, unknown, impulses, burns, bad;
        long after;
        long corrections;
        final List<String> first = new ArrayList<>();

        /** Counts other reasons for a failure of both. */
        void reasons(String story, String difference) { if (difference != null) synchronized (this) { bad++; first.add(story + ": " + difference); } }

        synchronized void add(Corrected want, Corrected got, boolean stop, String story) {
            cases++;
            if (want.failed()) failed++; else if (want.initial() != null) { found++; corrections += want.iterations(); if (want.iterations() > 0) corrected++; } else if (stop) stopped++; else missed++;
            if (!same(want, got)) { bad++; first.add(story + "\n  java=" + text(want) + "\n  rust=" + text(got)); }
        }

        void report(String name) {
            failures += bad;
            first.stream().sorted().limit(3).forEach(System.out::println);
            System.out.printf("%-4s %s: %,d transfers with %,d impulses and %,d burns, %,d values: %,d found (%,d of them after corrections, %.1f each), %,d not, %,d stopped by an event, %,d failed in both, %,d left out, %,d of them without derivatives in the port; %,d differ%n", bad == 0 ? "PASS" : "FAIL",
                name, cases, impulses, burns, 8L * cases + after, found, corrected, corrections / Math.max(1.0, corrected), missed, stopped, failed, left, unknown, bad);
        }
    }

    static String text(Vector3D v) { return v == null ? "none" : Arrays.toString(v.toArray()); }
    static String text(Corrected c) { return c.failed() ? "failed" : c.iterations() + " " + text(c.initial()) + " " + text(c.terminal()); }
    static boolean same(Vector3D a, Vector3D b) { return a == null || b == null ? a == b : MathParity.same(a.getX(), b.getX()) && MathParity.same(a.getY(), b.getY()) && MathParity.same(a.getZ(), b.getZ()); }
    static boolean same(Corrected a, Corrected b) { return a.failed() == b.failed() && a.iterations() == b.iterations() && same(a.initial(), b.initial()) && same(a.terminal(), b.terminal()); }

    static boolean known(RuntimeException e) { return e instanceof OrekitException || e instanceof OrekitIllegalArgumentException || e instanceof OrekitInternalError || e instanceof OrekitIllegalStateException || e instanceof MathRuntimeException; }

    static Correcting how(SplittableRandom r) {
        return r.nextInt(3) == 0 ? Correcting.DEFAULT : new Correcting(Math.pow(10, -6 + 7 * r.nextDouble()), r.nextInt(8) == 0 ? 1e5 * r.nextDouble() : Precision.EPSILON, r.nextInt(8));
    }

    /** What Orekit gives, where an attitude or endless impulses do not get in the way. */
    static Corrected orekit(AbstractPropagator p, Correcting how, LambertBoundaryConditions ends, Vector3D guess, double mass) {
        var c = new LambertDifferentialCorrector(ends);
        c.setInitialMass(mass);
        c.setPositionTolerance(how.tolerance());
        c.setThresholdMatrixSolver(how.singular());
        c.setMaxIter(how.maxIterations());
        var v = c.solve(p, guess);
        return v == null ? new Corrected(false, null, null, c.getCurrentIter()) : new Corrected(false, v.getInitialVelocity(), v.getTerminalVelocity(), c.getCurrentIter());
    }

    static final OrbitParamsType[] SETS = {OrbitParamsType.CARTESIAN, OrbitParamsType.EQUINOCTIAL, OrbitParamsType.CIRCULAR, OrbitParamsType.KEPLERIAN};

    static void numerical(EventParity.Tools t, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, int i, SplittableRandom r, Count n) {
        double mu = field.getMu();
        Frame gcrf = EventParity.gcrf;
        boolean forces = i % 5 == 4;
        OrbitParamsType set = SETS[i % 4];
        PositionAngleType angle = PositionAngleType.values()[r.nextInt(3)];
        AbsoluteDate from = EventParity.epoch.shiftedBy(43200.25 * r.nextInt(3));
        CartesianOrbit o = PropagationParity.orbit(r, from, mu);
        double length = r.nextInt(20) == 0 ? 0 : (r.nextInt(3) == 0 ? -1 : 1) * o.getKeplerianPeriod() * (r.nextInt(5) == 0 ? 2.5 : 0.9) * r.nextDouble();
        length = Math.max(-30000, Math.min(30000, length));
        AbsoluteDate to = from.shiftedBy(length);
        AttitudeProvider law = i % 3 == 0 ? new FrameAlignedProvider(AttitudeParity.rotation(r), gcrf) : ManeuverParity.local(LOFType.values()[r.nextInt(LOFType.values().length)], r);
        List<ManeuverParity.Both> maneuvers = length == 0 || r.nextInt(6) == 0 ? List.of() : ManeuverParity.draw(r, r.nextInt(100), from, length, law, EventParity.earth, o.getKeplerianPeriod(), 200);
        var s = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(o));
        List<EventParity.Asked> asked = new ArrayList<>();
        if (length != 0 && r.nextInt(3) == 0) do asked.add(EventParity.asked(r, s, List.of(), from, to, List.of("date", "node", "apside", "latitude").get(r.nextInt(4)))); while (r.nextInt(3) == 0);
        double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.01 : 10).getTolerances(o, set, angle);
        double area = forces ? 1 + 20 * r.nextDouble() : 0, drag = forces ? 1 + 5 * r.nextDouble() : 0, mass = 100 + 900 * r.nextDouble();
        var settings = new RustPropagation.Settings(forces ? gravity : null, t.planets(), forces ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), forces, null, 4, mu,
            EventParity.earth.getEquatorialRadius(), EventParity.earth.getFlattening(), 0.001, 1000, false, 1).integrating(set, angle, false);
        List<RustManeuvers.Maneuver> plan = maneuvers.stream().map(ManeuverParity.Both::rust).toList();
        var job = new RustPropagation.Job(from, o.getPVCoordinates(), mass, tol, to, area, 1.3, drag, 2.2);
        // near where the satellite would be anyway
        double[] there = RustManeuvers.run(t.ctx(), settings, List.of(job), List.of(plan), List.of()).last()[0];
        Vector3D target = Double.isNaN(there[0]) ? o.shiftedBy(length).getPosition() : new Vector3D(there[0], there[1], there[2]);
        target = target.add(ManeuverParity.vector(r).scalarMultiply(r.nextInt(4) == 0 ? 0 : Math.pow(10, 5 * r.nextDouble())));
        Vector3D guess = o.getVelocity().add(ManeuverParity.vector(r).scalarMultiply(r.nextInt(5) == 0 ? 0 : Math.pow(10, 3 * r.nextDouble() - 1)));
        Correcting how = how(r);
        boolean[] stopped = {false};
        String error = "";
        RuntimeException why = null;
        Corrected want;
        try {
            NumericalPropagator p = PropagationParity.java(o, tol, forces ? EventParity.itrf : null, field, forces ? PropagationParity.extra(mu) : new ForceModel[0]);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            p.setAttitudeProvider(law);
            p.setInitialState(new SpacecraftState(o, law.getAttitude(o, from, gcrf)).withMass(1));
            if (forces) {
                p.addForceModel(new SolarRadiationPressure(EventParity.sun, EventParity.earth, new IsotropicRadiationSingleCoefficient(area, 1.3)));
                p.addForceModel(new DragForce(new HarrisPriester(EventParity.sun, EventParity.earth), new IsotropicDragBuilder(drag).addDragCoeff(2.2).build()));
            }
            for (var m : maneuvers) if (m.burn() != null) p.addForceModel(m.burn()); else p.addEventDetector(m.impulse());
            for (int k = 0; k < asked.size(); k++) p.addEventDetector(EventParity.recording(asked.get(k), k, new ArrayList<>(), stopped));
            want = orekit(p, how, new LambertBoundaryConditions(from, o.getPosition(), to, target, gcrf), guess, mass);
        } catch (ManeuverParity.Endless e) { synchronized (n) { n.left++; } return;
        } catch (RuntimeException e) {
            // without a propagation there is no matrix
            if (!known(e) && !(length == 0 && e instanceof NullPointerException)) throw e;
            if (EventParity.ONE >= 0) e.printStackTrace(System.out);
            error = " (" + e.getMessage() + ")";
            why = e;
            want = Corrected.FAILED;
        }
        var scene = new Scene(t.ctx(), EventParity.earth, t.planets()).with(Law.of(law));
        Corrected got = RustControl.correct(t.ctx(), settings, List.of(new RustPropagation.Job(from, new PVCoordinates(o.getPosition(), guess), mass, tol, to, area, 1.3, drag, 2.2)), List.of(plan), asked.isEmpty() ? null : scene,
            asked.stream().map(EventParity.Asked::rust).toList(), List.of(target), how).getFirst();
        if (why != null && got.failed()) n.reasons("case " + i, RustErrors.difference(RustErrors.line(why), RustErrors.noted(t.ctx()).get(0)));
        synchronized (n) { for (var m : maneuvers) if (m.burn() != null) n.burns++; else n.impulses++; }
        n.add(want, got, stopped[0], "case " + i + ", " + set + (forces ? ", all forces" : "") + ", " + length + " s, " + how + ", " + asked.stream().map(EventParity.Asked::kind).toList() + ", "
            + maneuvers.stream().map(m -> m.burn() == null ? "impulse " + m.rust().kind() : "burn").toList() + error);
    }

    static void free(FreeManeuverParity.World w, int i, SplittableRandom r, Count n) {
        var c = FreeManeuverParity.craft(w, r, i);
        var job = c.trip().job();
        var motion = c.trip().motion();
        PVCoordinates pv = job.pv();
        Vector3D target;
        try {
            double[] there = RustFreeMotion.propagate(w.ctx, c.trip().set(), motion, job, List.of(), RustFreeMotion.Partials.NONE).last();
            target = new Vector3D(there[0], there[1], there[2]);
        } catch (RustFreeMotion.Lost e) { target = pv.getPosition(); }
        target = target.add(ManeuverParity.vector(r).scalarMultiply(r.nextInt(4) == 0 ? 0 : Math.pow(10, 5 * r.nextDouble())));
        Vector3D guess = pv.getVelocity().add(ManeuverParity.vector(r).scalarMultiply(r.nextInt(5) == 0 ? 0 : Math.pow(10, 2 * r.nextDouble() - 2)));
        Correcting how = how(r);
        String error = "";
        RuntimeException why = null;
        boolean[] stopped = {false};
        Corrected want;
        Frame frame = c.trip().frame().orekit();
        try {
            NumericalPropagator p = FreeMotionParity.propagator(c.trip(), c::prepare);
            p.setInitialState(new SpacecraftState(new AbsolutePVCoordinates(frame, job.start(), pv)).withMass(1));
            want = orekit(p, how, new LambertBoundaryConditions(job.start(), pv.getPosition(), job.end(), target, frame), guess, job.mass());
            stopped[0] = motion.stop() != null && want.initial() == null && want.iterations() < how.maxIterations();
        } catch (ManeuverParity.Endless e) { synchronized (n) { n.left++; } return;
        } catch (RuntimeException e) {
            if (!known(e)) throw e;
            if (EventParity.ONE >= 0) e.printStackTrace(System.out);
            if (c.unturned().get()) { synchronized (n) { n.left++; } return; }
            error = " (" + e.getMessage() + ")";
            why = e;
            want = Corrected.FAILED;
        }
        var start = new RustPropagation.Job(job.start(), new PVCoordinates(pv.getPosition(), guess), job.mass(), job.tolerances(), job.end(), job.area(), job.reflection(), job.dragArea(), job.dragCoefficient());
        Corrected got;
        try { got = RustFreeMotion.correct(w.ctx, c.trip().set(), motion, start, target, how, null, List.of()); }
        // shadows that turn with the Moon: the port has no derivatives there
        catch (IllegalArgumentException e) { if (!RustPropagation.NO_DERIVATIVES.equals(e.getMessage())) throw e; synchronized (n) { n.left++; n.unknown++; } return; }
        if (why != null && got.failed()) n.reasons("case " + i, RustErrors.difference(why, w.ctx, true));
        synchronized (n) { for (var m : c.maneuvers()) if (m.burn() != null) n.burns++; else n.impulses++; }
        n.add(want, got, stopped[0], "case " + i + ", " + c.trip().frame().rust() + ", " + how + ", " + c.maneuvers().stream().map(m -> m.burn() == null ? "impulse " + m.rust().kind() : "burn").toList() + error);
    }

    static void analytical(RustContext ctx, Model model, org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements<?> message, int i, SplittableRandom r, Count n) {
        var s = StateChangeParity.pair(ctx, model, r, message, TimeScalesFactory.getUTC(), EventParity.epoch.shiftedBy(86400 * 5 * r.nextDouble()), true);
        AbstractAnalyticalPropagator p = s.java();
        Frame frame = p.getFrame();
        double mu = p.getInitialState().getOrbit().getMu(), mass = 100 + 900 * r.nextDouble();
        boolean navigation = model.ordinal() > 3;
        // a navigation satellite takes the first state for the one at its reference date
        AbsoluteDate from = r.nextInt(3) > 0 ? s.start() : s.start().shiftedBy(10000 * (r.nextDouble() - 0.5));
        double length = r.nextInt(20) == 0 ? 0 : (r.nextInt(3) == 0 ? -1 : 1) * (navigation ? 40000 : 12000) * r.nextDouble();
        AbsoluteDate to = from.shiftedBy(length), first = navigation ? s.start() : from;
        try (RustFlights rust = s.rust(); Arena arena = Arena.ofConfined()) {
            PVCoordinates pv, there;
            try {
                pv = p.getPVCoordinates(from, frame);
                there = p.getPVCoordinates(to, frame);
            } catch (RuntimeException e) { if (!known(e)) throw e; synchronized (n) { n.left++; } return; }
            LofOffset law = new LofOffset(frame, LOFType.TNW);
            List<Watch> watches = new ArrayList<>();
            boolean events = length != 0 && model != Model.NAVIGATION_EME2000;
            Vector3D kicked = Vector3D.ZERO;
            var detection = new EventDetectionSettings(600, 1e-9, 100);
            for (int k = events && r.nextBoolean() ? 1 + r.nextInt(3) : 0; k > 0; k--) {
                AbsoluteDate d = first.shiftedBy(to.durationFrom(first) * r.nextDouble());
                double isp = 50 + 400 * r.nextDouble();
                AimParity.Size size = AimParity.size(r, pv.getPosition().getNorm2(), mu, StateChangeParity.kick(r, Math.pow(10, 3 * r.nextDouble() - 2)));
                p.addEventDetector(new ImpulseManeuver(new DateDetector(d).withDetectionSettings(detection), law, size.java(), isp, Control3DVectorCostType.TWO_NORM));
                watches.add(new Watch(new Detector(Measure.date(d), 600, 1e-9, 100).with(Response.STOP), Effect.impulse(size.rust(), isp, Control3DVectorCostType.TWO_NORM, Law.of(new LofOffset(EventParity.gcrf, LOFType.TNW)))));
            }
            int impulses = watches.size();
            boolean[] stopped = {false};
            if (events && r.nextInt(5) == 0) {
                AbsoluteDate d = first.shiftedBy(to.durationFrom(first) * 1.5 * r.nextDouble());
                p.addEventDetector(new DateDetector(d).withDetectionSettings(detection).withHandler((state, detector, increasing) -> { stopped[0] = true; return org.hipparchus.ode.events.Action.STOP; }));
                watches.add(new Watch(new Detector(Measure.date(d), 600, 1e-9, 100).with(Response.STOP), Effect.NONE));
            }
            Vector3D target = there.getPosition().add(ManeuverParity.vector(r).scalarMultiply(r.nextInt(4) == 0 ? 0 : Math.pow(10, 5 * r.nextDouble()))),
                guess = pv.getVelocity().add(ManeuverParity.vector(r).scalarMultiply(r.nextInt(5) == 0 ? 0 : Math.pow(10, 3 * r.nextDouble() - 2)));
            Correcting how = how(r);
            String error = "";
            RuntimeException why = null;
            Corrected want;
            // without events Orekit goes on with states that are not numbers
            StateChangeParity.CALM.set(watches.isEmpty());
            StateChangeParity.PATIENT.set(true);
            try { want = orekit(p, how, new LambertBoundaryConditions(from, pv.getPosition(), to, target, frame), guess, mass); } catch (RuntimeException e) {
                if (!known(e)) throw e;
                if (EventParity.ONE >= 0) e.printStackTrace(System.out);
                if (ImpulseParity.attitude(ImpulseParity.cause(e))) { synchronized (n) { n.left++; } return; }
                error = " (" + e.getMessage() + ")";
                why = e;
                want = Corrected.FAILED;
            } finally { StateChangeParity.CALM.set(false); StateChangeParity.PATIENT.set(false); }
            Corrected got = rust.correct(new Scene(ctx, EventParity.earth, null), List.of(watches), List.of(new Joining(from, pv.getPosition(), guess, mass, mu, to, target)), how).getFirst();
            if (why != null && got.failed()) n.reasons("case " + i, RustErrors.difference(RustErrors.line(why), RustErrors.noted(ctx).get(0)));
            synchronized (n) { n.impulses += impulses; }
            String story = "case " + i + ", " + length + " s, " + how + ", " + impulses + " impulses" + error;
            n.add(want, got, stopped[0], story);
            if (want.failed() || got.failed()) return;
            // both stay on the last orbit that was tried
            MemorySegment out = arena.allocate(56, 8);
            rust.states(ctx, RustTles.epochs(arena, List.of(to)), 1, out, 1);
            StateChangeParity.CALM.set(watches.isEmpty());
            double[] x = StateChangeParity.seen(p, to), y = out.toArray(ValueLayout.JAVA_DOUBLE);
            StateChangeParity.CALM.set(false);
            synchronized (n) {
                n.after += 7;
                if (!(Double.isNaN(x[0]) && Double.isNaN(y[0])) && !IntStream.range(0, 7).allMatch(k -> MathParity.same(x[k], y[k]))) { n.bad++; n.first.add(story + ", afterwards\n  java=" + Arrays.toString(x) + "\n  rust=" + Arrays.toString(y)); }
            }
        }
    }

    interface Trial { void run(int i, SplittableRandom r) throws Exception; }

    static void all(String name, int cases, long seed, Count n, Trial trial) {
        IntStream.range(Math.max(EventParity.ONE, 0), EventParity.ONE < 0 ? cases : EventParity.ONE + 1).parallel().forEach(i -> {
            try { trial.run(i, Seeds.random(1_000_003L * seed + i)); } catch (Exception | Error e) { synchronized (n) { if (n.bad++ < 3) e.printStackTrace(System.out); n.first.add("case " + i + ": " + e); } }
        });
        n.report(name);
    }

    public static void main(String[] args) throws Throwable {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        String part = args.length > 1 ? args[1] : "";
        long series = args.length > 2 ? Long.parseLong(args[2]) : 0;
        Path data = Setup.orekitData();
        EventParity.frames();
        AimParity.on = true;
        StateChangeParity.strict = true;
        StateChangeParity.gcrf = EventParity.gcrf; StateChangeParity.teme = EventParity.teme; StateChangeParity.itrf = GnssParity.itrf = EventParity.itrf;
        EventParity.epoch = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, TimeScalesFactory.getUTC());
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, EventParity.epoch);
        try (RustContext ctx = new RustContext(data)) {
            if ("numerical".startsWith(part)) try (RustGravity gravity = new RustGravity(field, EventParity.epoch); RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class),
                    EventParity.epoch.shiftedBy(-5 * 86400), EventParity.epoch.shiftedBy(5 * 86400))) {
                var t = new EventParity.Tools(ctx, planets, List.of());
                Count n = new Count();
                all("numerical", cases, 100 * series + 1, n, (i, r) -> numerical(t, field, gravity, i, r, n));
            }
            if ("free".startsWith(part)) try (var w = new FreeManeuverParity.World()) {
                Count n = new Count();
                all("without a central body", cases / 4, 100 * series + 2, n, (i, r) -> free(w, i, r, n));
            }
            if ("analytical".startsWith(part)) for (Model model : Model.values()) {
                Count n = new Count();
                int own = model.ordinal() < 4 ? cases : cases / 4;
                List<? extends org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements<?>> messages = model.ordinal() < 4 ? List.of() : IntStream.range(0, own).mapToObj(i -> ImpulseParity.near(i, series)).toList();
                all("on " + model, own, 100 * series + 10 + model.ordinal(), n, (i, r) -> analytical(ctx, model, messages.isEmpty() ? null : messages.get(i), i, r, n));
            }
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TRANSFERS DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
