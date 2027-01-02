package org.orekit.rust;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.RealMatrix;
import org.hipparchus.ode.events.Action;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.inertia.InertialForces;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.functions.PlaneCrossingFunction;
import org.orekit.propagation.numerical.*;
import org.orekit.propagation.numerical.cr3bp.CR3BPForceModel;
import org.orekit.propagation.sampling.*;
import org.orekit.rust.LocalFramesParity.Pair;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.RustThreeBody.Constraint;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/** Compares motion without a central body, in the frames of all bodies, and multiple shooting there with Orekit, bit for bit. */
public final class FreeMotionParity {
    static final BodyFrame GCRF = new BodyFrame(Center.EARTH, Axes.ICRF), ICRF = new BodyFrame(Center.SOLAR_SYSTEM_BARYCENTER, Axes.ICRF);

    /** One spacecraft: its motion and what Orekit adds for the forces near the Earth. */
    record Trip(Pair frame, Motion motion, List<ForceModel> others, CR3BPSystem system, RustPropagation.Settings set, RustPropagation.Job job) { }

    /** A frame that Orekit takes for an inertial one, unless it turns with a body. */
    static Pair frame(Center center, Axes axes, Center other) throws Exception {
        if (axes.ordinal() < 3) { BodyFrame f = new BodyFrame(center, axes); return new Pair(BodyFramesParity.frame(f), f); }
        Pair p = LocalFramesParity.pair(axes, center, other);
        return new Pair(new Frame(p.orekit().getParent(), p.orekit().getTransformProvider(), p.orekit().getName(), true), p.rust());
    }

    /** All kinds of frames in which a spacecraft can move. */
    static List<Pair> frames() throws Exception {
        List<Pair> frames = new ArrayList<>();
        for (Center c : List.of(Center.EARTH, Center.MOON, Center.SUN, Center.SOLAR_SYSTEM_BARYCENTER, Center.EARTH_MOON, Center.MARS, Center.JUPITER)) for (Axes a : List.of(Axes.ICRF, Axes.EQUATOR, Axes.FIXED)) frames.add(frame(c, a, c));
        for (Axes a : List.of(Axes.L1, Axes.L2, Axes.ROTATING)) for (Center[] c : new Center[][] {{Center.EARTH, Center.MOON}, {Center.SUN, Center.EARTH_MOON}}) frames.add(frame(c[0], a, c[1]));
        return frames;
    }

    /** Orekit takes very many steps, since an engine is switched on and off again and again. */
    static final class Slow extends RuntimeException { }

    /** Why the last call on this thread had no result, and why that of Orekit before had none. */
    private static final ThreadLocal<Throwable> WHY = new ThreadLocal<>(), OREKIT = new ThreadLocal<>();

    static double[] orRefusal(Callable<double[]> call) {
        return ThreeBodyParity.orRefusal(() -> { try { return call.call(); } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException e) { WHY.set(e); throw e; } catch (Lost | org.orekit.errors.OrekitIllegalStateException | org.orekit.errors.OrekitIllegalArgumentException | NullPointerException e) { EstimationParity.rethrowUnlessLimb(e); WHY.set(e); if (ForceParity.ONE >= 0) e.printStackTrace(System.out); return new double[] {1}; } });
    }

    /** Nanoseconds that Orekit and the port have taken since the last output. */
    private static final java.util.concurrent.atomic.LongAdder[] SPENT = {new java.util.concurrent.atomic.LongAdder(), new java.util.concurrent.atomic.LongAdder()};

    private static double[] timed(int side, Callable<double[]> call) {
        long from = System.nanoTime();
        double[] result = orRefusal(call);
        SPENT[side].add(System.nanoTime() - from);
        Throwable why = WHY.get();
        WHY.remove();
        if (side == 0) OREKIT.set(why);
        else {
            Throwable java = OREKIT.get();
            OREKIT.remove();
            if (why instanceof Lost && java != null && !late(java, why) && RustErrors.failed(java)[0] != 1) return new double[] {2};
        }
        return result;
    }

    /** Whether the port says at once that it has no derivatives, and Orekit fails for want of them only where the first engine starts or stops. Such cases differ with -Dstrict=true. */
    private static boolean late(Throwable java, Throwable rust) {
        return !Boolean.getBoolean("strict") && RustPropagation.NO_DERIVATIVES.equals(rust.getMessage()) && Arrays.stream(java.getStackTrace()).anyMatch(e -> e.getClassName().endsWith(".SwitchEventHandler"));
    }

    static ForceModel model(Trip t, Pull p) {
        return switch (p.kind()) {
            case RESTRICTED -> new CR3BPForceModel(t.system);
            case ABSOLUTE -> new SingleBodyAbsoluteAttraction(BodyFramesParity.body(p.body()));
            case RELATIVE -> new SingleBodyRelativeAttraction(BodyFramesParity.body(p.body()));
            case THIRD -> new ThirdBodyAttractionEpoch(BodyFramesParity.body(p.body()));
            case INERTIAL -> new InertialForces(BodyFramesParity.frame(p.from()));
            case INERTIAL_IN -> throw new IllegalArgumentException("a frame of a tree");
        };
    }

    static NumericalPropagator propagator(Trip t) { return propagator(t, p -> { }); }

    /** @param prepare what to do before the detector of the plane is added */
    static NumericalPropagator propagator(Trip t, Consumer<NumericalPropagator> prepare) {
        double[][] tol = t.job.tolerances();
        return propagator(t, prepare, new DormandPrince853Integrator(t.set.minStep(), t.set.maxStep(), tol[0], tol[1]));
    }

    static NumericalPropagator propagator(Trip t, Consumer<NumericalPropagator> prepare, org.hipparchus.ode.ODEIntegrator integrator) {
        var p = new NumericalPropagator(integrator, new FrameAlignedProvider(t.frame.orekit()));
        p.setOrbitParamsType(null);
        p.setIgnoreCentralAttraction(true);
        for (Pull pull : t.motion.pulls()) p.addForceModel(model(t, pull));
        t.others.forEach(p::addForceModel);
        if (!Double.isNaN(t.motion.central())) p.addForceModel(new NewtonianAttraction(t.motion.central()));
        prepare.accept(p);
        Plane plane = t.motion.stop();
        if (plane != null) p.addEventDetector(new PlaneCrossingDetector(new EventDetectionSettings(plane.maxCheck(), plane.threshold(), plane.maxCalls()), (s, d, up) -> Action.STOP,
            new PlaneCrossingFunction(plane.normal(), t.frame.orekit())));
        return p;
    }

    static String name(Trip t, int parameter) {
        return switch (parameter) {
            case 0 -> NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT; case 1 -> DragSensitive.DRAG_COEFFICIENT; case 2 -> RadiationSensitive.REFLECTION_COEFFICIENT;
            default -> BodyFramesParity.body(t.motion.pulls().get(parameter - 3).body()).getName() + AbstractBodyAttraction.ATTRACTION_COEFFICIENT_SUFFIX;
        };
    }

    interface Reader { double[] read(SpacecraftState s); }

    static Case follow(RustContext ctx, Trip t, List<AbsoluteDate> dates, Partials mode, int... parameters) { return follow(ctx, t, p -> { }, dates, mode, parameters); }

    static Case follow(RustContext ctx, Trip t, Consumer<NumericalPropagator> prepare, List<AbsoluteDate> dates, Partials mode, int... parameters) {
        return follow(t, prepare, () -> RustFreeMotion.propagate(ctx, t.set, t.motion, t.job, dates, mode, parameters), () -> new double[0], r -> new double[0], dates, mode, Arrays.stream(parameters).mapToObj(k -> name(t, k)).toList());
    }

    /** @param more what Orekit has found besides after the propagation, as {@code same} reads it from the result of the port */
    static Case follow(Trip t, Consumer<NumericalPropagator> prepare, Callable<Result> port, Supplier<double[]> more, Function<Result, double[]> same, List<AbsoluteDate> dates, Partials mode, List<String> parameters) {
        return follow(t, prepare, d -> { }, s -> { }, port, more, same, dates, mode, parameters);
    }

    /**
     * @param reached told where each step ends
     * @param seen told each state at a wanted date: a second step handler would ask for all attitudes twice, which shows in laws that remember
     */
    static Case follow(Trip t, Consumer<NumericalPropagator> prepare, Consumer<AbsoluteDate> reached, Consumer<SpacecraftState> seen, Callable<Result> port, Supplier<double[]> more, Function<Result, double[]> same,
        List<AbsoluteDate> dates, Partials mode, List<String> parameters) {
        var job = t.job;
        Callable<double[]> orekit = () -> {
            var p = propagator(t, prepare);
            SpacecraftState start = new SpacecraftState(new AbsolutePVCoordinates(t.frame.orekit(), job.start(), job.pv())).withMass(job.mass());
            Reader derivatives = s -> new double[0];
            if (mode == Partials.EPOCH) {
                var equations = new EpochDerivativesEquations("derivatives", p);
                start = equations.setInitialJacobians(start);
                derivatives = s -> s.getAdditionalState("derivatives");
            }
            // Orekit asks for an orbit to set up the columns itself
            if (mode == Partials.PARAMETERS) for (String name : parameters) start = start.addAdditionalData(name, new double[6]);
            p.setInitialState(start);
            if (mode == Partials.PARAMETERS) {
                for (ForceModel f : p.getAllForceModels()) for (ParameterDriver d : f.getParametersDrivers()) d.setSelected(parameters.contains(d.getName()));
                MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
                derivatives = s -> {
                    RealMatrix m = h.getStateTransitionMatrix(s), columns = h.getParametersJacobian(s);
                    double[] v = new double[36 + 6 * parameters.size()];
                    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) v[6 * i + j] = m.getEntry(i, j);
                    for (int k = 0; k < parameters.size(); k++) {
                        int column = h.getJacobiansColumnsNames().indexOf(parameters.get(k));
                        for (int i = 0; i < 6; i++) v[36 + 6 * k + i] = columns.getEntry(i, column);
                    }
                    return v;
                };
            }
            Reader rest = derivatives, all = s -> ThreeBodyParity.flat(s.getPosition(), s.getVelocity(), s.getMass(), rest.read(s));
            List<double[]> sampled = new ArrayList<>();
            boolean forward = job.end().isAfterOrEqualTo(job.start());
            p.getMultiplexer().add(new OrekitStepHandler() {
                int next, steps;
                @Override public void handleStep(OrekitStepInterpolator i) {
                    AbsoluteDate until = GuidanceParity.end(p, i);
                    reached.accept(until);
                    if (++steps > (mode == Partials.NONE ? 20000 : 3000)) throw new Slow();
                    while (next < dates.size() && (forward ? !dates.get(next).isAfter(until) : !dates.get(next).isBefore(until))) {
                        SpacecraftState s = i.getInterpolatedState(dates.get(next++));
                        seen.accept(s);
                        sampled.add(all.read(s));
                    }
                }
            });
            SpacecraftState end = p.propagate(job.end());
            double[] last = all.read(end);
            while (sampled.size() < dates.size()) sampled.add(new double[last.length]);
            return ThreeBodyParity.flat(end.getDate().durationFrom(job.start()), end.getAbsPVA().getAcceleration(), last, ThreeBodyParity.flat(sampled.toArray()), more.get());
        };
        Callable<double[]> rust = () -> {
            Result r = port.call();
            // Orekit gives a date, which has fewer digits
            return ThreeBodyParity.flat(job.start().shiftedBy(r.time()).durationFrom(job.start()), Arrays.copyOfRange(r.slope(), 3, 6), r.last(), ThreeBodyParity.flat((Object[]) r.sampled()), same.apply(r));
        };
        return new Case(job.start() + " for " + job.end().durationFrom(job.start()) + " s in " + t.frame.rust() + " with " + t.motion.pulls(), timed(0, orekit), timed(1, rust));
    }

    /** Where to stop, or null for a motion within the plane: Orekit looks for its start for ever, and the port refuses it after a while. */
    static Plane plane(Vector3D normal, PVCoordinates pv, double maxCheck, double threshold) {
        return pv.getPosition().dotProduct(normal) == 0 && pv.getVelocity().dotProduct(normal) == 0 ? null : new Plane(normal, maxCheck, threshold, 100);
    }

    static List<AbsoluteDate> dates(SplittableRandom r, AbsoluteDate start, double span, int n) { return r.doubles(n).sorted().mapToObj(x -> start.shiftedBy(x * span)).toList(); }

    static double[][] tolerances(double position, double velocity, double relative) {
        return new double[][] {{position, position, position, velocity, velocity, velocity, 1e-6}, {relative, relative, relative, relative, relative, relative, 0}};
    }

    static RustPropagation.Settings settings(RustEphemeris planets, double min, double max) {
        return new RustPropagation.Settings(null, planets, Set.of(), false, null, 4, Double.NaN, PartialsParity.RADIUS, PartialsParity.FLATTENING, min, max, false, 1);
    }

    /** Pulls of up to four different bodies; the third body and the relative attraction need a frame that is not at the body itself. */
    static List<Pull> pulls(SplittableRandom r, BodyFrame frame, boolean relative) {
        List<Center> bodies = new ArrayList<>(List.of(Center.values()));
        bodies.removeAll(List.of(Center.EARTH_MOON, Center.SOLAR_SYSTEM_BARYCENTER));
        List<Pull> pulls = new ArrayList<>();
        for (int i = r.nextInt(4); i >= 0; i--) {
            Center c = i == 0 && bodies.contains(frame.center()) ? frame.center() : bodies.get(r.nextInt(bodies.size()));
            bodies.remove(c);
            boolean own = c == frame.center() || c == frame.other();
            Kind kind = own ? r.nextBoolean() ? Kind.ABSOLUTE : Kind.RELATIVE : List.of(Kind.ABSOLUTE, Kind.THIRD, Kind.RELATIVE).get(r.nextInt(relative ? 3 : 2));
            pulls.add(Pull.of(kind, c, BodyFramesParity.body(c).getGM()));
        }
        return pulls;
    }

    /** Somewhere in the solar system, in any frame. */
    static Trip trip(SplittableRandom r, RustEphemeris planets, List<Pair> frames, int i, AbsoluteDate start) {
        Pair f = frames.get(i % frames.size());
        Center c = f.rust().center();
        boolean turns = f.rust().axes() == Axes.ROTATING, fixed = f.rust().axes() == Axes.FIXED;
        // in a frame that turns with a planet a distant origin has rough rates, and SingleBodyRelativeAttraction adds the apparent acceleration of a distant body: only for a short time
        boolean distant = r.nextInt(8) == 0;
        List<Pull> pulls = pulls(r, f.rust(), !fixed || distant);
        BodyFrame[] inertial = {ICRF, GCRF, new BodyFrame(Center.MARS, Axes.EQUATOR), new BodyFrame(Center.SUN, Axes.ICRF)};
        if (fixed || r.nextInt(3) == 0) pulls.add(r.nextInt(pulls.size() + 1), Pull.inertial(fixed && !distant ? new BodyFrame(c, r.nextBoolean() ? Axes.ICRF : Axes.EQUATOR) : inertial[r.nextInt(4)]));
        double central = r.nextInt(4) == 0 ? BodyFramesParity.body(c).getGM() : r.nextInt(8) == 0 ? 0 : Double.NaN;
        double far = Math.pow(10, 8 + (fixed ? 1 : 3) * r.nextDouble());
        // shorter than a free fall into the body, near which Orekit takes thousands of steps
        double pull = Math.max(BodyFramesParity.body(c).getGM(), turns || f.rust().axes() == Axes.L1 || f.rust().axes() == Axes.L2 ? BodyFramesParity.body(f.rust().other()).getGM() : 0);
        double span = (i % 3 == 0 ? -1 : 1) * r.nextDouble() * Math.min(fixed ? distant ? 60 : 6000 : 30 * 86400, 0.6 * Math.sqrt(far / pull) * far);
        PVCoordinates pv = new PVCoordinates(new Vector3D(far, ShapesParity.unit(r)), new Vector3D(3000 * r.nextDouble(), ShapesParity.unit(r)));
        double precise = Math.pow(10, 3 * r.nextDouble() - 1);
        Plane plane = i % 7 == 0 ? plane(ShapesParity.unit(r), pv, 3600, 1e-6) : null;
        return new Trip(f, new Motion(f.rust(), central, plane, pulls), List.of(), null, settings(planets, 1e-3, 86400),
            new RustPropagation.Job(start, pv, i % 2 == 0 ? 1000 : 1 + 5000 * r.nextDouble(), tolerances(precise, 1e-3 * precise, i % 5 == 0 ? 1e-12 : 0), start.shiftedBy(span)));
    }

    static List<Case> run(List<Callable<Case>> cases) {
        List<Case> done = cases.parallelStream().map(c -> { try { return c.call(); } catch (Exception e) { throw new IllegalStateException(e); } }).toList();
        if (Boolean.getBoolean("all")) for (Case c : done) if (c.orekit().length == 1 && c.rust().length == 1 && c.orekit()[0] != c.rust()[0]) System.out.println("other error in " + c.about());
        double orekit = SPENT[0].sumThenReset() * 1e-9, port = SPENT[1].sumThenReset() * 1e-9;
        System.out.printf("     time of all threads: Orekit %.2f s, the port %.3f s (%.0fx)%n", orekit, port, orekit / port);
        return done;
    }

    static Case shooting(RustContext ctx, SplittableRandom r, Trip t, int arcs, int i) { return shooting(ctx, r, t, p -> { }, arcs, i, false); }

    /** Points of a trajectory between which the arcs almost join. */
    static Case shooting(RustContext ctx, SplittableRandom r, Trip t, Consumer<NumericalPropagator> prepare, int arcs, int i, boolean earth) {
        var job = t.job;
        double span = job.end().durationFrom(job.start()), noise = i % 5 == 0 ? 0 : 1e-5;
        List<AbsoluteDate> dates = IntStream.rangeClosed(1, arcs).mapToObj(k -> job.start().shiftedBy(span * k / arcs)).toList();
        double[][] guess;
        if (earth) {
            // Keep every arc in the comparison even if a force would refuse the initial trajectory.
            var orbit = new org.orekit.orbits.CartesianOrbit(job.pv(), t.frame.orekit(), job.start(), t.set.mu());
            guess = dates.stream().map(d -> ThreeBodyParity.flat(orbit.shiftedBy(d.durationFrom(job.start())).getPVCoordinates())).toArray(double[][]::new);
        } else {
            try { guess = RustFreeMotion.propagate(ctx, t.set, t.motion, job, dates, Partials.NONE).sampled(); } catch (Lost e) { return new Case("no trajectory", new double[2], new double[2]); }
        }
        List<Patch> patches = new ArrayList<>(List.of(new Patch(job.start(), job.pv(), job.mass())));
        double length = i % 3 == 0 ? 1 : 1e8, time = i % 3 == 0 ? 1 : i % 3 == 1 ? 1e5 : 7e4;
        for (int k = 0; k < arcs; k++) {
            // sometimes the last point is at rest in the centre, where there are no local axes: Orekit then finds no attitude for it
            double[] s = k == arcs - 1 && i % 16 == 1 && !t.motion.maneuvers().isEmpty() ? new double[6] : guess[k];
            Vector3D p = new Vector3D(s[0], s[1], s[2]), v = new Vector3D(s[3], s[4], s[5]);
            p = p.add(new Vector3D(noise * p.getNorm() * r.nextDouble(), ShapesParity.unit(r)));
            patches.add(new Patch(dates.get(k).shiftedBy(noise * 100 * r.nextDouble()), new PVCoordinates(p, v.add(new Vector3D(noise * v.getNorm() * r.nextDouble(), ShapesParity.unit(r)))), 1 + 2000 * r.nextDouble()));
        }
        List<Constraint> fixed = new ArrayList<>(), wanted = new ArrayList<>();
        if (i % 2 == 0) for (int c = 0; c < 3; c++) fixed.add(new Constraint(0, c, 0));
        if (i % 4 == 1) for (int c = -1; c < 6; c++) fixed.add(new Constraint(arcs, c, 0));
        if (i % 4 > 1) for (int j = 0; j <= r.nextInt(arcs + 1); j++) fixed.add(new Constraint(r.nextInt(arcs + 1), r.nextInt(-1, 6), 0));
        if (i % 3 > 0) for (int j = 0; j < 1 + i % 5; j++) {
            int patch = r.nextInt(arcs + 1), component = r.nextInt(6);
            wanted.add(new Constraint(patch, component, ThreeBodyParity.flat(patches.get(patch).pv())[component] * (1 + 1e-6 * r.nextDouble())));
        }
        if (earth) return EarthShooting.limited(i, ctx, Collections.nCopies(arcs, t), prepare, patches, fixed, wanted, length, time, 1e-9, 4);
        return shooting(Collections.nCopies(arcs, t), prepare, patches, fixed, wanted, length, time, 1e-9, 4,
            () -> RustFreeMotion.shoot(ctx, Collections.nCopies(arcs, t.set), Collections.nCopies(arcs, t.motion), Collections.nCopies(arcs, job.tolerances()), patches, fixed, wanted, length, time, 1e-9, 4));
    }

    /** One propagator and one set of epoch derivatives per arc. */
    static Case shooting(List<Trip> trips, Consumer<NumericalPropagator> prepare, List<Patch> patches, List<Constraint> fixed, List<Constraint> wanted,
            double length, double time, double tolerance, int iterations, Callable<List<Patch>> port) {
        Trip t = trips.getFirst();
        var job = t.job;
        Callable<double[]> orekit = () -> {
            List<SpacecraftState> states = new ArrayList<>();
            for (Patch p : patches) states.add(new SpacecraftState(new AbsolutePVCoordinates(t.frame.orekit(), p.date(), p.pv())).withMass(p.mass()));
            List<NumericalPropagator> propagators = trips.stream().map(arc -> propagator(arc, prepare)).toList();
            var shooter = new MultipleShooter(states, propagators, propagators.stream().map(p -> new EpochDerivativesEquations("derivatives", p)).toList(), tolerance, iterations);
            shooter.setScaleLength(length);
            shooter.setScaleTime(time);
            for (Constraint c : fixed) if (c.component() < 0) shooter.setEpochFreedom(c.patch(), false); else shooter.setPatchPointComponentFreedom(c.patch(), c.component(), false);
            for (Constraint c : wanted) shooter.addConstraint(c.patch(), c.component(), c.value());
            return result(shooter.compute().stream().map(s -> new Patch(s.getDate(), s.getPVCoordinates(), s.getMass())).toList(), job.start());
        };
        Callable<double[]> rust = () -> {
            try {
                return result(port.call(), job.start());
            } catch (IllegalArgumentException e) {
                // Orekit then has to refuse as well
                if (RustPropagation.NO_DERIVATIVES.equals(e.getMessage())) return new double[] {1};
                throw e;
            }
        };
        return new Case(trips.size() + " arcs, " + fixed.size() + " fixed, " + wanted.size() + " wanted in " + t.frame.rust() + " with " + t.motion.pulls(), timed(0, orekit), timed(1, rust));
    }

    static double[] result(List<Patch> patches, AbsoluteDate from) {
        // A single double loses the low bits of the attoseconds.
        double[] all = ThreeBodyParity.flat(patches.stream().map(p -> (Object) ThreeBodyParity.flat((double) p.date().getSeconds(), (double) (int) p.date().getAttoSeconds(), (double) p.date().getAttoSeconds(), p.date().durationFrom(from), p.pv(), p.mass())).toArray());
        // if the last equations are singular, Orekit returns states that are not numbers; before that it throws
        return Arrays.stream(all).anyMatch(Double::isNaN) ? new double[] {1} : all;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 800;
        Setup.orekitData();
        TimeScale tdb = TimeScalesFactory.getTDB();
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, tdb);
        List<Pair> frames = frames();
        SplittableRandom r = Seeds.random(41);
        // the planets for longer than the cases, since corrections of multiple shooting move dates by years
        try (var w = new PartialsParity.World();
             var planets = new RustEphemeris(Setup.ephemeris(w.data), EnumSet.allOf(RustEphemeris.Body.class), new AbsoluteDate(1990, 1, 1, tdb), new AbsoluteDate(2149, 1, 1, tdb))) {
            if (args.length > 1 && args[1].equals("shooting")) {
                var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, w.date);
                try (var g = new RustGravity(field, w.date); var tides = new RustTides(field.getAe(), field.getMu(), new RustTides.Solid(true, true), null)) {
                    EarthShooting.run(w, planets, g, field, tides, n);
                }
                report();
                return;
            }
            for (Partials mode : Partials.values()) {
                List<Callable<Case>> cases = new ArrayList<>();
                for (int i = 0; i < (mode == Partials.NONE ? n : n / 2); i++) {
                    AbsoluteDate start = from.shiftedBy((1 + 32 * r.nextDouble()) * 365.25 * 86400);
                    Trip t = trip(r, planets, frames, i, start);
                    int[] parameters = mode != Partials.PARAMETERS || i % 3 == 0 ? new int[0] : IntStream.range(0, t.motion.pulls().size()).filter(k -> Set.of(Kind.ABSOLUTE, Kind.RELATIVE).contains(t.motion.pulls().get(k).kind()))
                        .map(k -> k + 3).toArray();
                    if (parameters.length > 0 && !Double.isNaN(t.motion.central()) && i % 2 == 0) { parameters = Arrays.copyOf(parameters, parameters.length + 1); parameters[parameters.length - 1] = 0; }
                    int[] wanted = parameters;
                    List<AbsoluteDate> dates = dates(r, start, t.job.end().durationFrom(start), 4);
                    // zeros of the matrix have signs at the start
                    if (mode == Partials.EPOCH && i % 4 == 0) dates = Stream.concat(Stream.of(start), dates.stream().skip(1)).toList();
                    List<AbsoluteDate> at = dates;
                    cases.add(() -> follow(w.ctx, t, at, mode, wanted));
                }
                ThreeBodyParity.compare("motion in frames of bodies, partials " + mode, run(cases));
            }

            CR3BPSystem system = CR3BPFactory.getEarthMoonCR3BP();
            Pair rotating = new Pair(system.getRotatingFrame(), new BodyFrame(Center.EARTH, Axes.ROTATING, Center.MOON));
            for (Partials mode : Partials.values()) {
                List<Callable<Case>> cases = new ArrayList<>();
                for (int i = 0; i < n / 4; i++) {
                    AbsoluteDate start = AbsoluteDate.ARBITRARY_EPOCH.shiftedBy(100 * r.nextDouble());
                    PVCoordinates pv = new PVCoordinates(new Vector3D(0.4 + 0.9 * r.nextDouble(), ShapesParity.unit(r)), new Vector3D(r.nextDouble(), ShapesParity.unit(r)));
                    double span = (i % 3 == 0 ? -1 : 1) * 4 * r.nextDouble(), precise = Math.pow(10, -6 - 6 * r.nextDouble());
                    Plane plane = i % 2 == 0 ? plane(i % 4 == 0 ? Vector3D.PLUS_J : ShapesParity.unit(r), pv, 0.05, 1e-10) : null;
                    List<Pull> pulls = new ArrayList<>(List.of(Pull.restricted(system.getMassRatio())));
                    if (i % 5 == 0) pulls.add(Pull.restricted(system.getMassRatio()));
                    Trip t = new Trip(rotating, new Motion(rotating.rust(), Double.NaN, plane, pulls), List.of(), system, settings(planets, 1e-4, 0.5),
                        new RustPropagation.Job(start, pv, 1000, tolerances(precise, precise, 0), start.shiftedBy(span)));
                    List<AbsoluteDate> dates = dates(r, start, span, 4);
                    cases.add(() -> follow(w.ctx, t, dates, mode));
                }
                ThreeBodyParity.compare("restricted problem, partials " + mode, run(cases));
            }

            var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, w.date);
            Pair earth = new Pair(FramesFactory.getGCRF(), GCRF);
            try (RustGravity g = new RustGravity(field, w.date); RustTides tides = new RustTides(field.getAe(), field.getMu(), new RustTides.Solid(true, true), null)) {
                for (Partials mode : Partials.values()) {
                    List<Callable<Case>> cases = new ArrayList<>();
                    for (int i = 0; i < n / 12; i++) {
                        AbsoluteDate start = w.date.shiftedBy(1e6 * r.nextDouble());
                        double span = (i % 3 == 0 ? -1 : 1) * 40000 * r.nextDouble();
                        PVCoordinates pv = PropagationParity.orbit(r, start, field.getMu()).getPVCoordinates();
                        boolean light = i % 2 == 0, drag = i % 5 < 2, relative = i % 3 == 0, tide = i % 10 == 9, third = i % 4 == 0;
                        List<Pull> pulls = new ArrayList<>(List.of(Pull.of(relative ? Kind.RELATIVE : Kind.ABSOLUTE, Center.EARTH, BodyFramesParity.body(Center.EARTH).getGM())));
                        pulls.add(Pull.of(Kind.THIRD, Center.SUN, BodyFramesParity.body(Center.SUN).getGM()));
                        if (i % 7 == 0) pulls.add(0, Pull.inertial(ICRF));
                        var job = new RustPropagation.Job(start, pv, 200 + 500 * r.nextDouble(), tolerances(0.1, 1e-4, 0), start.shiftedBy(span), light ? 20 * r.nextDouble() : 0, 1.3, drag ? 5 * r.nextDouble() : 0, 2.2);
                        List<ForceModel> others = new ArrayList<>(List.of(new HolmesFeatherstoneAttractionModel(w.exact.itrf, field)));
                        if (third) others.add(new ThirdBodyAttraction(CelestialBodyFactory.getMoon()));
                        if (i % 3 == 1) others.add(new Relativity(field.getMu()));
                        if (light) others.add(new SolarRadiationPressure(CelestialBodyFactory.getSun(), w.earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
                        if (drag) others.add(new DragForce(w.harris, new IsotropicDragBuilder(job.dragArea()).addDragCoeff(job.dragCoefficient()).build()));
                        if (tide) others.add(new HolmesFeatherstoneAttractionModel(w.exact.itrf, w.exact.solid(field.getAe(), field.getMu(), new RustTides.Solid(true, true))));
                        var set = new RustPropagation.Settings(g, planets, third ? Set.of(RustEphemeris.Body.MOON) : Set.of(), i % 3 == 1, null, 4, field.getMu(), PartialsParity.RADIUS, PartialsParity.FLATTENING, 0.001, 1000, false, 1,
                            tide ? tides : null);
                        Trip t = new Trip(earth, new Motion(GCRF, Double.NaN, i % 11 == 0 ? plane(Vector3D.PLUS_K, pv, 600, 1e-6) : null, pulls), others, null, set, job);
                        List<Integer> wanted = new ArrayList<>();
                        if (mode == Partials.PARAMETERS && i % 4 != 3) { wanted.add(0); wanted.add(i % 7 == 0 ? 4 : 3); if (light) wanted.add(2); if (drag) wanted.add(1); }
                        List<AbsoluteDate> dates = dates(r, start, span, 4);
                        cases.add(() -> follow(w.ctx, t, dates, mode, wanted.stream().mapToInt(k -> k).toArray()));
                    }
                    ThreeBodyParity.compare("forces near the Earth, partials " + mode, run(cases));
                }
                EarthShooting.run(w, planets, g, field, tides, Math.max(4, n / 16));
            }

            List<Callable<Case>> shots = new ArrayList<>();
            for (int i = 0; i < n / 8; i++) {
                AbsoluteDate start = from.shiftedBy((1 + 32 * r.nextDouble()) * 365.25 * 86400);
                Trip t = trip(r, planets, frames, i, start);
                Trip on = new Trip(t.frame, new Motion(t.motion.frame(), t.motion.central(), null, t.motion.pulls()), t.others, null, t.set, t.job);
                // more than eight arcs make matrices that Hipparchus keeps in blocks
                int arcs = i % 16 == 7 ? 12 : i % 16 == 15 ? 9 : 1 + i % 5, k = i;
                SplittableRandom own = r.split();
                shots.add(() -> shooting(w.ctx, own, on, arcs, k));
            }
            ThreeBodyParity.compare("multiple shooting", run(shots));
        }
        try (var world = new ControlParity.World()) {
            BodyFramesParity.failures += ControlFrames.compare(world, Math.max(8, n / 4), true);
            BodyFramesParity.failures += ControlShootingParity.compare(world, Math.max(4, n / 100), true);
        }
        report();
    }

    static void report() {
        System.out.println("  " + RustErrors.compared());
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(BodyFramesParity.failures == 0 ? 0 : 1);
    }
}
