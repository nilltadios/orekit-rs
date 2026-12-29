package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Files;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.ode.nonstiff.DormandPrince853FieldIntegrator;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.DataContext;
import org.orekit.errors.OrekitException;
import org.orekit.errors.OrekitIllegalArgumentException;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.DragForce;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.propagation.numerical.FieldNumericalPropagator;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares the accelerations by all force models, for states and dates with derivatives, with Orekit bit for bit: the value and every derivative of all types of numbers. The states are in inertial frames of a
 * tree, on orbits or moving freely, some of them with the variables of the numbers themselves as coordinates, for which Orekit takes shorter ways. The less common forces are those of ForceParity. Argument: forces of
 * each kind for each type of number.
 */
public final class FieldForceParity {
    private static final MethodHandle FORCES = Native.bind("orekit_rs_field_forces", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int STATE = 12, STATES = 8;
    private static final double MU = Constants.EIGEN5C_EARTH_MU;
    private static final List<String> USUAL = List.of("gravity field", "tides", "third body", "body alone", "body that is followed", "relativity");
    private static final List<String> FLOWN = List.of("sunlight with other bodies", "sunlight with a cone", "sunlight with a cylinder", "ECOM2", "drag that changes");
    private static final RustEphemeris.Body[] BODIES = RustEphemeris.Body.values();

    private final EnvironmentCheck c = new EnvironmentCheck(131);
    private final SplittableRandom r = c.random;

    /** A force for both sides; {@code which} says what of the settings it is. */
    record Case(ForceModel java, int which, int body, RustPropagation.Settings settings) { }

    /** A frame, states in it and the results. */
    record Asked(Case force, Frame frame, AbsoluteDate[] dates, boolean[] orbits, double[][] x) { }

    private double[] state(FieldKind<?> kind, Vector3D p, Vector3D v) {
        int size = kind.size;
        double[] values = {0, p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ(), c.uniform(1, 5000), 0, 0, 0, 0};
        double[] x = new double[STATE * size];
        boolean variables = size >= 7 && (kind.code == 3 || kind.code == 4) && r.nextInt(3) == 0, fixed = r.nextInt(8) == 0, turned = !variables && r.nextBoolean();
        for (int i = 0; i < STATE; i++) for (int k = 0; k < size; k++) {
            double d = fixed || r.nextInt(6) == 0 || i == 0 && !turned ? 0 : c.uniform(-1, 1) * (Math.abs(values[i]) + 1e-3);
            x[i * size + k] = k == 0 ? values[i] : variables && i > 0 && i < 7 ? k == i ? 1 : 0 : d;
        }
        // where a position alone is a variable
        if (variables && r.nextInt(4) == 0) x[r.nextBoolean() ? 4 * size + 2 : size + 3] = 0.5;
        return x;
    }

    private <T extends CalculusFieldElement<T>> void rotation(FieldKind<T> kind, double[] x) {
        double[] q = new double[4 * kind.size];
        for (int i = 0; i < q.length; i++) q[i] = c.uniform(-1, 1);
        FieldRotation<T> turn = new FieldRotation<>(kind.read(q, 0), kind.read(q, kind.size), kind.read(q, 2 * kind.size), kind.read(q, 3 * kind.size), true);
        kind.write(turn.getQ0(), x, 8 * kind.size); kind.write(turn.getQ1(), x, 9 * kind.size); kind.write(turn.getQ2(), x, 10 * kind.size); kind.write(turn.getQ3(), x, 11 * kind.size);
    }

    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Asked a, int i) {
        Numbers<T> x = new Numbers<>(kind, a.x[i]);
        Results<T> out = new Results<>(kind);
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.dates[i], x.next());
        FieldPVCoordinates<T> pv = new FieldPVCoordinates<>(x.vector(), x.vector());
        T mass = x.next();
        FieldRotation<T> q = new FieldRotation<>(x.next(), x.next(), x.next(), x.next(), false);
        try {
            FieldVector3D<T> zero = FieldVector3D.getZero(kind.field);
            FieldAttitude<T> attitude = new FieldAttitude<>(date, a.frame, q, zero, zero);
            FieldSpacecraftState<T> state = a.orbits[i] ? new FieldSpacecraftState<>(new FieldCartesianOrbit<>(pv, a.frame, date, kind.field.getZero().newInstance(MU)), attitude)
                : new FieldSpacecraftState<>(new FieldAbsolutePVCoordinates<>(a.frame, date, pv), attitude);
            state = state.withMass(mass);
            out.vector(a.force.java.acceleration(state, a.force.java.getParameters(kind.field)));
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return nothing(kind, 3); }
        return out.row(3);
    }

    /** What the Rust side writes where it gives an error. */
    private static double[] nothing(FieldKind<?> kind, int count) {
        double[] none = new double[count * kind.size];
        for (int k = 0; k < count; k++) none[k * kind.size] = Double.NaN;
        return none;
    }

    /** The satellite after a flight that starts in this state. */
    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Asked a, int i, Flight f) {
        Numbers<T> x = new Numbers<>(kind, a.x[i]);
        Results<T> out = new Results<>(kind);
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.dates[i], x.next());
        FieldPVCoordinates<T> pv = new FieldPVCoordinates<>(x.vector(), x.vector());
        T mass = x.next();
        FieldRotation<T> q = new FieldRotation<>(x.next(), x.next(), x.next(), x.next(), false);
        try {
            FieldVector3D<T> zero = FieldVector3D.getZero(kind.field);
            FieldSpacecraftState<T> state = new FieldSpacecraftState<>(new FieldCartesianOrbit<>(pv, a.frame, date, kind.field.getZero().newInstance(MU)), new FieldAttitude<>(date, a.frame, q, zero, zero)).withMass(mass);
            var p = new FieldNumericalPropagator<T>(new DormandPrince853FieldIntegrator<T>(kind.field, f.min, f.max, f.absolute, f.relative), new LofOffset(a.frame, f.axes));
            p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
            p.setInitialState(state);
            p.addForceModel(a.force.java);
            var end = p.propagate(date.shiftedBy(f.span)).getPVCoordinates();
            // the integrators of Orekit go on when nothing is a number any more, the port ends with an error
            if (end.getPosition().toVector3D().isNaN()) return nothing(kind, 6);
            out.vector(end.getPosition());
            out.vector(end.getVelocity());
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { return nothing(kind, 6); }
        return out.row(6);
    }

    /** The limits of the steps, the accuracy, how long it takes, and the axes that the satellite follows. */
    record Flight(double min, double max, double[] absolute, double[] relative, double span, LOFType axes) {
        MemorySegment write(Arena arena) {
            MemorySegment s = arena.allocate(8 * 18, 8);
            s.setAtIndex(JAVA_DOUBLE, 0, min); s.setAtIndex(JAVA_DOUBLE, 1, max);
            MemorySegment.copy(absolute, 0, s, JAVA_DOUBLE, 16, 7); MemorySegment.copy(relative, 0, s, JAVA_DOUBLE, 72, 7);
            s.setAtIndex(JAVA_DOUBLE, 16, span); s.set(JAVA_INT, 136, RustAttitudes.axes(axes)[0]);
            return s;
        }
    }

    private Flight flight() {
        double[] absolute = new double[7], relative = new double[7];
        double accuracy = Math.pow(10, c.uniform(-3, 1));
        for (int i = 0; i < 7; i++) absolute[i] = i < 3 ? accuracy : i < 6 ? accuracy * 1e-3 : 1e-3;
        return new Flight(1e-3, 300, absolute, relative, (r.nextBoolean() ? 1 : -1) * c.uniform(600, 7000), List.of(LOFType.VVLH, LOFType.TNW, LOFType.QSW).get(r.nextInt(3)));
    }

    private <T extends CalculusFieldElement<T>> void compare(RustContext context, World world, String name, FieldKind<T> kind, List<Case> cases, Frame itrf, List<Known> frames, boolean flying) {
        List<Asked> all = new ArrayList<>();
        List<Flight> flights = new ArrayList<>();
        int results = flying ? 6 : 3;
        MemorySegment out = c.allocate((long) results * cases.size() * STATES * kind.size);
        for (Case force : cases) try (RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false)); Arena arena = Arena.ofConfined()) {
            Known known = r.nextInt(3) == 0 || force.which == 5 ? frames.get(r.nextInt(frames.size())) : frames.getFirst();
            if (flying) known = frames.getFirst();
            Flight flight = flight();
            flights.add(flight);
            AbsoluteDate[] dates = new AbsoluteDate[STATES];
            boolean[] orbits = new boolean[STATES];
            double[][] x = new double[STATES][];
            MemorySegment moves = arena.allocate(JAVA_INT, STATES);
            for (int i = 0; i < STATES; i++) {
                CartesianOrbit o = ForceParity.state(r, i);
                dates[i] = i % 4 == 3 ? dates[i - 1] : o.getDate();
                PVCoordinates pv = FramesFactory.getGCRF().getTransformTo(known.orekit(), dates[i]).transformPVCoordinates(o.getPVCoordinates());
                x[i] = state(kind, pv.getPosition(), pv.getVelocity());
                rotation(kind, x[i]);
                // Orekit does not take a free motion into the frame of what hides the Sun (F233)
                orbits[i] = flying || r.nextInt(4) > 0 || name.startsWith("empirical") || name.contains("other bodies") || name.contains("ellipsoid");
                moves.setAtIndex(JAVA_INT, i, orbits[i] ? 1 : 0);
            }
            int ground = tree.earth(world.context(IERSConventions.IERS_2010, false), RustEarthFrames.Name.ITRF.ordinal());
            MemorySegment part = out.asSlice(8L * results * all.size() * STATES * kind.size, 8L * results * STATES * kind.size);
            MemorySegment way = flying ? flight.write(arena) : MemorySegment.NULL;
            long rc;
            try {
                rc = (long) FORCES.invokeExact(context.handle, RustPropagation.write(arena, force.settings), tree.handle, world.ephemeris.handle, kind.code, force.which, force.body, ground, known.rust().applyAsInt(tree),
                    (long) STATES, RustTles.epochs(arena, List.of(dates)), moves, c.rows(STATES, i -> x[i]), way, part);
            } catch (Throwable e) { throw RustTroposphere.wrap(e); }
            if (rc != 0) c.expect("the force is understood: " + name, false);
            all.add(new Asked(force, known.orekit(), dates, orbits, x));
        }
        c.compare(name + (flying ? " in a propagation, " : ", ") + kind.name, all.size() * STATES, out, i -> {
            if (Boolean.getBoolean("names")) {
                Asked a = all.get(i / STATES);
                double[] w = flying ? orekit(kind, a, i % STATES, flights.get(i / STATES)) : orekit(kind, a, i % STATES);
                int bad = 0;
                for (int k = 0; k < w.length; k++) if (Double.doubleToLongBits(w[k]) != Double.doubleToLongBits(out.getAtIndex(JAVA_DOUBLE, (long) i * w.length + k))) bad++;
                var model = a.force.java instanceof org.orekit.forces.drag.AbstractDragForceModel d ? d.getAtmosphere().getClass().getSimpleName() : "";
                System.out.println("NAME " + name + " " + kind.name + " " + i + " bad " + bad + " " + a.frame + " orbit " + a.orbits[i % STATES] + " " + model + " " + Arrays.toString(Arrays.copyOf(a.x[i % STATES], Math.min(9, kind.size))) + Arrays.toString(Arrays.copyOfRange(a.x[i % STATES], kind.size, kind.size + Math.min(9, kind.size))));
            }
            return flying ? orekit(kind, all.get(i / STATES), i % STATES, flights.get(i / STATES)) : orekit(kind, all.get(i / STATES), i % STATES);
        });
    }

    private Case less(String kind, RustPropagation.Settings settings) {
        var both = ForceParity.draw(kind, r, new ForceParity.Around(null, ForceParity.DATE.shiftedBy(-80 * 86400), 160 * 86400));
        ForceModel java = both.java();
        boolean own = java instanceof DragForce && r.nextInt(3) == 0;
        if (own) java = new DragForce(((DragForce) java).getAtmosphere(), ((DragForce) java).getSpacecraft(), false);
        return new Case(java, own ? 7 : 0, 0, settings.with(List.of(RustForces.More.of(RustManeuvers.Law.of(new FrameAlignedProvider(FramesFactory.getGCRF())), List.of(both.rust())))));
    }

    private static RustPropagation.Settings with(RustPropagation.Settings s, RustTides tides) {
        return new RustPropagation.Settings(s.gravity(), s.ephemeris(), s.bodies(), s.relativity(), s.weather(), s.bulge(), s.mu(), s.radius(), s.flattening(), s.minStep(), s.maxStep(), s.fast(), s.threads(), tides);
    }

    private Case usual(String kind, RustPropagation.Settings settings, NormalizedSphericalHarmonicsProvider field, List<ForceModel> tides, List<RustTides> rustTides, Frame itrf) {
        int body = r.nextInt(BODIES.length);
        CelestialBody other = BodyFramesParity.body(Center.valueOf(BODIES[body].name()));
        return switch (kind) {
            case "gravity field" -> new Case(new HolmesFeatherstoneAttractionModel(itrf, field), 1, 0, settings);
            case "tides" -> { int k = r.nextInt(tides.size()); yield new Case(tides.get(k), 2, 0, with(settings, rustTides.get(k))); }
            case "third body" -> new Case(new ThirdBodyAttraction(other), 3, body, settings);
            case "body alone" -> new Case(new SingleBodyAbsoluteAttraction(other), 4, body, settings);
            case "body that is followed" -> new Case(new SingleBodyRelativeAttraction(other), 5, body, settings);
            default -> new Case(new Relativity(settings.mu()), 6, 0, settings);
        };
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 12;
        String only = args.length > 1 ? args[1] : "";
        FieldForceParity p = new FieldForceParity();
        ForceParity.compare((ctx, planets, field, gravity) -> {
            var data = Setup.orekitData();
            try (World world = new World(data, ForceParity.DATE.shiftedBy(-90 * 86400), ForceParity.DATE.shiftedBy(90 * 86400))) {
                List<Known> frames = new ArrayList<>(world.earth());
                frames.addAll(world.bodies());
                frames.removeIf(k -> !k.orekit().isPseudoInertial());
                var parts = new EarthFramesParity.Exact(IERSConventions.IERS_2010, false, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));
                Frame itrf = world.exact(FramesFactory.getITRF(IERSConventions.IERS_2010, true), parts);
                ForceParity.earth = ForceParity.ground = new OneAxisEllipsoid(ForceParity.RADIUS, ForceParity.FLATTENING, itrf);
                var ut1 = new UT1Scale(FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true), TimeScalesFactory.getUTC()) { };
                double ae = field.getAe(), mu = field.getMu();
                List<ForceModel> tides = List.of(new SolidTides(itrf, ae, mu, TideSystem.ZERO_TIDE, true, 600, 1, IERSConventions.IERS_2010, ut1, CelestialBodyFactory.getSun(), CelestialBodyFactory.getMoon()),
                    new OceanTides(itrf, ae, mu, true, 600, 1, 4, 4, IERSConventions.IERS_2010, ut1, DataContext.getDefault().getGravityFields()));
                List<RustTides> rustTides = List.of(new RustTides(ae, mu, new RustTides.Solid(true, true), null),
                    new RustTides(ae, mu, null, new RustTides.Ocean(Files.readAllBytes(data.resolve("fes2004_Cnm-Snm.dat")), 4, 4, true)));
                var settings = ForceParity.settings(world.ephemeris, gravity, mu);
                if (!Boolean.getBoolean("flown")) for (String name : Stream.concat(USUAL.stream(), ForceParity.KINDS.stream().filter(k -> !k.startsWith("engine"))).filter(k -> k.contains(only)).toList()) {
                    int count = name.equals("light from the Earth") ? Math.max(1, n / 4) : n;
                    for (FieldKind<?> kind : FieldOrbitParity.kinds())
                        p.compare(ctx, world, name, kind, IntStream.range(0, count).mapToObj(i -> USUAL.contains(name) ? p.usual(name, settings, field, tides, rustTides, itrf) : p.less(name, settings)).toList(), itrf, frames, false);
                }
                // those that make the integration start anew, for a few types of numbers
                for (String name : FLOWN.stream().filter(k -> k.contains(only)).toList()) for (FieldKind<?> kind : FieldOrbitParity.kinds()) if (List.of(0, 2, 3, 6).contains(kind.code))
                    p.compare(ctx, world, name, kind, IntStream.range(0, Math.max(1, n / 4)).mapToObj(i -> p.less(name, settings)).toList(), itrf, frames, true);
                rustTides.forEach(RustTides::close);
            }
            p.c.finish();
        });
    }
}
