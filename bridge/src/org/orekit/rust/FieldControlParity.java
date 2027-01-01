package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.Field;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.hipparchus.util.MathArrays;
import org.orekit.control.indirect.adjoint.*;
import org.orekit.control.indirect.adjoint.cost.*;
import org.orekit.frames.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares the adjoint equations of optimal control with derivatives (FieldCartesianAdjointDerivativesProvider and all kinds of FieldCartesianCost) with Orekit bit for bit, the value and
 * every derivative, for all types of numbers and in frames of a tree: the thrust, the rates of the adjoint variables, the Hamiltonian, the running cost and the functions that tell when the control changes.
 * Arguments: states for each cost and choice of forces, and maybe a type of numbers.
 */
public final class FieldControlParity {
    private static final MethodHandle CONTROL = Native.bind("orekit_rs_field_control", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PULL = Native.bind("orekit_rs_own_pull", FunctionDescriptor.ofVoid(JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = 18, RESULTS = 15;
    private static final double MU = Constants.EIGEN5C_EARTH_MU;
    private static final String NAME = "adjoint";

    private final EnvironmentCheck c = new EnvironmentCheck(209);
    private final SplittableRandom r = c.random;

    /** The origin of a frame. */
    private record Origin(Frame of) implements ExtendedPositionProvider {
        @Override public Vector3D getPosition(AbsoluteDate date, Frame frame) { return of.getStaticTransformTo(frame, date).transformPosition(Vector3D.ZERO); }
        @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getPosition(FieldAbsoluteDate<T> date, Frame frame) { return of.getStaticTransformTo(frame, date).transformPosition(Vector3D.ZERO); }
    }

    /** One force, for both sides. */
    private record Pull(int kind, Pair frame, double gm, double radius, double j2) {
        CartesianAdjointEquationTerm orekit() {
            return switch (kind) {
                case 0 -> new CartesianAdjointKeplerianTerm(gm);
                case 1 -> new CartesianAdjointSingleBodyTerm(gm, new Origin(frame.orekit()));
                case 2 -> new CartesianAdjointThirdBodyTerm(gm, new Origin(frame.orekit()));
                case 3 -> new CartesianAdjointJ2Term(gm, radius, j2, frame.orekit());
                case 4 -> new CartesianAdjointInertialTerm(frame.orekit());
                default -> new Dragged(gm, radius);
            };
        }
    }

    /** An acceleration as a user may write one: an attraction that swings with the date, and a resistance that is less farther out. */
    private static final class Dragged extends AbstractCartesianAdjointEquationTerm {
        private final double gm, radius;
        Dragged(double gm, double radius) { this.gm = gm; this.radius = radius; }
        @Override protected Vector3D getAcceleration(AbsoluteDate date, double[] y, Frame frame) {
            Vector3D p = new Vector3D(y[0], y[1], y[2]), v = new Vector3D(y[3], y[4], y[5]);
            double r = p.getNorm(), swing = FastMath.cos(date.durationFrom(AbsoluteDate.J2000_EPOCH) * 1e-4) * 0.1 + 1;
            return p.scalarMultiply(1 / (r * r * r) * -gm * swing).add(v.scalarMultiply(FastMath.exp(r / -radius) * v.getNorm() * -1e-9));
        }
        @Override protected <T extends CalculusFieldElement<T>> FieldVector3D<T> getFieldAcceleration(FieldAbsoluteDate<T> date, T[] y, Frame frame) {
            FieldVector3D<T> p = new FieldVector3D<>(y[0], y[1], y[2]), v = new FieldVector3D<>(y[3], y[4], y[5]);
            T r = p.getNorm(), swing = date.durationFrom(AbsoluteDate.J2000_EPOCH).multiply(1e-4).cos().multiply(0.1).add(1);
            return p.scalarMultiply(r.multiply(r).multiply(r).reciprocal().multiply(-gm).multiply(swing)).add(v.scalarMultiply(r.divide(-radius).exp().multiply(v.getNorm()).multiply(-1e-9)));
        }
    }

    /** The part of such an acceleration in the equations without derivatives. */
    private void own(int n, AbsoluteDate start) throws Throwable {
        double radius = 1e7;
        List<double[]> orekit = new ArrayList<>();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment when = arena.allocate(JAVA_DOUBLE, 2L * n), x = arena.allocate(JAVA_DOUBLE, 12L * n), out = arena.allocate(JAVA_DOUBLE, 7L * n);
            for (int i = 0; i < n; i++) {
                AbsoluteDate date = start.shiftedBy(c.uniform(-3e8, 3e8));
                PVCoordinates pv = LofParity.state(r, i, true);
                double[] y = {pv.getPosition().getX(), pv.getPosition().getY(), pv.getPosition().getZ(), pv.getVelocity().getX(), pv.getVelocity().getY(), pv.getVelocity().getZ()};
                double[] adjoint = IntStream.range(0, 6).mapToDouble(k -> r.nextInt(12) == 0 ? -0.0 : c.uniform(-1, 1)).toArray();
                FieldCoordinateCases.write(when, 2L * i, date);
                MemorySegment.copy(y, 0, x, JAVA_DOUBLE, 96L * i, 6);
                MemorySegment.copy(adjoint, 0, x, JAVA_DOUBLE, 96L * i + 48, 6);
                var term = new Dragged(MU, radius);
                double[] all = Arrays.copyOf(term.getRatesContribution(date, y, adjoint, FramesFactory.getGCRF()), 7);
                all[6] = term.getHamiltonianContribution(date, y, adjoint, FramesFactory.getGCRF());
                orekit.add(all);
            }
            PULL.invokeExact(MU, radius, (long) n, when, x, out);
            c.compare("an acceleration of one's own, plain numbers", n, out, orekit::get);
        }
    }

    private static <T extends CalculusFieldElement<T>> FieldCartesianCost<T> cost(int kind, Field<T> field, T flow, T thrust, T weight) {
        return switch (kind) {
            case 0 -> new FieldCartesianFlightDurationCost<>(NAME, flow, thrust);
            case 1 -> new FieldUnboundedCartesianEnergyNeglectingMass<>(NAME, field);
            case 2 -> new FieldUnboundedCartesianEnergy<>(NAME, flow);
            case 3 -> new FieldBoundedCartesianEnergy<>(NAME, flow, thrust);
            case 4 -> new FieldCartesianFuelCost<>(NAME, flow, thrust);
            case 5 -> new FieldQuadraticPenaltyCartesianFuel<>(NAME, flow, thrust, weight);
            default -> new FieldLogarithmicBarrierCartesianFuel<>(NAME, flow, thrust, weight);
        };
    }

    private static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, int cost, Frame frame, List<Pull> pulls, double[] x, AbsoluteDate from) {
        Numbers<T> in = new Numbers<>(kind, x);
        var pv = new FieldPVCoordinates<>(in.vector(), in.vector());
        T mass = in.next();
        T[] adjoint = in.some(7);
        T flow = in.next(), thrust = in.next(), weight = in.next();
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, from, in.next());
        Results<T> r = new Results<>(kind);
        r.orNothing(RESULTS, () -> {
            FieldCartesianCost<T> price = cost(cost, kind.field, flow, thrust, weight);
            var provider = new FieldCartesianAdjointDerivativesProvider<>(price, pulls.stream().map(Pull::orekit).toArray(CartesianAdjointEquationTerm[]::new));
            T[] own = Arrays.copyOf(adjoint, price.getAdjointDimension());
            var state = new FieldSpacecraftState<>(new FieldAbsolutePVCoordinates<>(frame, date, pv)).withMass(mass).addAdditionalData(NAME, own);
            var rates = provider.combinedDerivatives(state);
            T[] main = rates.getMainStateDerivativesIncrements(), others = rates.getAdditionalDerivatives();
            for (int i = 3; i < 7; i++) r.put(main[i]);
            for (int i = 0; i < 7; i++) r.put(i < others.length ? others[i] : kind.field.getZero());
            r.put(provider.evaluateHamiltonian(state));
            r.put(price.getCostDerivativeProvider("cost").combinedDerivatives(state).getAdditionalDerivatives()[0]);
            List<T> switches = price.getFieldEventDetectors(kind.field).map(d -> d.g(state)).toList();
            for (int i = 0; i < 2; i++) if (i < switches.size()) r.put(switches.get(i)); else r.put(Double.NaN);
        });
        return r.row(RESULTS);
    }

    private static double[][] rust(FieldKind<?> kind, RustFrameTree tree, int cost, int frame, List<Pull> pulls, List<double[]> all, List<AbsoluteDate> dates) {
        int n = all.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment terms = arena.allocate(32L * pulls.size() + 8, 8), x = arena.allocate(JAVA_DOUBLE, (long) n * GIVEN * kind.size), when = arena.allocate(JAVA_DOUBLE, 2L * n), out = arena.allocate(JAVA_DOUBLE, (long) n * RESULTS * kind.size);
            for (int i = 0; i < pulls.size(); i++) {
                Pull p = pulls.get(i);
                MemorySegment.copy(new int[] {p.kind, p.frame.rust()}, 0, terms, JAVA_INT, 32L * i, 2);
                MemorySegment.copy(new double[] {p.gm, p.radius, p.j2}, 0, terms, JAVA_DOUBLE, 32L * i + 8, 3);
            }
            for (int i = 0; i < n; i++) {
                MemorySegment.copy(all.get(i), 0, x, JAVA_DOUBLE, 8L * i * GIVEN * kind.size, GIVEN * kind.size);
                FieldCoordinateCases.write(when, 2L * i, dates.get(i));
            }
            CONTROL.invokeExact(tree.handle, kind.code, cost, frame, (long) pulls.size(), terms, (long) n, x, when, out);
            return RustFrameTree.rows(out, n, RESULTS * kind.size);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** Numbers whose derivatives are a part of a given size; some have none. */
    private void put(FieldKind<?> kind, double[] x, int at, double size, double... values) {
        boolean none = r.nextInt(8) == 0;
        for (int j = 0; j < values.length; j++) {
            x[(at + j) * kind.size] = values[j];
            for (int k = 1; k < kind.size; k++) x[(at + j) * kind.size + k] = none ? 0 : r.nextInt(8) == 0 ? (r.nextBoolean() ? 0.0 : -0.0) : size * c.uniform(-1, 1) * Math.pow(10, c.uniform(-3, 0));
        }
    }

    private double[] item(FieldKind<?> kind, int cost, int i) {
        double[] x = new double[GIVEN * kind.size];
        PVCoordinates pv = LofParity.state(r, i, true);
        double mass = c.uniform(10, 1000), thrust = Math.pow(10, c.uniform(-2, 1)) * (r.nextInt(8) == 0 ? -1 : 1), flow = i % 3 == 0 ? 0 : Math.pow(10, c.uniform(-5, -3)) * (r.nextBoolean() ? 1 : -1);
        put(kind, x, 0, 1e6, pv.getPosition().toArray());
        put(kind, x, 3, 1e3, pv.getVelocity().toArray());
        put(kind, x, 6, 1, mass);
        // the thrust is off, on, or in between; now and then there is no direction for it
        double size = mass * (cost == 2 || cost == 3 ? Math.abs(thrust) * c.uniform(0, 2) : c.uniform(0, 2) * (r.nextBoolean() ? 1 : 1 + Math.abs(thrust)));
        Vector3D along = new Vector3D(size, new Vector3D(c.uniform(-3, 3), c.uniform(-1.5, 1.5)));
        put(kind, x, 7, 1, c.uniform(-1, 1), c.uniform(-1, 1), c.uniform(-1, 1));
        put(kind, x, 10, size, i % 29 == 7 ? new double[3] : along.toArray());
        put(kind, x, 13, 1, c.uniform(-100, 100));
        put(kind, x, 14, 1e-4, flow);
        if (flow == 0 && i % 9 > 0) Arrays.fill(x, 14 * kind.size, 15 * kind.size, i % 6 == 0 ? 0.0 : -0.0);
        put(kind, x, 15, 1, thrust);
        put(kind, x, 16, 0.1, c.uniform(0, 1));
        put(kind, x, 17, 1, r.nextInt(3) == 0 ? 0 : c.uniform(-100, 100));
        return x;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 100;
        String only = args.length > 1 ? String.join(" ", Arrays.asList(args).subList(1, args.length)) : "";
        var p = new FieldControlParity();
        var costs = List.of("duration", "energy without mass", "energy", "bounded energy", "fuel", "quadratic fuel", "barrier fuel");
        AbsoluteDate start = new AbsoluteDate(2015, 1, 1, TimeScalesFactory.getTDB());
        try (World world = new World(Setup.orekitData(), start, start.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            Pair gcrf = new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF);
            List<Pair> earth = world.earth().stream().map(k -> k.in(tree)).toList(), inertial = earth.stream().filter(k -> k.orekit().isPseudoInertial()).toList(), bodies = new ArrayList<>();
            for (int i = 0; i < 12; i++) {
                Transform change = new Transform(AbsoluteDate.J2000_EPOCH, new Transform(AbsoluteDate.J2000_EPOCH, new Vector3D(Math.pow(10, p.c.uniform(5, 9)), new Vector3D(p.c.uniform(-3, 3), p.c.uniform(-1.5, 1.5)))),
                    new Transform(AbsoluteDate.J2000_EPOCH, new Rotation(new Vector3D(p.c.uniform(-3, 3), p.c.uniform(-1.5, 1.5)), p.c.uniform(-3, 3), RotationConvention.FRAME_TRANSFORM)));
                // some that move and turn faster and faster
                if (i % 2 == 1) change = new Transform(change.getDate(), new PVCoordinates(change.getTranslation(), ManeuverParity.vector(p.r).scalarMultiply(1e3), ManeuverParity.vector(p.r)),
                    new AngularCoordinates(change.getRotation(), ManeuverParity.vector(p.r).scalarMultiply(1e-4), ManeuverParity.vector(p.r).scalarMultiply(1e-7)));
                Pair above = i % 3 == 0 ? gcrf : earth.get(p.r.nextInt(earth.size()));
                bodies.add(new Pair(new Frame(above.orekit(), change, "body " + i, false), tree.fixed(above.rust(), change, "body " + i, false)));
            }
            // only changes to a peer tell whether the derivatives by the date are lost where the oblate body is derived by the position
            Pair oblate = earth.stream().filter(k -> !k.orekit().isPseudoInertial()).findFirst().orElseThrow();
            bodies.getFirst().orekit().setPeerCaching(oblate.orekit(), 10);
            tree.peer(bodies.getFirst().rust(), oblate.rust(), 10);
            int compared = 0, found = 0;
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) for (int cost = 0; cost < costs.size(); cost++) for (int forces = 0; forces < 7; forces++) {
                int which = forces, price = cost;
                List<Pull> pulls = IntStream.range(0, which == 5 ? 5 : 1).mapToObj(k -> {
                    int sort = which == 5 ? p.r.nextInt(6) : which == 6 ? 5 : which;
                    Pair at = sort == 4 ? inertial.get(p.r.nextInt(inertial.size())) : sort == 3 ? which == 3 && price % 2 == 0 ? oblate : earth.get(p.r.nextInt(earth.size())) : bodies.get(p.r.nextInt(bodies.size()));
                    return new Pull(sort, at, MU * Math.pow(10, p.c.uniform(-3, 0)), Constants.WGS84_EARTH_EQUATORIAL_RADIUS, 1.0826e-3);
                }).toList();
                Pair frame = which == 3 && price % 2 == 0 ? bodies.getFirst() : p.r.nextInt(3) == 0 ? gcrf : p.r.nextBoolean() ? bodies.get(p.r.nextInt(bodies.size())) : earth.get(p.r.nextInt(earth.size()));
                List<double[]> all = IntStream.range(0, n).mapToObj(i -> p.item(kind, price, i)).toList();
                List<AbsoluteDate> dates = IntStream.range(0, n).mapToObj(i -> start.shiftedBy(p.c.uniform(0, 3e8))).toList();
                String name = costs.get(cost) + ", " + List.of("attraction of the origin", "of a body alone", "of a body", "of an oblate body", "frame that turns", "five forces", "an acceleration of one's own").get(which) + ", " + kind.name;
                if (!name.contains(only)) continue;
                double[][] rust = rust(kind, tree, cost, frame.rust(), pulls, all, dates), orekit = IntStream.range(0, n).mapToObj(i -> orekit(kind, price, frame.orekit(), pulls, all.get(i), dates.get(i))).toArray(double[][]::new);
                p.c.compare(name, n, p.c.rows(n, i -> rust[i]), i -> orekit[i]);
                compared++;
                if (Arrays.stream(orekit).filter(row -> Double.isFinite(row[11 * kind.size])).count() > n / 2) found++;
            }
            // there are none if the body is in the middle of the frame
            p.c.expect("%d of %d with results".formatted(found, compared), found >= 0.9 * compared);
            p.own(50 * n, start);
        }
        p.c.finish();
    }
}
