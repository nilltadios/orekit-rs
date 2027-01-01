package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Function;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.ode.events.Action;
import org.hipparchus.ode.nonstiff.DormandPrince853FieldIntegrator;
import org.orekit.attitudes.*;
import org.orekit.attitudes.transitions.models.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.FieldKeplerianPropagator;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.FieldNumericalPropagator;
import org.orekit.propagation.semianalytical.dsst.FieldDSSTPropagator;
import org.orekit.rust.AttitudeFramesParity.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares laws of attitude that follow each other at events which a propagation with derivatives finds itself (AttitudesSequence, AttitudesSwitcher) with Orekit bit for bit: two-body motion by formula and integrated, also with mean elements, forward,
 * backward and on again from where it ended, with one to three events and transitions or without. Argument: satellites for each type of number and kind of propagation.
 */
public final class FieldSwitchingParity {
    private static final MethodHandle RELAYED = Native.bind("orekit_rs_relayed_attitudes", FunctionDescriptor.of(JAVA_INT,
        ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final int ROW = 13, TIMES = 8, LEGS = 2, WAYS = 4;
    private static final double MU = Constants.EIGEN5C_EARTH_MU;
    private static final Frame GCRF = FramesFactory.getGCRF();
    /** Two events that are the same one can keep a propagation in one place for days (F351): after so many steps Orekit is stopped, and the port, which does the same, is not asked. The 273 of 400 others that reach their end take at most 136. */
    private static final int STEPS = 2000;
    private static final class Endless extends RuntimeException { }
    /** -Dcase=42 -Dof="first derivative" compares only this case, with the numbers that it has among all. */
    private static final int ONE = Integer.getInteger("case", -1);
    private static final String ONLY = System.getProperty("of", "");

    private final EnvironmentCheck c = new EnvironmentCheck(616);
    private final SplittableRandom r = c.random;
    private final Map<String, Integer> met = new TreeMap<>();

    private record Change(int past, int future, int when, int what, int conditions, int then, double duration, double threshold, double interval, double after) {
        void write(MemorySegment s, long i) {
            int[] whole = {past, future, when, what, conditions, then};
            double[] times = {duration, threshold, interval, after};
            MemorySegment.copy(whole, 0, s, JAVA_INT, 56 * i, 6);
            MemorySegment.copy(times, 0, s, JAVA_DOUBLE, 56 * i + 24, 4);
        }
        EventDetector detector(AbsoluteDate start) {
            var how = new EventDetectionSettings(interval, threshold, 100);
            org.orekit.propagation.events.handlers.EventHandler handler = (s, d, increasing) -> List.of(Action.CONTINUE, Action.STOP, Action.RESET_DERIVATIVES).get(then);
            return switch (what) {
                case 0 -> new SingleDateDetector(start.shiftedBy(after)).withDetectionSettings(how).withHandler(handler);
                case 1 -> new NodeDetector(how, handler, GCRF);
                default -> new ApsideDetector(how, handler);
            };
        }
    }

    private static AttitudeProvider law(List<AttitudeProvider> laws, List<Change> changes, boolean atOnce, AbsoluteDate start) {
        if (atOnce) {
            var all = new AttitudesSwitcher();
            all.resetActiveProvider(laws.getFirst());
            for (Change k : changes) all.addSwitchingCondition(laws.get(k.past), laws.get(k.future), k.detector(start), (k.when & 1) != 0, (k.when & 2) != 0, null);
            return all;
        }
        var all = new AttitudesSequence();
        all.resetActiveProvider(laws.getFirst());
        for (Change k : changes) all.addSwitchingCondition(laws.get(k.past), laws.get(k.future), k.detector(start), (k.when & 1) != 0, (k.when & 2) != 0,
            new TanyginTransitionModel(k.duration, AngularDerivativesFilter.values()[k.conditions - 1]), null);
        return all;
    }

    private <T extends CalculusFieldElement<T>> void put(FieldKind<T> kind, double[] out, int row, FieldSpacecraftState<T> s) {
        Results<T> r = new Results<>(kind);
        r.vector(s.getPosition());
        r.rotation(s.getAttitude().getRotation());
        r.vector(s.getAttitude().getSpin());
        r.vector(s.getAttitude().getRotationAcceleration());
        System.arraycopy(r.row(ROW), 0, out, row * ROW * kind.size, ROW * kind.size);
    }

    private <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, int how, AttitudeProvider law, Frame frame, AbsoluteDate start, double[] place, double[] legs, double[] times) {
        double[] out = new double[LEGS * (TIMES + 1) * ROW * kind.size];
        Arrays.fill(out, Double.NaN);
        int[] done = {0}, steps = {0};
        try {
            Numbers<T> x = new Numbers<>(kind, place);
            FieldAbsoluteDate<T> date = new FieldAbsoluteDate<>(kind.field, start);
            T mu = kind.field.getZero().newInstance(MU), mass = kind.field.getZero().newInstance(1000);
            FieldOrbit<T> orbit = new FieldCartesianOrbit<>(new FieldPVCoordinates<>(x.vector(), x.vector()), frame, date, mu);
            FieldPropagator<T> p;
            if (how == 0) p = new FieldKeplerianPropagator<>(orbit, law, mu, mass);
            else {
                double[] errors = how >= 2 ? new double[] {1e-2, 1e-9, 1e-9, 1e-9, 1e-9, 1e-9, 1e-3} : new double[] {1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 1e-3};
                if (how >= 2) orbit = new FieldEquinoctialOrbit<>(orbit);
                var integrator = new DormandPrince853FieldIntegrator<>(kind.field, 0.01, 300, errors, new double[7]);
                var initial = new FieldSpacecraftState<>(orbit, law.getAttitude(orbit, date, frame)).withMass(mass);
                if (how == 3) {
                    var averaged = new FieldDSSTPropagator<T>(integrator, PropagationType.MEAN, law);
                    averaged.setInitialState(initial, PropagationType.MEAN);
                    p = averaged;
                } else {
                    var numerical = new FieldNumericalPropagator<T>(integrator, law);
                    numerical.setOrbitParamsType(how == 2 ? OrbitParamsType.EQUINOCTIAL : OrbitParamsType.CARTESIAN);
                    numerical.setPositionAngleType(PositionAngleType.MEAN);
                    numerical.setInitialState(initial);
                    p = numerical;
                }
            }
            for (int leg = 0; leg < LEGS; leg++) {
                int first = leg;
                p.clearStepHandlers();
                p.setStepHandler(step -> {
                    if (++steps[0] > STEPS) throw new Endless();
                    AbsoluteDate a = step.getPreviousState().getDate().toAbsoluteDate(), b = step.getCurrentState().getDate().toAbsoluteDate();
                    for (int i = 0; i < TIMES; i++) {
                        AbsoluteDate at = start.shiftedBy(times[first * TIMES + i]);
                        if (at.isBetweenOrEqualTo(a, b)) put(kind, out, first * (TIMES + 1) + i, step.getInterpolatedState(new FieldAbsoluteDate<>(kind.field, at)));
                    }
                });
                put(kind, out, leg * (TIMES + 1) + TIMES, p.propagate(new FieldAbsoluteDate<>(kind.field, start.shiftedBy(legs[leg]))));
                done[0]++;
            }
            met.merge("ends", 1, Integer::sum);
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { met.merge("refused", 1, Integer::sum); }
        // what a leg gives before it fails depends on who asks first
        Arrays.fill(out, done[0] * (TIMES + 1) * ROW * kind.size, out.length, Double.NaN);
        return out;
    }

    private <T extends CalculusFieldElement<T>> void compare(World world, FieldKind<T> kind, int n) throws Exception {
        MemorySegment out = c.allocate((long) WAYS * n * LEGS * (TIMES + 1) * ROW * kind.size);
        List<double[]> want = new ArrayList<>();
        AbsoluteDate near = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e8, 6e8));
        AttitudeFramesParity.flights(world, r, near, 1, (tree, all) -> {
            all.withDerivatives();
            for (int i = 0; i < WAYS * n; i++) try (Arena arena = Arena.ofConfined()) {
                int how = i % WAYS, count = 2 + r.nextInt(3);
                List<Usable> laws = new ArrayList<>();
                while (laws.size() < count) laws.add(all.usable());
                boolean atOnce = r.nextInt(3) == 0;
                double period = 5000 + 9000 * r.nextDouble(), a = Math.cbrt(MU * Math.pow(period / (2 * Math.PI), 2));
                Orbit o = new KeplerianOrbit(a, c.uniform(0.001, 0.1), c.uniform(0.1, 3), c.uniform(0, 6), c.uniform(0, 6), c.uniform(0, 6), PositionAngleType.MEAN, GCRF, near, MU);
                double[] p = o.getPosition().toArray(), v = o.getVelocity().toArray(), place = new double[6 * kind.size];
                for (int j = 0; j < 6; j++) for (int s = 0; s < kind.size; s++) place[j * kind.size + s] = s == 0 ? j < 3 ? p[j] : v[j - 3] : r.nextInt(5) == 0 ? 0 : c.uniform(-1, 1) * (j < 3 ? 100 : 0.1);
                double direction = r.nextBoolean() ? 1 : -1;
                double[] legs = {direction * c.uniform(1000, 12000), 0}, times = new double[LEGS * TIMES];
                legs[1] = r.nextInt(3) == 0 ? -legs[0] : legs[0] + direction * c.uniform(100, 6000);
                for (int k = 0; k < LEGS; k++) for (int j = 0; j < TIMES; j++) times[k * TIMES + j] = c.uniform(k == 0 ? 0 : legs[0], legs[k]);
                List<Change> changes = new ArrayList<>();
                int now = 0;
                for (int k = 1 + r.nextInt(3); k > 0; k--) {
                    int next = r.nextInt(count), what = r.nextInt(3);
                    double threshold = Math.pow(10, c.uniform(-9, -4));
                    // now and then right where the first leg ends and the second one begins
                    double after = r.nextInt(3) == 0 ? legs[0] + r.nextInt(2) * c.uniform(-2, 2) * threshold : direction * c.uniform(0, 9000);
                    changes.add(new Change(direction > 0 ? now : next, direction > 0 ? next : now, 1 + r.nextInt(3), what, atOnce ? 0 : 1 + r.nextInt(3), r.nextInt(6) == 0 ? 1 : r.nextInt(2) * 2, Math.pow(10, c.uniform(0.5, 3)),
                        threshold, c.uniform(60, 900), after));
                    if (r.nextInt(4) > 0) now = next;
                }
                if (ONE >= 0 && (i != ONE || !kind.name.equals(ONLY))) continue;
                MemorySegment given = arena.allocate(56L * changes.size(), 8);
                for (int k = 0; k < changes.size(); k++) changes.get(k).write(given, k);
                long[] code = RustFramedAttitudes.Law.following(laws.stream().map(Usable::rust).toList(), 0, true, List.of()).code();
                double[] expected;
                try { expected = orekit(kind, how, law(laws.stream().map(Usable::orekit).toList(), changes, atOnce, near), GCRF, near, place, legs, times); }
                catch (Endless e) { met.merge("never ends", 1, Integer::sum); continue; }
                int rc;
                try {
                    rc = (int) RELAYED.invokeExact(tree.handle, world.ephemeris.handle, kind.code, arena.allocateFrom(JAVA_LONG, code), (long) code.length, RustFrameTree.GCRF, RustTles.epochs(arena, List.of(near)), MU, how,
                        arena.allocateFrom(JAVA_DOUBLE, place), (long) changes.size(), given, (long) LEGS, arena.allocateFrom(JAVA_DOUBLE, legs), (long) TIMES, arena.allocateFrom(JAVA_DOUBLE, times),
                        out.asSlice(8L * want.size() * LEGS * (TIMES + 1) * ROW * kind.size, 8L * LEGS * (TIMES + 1) * ROW * kind.size));
                } catch (Throwable e) { throw RustTroposphere.wrap(e); }
                if (rc != 0) c.expect("the laws are understood", false);
                want.add(expected);
                if (Boolean.getBoolean("names")) { int w = LEGS * (TIMES + 1) * ROW * kind.size, bad = 0, first = -1; for (int j = 0; j < w; j++) if (!MathParity.same(want.getLast()[j], out.getAtIndex(JAVA_DOUBLE, (long) (want.size() - 1) * w + j))) { if (bad++ == 0) first = j / (ROW * kind.size); }
                System.out.println("NAME " + (bad > 0 ? "BAD row " + first + " " : "ok ") + kind.name + " " + (want.size() - 1) + " how " + how + " at once " + atOnce + " " + changes + " legs " + Arrays.toString(legs) + laws.stream().map(Usable::kind).toList()); }
            }
        });
        c.compare("laws that follow each other, " + kind.name, want.size(), out, want::get);
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 12;
        FieldSwitchingParity p = new FieldSwitchingParity();
        var data = Setup.orekitData();
        try (World world = new World(data, AbsoluteDate.J2000_EPOCH.shiftedBy(-2e8), AbsoluteDate.J2000_EPOCH.shiftedBy(7e8))) {
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.compare(world, kind, n);
        }
        System.out.println("  " + p.met);
        p.c.finish();
    }
}
