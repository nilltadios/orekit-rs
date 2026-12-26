package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.FieldAttitude;
import org.orekit.control.heuristics.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.FieldDateDetector;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;
import org.orekit.utils.Constants;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares impulses with derivatives that are given or found from an orbit, and the orbit and mass after them, with Orekit's FieldImpulseManeuver and the package control.heuristics
 * bit for bit: the value and every derivative, for all types of numbers, all sets of elements, and both directions of time. Argument: items for each type.
 */
public final class FieldAimParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_aim_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle AIMS = Native.bind("orekit_rs_field_aims", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = count(0), RESULTS = count(1), CHOICES = count(2), ORBIT = 27;
    private static final Frame FRAME = FramesFactory.getGCRF();

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** The set of elements, the kind of angle, whether rates are given, the aim, the cost, and whether time runs forward. */
    record Item(double[] x, AbsoluteDate date, int[] choices) { }

    private final FieldOrbitParity p = new FieldOrbitParity();
    private final EnvironmentCheck c = p.c;
    private final FieldOrbitCases orbits = new FieldOrbitCases(p);
    /** Impulses, those that are cut to the largest size, and those without a result, for each aim. */
    private final long[][] met = new long[3][3];

    private Item item(FieldKind<?> kind, int i) {
        SplittableRandom r = c.random;
        double mu = Constants.EIGEN5C_EARTH_MU;
        int[] k = {r.nextInt(4), r.nextInt(3), r.nextInt(2), r.nextInt(3), r.nextInt(4), r.nextInt(2)};
        double[] v = new double[GIVEN];
        System.arraycopy(orbits.elements(k[0], FieldOrbitCases.ANGLES[k[1]], mu), 0, v, 0, 6);
        if (k[0] == 0) for (int j = 0; j < 3; j++) v[9 + j] = c.uniform(-9, 9); else for (int j = 0; j < 6; j++) v[6 + j] = r.nextInt(3) == 0 ? 0 : v[j] * Math.pow(10, c.uniform(-9, -5));
        v[12] = mu; v[13] = p.p.special(1e3); v[14] = c.uniform(100, 1000); v[15] = c.uniform(50, 450);
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e9, 1e9)), at = date.shiftedBy(v[13]);
        // the direction as FieldImpulseManeuver.init finds it: infinitely far away no date is later than another
        k[5] = at.shiftedBy(k[5] != 0 ? 100 : -100).durationFrom(at) >= 0 ? 1 : 0;
        Rotation q = r.nextInt(3) == 0 ? Rotation.IDENTITY : new Rotation(new Vector3D(c.uniform(-1, 1), c.uniform(-1, 1), c.uniform(-1, 1)), c.uniform(-3, 3), RotationConvention.VECTOR_OPERATOR);
        v[16] = q.getQ0(); v[17] = q.getQ1(); v[18] = q.getQ2(); v[19] = q.getQ3();
        if (k[3] == 0) for (int j = 0; j < 3; j++) v[20 + j] = r.nextInt(8) == 0 ? 0 : c.uniform(-1, 1) * Math.pow(10, c.uniform(-3, 3));
        else {
            v[20] = r.nextInt(3) == 0 ? Double.POSITIVE_INFINITY : (r.nextInt(6) == 0 ? -1 : 1) * Math.pow(10, c.uniform(-2, 4));
            // near the axis of the orbit, or an orbit that does not reach so far
            v[21] = (k[0] == 0 || r.nextInt(3) == 0 ? 8e6 : Math.abs(v[0])) * c.uniform(0.6, 2) * (r.nextInt(9) == 0 ? -1 : 1);
        }
        double[] x = new double[GIVEN * kind.size];
        double slope = Math.pow(10, c.uniform(-6, 0));
        boolean still = i % 7 == 0;
        for (int j = 0; j < GIVEN; j++) for (int s = 0; s < kind.size; s++) {
            double size = (Math.abs(v[j]) + 1e-3) * slope;
            x[j * kind.size + s] = s == 0 ? v[j] : still || Double.isInfinite(v[j]) || r.nextInt(6) == 0 ? 0 : c.uniform(-size, size);
        }
        return new Item(x, date, k);
    }

    private <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Item a) {
        Results<T> r = new Results<>(kind);
        Numbers<T> in = new Numbers<>(kind, a.x);
        T[] values = in.some(6), rates = in.some(6);
        T mu = in.next();
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, a.date, in.next());
        T mass = in.next(), isp = in.next();
        FieldRotation<T> rotation = new FieldRotation<>(in.next(), in.next(), in.next(), in.next(), false);
        FieldVector3D<T> vector = in.vector();
        int[] k = a.choices;
        boolean forward = k[5] != 0;
        FieldOrbit<T> orbit = FieldOrbitCases.orNull(() -> FieldOrbitCases.SETS[k[0]].mapArrayToOrbit(values, k[2] == 0 ? null : rates, FieldOrbitCases.ANGLES[k[1]], at, mu, FRAME));
        if (orbit == null) { while (r.all.size() < RESULTS) r.put(Double.NaN); return r.row(RESULTS); }
        T most = vector.getX();
        // without a limit there is a constructor of its own
        boolean free = most.getReal() == Double.POSITIVE_INFINITY;
        FieldImpulseProvider<T> provider = switch (k[3]) {
            case 0 -> FieldImpulseProvider.of(vector);
            case 1 -> free ? new FieldSmaChangingImpulseProvider<>(vector.getY()) : new FieldSmaChangingImpulseProvider<>(most, vector.getY());
            default -> free ? new FieldCircularizingImpulseProvider<>(kind.field) : new FieldCircularizingImpulseProvider<>(most);
        };
        FieldVector3D<T> none = FieldVector3D.getZero(kind.field);
        FieldSpacecraftState<T> state = FieldOrbitCases.orNull(() -> new FieldSpacecraftState<>(orbit, new FieldAttitude<>(at, FRAME, rotation, none, none)).withMass(mass));
        FieldVector3D<T> change = state == null ? null : FieldOrbitCases.orNull(() -> provider.getImpulse(state, forward));
        met[k[3]][change == null || Double.isNaN(change.getX().getReal()) ? 2 : k[3] > 0 && Math.abs(change.getNorm().getReal() / Math.abs(most.getReal()) - 1) < 1e-12 ? 1 : 0]++;
        if (change == null) r.vector(new Vector3D(Double.NaN, Double.NaN, Double.NaN)); else r.vector(change);
        FieldSpacecraftState<T> after = state == null ? null : FieldOrbitCases.orNull(() -> {
            var maneuver = new FieldImpulseManeuver<>(new FieldDateDetector<>(at), null, provider, isp, Control3DVectorCostType.values()[k[4]]);
            maneuver.init(state, at.shiftedBy(forward ? 100 : -100));
            return maneuver.getHandler().resetState(maneuver, state);
        });
        if (after == null) r.put(Double.NaN); else r.put(after.getMass());
        orbits.describe(r, a.date, () -> { if (after == null) throw new org.orekit.errors.OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR); return after.getOrbit(); });
        return r.row(RESULTS);
    }

    private <T extends CalculusFieldElement<T>> void compare(FieldKind<T> kind, int n) {
        List<Item> items = new ArrayList<>();
        for (int i = 0; i < n; i++) items.add(item(kind, i));
        MemorySegment x = c.rows(n, i -> items.get(i).x), dates = c.allocate(2L * n), choices = c.arena.allocate(4L * CHOICES * n, 8), out = c.allocate((long) n * RESULTS * kind.size);
        for (int i = 0; i < n; i++) {
            FieldCoordinateCases.write(dates, 2L * i, items.get(i).date);
            for (int j = 0; j < CHOICES; j++) choices.setAtIndex(JAVA_INT, (long) CHOICES * i + j, items.get(i).choices[j]);
        }
        try { AIMS.invokeExact(kind.code, (long) n, x, dates, choices, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        c.compare("impulses, " + kind.name, n, out, i -> orekit(kind, items.get(i)));
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 5000;
        FieldAimParity a = new FieldAimParity();
        for (FieldKind<?> kind : FieldOrbitParity.kinds()) a.compare(kind, n);
        List<String> names = List.of("given", "for a semi-major axis", "for a circular orbit");
        for (int i = 0; i < 3; i++) {
            System.out.printf("  %s: %,d impulses, %,d cut to the largest size, %,d without a result%n", names.get(i), a.met[i][0], a.met[i][1], a.met[i][2]);
            a.c.expect("every kind of impulse " + names.get(i) + " occurs", a.met[i][0] > 0 && (i == 0 || a.met[i][1] > 0 && a.met[i][2] > 0));
        }
        a.c.finish();
    }
}
