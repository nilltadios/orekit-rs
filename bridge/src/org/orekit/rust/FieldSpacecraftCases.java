package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Supplier;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.FieldAttitude;
import org.orekit.errors.*;
import org.orekit.frames.Frame;
import org.orekit.orbits.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.Pair;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** States of satellites with derivatives, made from the same numbers on both sides, and all there is to know about one. */
final class FieldSpacecraftCases {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_spacecraft_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    static final int GIVEN = count(0), CHOICES = count(1), STATE = count(3), ORBIT = 27;
    static final String[] NAMES = {"one", "two", "three"};

    static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** The numbers of a state, the dates and frames of its path and attitude, and what is chosen: how the path is made, elements, angle, and the lengths of data and rates. */
    record Given(double[] x, AbsoluteDate date, AbsoluteDate turned, Pair in, Pair seen, int[] how) {
        int[] choices() {
            int[] all = new int[CHOICES];
            System.arraycopy(how, 0, all, 0, 3);
            all[3] = in.rust();
            all[4] = seen.rust();
            System.arraycopy(how, 3, all, 5, 6);
            return all;
        }
    }

    private final EnvironmentCheck c;
    private final SplittableRandom r;
    private final FieldOrbitCases orbits;

    FieldSpacecraftCases(EnvironmentCheck c) { this.c = c; this.r = c.random; this.orbits = new FieldOrbitCases(new FieldOrbitParity()); }

    /** What the supplier gives, or null where Orekit throws one of its exceptions, or fails for want of a check, or finds that it contradicts itself. */
    static <R> R orNull(Supplier<R> s) {
        try { return s.get(); }
        catch (OrekitException | OrekitIllegalArgumentException | OrekitIllegalStateException | OrekitInternalError | MathRuntimeException | ArrayIndexOutOfBoundsException | NoSuchElementException | ClassCastException e) { return null; }
    }

    static boolean works(Runnable run) { return orNull(() -> { run.run(); return true; }) != null; }

    /** Results that are none where Orekit throws an exception. */
    static <T extends CalculusFieldElement<T>> void orNothing(Results<T> r, int n, Runnable run) {
        int before = r.all.size();
        if (works(run)) return;
        while (r.all.size() > before) r.all.removeLast();
        for (int i = 0; i < n; i++) r.put(Double.NaN);
    }

    /** Coordinates that are in the frame that is asked for, unlike Orekit's, see F233. */
    static final class Place<T extends CalculusFieldElement<T>> extends FieldAbsolutePVCoordinates<T> {
        Place(FieldAbsolutePVCoordinates<T> p) { super(p.getFrame(), p.getPVCoordinates()); }
        @Override public FieldVector3D<T> getPosition(FieldAbsoluteDate<T> at, Frame to) {
            FieldVector3D<T> own = super.getPosition(at, getFrame());
            return to == getFrame() ? own : getFrame().getStaticTransformTo(to, at).transformPosition(own);
        }
        @Override public Place<T> shiftedBy(T dt) { return new Place<>(super.shiftedBy(dt)); }
        @Override public Place<T> shiftedBy(double dt) { return new Place<>(super.shiftedBy(dt)); }
        @Override public Place<T> shiftedBy(TimeOffset dt) { return new Place<>(super.shiftedBy(dt)); }
    }

    @SuppressWarnings("unchecked")
    static <T extends CalculusFieldElement<T>> FieldSpacecraftState<T> read(FieldKind<T> kind, Numbers<T> in, Given g) {
        FieldPVCoordinates<T> place = in.place();
        T[] values = in.some(6), rates = in.some(6);
        T mu = in.next();
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, g.date, in.next());
        FieldAngularCoordinates<T> turn = in.turn();
        FieldAttitude<T> attitude = new FieldAttitude<>(FieldCoordinateCases.at(kind, g.turned, in.next()), g.seen.orekit(), turn);
        T mass = in.next(), massRate = in.next();
        T[][] numbers = (T[][]) new CalculusFieldElement<?>[3][], slopes = (T[][]) new CalculusFieldElement<?>[3][];
        for (int k = 0; k < 3; k++) numbers[k] = in.some(3);
        for (int k = 0; k < 3; k++) slopes[k] = in.some(3);
        OrbitParamsType set = FieldOrbitCases.SETS[g.how[1]];
        PositionAngleType angle = FieldOrbitCases.ANGLES[g.how[2]];
        Frame frame = g.in.orekit();
        return orNull(() -> {
            FieldSpacecraftState<T> s = switch (g.how[0]) {
                case 0, 1 -> new FieldSpacecraftState<>(set.mapArrayToOrbit(values, g.how[0] == 0 ? null : rates, angle, at, mu, frame), attitude, mass, null, null);
                case 2 -> new FieldSpacecraftState<>(FieldOrbitCases.through(g.how[1], new TimeStampedFieldPVCoordinates<>(at, place), mu, frame), attitude, mass, null, null);
                default -> new FieldSpacecraftState<>(new Place<>(new FieldAbsolutePVCoordinates<>(frame, at, place)), attitude, mass, null, null);
            };
            s = s.withMassRate(massRate);
            for (int k = 0; k < 3; k++) {
                int n = g.how[3 + k];
                if (n >= 20) s = s.addAdditionalData(NAMES[k], (long) (n - 20));
                else if (n >= 10) s = s.addAdditionalData(NAMES[k], n - 10);
                else if (n == 1) s = s.addAdditionalData(NAMES[k], numbers[k][0]);
                else if (n >= 0) s = s.addAdditionalData(NAMES[k], Arrays.copyOf(numbers[k], n));
                if (g.how[6 + k] >= 0) s = s.addAdditionalStateDerivative(NAMES[k], Arrays.copyOf(slopes[k], g.how[6 + k]));
            }
            return s;
        });
    }

    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> void named(Results<T> r, List<String> names, Map<String, Object> things, boolean inOrder) {
        for (String name : NAMES) {
            int at = names.indexOf(name);
            Object thing = things.get(name);
            r.put(at < 0 || inOrder ? at : 0);
            if (thing instanceof Integer n) { r.put(1); r.put(n); r.put(0.0); r.put(0.0); }
            else if (thing instanceof Long n) { r.put(1); r.put(100.0 + n); r.put(0.0); r.put(0.0); }
            else {
                T[] numbers = thing == null ? (T[]) new CalculusFieldElement<?>[0] : (T[]) thing;
                r.put(numbers.length);
                for (int k = 0; k < 3; k++) if (k < numbers.length) r.put(numbers[k]); else r.put(0.0);
            }
        }
    }

    /** All there is to know about a state, or nothing where Orekit throws an exception. */
    <T extends CalculusFieldElement<T>> void describe(Results<T> r, List<Pair> frames, AbsoluteDate date, boolean inOrder, Supplier<FieldSpacecraftState<T>> make) {
        FieldSpacecraftState<T> s = orNull(make);
        if (s == null) { for (int i = 0; i < STATE; i++) r.put(Double.NaN); return; }
        r.put(s.isOrbitDefined() ? 1 : 0);
        r.put(number(frames, s.getFrame()));
        r.put(s.getDate().durationFrom(date));
        r.put(s.getDate().hasZeroField() ? 1 : 0);
        if (s.isOrbitDefined()) orbits.describe(r, date, s::getOrbit); else for (int i = 0; i < ORBIT; i++) r.put(Double.NaN);
        orNothing(r, 3, () -> r.vector(s.getPosition()));
        orNothing(r, 9, () -> r.place(s.getPVCoordinates()));
        r.put(number(frames, s.getAttitude().getReferenceFrame()));
        r.put(s.getAttitude().getDate().durationFrom(date));
        r.turn(s.getAttitude().getOrientation());
        r.put(s.getMass());
        r.put(s.getMassRate());
        List<String> names = new ArrayList<>(), slopes = new ArrayList<>();
        Map<String, Object> things = new HashMap<>(), rates = new HashMap<>();
        for (var e : s.getAdditionalDataValues().getData()) { names.add(e.getKey()); things.put(e.getKey(), e.getValue()); }
        for (var e : s.getAdditionalStatesDerivatives().getData()) { slopes.add(e.getKey()); rates.put(e.getKey(), e.getValue()); }
        named(r, names, things, inOrder);
        named(r, slopes, rates, inOrder);
    }

    static int number(List<Pair> frames, Frame frame) {
        for (Pair p : frames) if (p.orekit() == frame) return p.rust();
        throw new IllegalStateException("another frame: " + frame.getName());
    }

    /** Numbers with derivatives, some of which are zero. */
    void put(double[] x, int size, int at, double... values) {
        for (int j = 0; j < values.length; j++) {
            x[(at + j) * size] = values[j];
            for (int k = 1; k < size; k++) x[(at + j) * size + k] = r.nextInt(4) == 0 ? 0 : (values[j] == 0 ? 1 : values[j]) * c.uniform(-1, 1) * Math.pow(10, c.uniform(-3, 0));
        }
    }

    /** A quaternion of length one, whatever it depends on. */
    static double[] quaternion(Rotation q) { return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()}; }

    Rotation rotation() { return new Rotation(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, true); }

    /** What a date is shifted by: often nothing, or only derivatives. */
    double[] shift(FieldKind<?> kind) {
        double[] x = new double[kind.size];
        int how = r.nextInt(4);
        if (how == 0) return x;
        if (how == 3) x[0] = r.nextDouble() - 0.5;
        for (int j = 1; j < x.length; j++) x[j] = r.nextInt(4) == 0 ? r.nextInt(2) : Math.pow(10, 4 * r.nextDouble() - 2) * (r.nextDouble() - 0.5);
        return x;
    }

    /** The place in an array where the numbers of an attitude, the masses, the data and the rates begin. */
    static final int TURN = 23, MASS = 34, DATA = 36;

    /** A state on the way of a satellite, with a turn. The dates of path and attitude have the same derivatives, now and then others. */
    Given given(FieldKind<?> kind, int way, int set, int angle, Orbit orbit, TimeStampedAngularCoordinates turn, double mass, double massRate, Pair in, Pair seen, int[] lengths, double[] shift, AbsoluteDate turned) {
        double[] x = new double[GIVEN * kind.size], y = new double[6], d = new double[6];
        PVCoordinates pv = orbit.getPVCoordinates();
        put(x, kind.size, 0, pv.getPosition().toArray()); put(x, kind.size, 3, pv.getVelocity().toArray()); put(x, kind.size, 6, pv.getAcceleration().toArray());
        FieldOrbitCases.SETS[set].mapOrbitToArray(orbit, FieldOrbitCases.ANGLES[angle], y, d);
        put(x, kind.size, 9, y);
        for (int j = 0; j < 6; j++) put(x, kind.size, 15 + j, d[j]);
        put(x, kind.size, 21, orbit.getMu());
        System.arraycopy(shift, 0, x, 22 * kind.size, kind.size);
        put(x, kind.size, TURN, quaternion(turn.getRotation())); put(x, kind.size, TURN + 4, turn.getRotationRate().toArray()); put(x, kind.size, TURN + 7, turn.getRotationAcceleration().toArray());
        System.arraycopy(r.nextInt(4) == 0 ? shift(kind) : shift, 0, x, (TURN + 10) * kind.size, kind.size);
        x[(TURN + 10) * kind.size] = shift[0];
        put(x, kind.size, MASS, mass, massRate);
        for (int j = 0; j < 18; j++) put(x, kind.size, DATA + j, switch (r.nextInt(8)) { case 0 -> 0; case 1 -> -0.0; default -> c.uniform(-3, 3); });
        // now and then nothing has a derivative
        if (r.nextInt(6) == 0) for (int i = 0; i < x.length; i++) if (i % kind.size > 0) x[i] = 0;
        int[] how = new int[9];
        how[0] = way; how[1] = set; how[2] = angle;
        System.arraycopy(lengths, 0, how, 3, 6);
        return new Given(x, orbit.getDate(), turned, in, seen, how);
    }

    /** How many numbers have each of the names, and how many rates: none, up to three, or something else instead. */
    int[] lengths(boolean sound) {
        int[] n = new int[6];
        for (int k = 0; k < 3; k++) {
            n[k] = switch (r.nextInt(6)) { case 0 -> -1; case 1 -> 10 + r.nextInt(9); case 2 -> 20 + r.nextInt(9); default -> r.nextInt(4); };
            n[3 + k] = switch (r.nextInt(3)) { case 0 -> -1; case 1 -> sound && n[k] >= 0 && n[k] < 4 ? r.nextInt(n[k] + 1) : r.nextInt(4); default -> n[k] >= 0 && n[k] < 4 ? n[k] : 1; };
        }
        return n;
    }

    /** What the foreign function reads: the choices of states in a row. */
    static void write(MemorySegment choices, long at, Given g) { MemorySegment.copy(g.choices(), 0, choices, JAVA_INT, 4 * at * CHOICES, CHOICES); }
}
