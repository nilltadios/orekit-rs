package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Supplier;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.Binary64;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.signal.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares how long signals travel with the package org.orekit.signal bit for bit, for plain numbers and for the value and every derivative of all types of numbers: from and to points, motions with constant
 * acceleration and orbits in frames of random trees, by a relay and to two receivers, with guesses and without, and with a model that starts warm. The things that move are the position providers
 * ConstantPositionProvider, TaylorExtendedPositionProvider and KeplerianExtendedPositionProvider. Also where these and the origins of frames are at other dates and how fast they move, in any frame, and what ExtendedPositionProvider makes of positions alone. Argument: items for each type of number.
 */
public final class SignalParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_signal_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle SIGNALS = Native.bind("orekit_rs_signals", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int CHOICES = count(0), MOVER = count(1), GIVEN = count(2), RESULTS = count(3), TREES = 20;
    private static final double MU = 3.986004415e14;

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    record Item(int[] choices, AbsoluteDate date, double[][] movers, double[] x, List<Pair> frames) { }

    private final EnvironmentCheck c = new EnvironmentCheck(77);
    private final SplittableRandom r = c.random;
    private final Map<String, Integer> met = new TreeMap<>();
    /** The first reason why Orekit has nothing, or only a part, for an item, and what Rust notes for it. */
    private final Map<Item, String> why = Collections.synchronizedMap(new IdentityHashMap<>()), told = new IdentityHashMap<>();

    /** A place around the Earth and how it moves, sometimes near its centre or at rest. */
    private double[] mover() {
        double size = r.nextInt(12) == 0 ? 0 : Math.pow(10, c.uniform(6.8, 8.7));
        Vector3D p = AttitudeParity.vector(r).normalize().scalarMultiply(size), v = AttitudeParity.vector(r).normalize().scalarMultiply(r.nextInt(6) == 0 ? 0 : size == 0 ? 1000 : Math.sqrt(MU / size) * c.uniform(0.3, 1.6)),
            a = AttitudeParity.vector(r).normalize().scalarMultiply(r.nextInt(3) == 0 ? 0 : c.uniform(0, 1));
        return new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ(), a.getX(), a.getY(), a.getZ()};
    }

    private Item item(int size, List<Pair> frames, AbsoluteDate near) {
        int n = frames.size(), what = r.nextInt(4);
        int[] kinds = {r.nextInt(3), r.nextInt(3)}, in = {r.nextInt(n), r.nextInt(n)};
        // orbits only where time runs evenly
        for (int k = 0; k < 2; k++) if (kinds[k] == 2) in[k] = 0;
        int[] choices = {what, r.nextInt(2), r.nextInt(3) == 0 ? 1 : 0, kinds[0], in[0], kinds[1], in[1], r.nextInt(n), r.nextInt(4), r.nextInt(3)};
        double[] v = {r.nextInt(3) == 0 ? 0 : c.uniform(-1000, 1000), 0, 0, 0, r.nextInt(4) == 0 ? 0 : c.uniform(-0.5, 0.5), r.nextInt(4) == 0 ? 0 : c.uniform(-0.5, 0.5)}, p = mover();
        System.arraycopy(p, 0, v, 1, 3);
        double[] x = new double[GIVEN * size];
        for (int j = 0; j < GIVEN; j++) for (int s = 0; s < size; s++) x[j * size + s] = s == 0 ? v[j] : r.nextInt(5) == 0 ? 0 : c.uniform(-1, 1) * (Math.abs(v[j]) + 1e-3);
        return new Item(choices, near.shiftedBy(c.uniform(-100, 100)), new double[][] {mover(), mover()}, x, frames);
    }

    private static Vector3D vector(double[] x, int i) { return new Vector3D(x[i], x[i + 1], x[i + 2]); }

    private static ExtendedPositionProvider provider(Item a, int k) {
        double[] x = a.movers[k];
        Frame frame = a.frames.get(a.choices[4 + 2 * k]).orekit();
        return switch (a.choices[3 + 2 * k]) {
            case 0 -> new ConstantPositionProvider(vector(x, 0), frame);
            case 1 -> new TaylorExtendedPositionProvider(new AbsolutePVCoordinates(frame, a.date, vector(x, 0), vector(x, 3), vector(x, 6)));
            default -> {
                var orbit = new CartesianOrbit(new PVCoordinates(vector(x, 0), vector(x, 3)), frame, a.date, MU);
                var type = FieldOrbitCases.SETS[a.choices[8]];
                var angle = FieldOrbitCases.ANGLES[a.choices[9]];
                double[] values = new double[6];
                type.mapOrbitToArray(type.convertType(orbit), angle, values, null);
                yield new KeplerianExtendedPositionProvider(type.mapArrayToOrbit(values, null, angle, a.date, MU, frame));
            }
        };
    }

    /** None where Orekit throws an exception or has no orbit. */
    private <T> T orNull(Item a, Supplier<T> run) { try { return run.get(); } catch (OrekitException | org.orekit.errors.OrekitIllegalArgumentException | MathRuntimeException e) { why.putIfAbsent(a, RustErrors.line(e)); return null; } }
    /** Compares why both sides have nothing. */
    private void reasons() {
        int bad = 0;
        for (Item a : told.keySet()) if (why.containsKey(a)) {
            String difference = RustErrors.difference(why.get(a), told.get(a));
            if (difference != null && bad++ < 3) System.out.println(difference);
        }
        c.expect("the same errors, not " + bad + " others", bad == 0);
        why.clear();
        told.clear();
    }

    private void met(Item a, boolean found) { met.merge(List.of("from the emitter", "to the receiver", "by a relay", "to two").get(a.choices[0]) + (found ? "" : ", refused"), 1, Integer::sum); }

    private double[] plain(Item a) {
        double[] out = new double[RESULTS];
        Arrays.fill(out, Double.NaN);
        SignalTravelTimeModel usual = new SignalTravelTimeModel(), model = a.choices[2] != 0 ? usual.getWarmedUpModel() : usual;
        var one = orNull(a, () -> provider(a, 0));
        var two = a.choices[0] < 2 ? null : orNull(a, () -> provider(a, 1));
        Frame to = a.frames.get(a.choices[7]).orekit();
        AbsoluteDate at = a.date.shiftedBy(a.x[0]), g1 = at.shiftedBy(a.x[4]), g2 = at.shiftedBy(a.x[5]);
        Vector3D place = vector(a.x, 1);
        var received = new SignalReceptionCondition(at, place, to);
        var sent = new SignalEmissionCondition(at, place, to);
        boolean guessed = a.choices[1] != 0;
        double[] delays = one == null || two == null && a.choices[0] > 1 ? null : orNull(a, () -> switch (a.choices[0]) {
            case 0 -> { var t = model.getAdjustableEmitterComputer(one); yield new double[] {guessed ? t.computeDelay(received, g1) : t.computeDelay(received), Double.NaN}; }
            case 1 -> { var t = model.getAdjustableReceiverComputer(one); yield new double[] {guessed ? t.computeDelay(sent, g1) : t.computeDelay(sent), Double.NaN}; }
            case 2 -> { var t = new TwoLeggedSignalTimer(model); yield guessed ? t.computeDelays(received, one, g1, two, g2) : t.computeDelays(received, one, two); }
            default -> { var t = new DifferencesOfSignalArrival(model); yield guessed ? t.computeDelays(received, one, g1, two, g2) : t.computeDelays(received, one, two); }
        });
        met(a, delays != null);
        if (delays == null) return out;
        System.arraycopy(delays, 0, out, 0, 2);
        if (!guessed || a.choices[0] > 1) return out;
        SignalReceptionCondition end = orNull(a, () -> {
            if (a.choices[0] == 1) return model.getAdjustableReceiverComputer(one).computeReceptionCondition(sent, g1);
            var e = model.getAdjustableEmitterComputer(one).computeEmissionCondition(received, g1);
            return new SignalReceptionCondition(e.emissionDate(), e.emitterPosition(), to);
        });
        if (end == null) return out;
        out[2] = end.receptionDate().durationFrom(at);
        System.arraycopy(end.receiverPosition().toArray(), 0, out, 3, 3);
        return out;
    }

    private <T extends CalculusFieldElement<T>> double[] field(FieldKind<T> kind, Item a) {
        Results<T> out = new Results<>(kind);
        Numbers<T> in = new Numbers<>(kind, a.x);
        SignalTravelTimeModel usual = new SignalTravelTimeModel(), model = a.choices[2] != 0 ? usual.getWarmedUpModel() : usual;
        var one = orNull(a, () -> provider(a, 0).toFieldPVCoordinatesProvider(kind.field));
        var two = a.choices[0] < 2 ? null : orNull(a, () -> provider(a, 1).toFieldPVCoordinatesProvider(kind.field));
        Frame to = a.frames.get(a.choices[7]).orekit();
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, a.date, in.next());
        FieldVector3D<T> place = in.vector();
        FieldAbsoluteDate<T> g1 = at.shiftedBy(in.next()), g2 = at.shiftedBy(in.next());
        var received = new FieldSignalReceptionCondition<>(at, place, to);
        var sent = new FieldSignalEmissionCondition<>(at, place, to);
        boolean guessed = a.choices[1] != 0;
        T nothing = kind.field.getZero().newInstance(Double.NaN);
        List<T> delays = one == null || two == null && a.choices[0] > 1 ? null : orNull(a, () -> switch (a.choices[0]) {
            case 0 -> { var t = model.getFieldAdjustableEmitterComputer(kind.field, one); yield List.of(guessed ? t.computeDelay(received, g1) : t.computeDelay(received), nothing); }
            case 1 -> { var t = model.getFieldAdjustableReceiverComputer(kind.field, one); yield List.of(guessed ? t.computeDelay(sent, g1) : t.computeDelay(sent), nothing); }
            case 2 -> { var t = new TwoLeggedSignalTimer(model); yield Arrays.asList(guessed ? t.computeDelays(received, one, g1, two, g2) : t.computeDelays(received, one, two)); }
            default -> { var t = new DifferencesOfSignalArrival(model); yield Arrays.asList(guessed ? t.computeDelays(received, one, g1, two, g2) : t.computeDelays(received, one, two)); }
        });
        if (delays == null) out.put(Double.NaN); else out.put(delays.get(0));
        if (delays == null) out.put(Double.NaN); else out.put(delays.get(1));
        if (delays == null || !guessed || a.choices[0] > 1) { for (int k = 0; k < 4; k++) out.put(Double.NaN); return out.row(RESULTS); }
        out.orNothing(4, () -> {
            if (a.choices[0] == 0) { var e = model.getFieldAdjustableEmitterComputer(kind.field, one).computeEmissionCondition(received, g1); out.put(e.emissionDate().durationFrom(at)); out.vector(e.emitterPosition()); }
            else { var e = model.getFieldAdjustableReceiverComputer(kind.field, one).computeReceptionCondition(sent, g1); out.put(e.receptionDate().durationFrom(at)); out.vector(e.receiverPosition()); }
        });
        return out.row(RESULTS);
    }

    /** Without a kind the plain timers, otherwise those with derivatives. */
    private void compare(RustContext context, FieldKind<?> kind, int n) {
        int size = kind == null ? 1 : kind.size;
        List<Item> items = new ArrayList<>();
        MemorySegment out = c.allocate((long) TREES * n * RESULTS * size);
        for (int t = 0; t < TREES; t++) try (RustFrameTree tree = new RustFrameTree(context)) {
            AbsoluteDate near = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e8, 7e8));
            List<Pair> frames = new ArrayList<>(List.of(new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF)));
            for (int k = 0; k < 4; k++) frames.add(FrameTreeParity.hang(r, tree, frames.get(r.nextInt(frames.size())), near, "frame " + k));
            List<Item> own = new ArrayList<>();
            for (int i = 0; i < n; i++) own.add(item(size, frames, near));
            MemorySegment choices = c.arena.allocate(4L * CHOICES * n, 8), dates = c.allocate(2L * n), movers = c.allocate(2L * MOVER * n);
            for (int i = 0; i < n; i++) {
                Item a = own.get(i);
                for (int j = 0; j < CHOICES; j++) choices.setAtIndex(JAVA_INT, (long) CHOICES * i + j, j == 4 || j == 6 || j == 7 ? frames.get(a.choices[j]).rust() : a.choices[j]);
                FieldCoordinateCases.write(dates, 2L * i, a.date);
                for (int k = 0; k < 2; k++) MemorySegment.copy(a.movers[k], 0, movers, JAVA_DOUBLE, 8L * MOVER * (2L * i + k), MOVER);
            }
            MemorySegment x = c.rows(n, i -> own.get(i).x);
            try { SIGNALS.invokeExact(tree.handle, kind == null ? -1 : kind.code, (long) n, choices, dates, movers, x, out.asSlice(8L * t * n * RESULTS * size)); } catch (Throwable e) { throw RustTroposphere.wrap(e); }
            RustErrors.noted(context).forEach((i, text) -> told.put(own.get(i), text));
            items.addAll(own);
        }
        c.about = i -> { Item a = items.get(i); return Arrays.toString(a.choices) + " " + a.date.getSeconds() + " " + Arrays.deepToString(a.movers) + " " + Arrays.toString(a.x); };
        c.compare("signals, " + (kind == null ? "without derivatives" : kind.name), items.size(), out, i -> kind == null ? plain(items.get(i)) : field(kind, items.get(i)));
        reasons();
    }

    private static final MethodHandle MOTIONS = Native.bind("orekit_rs_motions", FunctionDescriptor.ofVoid(ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int MOTION = 24;

    /** Something of which only positions are known: velocity and acceleration are what the interface makes of these. */
    private static ExtendedPositionProvider onlyPositions(ExtendedPositionProvider p) {
        return new ExtendedPositionProvider() {
            @Override public Vector3D getPosition(AbsoluteDate date, Frame frame) { return p.getPosition(date, frame); }
            @Override public <T extends CalculusFieldElement<T>> FieldVector3D<T> getPosition(FieldAbsoluteDate<T> date, Frame frame) { return p.getPosition(date, frame); }
        };
    }

    private static double[] row(PVCoordinates pv, Vector3D v) {
        double[] out = new double[12];
        int k = 0;
        for (Vector3D u : List.of(v, pv.getPosition(), pv.getVelocity(), pv.getAcceleration())) for (double x : u.toArray()) out[k++] = x;
        return out;
    }

    private <T extends CalculusFieldElement<T>> double[] motion(FieldKind<T> kind, Item a) {
        ExtendedPositionProvider p = orNull(a, () -> a.choices[3] == 3 ? new FrameAdapter(a.frames.get(a.choices[4]).orekit()) : provider(a, 0));
        Frame to = a.frames.get(a.choices[7]).orekit();
        boolean both = kind == null || kind.code == 0 || kind.code == 3;
        if (kind == null) {
            AbsoluteDate at = a.date.shiftedBy(a.x[0]);
            double[] out = new double[MOTION], none = new double[12];
            Arrays.fill(none, Double.NaN);
            for (int k = 0; k < 2; k++) {
                var who = p == null ? null : k == 0 ? p : onlyPositions(p);
                double[] row = who == null ? null : orNull(a, () -> row(who.getPVCoordinates(at, to), who.getVelocity(at, to)));
                System.arraycopy(row == null ? none : row, 0, out, 12 * k, 12);
            }
            return out;
        }
        Results<T> out = new Results<>(kind);
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, a.date, new Numbers<>(kind, a.x).next());
        for (int k = 0; k < 2; k++) {
            var who = p == null || k == 1 && !both ? null : k == 0 ? p : onlyPositions(p);
            FieldOrbitCases.orNothing(out, 12, () -> {
                if (who == null) throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR);
                out.vector(who.getVelocity(at, to));
                out.place(who.getPVCoordinates(at, to));
            });
        }
        return out.row(MOTION);
    }

    /** Where things are and how fast they move, in other frames. */
    private void motions(RustContext context, FieldKind<?> kind, int n) {
        int size = kind == null ? 1 : kind.size;
        List<Item> items = new ArrayList<>();
        MemorySegment out = c.allocate((long) TREES * n * MOTION * size);
        for (int t = 0; t < TREES; t++) try (RustFrameTree tree = new RustFrameTree(context)) {
            AbsoluteDate near = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e8, 7e8));
            List<Pair> frames = new ArrayList<>(List.of(new Pair(FramesFactory.getGCRF(), RustFrameTree.GCRF)));
            for (int k = 0; k < 4; k++) frames.add(FrameTreeParity.hang(r, tree, frames.get(r.nextInt(frames.size())), near, "frame " + k));
            List<Item> own = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                Item a = item(size, frames, near);
                if (i % 4 == 3) a.choices[3] = 3;
                // FieldAbsolutePVCoordinates.getPosition stays in its frame
                if (a.choices[3] == 1) a.choices[7] = a.choices[4];
                own.add(a);
            }
            MemorySegment choices = c.arena.allocate(4L * CHOICES * n, 8), dates = c.allocate(2L * n), movers = c.allocate(2L * MOVER * n);
            for (int i = 0; i < n; i++) {
                Item a = own.get(i);
                for (int j = 0; j < CHOICES; j++) choices.setAtIndex(JAVA_INT, (long) CHOICES * i + j, j == 4 || j == 6 || j == 7 ? frames.get(a.choices[j]).rust() : a.choices[j]);
                FieldCoordinateCases.write(dates, 2L * i, a.date);
                for (int k = 0; k < 2; k++) MemorySegment.copy(a.movers[k], 0, movers, JAVA_DOUBLE, 8L * MOVER * (2L * i + k), MOVER);
            }
            MemorySegment x = c.rows(n, i -> own.get(i).x);
            try { MOTIONS.invokeExact(tree.handle, kind == null ? -1 : kind.code, (long) n, choices, dates, movers, x, out.asSlice(8L * t * n * MOTION * size)); } catch (Throwable e) { throw RustTroposphere.wrap(e); }
            RustErrors.noted(context).forEach((i, text) -> told.put(own.get(i), text));
            items.addAll(own);
        }
        c.compare("motions, " + (kind == null ? "without derivatives" : kind.name), items.size(), out, i -> motion(kind, items.get(i)));
        reasons();
    }

    public static void main(String[] args) throws Exception {
        int n = Math.max(1, (args.length > 0 ? Integer.parseInt(args[0]) : 6000) / TREES);
        var data = Setup.orekitData();
        SignalParity p = new SignalParity();
        try (RustContext context = new RustContext(data)) {
            p.compare(context, null, 5 * n);
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.compare(context, kind, n);
            p.motions(context, null, 5 * n);
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.motions(context, kind, n);
        }
        System.out.println("  " + p.met);
        p.c.expect("all kinds of ways occur", p.met.size() >= 4);
        p.c.finish();
    }
}
