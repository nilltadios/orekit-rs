package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.function.Supplier;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.differentiation.FieldUnivariateDerivative2;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.frames.*;
import org.orekit.orbits.FieldOrbit;
import org.orekit.propagation.analytical.intelsat.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares satellites from Intelsat's eleven elements with derivatives by any parameters with Orekit's FieldIntelsatElevenElementsPropagator: the Earth-fixed motion, longitude, latitude and radius with
 * two derivatives by time, and the orbit in several inertial frames from several Earth-fixed ones. The changes of frame are Orekit's own.
 */
public final class IntelsatFieldParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_intelsat_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle RUN = Native.bind("orekit_rs_field_intelsat", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = count(0), RESULTS = count(1), OWN = 13;
    private static final double[] SIZE = {360, 0.05, 0.001, 0.1, 0.01, 0.1, 0.01, 5, 0.01, 5, 0.01};

    private final FieldOrbitParity p = new FieldOrbitParity();
    private final EnvironmentCheck c = p.c;
    private final FieldOrbitCases orbits = new FieldOrbitCases(p);
    /** Earth-fixed or not, and inertial ones. */
    private final List<Frame> grounds, inertial;

    private IntelsatFieldParity() throws Exception {
        Frame gcrf = FramesFactory.getGCRF();
        Frame earth = new Frame(gcrf, new ExactEarth(false, true), "exact ITRF");
        var mars = BodyFramesParity.body(RustBodyFrames.Center.MARS);
        var random = Seeds.random(155);
        grounds = List.of(earth, earth, mars.getBodyOrientedFrame(), new Frame(earth, new FixedTransformProvider(FrameTreeParity.change(random)), "beside the Earth"), gcrf);
        inertial = List.of(gcrf, FramesFactory.getEME2000(), mars.getInertiallyOrientedFrame(), new Frame(gcrf, new FixedTransformProvider(FrameTreeParity.change(random)), "elsewhere", true));
    }

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    private record Item(double[] x, AbsoluteDate epoch, AbsoluteDate date, Frame ground, Frame frame) { }

    /** Elements, and what both dates are shifted by. */
    private Item item(FieldKind<?> kind, int i) {
        double[] x = p.p.numbers(kind.size, OWN, 1);
        double wide = i % 7 == 0 ? 100 : 1;
        for (int k = 0; k < 11; k++) x[k * kind.size] = c.random.nextInt(12) == 0 ? c.random.nextBoolean() ? 0.0 : -0.0 : c.uniform(-1, 1) * SIZE[k] * (k == 0 ? 1 : wide);
        for (int k = 11; k < OWN; k++) x[k * kind.size] = i % 3 == 0 ? 0 : p.p.special(1e3);
        if (i % 90 == 17) x[c.random.nextInt(11) * kind.size] = Double.NaN;
        // what is shifted by something that is no number has no date
        for (int k = 11; k < OWN; k++) if (!(Math.abs(x[k * kind.size]) < 1e6)) x[k * kind.size] = 0;
        // elements without derivatives
        if (i % 11 == 0) for (int k = 0; k < 11; k++) for (int s = 1; s < kind.size; s++) x[k * kind.size + s] = 0;
        // a few dates near each other, because Orekit reads the ephemeris again for others
        AbsoluteDate epoch = AbsoluteDate.J2000_EPOCH.shiftedBy(86400 * (3000 + 2000 * (i % 4) + c.uniform(0, 20)));
        AbsoluteDate date = i % 10 == 0 ? epoch : epoch.shiftedBy(c.uniform(-1, 1) * (i % 2 == 0 ? 1e4 : 8e5));
        return new Item(x, epoch, date, grounds.get(c.random.nextInt(grounds.size())), inertial.get(c.random.nextInt(inertial.size())));
    }

    private static <T extends CalculusFieldElement<T>> FieldAbsoluteDate<T> date(FieldKind<T> kind, AbsoluteDate date, double[] x, int k) {
        return new FieldAbsoluteDate<>(kind.field, date).shiftedBy(kind.read(x, k * kind.size));
    }

    private static <T extends CalculusFieldElement<T>> FieldIntelsatElevenElements<T> elements(FieldKind<T> kind, Item item) {
        T[] y = FieldTimeParity.read(kind, item.x, 11);
        return new FieldIntelsatElevenElements<>(date(kind, item.epoch, item.x, 11), y[0], y[1], y[2], y[3], y[4], y[5], y[6], y[7], y[8], y[9], y[10]);
    }

    /** All that Rust reads: the item and Orekit's change of frame at its date. */
    private static <T extends CalculusFieldElement<T>> double[] row(FieldKind<T> kind, Item item) {
        var r = new FieldCoordinateCases.Results<>(kind);
        FieldAbsoluteDate<T> date = date(kind, item.date, item.x, 12);
        FieldTransform<T> t = item.ground.getTransformTo(item.frame, date);
        r.place(t.getCartesian());
        r.turn(t.getAngular());
        // from a frame to itself Orekit changes nothing, but at dates without derivatives it multiplies by a unit matrix
        r.put(item.ground == item.frame && !date.hasZeroField() ? 1 : 0);
        double[] own = Arrays.copyOf(item.x, GIVEN * kind.size), more = r.row(GIVEN - OWN);
        System.arraycopy(more, 0, own, OWN * kind.size, more.length);
        return own;
    }

    private <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Item item) {
        var r = new FieldCoordinateCases.Results<>(kind);
        FieldAbsoluteDate<T> date = date(kind, item.date, item.x, 12);
        var propagator = new FieldIntelsatElevenElementsPropagator<>(elements(kind, item), item.frame, item.ground, FrameAlignedProvider.of(item.frame), kind.field.getZero().newInstance(1000));
        r.place(propagator.propagateInEcef(date));
        for (FieldUnivariateDerivative2<T> u : List.of(propagator.getEastLongitudeDegrees(), propagator.getGeocentricLatitudeDegrees(), propagator.getOrbitRadius()))
            for (int k = 0; k < 3; k++) r.put(u.getDerivative(k));
        Supplier<FieldOrbit<T>> orbit = () -> propagator.propagateOrbit(date, propagator.getParameters(kind.field));
        orbits.describe(r, item.date, orbit);
        r.orNothing(1, () -> r.put(orbit.get().getMu()));
        return r.row(RESULTS);
    }

    private <T extends CalculusFieldElement<T>> void compare(FieldKind<T> kind, int n) {
        List<Item> items = new ArrayList<>();
        for (int i = 0; i < n; i++) items.add(item(kind, i));
        MemorySegment out = c.allocate((long) n * RESULTS * kind.size);
        call(kind, items, out);
        c.compare("Intelsat's elements, " + kind.name, n, out, i -> orekit(kind, items.get(i)));
    }

    private MemorySegment[] given(FieldKind<?> kind, List<Item> items) {
        MemorySegment dates = c.allocate(4L * items.size());
        for (int i = 0; i < items.size(); i++) { FieldCoordinateCases.write(dates, 4L * i, items.get(i).epoch); FieldCoordinateCases.write(dates, 4L * i + 2, items.get(i).date); }
        return new MemorySegment[] {c.rows(items.size(), i -> row(kind, items.get(i))), dates};
    }

    private static void run(FieldKind<?> kind, int n, MemorySegment[] given, MemorySegment out) {
        try { RUN.invokeExact(kind.code, (long) n, given[0], given[1], out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private void call(FieldKind<?> kind, List<Item> items, MemorySegment out) { run(kind, items.size(), given(kind, items), out); }

    private <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) {
        int n = 500;
        List<Item> items = new ArrayList<>();
        for (int i = 0; i < n; i++) { Item one = item(kind, 1); items.add(new Item(one.x, one.epoch, one.date, inertial.getFirst(), inertial.getFirst())); }
        MemorySegment out = c.allocate((long) n * RESULTS * kind.size);
        MemorySegment[] given = given(kind, items);
        EnvironmentCheck.speed("Intelsat's elements with an orbit, " + kind.name, n, () -> { for (Item item : items) if (orekit(kind, item).length == 0) throw new IllegalStateException(); }, () -> run(kind, n, given, out));
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? 10 * Integer.parseInt(args[0]) : 3_000;
        Setup.orekitData();
        var p = new IntelsatFieldParity();
        for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.compare(kind, kind.size > 6 ? n / 2 : n);
        if (args.length == 0) for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.speed(kind);
        p.c.finish();
    }
}
