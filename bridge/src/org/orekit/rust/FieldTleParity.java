package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.conversion.osc2mean.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares two-line elements with derivatives, bit for bit and character for character: what FieldTLE reads from two lines, the lines it writes for elements with derivatives, and the elements with all derivatives and
 * the lines that stateToTLE finds for a state. Also which lines TLE.isFormatOK takes, and propagation after the driver of the drag term got another value. Argument: satellites for each type of number.
 */
public final class FieldTleParity {
    private static final MethodHandle TLES = Native.bind("orekit_rs_field_tles", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FORMAT = Native.bind("orekit_rs_tle_format", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_LONG));
    private static final int GIVEN = 15, RESULTS = 11;

    private final EnvironmentCheck c = new EnvironmentCheck(301);
    private final SplittableRandom r = c.random;
    private final TimeScale utc = TimeScalesFactory.getUTC();
    private final Frame teme = FramesFactory.getTEME();

    record Item(TLE tle, AbsoluteDate date, double[] x) { }

    private double[] row(int size, double... values) {
        double[] x = new double[GIVEN * size];
        for (int j = 0; j < GIVEN; j++) for (int s = 0; s < size; s++) x[j * size + s] = s == 0 ? values[j] : r.nextInt(5) == 0 ? 0 : c.uniform(-1, 1) * (Math.abs(values[j]) + 1e-3);
        return x;
    }

    private Item item(int size, int i) {
        TLE t = Satellites.random(1 + i % 8, r, utc);
        double turns = r.nextInt(3) == 0 ? 0 : c.uniform(-3, 3);
        // the place of the satellite some time later, or of another one, which may be on no orbit
        AbsoluteDate at = t.getDate().shiftedBy(r.nextInt(4) == 0 ? 0 : c.uniform(-3e5, 3e5));
        PVCoordinates pv;
        try { pv = TLEPropagator.selectExtrapolator(t).getPVCoordinates(at, teme); }
        catch (OrekitException e) { pv = new PVCoordinates(new Vector3D(7e6, 1e5, 2e6), new Vector3D(300, 7000, 2000)); }
        Vector3D p = pv.getPosition(), v = pv.getVelocity().scalarMultiply(r.nextInt(6) == 0 ? c.uniform(0.7, 1.5) : 1);
        double shift = r.nextInt(3) == 0 ? 0 : c.uniform(-1e4, 1e4);
        return new Item(t, at.shiftedBy(-shift), row(size, r.nextInt(3) == 0 ? 0 : c.uniform(-1e5, 1e5), t.getMeanMotion() * c.uniform(0.9, 1.1), r.nextInt(6) == 0 ? c.uniform(0, 1) : t.getE(), t.getI(), t.getPerigeeArgument() + turns, t.getRaan() - turns,
            t.getMeanAnomaly() + 2 * turns, r.nextInt(8) == 0 ? -1e-9 * r.nextDouble() : t.getBStar() * c.uniform(-2, 2), shift, p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()));
    }

    private static String lines(FieldTLE<?> t) { try { return t.getLine1() + t.getLine2(); } catch (OrekitException e) { return "\0".repeat(138); } }

    private <T extends CalculusFieldElement<T>> void compare(RustContext context, FieldKind<T> kind, int n) {
        List<Item> items = IntStream.range(0, n).mapToObj(i -> item(kind.size, i)).toList();
        MemorySegment out = c.allocate((long) n * RESULTS * kind.size), text = c.arena.allocate(276L * n), given = c.arena.allocate(138L * n);
        for (int i = 0; i < n; i++) MemorySegment.copy((items.get(i).tle.getLine1() + items.get(i).tle.getLine2()).getBytes(StandardCharsets.US_ASCII), 0, given, JAVA_BYTE, 138L * i, 138);
        try (RustFrameTree tree = new RustFrameTree(context)) {
            int frame = tree.teme();
            TLES.invokeExact(context.handle, tree.handle, frame, kind.code, (long) n, given, RustTles.epochs(c.arena, items.stream().map(Item::date).toList()), c.rows(n, i -> items.get(i).x), out, text);
        } catch (Throwable e) { throw RustTroposphere.wrap(e); }
        String[][] want = new String[n][];
        int[] found = new int[2];
        c.compare("elements, " + kind.name, n, out, i -> {
            Item a = items.get(i);
            Numbers<T> x = new Numbers<>(kind, a.x);
            Results<T> o = new Results<>(kind);
            // only the text has all numbers as they are read
            TLE read = new TLE(a.tle.getLine1(), a.tle.getLine2(), utc);
            FieldTLE<T> fixed = new FieldTLE<>(kind.field, a.tle.getLine1(), a.tle.getLine2(), utc);
            same(read, fixed);
            o.put(fixed.getMeanMotion());
            o.put(fixed.computeSemiMajorAxis());
            FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, read.getDate(), x.next());
            FieldTLE<T> t = new FieldTLE<>(read.getSatelliteNumber(), read.getClassification(), read.getLaunchYear(), read.getLaunchNumber(), read.getLaunchPiece(), read.getEphemerisType(), read.getElementNumber(), at,
                x.next(), fixed.getMeanMotionFirstDerivative(), fixed.getMeanMotionSecondDerivative(), x.next(), x.next(), x.next(), x.next(), x.next(), read.getRevolutionNumberAtEpoch(), x.next(), utc);
            o.put(t.computeSemiMajorAxis());
            want[i] = new String[] {lines(t), "\0".repeat(138)};
            FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, x.next());
            var pv = new FieldPVCoordinates<>(x.vector(), x.vector());
            FieldOrbitCases.orNothing(o, 8, () -> {
                var state = new FieldSpacecraftState<>(new FieldCartesianOrbit<>(pv, teme, date, kind.field.getZero().newInstance(TLEPropagator.getMU())));
                FieldTLE<T> s = FieldTLE.stateToTLE(state, fixed, new FixedPointConverter(1e-10, 100, 1.0));
                o.put(s.getMeanMotion()); o.put(s.getE()); o.put(s.getI()); o.put(s.getPerigeeArgument()); o.put(s.getRaan()); o.put(s.getMeanAnomaly()); o.put(s.getBStar()); o.put(s.getRevolutionNumberAtEpoch());
                want[i][1] = lines(s);
                found[0]++;
                if (want[i][1].charAt(0) == 0) found[1]++;
            });
            return o.row(RESULTS);
        });
        long bad = 0;
        String first = "";
        for (int i = 0; i < n; i++) for (int k = 0; k < 2; k++) {
            String got = new String(text.asSlice(276L * i + 138 * k, 138).toArray(JAVA_BYTE), StandardCharsets.US_ASCII);
            if (!got.equals(want[i][k]) && bad++ == 0) first = "; first: item " + i + ", " + k + ": " + got + " for " + want[i][k];
        }
        c.expect("lines, " + kind.name + ": " + 2 * n + ", " + bad + " differ" + first + " (" + found[0] + " states have elements)", bad == 0 && found[0] > n / 2);
    }

    /** What both classes read beside the mean motion must be the same: the port has only one reader. */
    private void same(TLE a, FieldTLE<?> b) {
        double[] x = {a.getMeanMotionFirstDerivative(), a.getMeanMotionSecondDerivative(), a.getE(), a.getI(), a.getPerigeeArgument(), a.getRaan(), a.getMeanAnomaly(), a.getBStar()},
            y = {b.getMeanMotionFirstDerivative().getReal(), b.getMeanMotionSecondDerivative().getReal(), b.getE().getReal(), b.getI().getReal(), b.getPerigeeArgument().getReal(), b.getRaan().getReal(),
                b.getMeanAnomaly().getReal(), b.getBStar().getReal()};
        if (!Arrays.equals(x, y) || !a.getDate().equals(b.getDate().toAbsoluteDate()) || a.getRevolutionNumberAtEpoch() != b.getRevolutionNumberAtEpoch() || a.getSatelliteNumber() != b.getSatelliteNumber()
            || a.getElementNumber() != b.getElementNumber() || !b.equals(new FieldTLE<>(kindless(b), a.getLine1(), a.getLine2(), utc))) c.expect("both read the same from " + a + " " + Arrays.toString(x) + Arrays.toString(y) + a.getDate() + b.getDate(), false);
    }
    @SuppressWarnings({"unchecked", "rawtypes"})
    private static org.hipparchus.Field kindless(FieldTLE<?> b) { return b.getE().getField(); }

    /** Lines with changed characters. */
    private void format(int n) {
        String some = " 0123456789.+-AIOZabz\t,";
        int[] seen = new int[3];
        long bad = 0;
        String first = "";
        for (int i = 0; i < n; i++) try (Arena arena = Arena.ofConfined()) {
            TLE t = Satellites.random(1 + i % 8, r, utc);
            StringBuilder[] l;
            try { l = new StringBuilder[] {new StringBuilder(t.getLine1()), new StringBuilder(t.getLine2())}; } catch (OrekitException e) { continue; }
            for (int k = r.nextInt(3); k > 0; k--) l[r.nextInt(2)].setCharAt(r.nextInt(69), some.charAt(r.nextInt(some.length())));
            if (r.nextInt(4) == 0) l[0].replace(33, 43, " +.0000218");
            if (r.nextInt(20) == 0) l[r.nextInt(2)].setLength(r.nextInt(70));
            if (r.nextInt(20) == 0) l[r.nextInt(2)].append(' ');
            // most have the right sums
            if (r.nextInt(4) > 0) for (StringBuilder s : l) if (s.length() == 69) s.setCharAt(68, (char) ('0' + s.substring(0, 68).chars().map(x -> x >= '0' && x <= '9' ? x - '0' : x == '-' ? 1 : 0).sum() % 10));
            int want;
            try { want = TLE.isFormatOK(l[0].toString(), l[1].toString()) ? 1 : 0; } catch (OrekitException | NumberFormatException e) { want = -1; }
            int got;
            try { got = (int) FORMAT.invokeExact(arena.allocateFrom(l[0].toString() + l[1]), (long) l[0].length(), (long) l[1].length()); } catch (Throwable e) { throw RustTroposphere.wrap(e); }
            seen[want + 1]++;
            if (got != want && bad++ == 0) first = "; first: " + l[0] + "|" + l[1] + ": " + got + " for " + want;
        }
        c.expect("forms of lines: " + n + ", " + bad + " differ" + first + " " + Arrays.toString(seen), bad == 0 && Arrays.stream(seen).allMatch(x -> x > 0));
    }

    /** Another value of the driver of the drag term counts for getPVCoordinates alone: propagation goes back to the elements that the propagator was made with (NEW-7). */
    private void drag(RustContext context, int n) {
        List<TLE> before = new ArrayList<>(), after = new ArrayList<>();
        while (before.size() < n) {
            TLE t = Satellites.random(1 + r.nextInt(3), r, utc), u = Satellites.random(1, r, utc);
            t = new TLE(t.getLine1(), t.getLine2(), utc);
            String line = t.getLine1().substring(0, 53) + u.getLine1().substring(53, 61) + t.getLine1().substring(61, 68);
            line += line.chars().map(x -> x >= '0' && x <= '9' ? x - '0' : x == '-' ? 1 : 0).sum() % 10;
            before.add(t);
            after.add(new TLE(line, t.getLine2(), utc));
        }
        double[] seconds = IntStream.range(0, n).mapToDouble(i -> c.uniform(-2e5, 2e5)).toArray();
        MemorySegment out = c.allocate(12L * n);
        for (int i = 0; i < n; i++) try (RustTles one = new RustTles(context, List.of(after.get(i), before.get(i))); Arena arena = Arena.ofConfined()) {
            one.propagate(RustTles.epochs(arena, List.of(after.get(i).getDate().shiftedBy(seconds[i]))), 1, out.asSlice(96L * i, 96), 1);
        }
        c.compare("another drag term", n, out, i -> {
            double[] all = new double[12];
            Arrays.fill(all, Double.NaN);
            var p = TLEPropagator.selectExtrapolator(before.get(i));
            p.getParametersDrivers().getFirst().setValue(after.get(i).getBStar());
            AbsoluteDate then = before.get(i).getDate().shiftedBy(seconds[i]);
            for (int k = 0; k < 2; k++) try {
                PVCoordinates pv = k == 0 ? p.getPVCoordinates(then) : p.propagate(then).getPVCoordinates();
                System.arraycopy(pv.getPosition().toArray(), 0, all, 6 * k, 3);
                System.arraycopy(pv.getVelocity().toArray(), 0, all, 6 * k + 3, 3);
            } catch (OrekitException | MathRuntimeException e) { }
            return all;
        });
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 400;
        var data = Setup.orekitData();
        FieldTleParity p = new FieldTleParity();
        try (RustContext context = new RustContext(data)) {
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.compare(context, kind, n);
            p.format(20 * n);
            p.drag(context, n);
        }
        p.c.finish();
    }
}
