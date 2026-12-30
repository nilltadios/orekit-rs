package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.orekit.data.DataContext;
import org.orekit.frames.FramesFactory;
import org.orekit.orbits.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares conversions with Orekit, bit for bit, for numbers that no other comparison gives them: what is not a number, infinities, zeros of both signs, the smallest and largest numbers, eccentricities
 * at 1, angles and lengths of any size, and dates at the ends of what a duration can hold. Where Orekit throws, the port must refuse. Argument: how many rows of each kind.
 */
public final class HostileParity {
    static double[] odd(SplittableRandom r, double[] usual) {
        double[] x = usual.clone();
        // one, two or all of them
        int which = r.nextInt(4);
        if (which == 3) for (int i = 0; i < x.length; i++) x[i] = Seeds.strange(r, x[i]);
        else for (int k = 0; k <= which; k++) { int i = r.nextInt(x.length); x[i] = Seeds.strange(r, x[i]); }
        return x;
    }

    static void elements() {
        SplittableRandom r = Seeds.random(4711);
        var gcrf = FramesFactory.getGCRF();
        double mu = ElementsParity.MU;
        AbsoluteDate date = ElementsParity.DATE;
        double[][] states = ElementsParity.rows(i -> odd(r, ElementsParity.state(r, i)));
        for (OrbitParamsType set : ElementsParity.SETS) {
            double[][] elements = ElementsParity.rows(i -> odd(r, ElementsParity.draw(set, r, i)));
            double[][] angles = ElementsParity.rows(i -> { double[] e = elements[i]; return set == OrbitParamsType.KEPLERIAN ? new double[] {e[1], 0, e[5]} : new double[] {e[1], e[2], e[5]}; });
            for (PositionAngleType from : PositionAngleType.values()) for (PositionAngleType to : PositionAngleType.values())
                ElementsParity.compare(set + " angle, " + from + " to " + to, angles, 1, (x, y) -> RustElements.angle(set, from, to, ElementsParity.N, x, y), e -> new double[] {switch (set) {
                    case CIRCULAR -> CircularLatitudeArgumentUtility.convertAlpha(from, e[2], e[0], e[1], to);
                    case EQUINOCTIAL -> EquinoctialLongitudeArgumentUtility.convertL(from, e[2], e[0], e[1], to);
                    default -> KeplerianAnomalyUtility.convertAnomaly(from, e[2], e[0], to); }});
            for (PositionAngleType type : PositionAngleType.values()) {
                String name = set + " with " + type + " angle, ";
                ElementsParity.compare(name + "to states", elements, 6, (x, y) -> RustElements.states(set, mu, type, ElementsParity.N, x, y),
                    e -> PropagationParity.values(ElementsParity.orbit(set, e, type, mu, date).getPVCoordinates()));
                ElementsParity.compare(name + "from states", states, 6, (x, y) -> RustElements.elements(set, mu, type, ElementsParity.N, x, y), s -> ElementsParity.elements(set, switch (set) {
                    case EQUINOCTIAL -> new EquinoctialOrbit(ElementsParity.pv(s), gcrf, date, mu);
                    case CIRCULAR -> new CircularOrbit(ElementsParity.pv(s), gcrf, date, mu);
                    default -> new KeplerianOrbit(ElementsParity.pv(s), gcrf, date, mu);
                }, type));
                ElementsParity.compare(name + "from Cartesian orbits", states, 6, (x, y) -> RustElements.elementsOfOrbit(set, mu, type, ElementsParity.N, x, y),
                    s -> ElementsParity.elements(set, new CartesianOrbit(ElementsParity.pv(s), gcrf, date, mu), type));
            }
        }
    }

    /** Offsets of time scales and calendar dates at any date. */
    static void dates() throws Throwable {
        FunctionDescriptor convert = FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS);
        MethodHandle to = Native.bind("orekit_rs_to_calendar", convert);
        TimeScales ts = DataContext.getDefault().getTimeScales();
        TimeScale[] scales = {ts.getTAI(), ts.getTT(), ts.getTDB(), ts.getTCG(), ts.getTCB(), ts.getGPS(), ts.getBDT(), ts.getUTC()};
        int n = ElementsParity.N;
        try (RustContext ctx = new RustContext(Setup.orekitData()); Arena arena = Arena.ofConfined()) {
            for (int k = 0; k < scales.length; k++) {
                SplittableRandom r = Seeds.random(k + 90);
                TimeScale scale = scales[k];
                List<AbsoluteDate> dates = IntStream.range(0, n).mapToObj(i -> i == 0 ? new AbsoluteDate(TimeOffset.NaN) : i == 1 ? AbsoluteDate.PAST_INFINITY : i == 2 ? AbsoluteDate.FUTURE_INFINITY
                    : new AbsoluteDate(new TimeOffset(switch (i % 4) {
                        // about 2^31 days, where days begin again
                        case 0 -> (r.nextBoolean() ? 1 : -1) * ((1L << 31) * 86400 + r.nextLong(-100_000_000_000L, 100_000_000_000L));
                        case 1 -> r.nextLong();
                        case 2 -> (r.nextBoolean() ? 1 : -1) * (long) Math.pow(10, 19 * r.nextDouble());
                        default -> r.nextBoolean() ? Long.MAX_VALUE - r.nextLong(100_000) : Long.MIN_VALUE + r.nextLong(100_000);
                    }, r.nextLong(1_000_000_000_000_000_000L)))).toList();
                MemorySegment in = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_LONG, 9L * n);
                if ((int) to.invokeExact(ctx.handle, k, (long) n, in, out) != 0) throw new IllegalStateException();
                long bad = 0;
                String first = "";
                for (int i = 0; i < n; i++) {
                    long[] got = out.asSlice(72L * i, 72).toArray(JAVA_LONG), want = got.clone();
                    AbsoluteDate d = dates.get(i);
                    try {
                        TimeOffset o = scale.offsetFromTAI(d);
                        want[0] = o.getSeconds(); want[1] = o.getAttoSeconds();
                        DateTimeComponents c = d.getComponents(scale);
                        want = new long[] {want[0], want[1], c.getDate().getYear(), c.getDate().getMonth(), c.getDate().getDay(), c.getTime().getHour(), c.getTime().getMinute(),
                            c.getTime().getSplitSecond().getSeconds(), c.getTime().getSplitSecond().getAttoSeconds()};
                    } catch (RuntimeException e) { want[2] = Long.MIN_VALUE; if (first.isEmpty()) first = " " + e; }
                    if (!Arrays.equals(want, got) && bad++ < 3) first += "\n     " + d.getSeconds() + " s " + d.getAttoSeconds() + " as: Orekit " + Arrays.toString(want) + ", Rust " + Arrays.toString(got);
                }
                ElementsParity.report("odd dates in " + scale.getName(), bad, n, first);
            }
        }
    }

    /** Gravity at places one after the other with the same work space, some of which are not numbers, at the centre or exactly above a pole: they must not change what comes after them. */
    static void gravity() throws Exception {
        var date = AbsoluteDate.J2000_EPOCH;
        SplittableRandom r = Seeds.random(812);
        int n = ElementsParity.N;
        for (int[] size : new int[][] {{2, 0}, {8, 8}, {20, 5}}) {
            var field = org.orekit.forces.gravity.potential.GravityFieldFactory.getConstantNormalizedProvider(size[0], size[1], date);
            var model = new org.orekit.forces.gravity.HolmesFeatherstoneAttractionModel(FramesFactory.getGCRF(), field);
            try (RustGravity rust = new RustGravity(field, date)) {
                ElementsParity.compare("gravity of degree " + size[0] + " and order " + size[1] + " after odd places", ElementsParity.rows(i -> {
                    double[] p = ShapesParity.position(r, 6.5e6).toArray();
                    return r.nextInt(20) == 0 ? odd(r, p) : p;
                }), 3, (x, y) -> rust.acceleration(n, x, y), p -> model.gradient(date, new org.hipparchus.geometry.euclidean.threed.Vector3D(p), field.getMu()));
            }
        }
    }

    /** RINEX files whose interval is below zero, with which Orekit counts each satellite as a date of the receiver's clock. */
    static void intervals() throws java.io.IOException {
        GnssFilesParity.ctx = new RustContext(Setup.orekitData());
        GnssFilesParity.likeOrekit = true;
        GnssFilesParity.R = Seeds.random(5);
        var kind = new GnssFilesParity.Kind<org.orekit.files.rinex.observation.RinexObservation>(RustGnssFiles.Kind.OBSERVATIONS, GnssFilesParity.Observations::java, GnssFilesParity.Observations::compare);
        for (int i = 0; i < 300; i++) {
            String text = RinexWriterParity.randomObservations().replaceAll("(?m)^.*INTERVAL *\\R", "").replaceFirst("(?m)^.*END OF HEADER", String.format("%10.3f%50sINTERVAL            \n$0", -30.0, ""));
            GnssFilesParity.context = "file " + i;
            GnssFilesParity.both(kind, "file " + i, text, true);
        }
        GnssFilesParity.report("observations with an interval below zero");
        ElementsParity.failures += GnssFilesParity.failures;
    }

    public static void main(String[] args) throws Throwable {
        ElementsParity.N = args.length > 0 ? Integer.parseInt(args[0]) : 30_000;
        Setup.orekitData();
        dates();
        elements();
        gravity();
        intervals();
        System.out.println(ElementsParity.failures == 0 ? "ALL BIT-IDENTICAL" : ElementsParity.failures + " VALUES DIFFER");
        System.exit(ElementsParity.failures == 0 ? 0 : 1);
    }
}
