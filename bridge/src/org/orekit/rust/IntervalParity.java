package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.errors.*;
import org.orekit.frames.TopocentricFrame;
import org.orekit.propagation.events.intervals.*;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.rust.RustEvents.Interval;
import org.orekit.time.*;

/**
 * Compares the intervals between checks of detectors with Orekit's factories, bit for bit, at the states that every kind of propagator reaches, in both directions: a share of the period, the next apside, periapsis or
 * apoapsis, half of the shortest time between dates, the next of several dates in any order, also twice the same one or the date of the state itself, elevations between usual and other limits, and the shortest of several. Arguments and
 * -Dcase as for {@link PropagatorParity}.
 */
public final class IntervalParity {
    record Both(AdaptableInterval java, Interval rust) { }
    static final Map<String, Integer> DONE = new TreeMap<>();
    static void count(String what) { synchronized (DONE) { DONE.merge(what, 1, Integer::sum); } }

    /** Near a date; some twice, or that date itself. */
    static List<AbsoluteDate> dates(SplittableRandom r, AbsoluteDate at, double span) {
        double length = Math.max(1, Math.abs(span)) * Math.pow(10, r.nextDouble(-3, 1));
        List<AbsoluteDate> all = new ArrayList<>();
        for (int n = r.nextInt(7); n > 0; n--) all.add(!all.isEmpty() && r.nextInt(5) == 0 ? all.get(r.nextInt(all.size())) : r.nextInt(6) == 0 ? at : at.shiftedBy(length * r.nextDouble(-1, 1)));
        return all;
    }

    static Both draw(SplittableRandom r, AbsoluteDate at, double span, int depth) {
        int k = r.nextInt(depth == 0 ? 10 : 9);
        TimeStamped[] dates = dates(r, at, span).toArray(TimeStamped[]::new);
        List<AbsoluteDate> given = Stream.of(dates).map(TimeStamped::getDate).toList();
        GeodeticPoint p = new GeodeticPoint(r.nextDouble(-1.57, 1.57), r.nextDouble(-3.14, 3.14), r.nextDouble(-100, 5000));
        double fine = r.nextDouble(10, 180), limit = Math.pow(10, r.nextDouble(1, 6)), share = r.nextDouble(0.01, 2);
        count("kind " + k + (k == 4 || k == 5 ? dates.length < 2 ? " few" : " many" : ""));
        return switch (k) {
            case 0 -> new Both(new PeriodBasedAdaptableInterval(share, limit), Interval.period(share, limit));
            case 1 -> new Both(ApsideDetectionAdaptableIntervalFactory.getApsideDetectionAdaptableInterval(), Interval.apside());
            case 2 -> new Both(ApsideDetectionAdaptableIntervalFactory.getPeriapsisDetectionAdaptableInterval(), Interval.periapsis());
            case 3 -> new Both(ApsideDetectionAdaptableIntervalFactory.getApoapsisDetectionAdaptableInterval(), Interval.apoapsis());
            case 4 -> new Both(DateDetectionAdaptableIntervalFactory.getDatesDetectionConstantInterval(dates), Interval.halfGap(given));
            case 5 -> new Both(DateDetectionAdaptableIntervalFactory.getDatesDetectionInterval(dates), Interval.nextOf(given));
            case 6 -> new Both(ElevationDetectionAdaptableIntervalFactory.getAdaptableInterval(new TopocentricFrame(ForceParity.earth, p, "station"),
                ElevationDetectionAdaptableIntervalFactory.DEFAULT_ELEVATION_SWITCH_INF, ElevationDetectionAdaptableIntervalFactory.DEFAULT_ELEVATION_SWITCH_SUP, fine), Interval.nearHorizon(p, fine));
            case 7 -> {
                double lower = r.nextDouble(-0.5, 0.1), upper = r.nextDouble(0, 1.3);
                yield new Both(ElevationDetectionAdaptableIntervalFactory.getAdaptableInterval(new TopocentricFrame(ForceParity.earth, p, "station"), lower, upper, fine), Interval.elevation(p, lower, upper, fine));
            }
            case 8 -> new Both(DateDetectionAdaptableIntervalFactory.getSingleDateDetectionAdaptableInterval(), Interval.halfGap(List.of()));
            default -> {
                List<Both> all = Stream.generate(() -> draw(r, at, span, 1)).limit(r.nextInt(4)).toList();
                yield new Both(AdaptableInterval.of(limit, all.stream().map(Both::java).toArray(AdaptableInterval[]::new)), Interval.of(limit, all.stream().map(Both::rust).toArray(Interval[]::new)));
            }
        };
    }

    /** One interval at the latest state, and the shortest time between dates. */
    static void ask(Script s, AbsoluteDate at, double span) {
        SplittableRandom r = s.r;
        // detectors of the port look at states in GCRF and TEME, and of bodies without a central attraction
        if (s.kind != Kind.FREE && s.f != 0 && s.f != 2) return;
        boolean forward = r.nextBoolean();
        List<AbsoluteDate> dates = dates(r, at, span);
        Both both = draw(r, at, span, 0);
        s.order("interval " + (forward ? "forward" : "backward"), 19, RustEvents.code(forward, dates, both.rust), () -> {
            s.log.numbers(DateDetectionAdaptableIntervalFactory.getMinGap(dates.toArray(TimeStamped[]::new)));
            if (s.latest == null) return;
            double x = both.java.currentInterval(s.latest, forward);
            count(Double.isNaN(x) ? "not a number" : Double.isInfinite(x) ? "infinite" : x < 0 ? "negative" : "positive");
            s.log.numbers(x);
        });
    }

    public static void main(String[] args) throws Exception {
        PropagatorParity.told = () -> DONE.entrySet().stream().map(e -> e.getKey() + ": " + e.getValue()).collect(Collectors.joining("; "));
        PropagatorParity.compare(args.length > 0 ? args : new String[] {"300"}, Focus.INTERVALS);
    }
}
