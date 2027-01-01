package org.orekit.rust;

import java.util.Map;
import java.util.function.BiConsumer;
import java.util.stream.Stream;
import org.hipparchus.Field;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.Binary64;
import org.hipparchus.util.Binary64Field;
import org.orekit.forces.BoxAndSolarArraySpacecraft;
import org.orekit.geometry.fov.*;
import org.orekit.propagation.events.*;
import org.orekit.time.*;
import org.orekit.utils.ExpungePolicy;
import org.orekit.utils.ElevationMask;
import org.orekit.utils.TimeSpanMap;

/** The parts of {@link RefusalsParity} about detectors. */
final class RefusedEvents {
    private static final Field<Binary64> FIELD = Binary64Field.getInstance();

    private RefusedEvents() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        parts.put("masks", (p, n) -> { for (int i = 0; i < n; i++) mask(p); });
        parts.put("dates to wait for", (p, n) -> { for (int i = 0; i < n; i++) dates(p); });
        parts.put("changes of a value", (p, n) -> { for (int i = 0; i < n; i++) change(p); });
        parts.put("values that are not kept", (p, n) -> { for (int i = 0; i < n; i++) old(p); });
        parts.put("satellites like a ball", (p, n) -> {
            for (int i = 0; i < n / 20; i++) {
                int facets = p.below(60) - 20;
                double diameter = p.within(0.1, 3);
                p.ask("ball", () -> BoxAndSolarArraySpacecraft.buildDiscoBall(facets, diameter, 2, 0, 0.5, 0), facets, diameter);
            }
        });
        parts.put("fields of view", (p, n) -> { for (int i = 0; i < n; i++) if (p.one(3)) polygon(p); else ellipse(p); });
    }

    /** Some directions come again, with the same elevation or another one. */
    private static void mask(RefusalsParity.Part p) {
        double[][] points = new double[1 + p.below(6)][];
        for (int i = 0; i < points.length; i++) {
            double azimuth = i > 0 && p.one(3) ? points[p.below(i)][0] : p.one(4) ? 0.5 * p.below(20) : p.within(-7, 13);
            points[i] = new double[] {azimuth, p.one(2) ? 0.1 * p.below(2) : p.within(-0.2, 1)};
        }
        p.ask("mask", () -> new ElevationMask(points), points.length, Stream.of(points).flatMapToDouble(java.util.Arrays::stream).toArray());
    }

    private static void dates(RefusalsParity.Part p) {
        double gap = p.one(4) ? 1 : p.within(0, 100);
        AbsoluteDate[] dates = new AbsoluteDate[1 + p.below(5)];
        double at = p.within(-1e9, 1e9);
        for (int i = 0; i < dates.length; i++) {
            at += p.one(5) ? 0 : p.within(-200, 400);
            dates[i] = AbsoluteDate.J2000_EPOCH.shiftedBy(p.one(2) ? at : Math.rint(at));
        }
        Object[] all = Stream.concat(Stream.of(gap, dates.length), Stream.of(dates)).toArray();
        p.ask("dates", () -> new DateDetector(gap, dates), all);
        // the dates given at once are not checked (NEW-2)
        p.ask("dates with derivatives", () -> {
            FieldDateDetector<Binary64> detector = new FieldDateDetector<>(FIELD).withMinGap(gap);
            for (AbsoluteDate date : dates) detector.addEventDate(new FieldAbsoluteDate<>(FIELD, date));
        }, all);
    }

    /** A change that moves, perhaps to the date of another one or beyond. */
    private static void change(RefusalsParity.Part p) {
        AbsoluteDate[] dates = new AbsoluteDate[1 + p.below(5)];
        double at = p.within(-1e9, 1e9);
        for (int i = 0; i < dates.length; i++) dates[i] = AbsoluteDate.J2000_EPOCH.shiftedBy(at += p.within(1, 300));
        int k = p.below(dates.length);
        boolean erase = p.one(4);
        AbsoluteDate to = p.one(4) ? dates[p.below(dates.length)] : p.one(10) ? p.one(2) ? AbsoluteDate.PAST_INFINITY : AbsoluteDate.FUTURE_INFINITY : dates[k].shiftedBy(p.within(-500, 500));
        p.ask("change", () -> {
            TimeSpanMap<Integer> map = new TimeSpanMap<>(-1);
            for (int i = 0; i < dates.length; i++) map.addValidAfter(i, dates[i], false);
            TimeSpanMap.Transition<Integer> change = map.getFirstTransition();
            for (int i = 0; i < k; i++) change = change.next();
            change.resetDate(to, erase);
        }, Stream.concat(Stream.of(k, to, erase ? 1 : 0, dates.length), Stream.of(dates)).toArray());
    }

    /** A value for a date when there were too many of them. */
    private static void old(RefusalsParity.Part p) {
        AbsoluteDate[] dates = new AbsoluteDate[3 + p.below(5)];
        double at = p.within(-1e9, 1e9);
        for (int i = 0; i < dates.length; i++) dates[i] = AbsoluteDate.J2000_EPOCH.shiftedBy(at += p.within(1, 300));
        int most = p.one(3) ? 100 : 2 + p.below(5), policy = p.below(3);
        double range = p.one(3) ? 1e9 : p.within(50, 1000);
        AbsoluteDate asked = p.one(4) ? dates[p.below(dates.length)] : AbsoluteDate.J2000_EPOCH.shiftedBy(at + p.within(-1500, 300));
        p.ask("old value", () -> {
            TimeSpanMap<Integer> map = new TimeSpanMap<>(0);
            map.configureExpunge(most, range, ExpungePolicy.values()[policy]);
            for (int i = 0; i < dates.length; i++) map.addValidAfter(i, dates[i], false);
            map.get(asked);
        }, Stream.concat(Stream.of(most, range, policy, asked, dates.length), Stream.of(dates)).toArray());
    }

    /** Also very small ones. */
    private static void polygon(RefusalsParity.Part p) {
        Vector3D center = new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5)), meridian = new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5));
        double radius = p.one(2) ? Math.pow(10, p.within(-6, -1)) : p.within(0.01, 1.3);
        int sides = 3 + p.below(8);
        boolean inside = p.one(2);
        p.ask("polygon", () -> new PolygonalFieldOfView(center, inside ? PolygonalFieldOfView.DefiningConeType.INSIDE_CONE_TOUCHING_POLYGON_AT_EDGES_MIDDLE
            : PolygonalFieldOfView.DefiningConeType.OUTSIDE_CONE_TOUCHING_POLYGON_AT_VERTICES, meridian, radius, sides, 0), center, meridian, radius, sides, inside ? 1 : 0);
    }

    /** Towards the primary meridian or nearly so. */
    private static void ellipse(RefusalsParity.Part p) {
        Vector3D center = new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5)), other = new Vector3D(p.within(-4, 4), p.within(-1.5, 1.5));
        Vector3D meridian = switch (p.below(4)) { case 0 -> center.scalarMultiply(p.one(2) ? 2 : -1); case 1 -> Vector3D.ZERO; default -> other; };
        double x = p.within(0, 1.5), y = p.within(0, 1.5);
        p.ask("ellipse", () -> new EllipticalFieldOfView(center, meridian, x, y, 0), center, meridian, x, y);
    }
}
