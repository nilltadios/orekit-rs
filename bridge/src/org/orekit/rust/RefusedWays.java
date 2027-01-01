package org.orekit.rust;

import java.util.*;
import java.util.function.BiConsumer;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.*;
import org.orekit.control.relative.*;
import org.orekit.control.relative.forced.*;
import org.orekit.control.relative.natural.*;
import org.orekit.control.relative.theories.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.events.FieldDateDetector;
import org.orekit.propagation.relative.clohessywiltshire.*;
import org.orekit.propagation.relative.maneuver.*;
import org.orekit.propagation.relative.yamanakaankersen.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** The parts of {@link RefusalsParity} about ways of a chaser around a target. */
final class RefusedWays {
    private static final Frame FRAME = FramesFactory.getGCRF(), TURNING = new Frame(FRAME, Transform.IDENTITY, "turning", false);
    private static final AbsoluteDate START = AbsoluteDate.J2000_EPOCH;
    private static final double MU = 3.986004415e14;
    private static final Binary64Field FIELD = Binary64Field.getInstance();
    private static final FieldAbsoluteDate<Binary64> FIELD_START = FieldAbsoluteDate.getJ2000Epoch(FIELD);

    private RefusedWays() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        for (boolean field : new boolean[] {false, true}) {
            String with = field ? " with derivatives" : "";
            parts.put("paths around a target" + with, (p, n) -> { for (int i = 0; i < n; i++) path(p, field); });
            parts.put("impulses around a target" + with, (p, n) -> { for (int i = 0; i < n; i++) impulses(p, field); });
            parts.put("orbits around a target" + with, (p, n) -> { for (int i = 0; i < n; i++) around(p, field); });
        }
    }

    private static Binary64 b(double x) { return new Binary64(x); }
    private static FieldVector3D<Binary64> b(Vector3D v) { return new FieldVector3D<>(FIELD, v); }

    private static void path(RefusalsParity.Part p, boolean field) {
        String name = field ? "field path" : "path";
        double first = p.one(6) ? 0 : p.within(-1000, 1000), second = p.one(6) ? 0 : p.one(10) ? first : p.within(-1000, 1000);
        int some = p.below(7) - 2, more = p.below(7) - 2;
        switch (p.below(3)) {
            case 0 -> p.ask(name, () -> {
                if (field) new FieldCircularMotion<>(FIELD_START, FieldVector3D.getZero(FIELD), b(first), b(0.1), b(0.2), b(second), some, more, b(0.3), false).waypoints();
                else new CircularMotion(START, Vector3D.ZERO, first, 0.1, 0.2, second, some, more, 0.3, false).waypoints();
            }, 0, first, second, some, more);
            case 1 -> p.ask(name, () -> {
                PVCoordinates zero = PVCoordinates.ZERO;
                if (field) new FieldLinearMotion<>(new TimeStampedFieldPVCoordinates<>(FIELD_START, b(Vector3D.ZERO), b(Vector3D.ZERO), b(Vector3D.ZERO)), some,
                    new TimeStampedFieldPVCoordinates<>(FIELD_START.shiftedBy(100.0), b(Vector3D.ZERO), b(Vector3D.ZERO), b(Vector3D.ZERO)), LOFType.QSW).waypoints();
                else new LinearMotion(new TimeStampedPVCoordinates(START, zero), some, new TimeStampedPVCoordinates(START.shiftedBy(100.0), zero), LOFType.QSW).waypoints();
            }, 1, some);
            default -> {
                int most = p.one(3) ? p.below(4) : 1000;
                p.ask(name, () -> {
                    if (field) new FieldTearDropMotion<>(b(1e-3), b(first), b(second), some, FIELD_START).withMaxIterations(most).waypoints();
                    else new TearDropMotion(1e-3, first, second, some, START).withMaxIterations(most).waypoints();
                }, 2, first, second, some, most);
            }
        }
    }

    /** Elements of a target, some of which are those of a hyperbola. */
    private static double[] target(RefusalsParity.Part p) {
        boolean open = p.one(8);
        double e = open ? p.within(1.01, 3) : p.one(4) ? 0 : p.within(0, 0.9);
        return new double[] {(open ? -1 : 1) * p.within(7e6, 4e7) * (p.one(20) ? -1 : 1), e, p.one(10) ? 0 : p.within(0, 3), p.within(-3, 3), p.within(-3, 3), p.within(-3, 3)};
    }

    private static KeplerianOrbit orbit(double[] k) { return new KeplerianOrbit(k[0], k[1], k[2], k[3], k[4], k[5], PositionAngleType.TRUE, FRAME, START, MU); }
    private static FieldKeplerianOrbit<Binary64> fieldOrbit(double[] k) { return new FieldKeplerianOrbit<>(b(k[0]), b(k[1]), b(k[2]), b(k[3]), b(k[4]), b(k[5]), PositionAngleType.TRUE, FRAME, FIELD_START, b(MU)); }

    private static void impulses(RefusalsParity.Part p, boolean field) {
        double[] k = target(p);
        int theory = p.below(2), axes = p.one(2) ? 2 : p.below(LOFType.values().length), other = p.below(LOFType.values().length), count = p.one(10) ? p.below(2) : 2 + p.below(3);
        List<Object> given = new ArrayList<>(List.of(k, theory, axes, other, count));
        List<Vector3D> places = new ArrayList<>();
        double[] dates = new double[count];
        for (int i = 0; i < count; i++) {
            dates[i] = i == 0 ? 0 : p.one(4) ? dates[i - 1] : dates[i - 1] + p.within(0, 2000);
            places.add(new Vector3D(p.within(-1000, 1000), p.within(-1000, 1000), p.within(-1000, 1000)));
            given.add(dates[i]);
            given.add(places.get(i));
        }
        LOFType in = LOFType.values()[axes], of = LOFType.values()[other];
        Vector3D velocity = new Vector3D(1, 2, 3);
        if (!field) {
            p.ask("impulses", () -> {
                KeplerianOrbit o = orbit(k);
                List<TimeStampedPVCoordinates> way = new ArrayList<>();
                for (int i = 0; i < count; i++) way.add(new TimeStampedPVCoordinates(START.shiftedBy(dates[i]), places.get(i), Vector3D.ZERO));
                RelativeManeuverComputer.forcedManeuvers(velocity, of, o, theory == 0 ? new CWTheory(new ClohessyWiltshireProvider(o)) : new YATheory(new YamanakaAnkersenProvider(o)), new CustomMotion(way, in));
            }, given.toArray());
            return;
        }
        int turning = p.one(8) ? 1 : 0, trigger = p.one(3) ? p.below(4) : 1;
        given.add(turning);
        given.add(trigger);
        p.ask("field impulses", () -> {
            FieldKeplerianOrbit<Binary64> o = fieldOrbit(k);
            List<TimeStampedFieldPVCoordinates<Binary64>> way = new ArrayList<>();
            for (int i = 0; i < count; i++) way.add(new TimeStampedFieldPVCoordinates<>(FIELD_START.shiftedBy(dates[i]), b(places.get(i)), b(Vector3D.ZERO), b(Vector3D.ZERO)));
            FieldRPOTheory<Binary64> by = theory == 0 ? new FieldCWTheory<>(new FieldClohessyWiltshireProvider<>(o)) : new FieldYATheory<>(new FieldYamanakaAnkersenProvider<>(o));
            List<FieldRelativeManeuver<Binary64>> all = new ArrayList<>(FieldRelativeManeuverComputer.forcedManeuvers(b(velocity), of, o, by, new FieldCustomMotion<>(way, in)));
            if (!all.isEmpty()) {
                @SuppressWarnings("unchecked") FieldTimeStamped<Binary64>[] when = new FieldTimeStamped[trigger];
                for (int i = 0; i < trigger; i++) when[i] = FIELD_START.shiftedBy((double) i);
                all.set(0, by.getManeuver(new FieldDateDetector<>(FIELD, when), all.getFirst().getDeltaV()));
            }
            FieldRelativeManeuverComputer.convertToImpulseManeuver(all, turning == 1 ? TURNING : FRAME, o, b(300));
        }, given.toArray());
    }

    private static void around(RefusalsParity.Part p, boolean field) {
        double[] k = target(p);
        int kind = p.below(2);
        double[] x = kind == 0 ? new double[] {p.within(-5000, 5000), p.one(3) ? 0 : p.within(-1.5, 1.5), p.within(-1e4, 1e4), 0, 0}
            : new double[] {p.one(8) ? -p.within(1e3, 1e7) : p.within(0, 5000), p.within(-3000, 3000), p.within(-3000, 3000), p.within(-2000, 2000), p.within(-7, 7)};
        p.ask(field ? "field around" : "around", () -> {
            if (!field && kind == 0) new CWNaturalCircumnavigation(orbit(k), START.shiftedBy(x[2]), x[0], x[1]);
            else if (!field) new CoEllipticNaturalCircumnavigation(orbit(k), x[0], x[1], x[2], x[3], x[4]);
            else if (kind == 0) new FieldCWNaturalCircumnavigation<>(fieldOrbit(k), FIELD_START.shiftedBy(x[2]), b(x[0]), b(x[1]));
            else new FieldCoEllipticNaturalCircumnavigation<>(fieldOrbit(k), b(x[0]), b(x[1]), b(x[2]), b(x[3]), b(x[4]));
        }, k, kind, x);
    }
}
