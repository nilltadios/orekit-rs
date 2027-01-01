package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.orekit.frames.FramesFactory;
import org.orekit.orbits.*;
import org.orekit.orbits.WalkerConstellation.Pattern;
import org.orekit.rust.RustWalker.*;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static org.orekit.rust.ThreeBodyParity.*;

/** Compares Walker constellations with Orekit, bit for bit. */
public final class WalkerParity {
    static double[] numbers(Orbit o, PositionAngleType type) {
        double[] elements = new double[6];
        o.getType().mapOrbitToArray(o, type, elements, null);
        return flat(elements, o.getPVCoordinates());
    }
    static double[] numbers(Built b) { return flat(b.elements(), b.pv()); }

    static Orbit reference(SplittableRandom r, int i) {
        double e = i % 3 == 0 ? 0 : i % 7 == 1 ? 1.5 : 0.7 * r.nextDouble(), a = 7e6 + 3e7 * r.nextDouble(), inc = i % 11 == 4 ? 0 : i % 11 == 5 ? Math.PI : 3.1 * r.nextDouble();
        double angle = e > 1 ? 0.5 - r.nextDouble() : 7 * r.nextDouble() - 3.5;
        Orbit o = new KeplerianOrbit(e > 1 ? -a : a, e, inc, 7 * r.nextDouble() - 3.5, 7 * r.nextDouble() - 3.5, angle, PositionAngleType.values()[r.nextInt(3)], FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH,
            Constants.EIGEN5C_EARTH_MU);
        OrbitParamsType type = e > 1 ? i % 2 == 0 ? OrbitParamsType.CARTESIAN : OrbitParamsType.KEPLERIAN : OrbitParamsType.values()[r.nextInt(4)];
        // elements as a user gives them, with any kind of angle
        double[] x = new double[6];
        PositionAngleType kind = PositionAngleType.values()[r.nextInt(3)];
        type.mapOrbitToArray(o, kind, x, null);
        return type.mapArrayToOrbit(x, null, kind, o.getDate(), o.getMu(), o.getFrame());
    }

    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 6000;
        SplittableRandom r = Seeds.random(5);
        List<Case> regular = new ArrayList<>(), spare = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            int p = 1 + r.nextInt(8), t = p * (1 + r.nextInt(6)) + (i % 13 == 12 ? 1 : 0), f = r.nextInt(-3, p + 1);
            Pattern pattern = Pattern.values()[r.nextInt(2)];
            Orbit orbit;
            try { orbit = reference(r, i); } catch (RuntimeException e) { continue; }
            PositionAngleType kept = orbit instanceof PositionAngleBased<?> b ? b.getCachedPositionAngleType() : PositionAngleType.TRUE;
            RustWalker rust = new RustWalker(t, p, f, pattern);
            double[] elements = new double[6];
            orbit.getType().mapOrbitToArray(orbit, kept, elements, null);
            String about = rust + " from " + orbit.getType() + " " + kept + " " + Arrays.toString(elements);
            // the first slot of Orekit is the reference itself
            regular.add(new Case(about, attempt(() -> flat(new WalkerConstellation(t, p, f, pattern).buildRegularSlots(orbit).stream().flatMap(List::stream).skip(1).map(s -> numbers(s.getOrbit(), kept)).toArray())),
                found(() -> flat(rust.build(new Slot(0, 0), orbit, kept, IntStream.range(1, t).mapToObj(k -> new Slot(k / (t / p), k % (t / p))).toList()).stream().map(WalkerParity::numbers).toArray()))));
            int plane = r.nextInt(p), other = r.nextInt(p);
            double satellite = r.nextInt(4) * 0.5, wanted = 6 * r.nextDouble();
            WalkerConstellation orekit;
            Orbit known;
            try {
                orekit = new WalkerConstellation(t, p, f, pattern);
                known = orekit.buildSlot(orekit.buildReferenceSlot(orbit), plane, satellite).getOrbit();
            } catch (RuntimeException e) { continue; }
            // a converted orbit has another kind of angle than the reference
            PositionAngleType now = known instanceof PositionAngleBased<?> b ? b.getCachedPositionAngleType() : PositionAngleType.TRUE;
            spare.add(new Case(about, attempt(() -> {
                var slot = orekit.buildSlot(orekit.buildReferenceSlot(orbit), plane, satellite);
                return flat(numbers(known, kept), numbers(orekit.buildSlot(slot, other, wanted).getOrbit(), now));
            }), found(() -> flat(numbers(rust.build(new Slot(0, 0), orbit, kept, List.of(new Slot(plane, satellite))).get(0)),
                numbers(rust.build(new Slot(plane, satellite), known, now, List.of(new Slot(other, wanted))).get(0))))));
        }
        compare("regular slots", regular);
        compare("slots next to others", spare);
        System.out.println(RustErrors.compared());
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
    }

    /** Why Orekit has no orbits at the last attempt. */
    private static Exception thrown;

    /** What both sides refuse is a single number; Rust gives not numbers where there is no orbit. */
    static double[] attempt(java.util.concurrent.Callable<double[]> call) {
        thrown = null;
        try { return orOne(call.call()); } catch (Exception e) { thrown = e; return new double[] {1}; }
    }

    /** The same by Rust after Orekit's attempt; another number if the reason is another one. */
    static double[] found(java.util.concurrent.Callable<double[]> call) {
        String difference = null;
        double[] x = {1};
        try {
            x = call.call();
            if (thrown != null && Arrays.stream(x).anyMatch(Double::isNaN)) difference = RustErrors.difference(RustErrors.line(thrown), RustErrors.noted(null).values().stream().findFirst().orElse(null));
        } catch (Exception e) { if (thrown != null) difference = RustErrors.difference(thrown, null, true); }
        if (difference != null) System.out.println(difference);
        return difference != null ? new double[] {2} : orOne(x);
    }

    private static double[] orOne(double[] x) { return Arrays.stream(x).anyMatch(Double::isNaN) ? new double[] {1} : x; }
}
