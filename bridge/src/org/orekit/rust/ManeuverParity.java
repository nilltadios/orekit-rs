package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.BasicConstantThrustPropulsionModel;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.HarrisPriester;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.RustManeuvers.*;
import org.orekit.rust.RustManeuvers.Maneuver;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares attitudes, and numerical propagation with manoeuvres, with Orekit, bit for bit. */
public final class ManeuverParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING;
    static final int SAMPLES = 20;
    static long failures = 0;
    /** Other random cases for another number. */
    static long series = 0;

    /** Places for a manoeuvre, besides the ordinary ones: where a search for its start or stop could go wrong. */
    static final String[] PLACES = {"inside", "before the start", "from the start date", "up to the start date", "across the start", "cut by the end", "up to the end date",
        "from the end date", "zero length", "shorter than the accuracy", "of a microsecond", "negative duration", "overlapping", "back to back"};

    static void report(String name, long bad, long n, String more) {
        failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ%s%n", bad == 0 ? "PASS" : "FAIL", name, n, bad, more);
    }

    static double[] values(Rotation q) { return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()}; }

    static LofOffset local(LOFType type, SplittableRandom r) { return local(type, r, GCRF); }

    static LofOffset local(LOFType type, SplittableRandom r, Frame laws) {
        return r.nextInt(3) == 0 ? new LofOffset(laws, type) : new LofOffset(laws, type, RotationOrder.values()[r.nextInt(12)], r.nextDouble() * 6 - 3, r.nextDouble() * 6 - 3, r.nextDouble() * 6 - 3);
    }

    static Vector3D vector(SplittableRandom r) {
        Vector3D[] axes = {Vector3D.PLUS_I, Vector3D.MINUS_I, Vector3D.PLUS_J, Vector3D.MINUS_K};
        return r.nextInt(3) == 0 ? axes[r.nextInt(4)] : new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
    }

    static void attitudes(RustContext ctx, OneAxisEllipsoid earth, AbsoluteDate date) {
        SplittableRandom r = Seeds.random(5);
        List<AttitudeProvider> laws = new ArrayList<>(List.of(new FrameAlignedProvider(GCRF), new FrameAlignedProvider(FramesFactory.getEME2000()),
            new FrameAlignedProvider(new Rotation(0.1, 0.2, -0.3, 0.9, true), GCRF), new NadirPointing(GCRF, earth), new BodyCenterPointing(GCRF, earth)));
        for (LOFType type : LOFType.values()) { laws.add(new LofOffset(GCRF, type)); laws.add(local(type, r)); }
        long bad = 0, count = 0, full = 0;
        for (AttitudeProvider law : laws) {
            boolean ground = law instanceof GroundPointing;
            int n = ground ? 2000 : 20_000;
            List<AbsoluteDate> dates = new ArrayList<>();
            List<PVCoordinates> states = new ArrayList<>();
            List<Orbit> orbits = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                Orbit o = PropagationParity.orbit(r, date.shiftedBy(1e7 * r.nextDouble()), Constants.EIGEN5C_EARTH_MU);
                // over a pole
                if (i % 500 == 0) o = new CartesianOrbit(new PVCoordinates(new Vector3D(0, 0, 7e6), new Vector3D(7e3, 100, 0)), GCRF, o.getDate(), o.getMu());
                orbits.add(o);
                dates.add(o.getDate());
                states.add(o.getPVCoordinates());
            }
            Rotation[] got = RustManeuvers.attitudes(ctx, Law.of(law), RADIUS, FLATTENING, dates, states);
            for (int i = 0; i < n; i++) {
                double[] v = values(got[i]), a = values(law.getAttitudeRotation(orbits.get(i), dates.get(i), GCRF));
                for (int j = 0; j < 4; j++) if (!MathParity.same(v[j], a[j])) bad++;
                // the rotation that comes with a rate, where Orekit can compute it
                if (ground || i % 500 == 0) continue;
                double[] b = values(law.getAttitude(orbits.get(i), dates.get(i), GCRF).getRotation());
                for (int j = 0; j < 4; j++) if (!MathParity.same(v[j], b[j])) full++;
            }
            count += 4L * n;
        }
        report(laws.size() + " attitude laws", bad, count, String.format(" (%,d differ from the rotation Orekit gives with a rate)", full));
    }

    /** One manoeuvre for both sides. */
    record Both(Maneuver rust, ForceModel burn, EventDetector impulse) { }

    static AbsoluteDate[] span(String place, SplittableRandom r, AbsoluteDate start, double length, AbsoluteDate last) {
        double sign = Math.signum(length), arc = Math.min(Math.pow(10, 4 * r.nextDouble()), Math.abs(length) / 2), at = r.nextDouble() * Math.abs(length);
        AbsoluteDate end = start.shiftedBy(length);
        double[] fromTo = switch (place) {
            case "before the start" -> new double[] {-2 * arc, -arc};
            case "from the start date" -> new double[] {0, arc};
            case "up to the start date" -> new double[] {-arc, 0};
            case "across the start" -> new double[] {-arc / 3, arc};
            case "cut by the end" -> new double[] {Math.abs(length) - arc / 2, Math.abs(length) + arc};
            case "zero length" -> new double[] {at, at};
            case "shorter than the accuracy" -> new double[] {at, at + 3e-11};
            case "of a microsecond" -> new double[] {at, at + 1e-6};
            default -> new double[] {at, at + arc};
        };
        AbsoluteDate a = start.shiftedBy(sign * fromTo[0]), b = place.equals("zero length") ? a : start.shiftedBy(sign * fromTo[1]);
        if (place.equals("up to the end date")) { a = end.shiftedBy(-sign * arc); b = end; }
        if (place.equals("from the end date")) { a = end; b = end.shiftedBy(sign * arc); }
        if (place.equals("overlapping") && last != null) { a = last.shiftedBy(-sign * arc / 2); b = a.shiftedBy(sign * arc); }
        if (place.equals("back to back") && last != null) { a = last; b = a.shiftedBy(sign * arc); }
        return new AbsoluteDate[] {a, b};
    }

    /** Up to four burns and three impulses, in the direction of the propagation. */
    /** The law of a manoeuvre, which is that of the satellite without one of its own; {@code common} is null if that is not simple. */
    static Law law(AttitudeProvider own, AttitudeProvider common, Frame laws) { return own == null && common == null ? Law.SATELLITE : Law.of(own == null ? common : own, laws); }

    static List<Both> draw(SplittableRandom r, int i, AbsoluteDate start, double length, AttitudeProvider common, OneAxisEllipsoid earth, double period, int most) {
        return draw(r, i, start, length, common, earth, period, most, GCRF, GCRF);
    }

    /** The same for an orbit in any frame, with attitude laws that are given in another one. */
    static List<Both> draw(SplittableRandom r, int i, AbsoluteDate start, double length, AttitudeProvider common, OneAxisEllipsoid earth, double period, int most, Frame frame, Frame laws) {
        List<Both> all = new ArrayList<>();
        AbsoluteDate last = null;
        int burns = i % 5 == 4 ? 0 : 1 + r.nextInt(4), impulses = i % 5 == 4 ? 1 + r.nextInt(3) : r.nextInt(4) == 0 ? 1 + r.nextInt(2) : 0;
        AbsoluteDate impulse = null;
        for (int k = 0; k < burns; k++) {
            String place = PLACES[(i + k * 5) % PLACES.length];
            AbsoluteDate[] s = span(place, r, start, length, last);
            boolean forward = s[0].isBeforeOrEqualTo(s[1]);
            AbsoluteDate from = forward ? s[0] : s[1], to = forward ? s[1] : s[0];
            last = s[1];
            impulse = s[r.nextInt(2)];
            double duration = to.durationFrom(from), thrust = r.nextInt(20) == 0 ? 0 : Math.pow(10, 4 * r.nextDouble() - 1.5), isp = r.nextInt(6) == 0 ? 40 : 200 + 3000 * r.nextDouble();
            boolean negative = place.equals("negative duration");
            if (negative) { from = to; duration = -duration; }
            Vector3D direction = vector(r);
            AttitudeProvider override = override(r, earth, laws);
            var cost = r.nextInt(3) > 0 ? Control3DVectorCostType.TWO_NORM : Control3DVectorCostType.values()[r.nextInt(4)];
            all.add(new Both(Maneuver.burn(from, duration, thrust, isp, direction, law(override, common, laws), cost),
                new ConstantThrustManeuver(from, duration, override, new BasicConstantThrustPropulsionModel(thrust, isp, direction, cost, "burn " + k)), null));
        }
        for (int k = 0; k < impulses; k++) {
            // sometimes where a burn starts or stops, or where the last impulse was
            if (impulse == null || r.nextInt(3) == 0) impulse = switch (r.nextInt(8)) { case 0 -> start; case 1, 2 -> start.shiftedBy(length); default -> start.shiftedBy(r.nextDouble() * length); };
            Vector3D change = vector(r).scalarMultiply(Math.pow(10, 3 * r.nextDouble() - 1));
            double isp = 200 + 200 * r.nextDouble(), threshold = 1e-13 * period;
            AttitudeProvider override = override(r, earth, laws);
            Law law = law(override, common, laws);
            var cost = r.nextInt(3) > 0 ? Control3DVectorCostType.TWO_NORM : Control3DVectorCostType.values()[r.nextInt(4)];
            Crossing crossing = Crossing.values()[r.nextInt(3)];
            EventHandler handler = switch (crossing) { case ALL -> new StopOnEvent(); case INCREASING -> new StopOnIncreasing(); case DECREASING -> new StopOnDecreasing(); };
            var settings = new EventDetectionSettings(period / 5, threshold, 100);
            int kind = i % 5 == 4 ? r.nextInt(3) : 0;
            if (kind > 0) change = change.scalarMultiply(0.1);
            EventDetector trigger = kind == 0 ? new DateDetector(impulse) : kind == 1 ? new NodeDetector(settings, handler, frame) : new ApsideDetector(settings, handler);
            // sizes that depend on the state, only for AimParity
            double n = 2 * Math.PI / period;
            AimParity.Size size = AimParity.on ? AimParity.size(r, Math.cbrt(Constants.EIGEN5C_EARTH_MU / (n * n)), Constants.EIGEN5C_EARTH_MU, change) : null;
            RustImpulses.Aim aim = size == null ? RustImpulses.Aim.of(change) : size.rust();
            boolean own = override == null && common != null;
            Maneuver rust = kind == 0 ? Maneuver.impulse(impulse, aim, isp, law, cost) : kind == 1 ? Maneuver.atNodes(crossing, period / 5, threshold, aim, isp, law, cost)
                : Maneuver.atApsides(crossing, period / 5, threshold, aim, isp, law, cost);
            all.add(new Both(own ? rust.inOwnAttitude() : rust, null, new ImpulseManeuver(trigger, override, limited(size == null ? ImpulseProvider.of(change) : size.java(), most), isp, cost)));
        }
        return all;
    }

    /** The law of one manoeuvre, or null to follow the law of the propagator. */
    static AttitudeProvider override(SplittableRandom r, OneAxisEllipsoid earth, Frame laws) {
        return switch (r.nextInt(6)) {
            case 0 -> new FrameAlignedProvider(laws);
            case 1 -> local(LOFType.values()[r.nextInt(LOFType.values().length)], r, laws);
            case 2 -> new NadirPointing(laws, earth);
            case 3 -> new BodyCenterPointing(laws, earth);
            default -> null;
        };
    }

    /** One of the default satellites makes 9,387; it is the only one that tells the 32-bit weights in src/math/roots.rs from others. */
    static final int MOST = 10_000;

    /** Impulses of a satellite set each other off without end. */
    static class Endless extends RuntimeException { }

    /** The same impulse each time, up to a number of times: Orekit's ephemeris keeps every step in memory. */
    static ImpulseProvider limited(Vector3D change, int most) { return limited(ImpulseProvider.of(change), most); }

    static ImpulseProvider limited(ImpulseProvider change, int most) {
        int[] done = {0};
        return (state, forward) -> { if (++done[0] > most) throw new Endless(); return change.getImpulse(state, forward); };
    }

    static double[] result(SpacecraftState s) { double[] v = Arrays.copyOf(PropagationParity.values(s.getPVCoordinates()), 7); v[6] = s.getMass(); return v; }

    static void propagation(RustContext ctx, RustEphemeris planets, OneAxisEllipsoid earth, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, OrbitParamsType set,
        PositionAngleType angle, boolean forces, int cases) {
        double mu = field.getMu();
        // Orekit is slow with all forces
        int most = forces ? 500 : MOST;
        Frame body = earth.getBodyFrame();
        SplittableRandom seeds = Seeds.random(series * 100 + set.ordinal() * 10L + (forces ? 1 : 0));
        long[] seed = seeds.longs(cases).toArray();
        long[] bad = new long[3], events = new long[2];
        int[] failed = new int[2];
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        IntStream.range(0, cases).parallel().forEach(i -> {
            SplittableRandom r = Seeds.random(seed[i]);
            AbsoluteDate start = date.shiftedBy(r.nextDouble() * 1e6);
            CartesianOrbit first = PropagationParity.orbit(r, start, mu), o = first;
            // sometimes with the ascending node about half a turn from the origin, where its angle jumps
            if (i % 8 == 5) {
                KeplerianOrbit k = new KeplerianOrbit(o);
                o = new CartesianOrbit(new KeplerianOrbit(k.getA(), k.getE(), k.getI(), k.getPeriapsisArgument(), Math.PI + 1e-3 * (r.nextDouble() - 0.5), k.getTrueAnomaly(), PositionAngleType.TRUE, GCRF, start, mu));
            }
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            double length = (i % 3 == 0 ? -1 : 1) * (1000 + r.nextDouble() * (forces ? 2e4 : 6e4));
            AttitudeProvider common = i % 3 == 0 ? new FrameAlignedProvider(FramesFactory.getEME2000()) : local(LOFType.values()[i % LOFType.values().length], r);
            List<Both> maneuvers = draw(r, i, start, length, common, earth, o.getKeplerianPeriod(), most);
            AbsoluteDate end = start.shiftedBy(length);
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, forces ? 1 + 20 * r.nextDouble() : 0, 1.3, forces ? 1 + 5 * r.nextDouble() : 0, 2.2);
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(end);
            // also exactly when burns start and stop, unless the velocity jumps there: Orekit then gives the state before or after
            int next = 0;
            for (Both m : maneuvers) if (m.burn != null) for (AbsoluteDate d : List.of(m.rust.date(), m.rust.date().shiftedBy(m.rust.duration())))
                if (d.durationFrom(start) * length > 0 && end.durationFrom(d) * length > 0
                    && maneuvers.stream().noneMatch(x -> x.rust.kind() == 1 && Math.abs(x.rust.date().durationFrom(d)) < 1e-5)) dates.set(next++, d);
            dates.sort(length > 0 ? Comparator.naturalOrder() : Comparator.reverseOrder());

            NumericalPropagator p = PropagationParity.java(o, tol, forces ? body : null, field, forces ? PropagationParity.extra(mu) : new ForceModel[0]);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            p.setAttitudeProvider(common);
            p.setInitialState(new SpacecraftState(o, common.getAttitude(o, start, GCRF)).withMass(500));
            if (forces) {
                p.addForceModel(new SolarRadiationPressure(CelestialBodyFactory.getSun(), earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
                p.addForceModel(new DragForce(new HarrisPriester(CelestialBodyFactory.getSun(), earth), new IsotropicDragBuilder(job.dragArea()).addDragCoeff(job.dragCoefficient()).build()));
            }
            for (Both m : maneuvers) if (m.burn != null) p.addForceModel(m.burn); else p.addEventDetector(m.impulse);
            double[][] want = new double[SAMPLES + 1][];
            String reason = "";
            EphemerisGenerator generator = p.getEphemerisGenerator();
            try {
                want[SAMPLES] = result(p.propagate(end));
                var ephemeris = generator.getGeneratedEphemeris();
                for (int k = 0; k < SAMPLES; k++) want[k] = result(ephemeris.propagate(dates.get(k)));
            } catch (Endless e) { synchronized (bad) { failed[1]++; } return;
            } catch (RuntimeException e) { reason = " (" + e.getMessage() + ")"; for (int k = 0; k <= SAMPLES; k++) want[k] = ElementsParity.nan(7); }
            var settings = new RustPropagation.Settings(forces ? gravity : null, planets, forces ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), forces, null, 4, mu,
                RADIUS, FLATTENING, 0.001, 1000, false, 1).integrating(set, angle, false);
            var got = RustManeuvers.run(ctx, settings, List.of(job), List.of(maneuvers.stream().map(Both::rust).toList()), dates);
            synchronized (bad) {
                long before = bad[0] + bad[1];
                for (int k = 0; k <= SAMPLES; k++) for (int j = 0; j < 7; j++)
                    if (!MathParity.same(want[k][j], k == SAMPLES ? got.last()[0][j] : got.sampled()[0][k][j])) bad[k / SAMPLES]++;
                if (bad[0] + bad[1] > before && bad[2]++ < 3) System.out.printf("     case %d, %s: %.3f s, want %s%s got %s%n", i,
                    maneuvers.stream().map(m -> m.burn == null ? "impulse " + m.rust.kind() : "burn for " + m.rust.duration() + " s").toList(), length,
                    Arrays.toString(want[SAMPLES]), reason, Arrays.toString(got.last()[0]));
                if (Double.isNaN(want[SAMPLES][0])) failed[0]++; else if (want[SAMPLES][6] != 500) events[0]++;
                events[1] += maneuvers.size();
            }
        });
        report(String.format("%s with %s angle, %s, %d satellites with %d manoeuvres", set, angle, forces ? "all forces" : "two-body", cases, events[1]), bad[0] + bad[1], 7L * (SAMPLES + 1) * (cases - failed[1]),
            String.format(" (%d final, %d intermediate; the mass changes for %d satellites, %d fail in Orekit, %d left out with over %d impulses)", bad[1], bad[0], events[0], failed[0], failed[1], most));
    }

    public static void main(String[] args) throws Throwable {
        // arguments: number of satellites, number of the random series
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 280;
        if (args.length > 1) series = Long.parseLong(args[1]);
        Path data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        var earth = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, date);
        try (RustContext ctx = new RustContext(data); RustGravity gravity = new RustGravity(field, date);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            attitudes(ctx, earth, date);
            Object[][] variables = {{OrbitParamsType.CARTESIAN, PositionAngleType.TRUE}, {OrbitParamsType.EQUINOCTIAL, PositionAngleType.ECCENTRIC},
                {OrbitParamsType.CIRCULAR, PositionAngleType.MEAN}, {OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE}};
            for (Object[] v : variables) for (boolean forces : new boolean[] {false, true})
                propagation(ctx, planets, earth, field, gravity, (OrbitParamsType) v[0], (PositionAngleType) v[1], forces, forces ? cases / 4 : cases);
            if (args.length == 0) {
                // here an orbit gets a negative eccentricity at a point of a step that serves only output, where Orekit fails
                series = 6;
                propagation(ctx, planets, earth, field, gravity, OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE, false, cases);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
