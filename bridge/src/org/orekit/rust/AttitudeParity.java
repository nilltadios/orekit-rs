package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.function.Function;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.rust.RustAttitudes.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares attitudes with their rates and accelerations with Orekit, bit for bit. */
public final class AttitudeParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING;
    static long failures = 0;

    /** One law on both sides. */
    record Both(Law rust, AttitudeProvider java) { }

    /** A satellite whose state is known at one date only. */
    record Known(TimeStampedPVCoordinates state) implements PVCoordinatesProvider {
        @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate date, Frame frame) {
            if (!date.equals(state.getDate())) throw new IllegalArgumentException("asked for another date");
            return frame == GCRF ? state : GCRF.getTransformTo(frame, date).transformPVCoordinates(state);
        }
    }

    static double[] values(AngularCoordinates a) {
        Rotation q = a.getRotation();
        Vector3D o = a.getRotationRate(), d = a.getRotationAcceleration();
        return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), o.getX(), o.getY(), o.getZ(), d.getX(), d.getY(), d.getZ()};
    }

    static Vector3D vector(SplittableRandom r) {
        Vector3D[] axes = {Vector3D.PLUS_I, Vector3D.MINUS_I, Vector3D.PLUS_J, Vector3D.MINUS_K, Vector3D.PLUS_K};
        return r.nextInt(3) == 0 ? axes[r.nextInt(5)] : new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
    }

    static Rotation rotation(SplittableRandom r) {
        return r.nextInt(4) == 0 ? Rotation.IDENTITY : new Rotation(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, true);
    }

    /** States of real orbits, of orbits over a pole or the equator, with other forces, and if {@code unknown} without acceleration. */
    static TimeStampedPVCoordinates state(SplittableRandom r, int i, AbsoluteDate date, boolean unknown) {
        TimeStampedPVCoordinates s = PropagationParity.orbit(r, date.shiftedBy(1e7 * r.nextDouble()), Constants.EIGEN5C_EARTH_MU).getPVCoordinates();
        Vector3D p = s.getPosition(), v = s.getVelocity(), a = s.getAcceleration();
        switch (i % 25) {
            case 3 -> p = new Vector3D(p.getX() * 1e-6, p.getY() * 1e-6, Math.copySign(p.getNorm(), p.getZ()));
            case 7 -> p = new Vector3D(p.getX(), p.getY(), p.getZ() * 1e-6);
            case 11, 12, 13 -> a = new Vector3D(1, a, 0.1 * r.nextDouble(), vector(r));
            case 17, 18 -> { if (unknown) a = Vector3D.ZERO; }
            default -> { }
        }
        return new TimeStampedPVCoordinates(s.getDate(), p, v, a);
    }

    static void compare(String name, RustContext ctx, AbsoluteDate date, CelestialBody body, boolean unknown, int laws, int n, Function<SplittableRandom, Both> draw) {
        SplittableRandom r = new SplittableRandom(name.hashCode());
        long bad = 0, undefined = 0;
        for (int k = 0; k < laws; k++) {
            Both law = draw.apply(r);
            List<AbsoluteDate> dates = new ArrayList<>();
            List<TimeStampedPVCoordinates> states = new ArrayList<>(), bodies = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                TimeStampedPVCoordinates s = state(r, i, date, unknown);
                states.add(s);
                dates.add(s.getDate());
                bodies.add(body == null ? new TimeStampedPVCoordinates(s.getDate(), PVCoordinates.ZERO) : body.getPVCoordinates(s.getDate(), GCRF));
            }
            AngularCoordinates[] got = RustAttitudes.attitudes(ctx, law.rust, RADIUS, FLATTENING, dates, states, bodies);
            for (int i = 0; i < n; i++) {
                double[] a = values(got[i]), b;
                try {
                    b = values(law.java.getAttitude(new Known(states.get(i)), dates.get(i), GCRF).getOrientation());
                } catch (OrekitException e) {
                    b = new double[10];
                    Arrays.fill(b, Double.NaN);
                }
                for (int j = 0; j < 10; j++) if (Double.isNaN(b[j])) undefined++;
                for (int j = 0; j < 10; j++) if (a[j] != b[j] && !(Double.isNaN(a[j]) && Double.isNaN(b[j]))) {
                    if (bad++ < 3) System.out.printf("  %s, law %d, state %d, value %d: Orekit %s, Rust %s%n", name, k, i, j, b[j], a[j]);
                }
            }
        }
        failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ (%,d are not numbers in Orekit, or it throws)%n", bad == 0 ? "PASS" : "FAIL", name, 10L * laws * n, bad, undefined);
    }

    static LofOffset offset(LOFType type, SplittableRandom r) {
        return r.nextInt(3) == 0 ? new LofOffset(GCRF, type)
            : new LofOffset(GCRF, type, RotationOrder.values()[r.nextInt(12)], r.nextDouble() * 6 - 3, r.nextDouble() * 6 - 3, r.nextDouble() * 6 - 3);
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        Path data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame itrf = new Frame(GCRF, new ExactEarth(false), "exact ITRF");
        var earth = new OneAxisEllipsoid(RADIUS, FLATTENING, itrf);
        CelestialBody sun = CelestialBodyFactory.getSun(), moon = CelestialBodyFactory.getMoon();
        LOFType[] types = LOFType.values();
        try (RustContext ctx = new RustContext(data)) {
            compare("constant rate and acceleration", ctx, date, null, true, 20, n, r -> {
                boolean still = r.nextInt(4) == 0, steady = r.nextInt(2) == 0;
                var motion = new AngularCoordinates(rotation(r), still ? Vector3D.ZERO : vector(r).scalarMultiply(1e-3), steady ? Vector3D.ZERO : vector(r).scalarMultiply(1e-9));
                AbsoluteDate start = date.shiftedBy(1e7 * r.nextDouble());
                return new Both(Law.fixedRate(start, motion), new FixedRate(new Attitude(start, GCRF, motion)));
            });
            int[] next = {0};
            compare(types.length + " local orbital frames", ctx, date, null, true, 2 * types.length, n, r -> {
                LOFType type = types[next[0]++ % types.length];
                LofOffset l = offset(type, r);
                return new Both(Law.local(type, l.getOffset()), l);
            });
            compare("spin about an axis", ctx, date, null, true, 20, n, r -> {
                LOFType type = types[r.nextInt(types.length)];
                LofOffset l = offset(type, r);
                AbsoluteDate start = date.shiftedBy(1e7 * r.nextDouble());
                Vector3D axis = vector(r);
                double rate = r.nextDouble() - 0.5;
                return new Both(Law.spinning(Law.local(type, l.getOffset()), start, axis, rate), new SpinStabilized(l, start, axis, rate));
            });
            for (int kind = 0; kind < 3; kind++) {
                int k = kind;
                String name = List.of("a point on the ground", "the centre of the Earth", "the nadir").get(kind);
                record Pair(Target rust, GroundPointing java) { }
                Function<SplittableRandom, Pair> target = r -> switch (k) {
                    case 0 -> {
                        Vector3D p = earth.transform(new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6 * r.nextDouble() - 3, 3000 * r.nextDouble()));
                        yield new Pair(Target.point(p), new TargetPointing(GCRF, itrf, p));
                    }
                    case 1 -> new Pair(Target.CENTRE, new BodyCenterPointing(GCRF, earth));
                    default -> new Pair(Target.NADIR, new NadirPointing(GCRF, earth));
                };
                compare("towards " + name, ctx, date, null, k < 2, k == 0 ? 10 : 4, n, r -> { Pair t = target.apply(r); return new Both(Law.towards(t.rust), t.java); });
                compare("yaw compensation towards " + name, ctx, date, null, k < 2, k == 0 ? 10 : 4, n, r -> {
                    Pair t = target.apply(r);
                    return new Both(Law.compensated(t.rust), new YawCompensation(GCRF, t.java));
                });
                compare("yaw steering towards " + name, ctx, date, sun, k < 2, k == 0 ? 10 : 4, n, r -> {
                    Pair t = target.apply(r);
                    Vector3D phasing = r.nextInt(2) == 0 ? Vector3D.PLUS_I : new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
                    return new Both(Law.steered(t.rust, phasing), new YawSteering(GCRF, t.java, sun, phasing));
                });
            }
            for (CelestialBody body : List.of(sun, moon)) compare("towards the " + body.getName(), ctx, date, body, true, 10, n, r -> {
                Vector3D sky = vector(r), pointing = vector(r), phasing = pointing.orthogonal();
                return new Both(Law.celestial(sky, pointing, phasing), new CelestialBodyPointed(GCRF, body, sky, pointing, phasing));
            });
            PredefinedTarget[] all = PredefinedTarget.values();
            int[] pair = {0};
            compare("pairs of directions", ctx, date, sun, true, all.length * (all.length - 1), n / 2, r -> {
                int i = pair[0] / (all.length - 1), j = pair[0]++ % (all.length - 1);
                PredefinedTarget a = all[i], b = all[j < i ? j : j + 1];
                Vector3D first = vector(r), second = first.orthogonal();
                if (r.nextInt(2) == 0) second = new Vector3D(1, second, r.nextDouble() - 0.5, first);
                return new Both(Law.aligned(first, a, second, b), new AlignedAndConstrained(first, a, second, b, GCRF, sun, earth));
            });
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
