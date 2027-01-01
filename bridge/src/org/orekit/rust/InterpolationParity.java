package org.orekit.rust;

import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.analysis.polynomials.SmoothStepFactory;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.*;
import org.hipparchus.util.FastMath;
import org.orekit.attitudes.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.covariance.*;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.rust.RustInterpolation.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares orbits with rates, interpolation of states and covariances, and covariances along a trajectory with Orekit, bit for bit. */
public final class InterpolationParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = Constants.EIGEN5C_EARTH_MU;
    static final OrbitParamsType[] TYPES = RustCovariance.SETS;
    static final PositionAngleType[] ANGLES = RustCovariance.ANGLES;
    static final CartesianDerivativesFilter[] FILTERS = {CartesianDerivativesFilter.USE_P, CartesianDerivativesFilter.USE_PV, CartesianDerivativesFilter.USE_PVA};
    static final AngularDerivativesFilter[] TURNS = {AngularDerivativesFilter.USE_R, AngularDerivativesFilter.USE_RR, AngularDerivativesFilter.USE_RRA};
    static long failures;

    /** An orbit in Orekit and as the port takes it. */
    record Both(Orbit orbit, Row row) { }

    /** Where orbits are given, and the attraction of the body there. */
    record Home(Frame frame, double mu) {
        /** The same motion around this body: all is larger or smaller, in the same time. */
        PVCoordinates like(PVCoordinates s) { return this == EARTH ? s : new PVCoordinates(FastMath.cbrt(mu / MU), s); }
    }
    static final Home EARTH = new Home(GCRF, MU);

    /** A trajectory with or without other forces, near circles, the equator and escape too, whose orbits are given in different ways. */
    static final class Track {
        final List<AbsoluteDate> dates = new ArrayList<>();
        final List<Both> orbits = new ArrayList<>();
        final double step;

        /** @param same whether all orbits are of one type */
        Track(SplittableRandom r, AbsoluteDate start, int n, OrbitParamsType type, boolean same) { this(r, start, n, type, same, EARTH); }

        Track(SplittableRandom r, AbsoluteDate start, int n, OrbitParamsType type, boolean same, Home home) {
            step = Math.pow(10, 1 + 2 * r.nextDouble());
            Vector3D force = r.nextInt(3) == 0 ? Vector3D.ZERO : CollisionParity.vector(r, Math.pow(10, -5 * r.nextDouble()));
            double noise = r.nextInt(3) == 0 ? 0 : Math.pow(10, 3 * r.nextDouble());
            Orbit first = first(r, start, type);
            boolean elements = r.nextBoolean(), mixed = r.nextInt(4) == 0;
            for (int i = 0; i < n; i++) {
                double dt = i * step * (r.nextInt(3) == 0 ? 1 : 0.8 + 0.4 * r.nextDouble());
                // now and then two orbits at one date
                if (i > 0 && r.nextInt(400) == 0) dt = dates.get(i - 1).durationFrom(start);
                PVCoordinates s = first.shiftedBy(dt).getPVCoordinates();
                Vector3D p = s.getPosition().add(CollisionParity.vector(r, noise)), v = s.getVelocity().add(CollisionParity.vector(r, noise * 1e-3));
                dates.add(start.shiftedBy(dt));
                boolean pushed = !mixed || r.nextInt(3) > 0;
                double r2 = p.getNorm2Sq();
                PVCoordinates place = new PVCoordinates(p, v, pushed ? new Vector3D(1, force, -MU / (r2 * Math.sqrt(r2)), p) : Vector3D.ZERO);
                OrbitParamsType t = same || r.nextInt(3) > 0 ? type : TYPES[r.nextInt(4)];
                orbits.add(both(r, t, home.like(place), dates.get(i), mixed ? r.nextBoolean() : elements, home));
            }
        }

        static Orbit first(SplittableRandom r, AbsoluteDate date, OrbitParamsType type) {
            boolean angles = type == OrbitParamsType.CIRCULAR || type == OrbitParamsType.EQUINOCTIAL;
            return switch (r.nextInt(12)) {
                // in the equator, or with the node on the x axis
                case 0 -> { double u = 6 * r.nextDouble(); yield new KeplerianOrbit(7.2e6, 0, u < 2 ? 0.9 : 0, 0, 0, u, PositionAngleType.TRUE, GCRF, date, MU); }
                case 1 -> new KeplerianOrbit(4.2e7, 1e-5 * r.nextDouble(), 1e-6 * r.nextDouble(), 1, 2, 6 * r.nextDouble(), PositionAngleType.TRUE, GCRF, date, MU);
                case 2, 3 -> angles ? PropagationParity.orbit(r, date, MU)
                    : new KeplerianOrbit(-8e6 - 1e8 * r.nextDouble(), 1.9 + r.nextDouble(), 3 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), 4 * r.nextDouble() - 2, PositionAngleType.MEAN, GCRF, date, MU);
                default -> PropagationParity.orbit(r, date, MU);
            };
        }

        /** Elements without rates, on which only the central body acts. */
        static Orbit alone(OrbitParamsType type, double[] y, PositionAngleType angle, AbsoluteDate date) { return alone(type, y, angle, date, EARTH); }

        static Orbit alone(OrbitParamsType type, double[] y, PositionAngleType angle, AbsoluteDate date, Home home) {
            return switch (type) {
                case KEPLERIAN -> new KeplerianOrbit(y[0], y[1], y[2], y[3], y[4], y[5], angle, home.frame, date, home.mu);
                case CIRCULAR -> new CircularOrbit(y[0], y[1], y[2], y[3], y[4], y[5], angle, home.frame, date, home.mu);
                default -> new EquinoctialOrbit(y[0], y[1], y[2], y[3], y[4], y[5], angle, home.frame, date, home.mu);
            };
        }

        static Both both(SplittableRandom r, OrbitParamsType type, PVCoordinates place, AbsoluteDate date, boolean elements, Home home) {
            Orbit o;
            try {
                o = InterpolationParity.through(type, place, date, home);
            } catch (RuntimeException e) { return both(r, OrbitParamsType.CARTESIAN, place, date, false, home); }
            if (!elements || type == OrbitParamsType.CARTESIAN) return new Both(o, Row.through(type, place, home.mu));
            double[] y = new double[6], d = new double[6];
            PositionAngleType angle = ANGLES[r.nextInt(3)];
            try {
                type.mapOrbitToArray(o, angle, y, d);
                if (r.nextInt(4) == 0) return new Both(alone(type, y, angle, date, home), new Row(type, angle, false, false, home.mu, y, null, null));
                Orbit made = type.mapArrayToOrbit(y, d, angle, date, home.mu, home.frame);
                return new Both(made, Row.of(made));
            } catch (RuntimeException e) { return new Both(o, Row.through(type, place, home.mu)); }
        }

        List<Row> rows() { return orbits.stream().map(Both::row).toList(); }

        /** Dates between and at the samples, and a little or far outside. */
        List<AbsoluteDate> wanted(SplittableRandom r, int n) {
            double span = dates.getLast().durationFrom(dates.getFirst());
            return IntStream.range(0, n).mapToObj(i -> switch (r.nextInt(10)) {
                case 0 -> dates.get(r.nextInt(dates.size()));
                case 1 -> dates.getFirst().shiftedBy(-0.01 * r.nextDouble());
                case 2 -> dates.getLast().shiftedBy(0.01 * r.nextDouble());
                default -> dates.getFirst().shiftedBy(span * r.nextDouble());
            }).toList();
        }

        /** Orekit wants its samples in order, which duplicate dates must not hide. */
        boolean ordered() { return IntStream.range(1, dates.size()).allMatch(i -> dates.get(i).compareTo(dates.get(i - 1)) >= 0); }
    }

    static double[] numbers(Row row) {
        double[] out = new double[24];
        Arrays.fill(out, Double.NaN);
        if (row.type() == null) return out;
        out[0] = List.of(TYPES).indexOf(row.type());
        out[1] = List.of(ANGLES).indexOf(row.angle());
        out[2] = row.forced() ? 1 : 0;
        System.arraycopy(row.values(), 0, out, 3, 6);
        System.arraycopy(row.rates(), 0, out, 9, 6);
        System.arraycopy(RustInterpolation.array(row.place()), 0, out, 15, 9);
        return out;
    }

    /** Orekit computes places only when asked, and may throw then. */
    static double[] numbers(Orbit o) {
        try { return numbers(Row.of(o)); } catch (RuntimeException e) {
            PositionAngleType angle = ((PositionAngleBased<?>) o).getCachedPositionAngleType();
            double[] y = new double[6], d = new double[6];
            o.getType().mapOrbitToArray(o, angle, y, d);
            return numbers(new Row(o.getType(), angle, false, o.hasNonKeplerianAcceleration(), o.getMu(), y, d, new PVCoordinates(Vector3D.NaN, Vector3D.NaN, Vector3D.NaN)));
        }
    }

    /** The results of Orekit, or not numbers if it throws. */
    static double[] tried(int n, Supplier<double[]> orekit) {
        WHY.remove();
        try { return orekit.get(); } catch (RuntimeException e) { WHY.set(e); double[] out = new double[n]; Arrays.fill(out, Double.NaN); return out; }
    }

    /** What the last call of {@link #tried} on this thread has caught. */
    private static final ThreadLocal<RuntimeException> WHY = new ThreadLocal<>();

    /** The results of both, whose errors are compared if neither has any. */
    static double[][] both(String what, RustContext ctx, int n, Supplier<double[]> orekit, Supplier<double[]> ours) {
        double[] want = tried(n, orekit);
        RuntimeException why = WHY.get();
        RustErrors.last(null, "");
        double[] got = ours.get();
        judge(what, why, got, () -> RustErrors.last(ctx, ""));
        return new double[][] {want, got};
    }

    /** Compares the error of Rust, if it has no numbers, with this one of Orekit. */
    static void judge(String what, RuntimeException why, double[] numbers, Supplier<RustErrors.Error> got) {
        if (why == null || !Arrays.stream(numbers).allMatch(Double::isNaN)) return;
        String unlike = RustErrors.difference(RustErrors.of(why), why, got.get(), false);
        if (unlike != null) synchronized (WHY) { if (failures++ < 40) System.out.println("  " + what + ": " + unlike); }
    }

    static RuntimeException why() { return WHY.get(); }

    static double[] join(double[]... parts) { return Arrays.stream(parts).flatMapToDouble(Arrays::stream).toArray(); }

    static double[] flat(RealMatrix m) { return Arrays.stream(m.getData()).flatMapToDouble(Arrays::stream).toArray(); }

    /** For the dates in errors. */
    static RustContext context;

    static final class Count {
        long cases, values, bad, refused;
        /** Why Orekit gives nothing in the cases of the last call of Rust. */
        private RustErrors.Reasons reasons = new RustErrors.Reasons();

        double[] tried(int place, int n, Supplier<double[]> orekit) { return reasons.tried(place, n, orekit); }

        void why(int place, Throwable e) { reasons.add(place, e); }

        /** After all cases of a call. */
        void reasons(String what) { reasons(what, null); }

        /** The same where the call could not even be made, for this reason. */
        void reasons(String what, String why) { bad += why == null ? reasons.compare(what, context) : reasons.compare(what, why); reasons = new RustErrors.Reasons(); }

        void compare(String what, double[] want, double[] got) {
            cases++;
            if (Double.isNaN(want[0])) refused++;
            boolean shown = false;
            for (int j = 0; j < want.length; j++) {
                values++;
                if (Double.doubleToLongBits(want[j]) == Double.doubleToLongBits(got[j])) continue;
                if (bad++ < 40 && !shown) System.out.printf("  %s, value %d: Orekit %s, Rust %s%n", what, j, want[j], got[j]);
                shown = true;
            }
        }

        void report(String title) {
            System.out.printf("%-4s %s: %,d cases, %,d values, %,d differ (Orekit refuses %,d cases)%n", bad == 0 ? "PASS" : "FAIL", title, cases, values, bad, refused);
            failures += bad;
        }
    }

    static void orbits(int n, AbsoluteDate start, OrbitParamsType type) {
        Count count = new Count();
        SplittableRandom r = Seeds.random(type.ordinal());
        for (int i = 0; i < n; i++) {
            Track t = new Track(r, start, 4, type, true);
            OrbitParamsType to = TYPES[r.nextInt(4)];
            PositionAngleType angle = ANGLES[r.nextInt(3)];
            double dt = r.nextInt(3) == 0 ? 0 : t.step * (2 * r.nextDouble() - 1) * (r.nextInt(8) == 0 ? 1e-5 : 1);
            converted(count, "track " + i, t.orbits, to, angle, dt);
        }
        count.report(type + " orbits converted and moved");
    }

    static void converted(Count count, String what, List<Both> orbits, OrbitParamsType to, PositionAngleType angle, double dt) {
        Row[] got = RustInterpolation.convert(orbits.stream().map(Both::row).toList(), to, angle, dt);
        for (int k = 0; k < got.length; k++) {
            Orbit o = orbits.get(k).orbit;
            double[] want = count.tried(k, 24, () -> {
                Orbit there = to.convertType(o), c = dt == 0 ? there : there.shiftedBy(dt);
                double[] y = new double[6], d = new double[6];
                to.mapOrbitToArray(c, angle, y, d);
                return join(new double[] {List.of(TYPES).indexOf(to), to == OrbitParamsType.CARTESIAN ? 0 : List.of(ANGLES).indexOf(angle), c.hasNonKeplerianAcceleration() ? 1 : 0},
                    y, d, Arrays.copyOfRange(numbers(c), 15, 24));
            });
            count.compare(what + ", " + o.getType() + " to " + to + " " + angle + ", " + dt + " s later, forced " + o.hasNonKeplerianAcceleration(), want, numbers(got[k]));
        }
        count.reasons(what);
    }

    /** Orbits that random numbers do not meet: exactly at the perigee of a hyperbola, moved by less than an attosecond, and pushed so hard that Orekit's iteration does not end. */
    static void corners(AbsoluteDate start) {
        Count count = new Count();
        Vector3D pushed = new Vector3D(1e-3, 2e-3, -3e-3);
        for (OrbitParamsType type : TYPES) for (PVCoordinates place : List.of(new PVCoordinates(new Vector3D(8e7, 0, 0), new Vector3D(0, 3000, 4000)),
                new PVCoordinates(new Vector3D(5353341.275150294, 1650269.839456873, -4089369.7929397323), new Vector3D(-4730.668877528747, 3496.400975077222, -4781.881041691892)))) {
            boolean closed = place.getPosition().getX() < 8e7;
            if (!closed && (type == OrbitParamsType.CIRCULAR || type == OrbitParamsType.EQUINOCTIAL)) continue;
            Vector3D central = place.getPosition().scalarMultiply(-MU / Math.pow(place.getPosition().getNorm(), 3));
            for (double push : new double[] {0, 1, 1e17}) {
                PVCoordinates s = new PVCoordinates(place.getPosition(), place.getVelocity(), new Vector3D(1, central, push, pushed));
                List<Both> one = List.of(new Both(through(type, s, start), Row.through(type, s, MU)));
                for (OrbitParamsType to : TYPES) for (PositionAngleType angle : ANGLES) for (double dt : new double[] {0, 1e-20, -1e-20, 60, -492.5, Double.POSITIVE_INFINITY}) converted(count, "corners, pushed " + push, one, to, angle, dt);
            }
        }
        // a search for elements can pass such an orbit, whose anomaly is not a number later
        double[] nothing = {0, 0, 1.2, 0.5, 3, -0.7};
        for (PositionAngleType from : ANGLES) {
            List<Both> one = List.of(new Both(Track.alone(OrbitParamsType.KEPLERIAN, nothing, from, start), new Row(OrbitParamsType.KEPLERIAN, from, false, false, MU, nothing, null, null)));
            for (PositionAngleType angle : ANGLES) for (double dt : new double[] {0, 60}) converted(count, "corners, without size", one, OrbitParamsType.KEPLERIAN, angle, dt);
        }
        count.report("orbits at corners");
    }

    static Orbit through(OrbitParamsType type, PVCoordinates s, AbsoluteDate date) { return through(type, s, date, EARTH); }

    static Orbit through(OrbitParamsType type, PVCoordinates s, AbsoluteDate date, Home home) {
        return switch (type) {
            case CARTESIAN -> new CartesianOrbit(s, home.frame, date, home.mu);
            case KEPLERIAN -> new KeplerianOrbit(s, home.frame, date, home.mu);
            case CIRCULAR -> new CircularOrbit(s, home.frame, date, home.mu);
            default -> new EquinoctialOrbit(s, home.frame, date, home.mu);
        };
    }

    /** Elements of which only the angle does not change as in two-body motion, and hardly: from how much on does Orekit see other forces? */
    static void hardlyForced(int n, AbsoluteDate start) {
        Count count = new Count();
        SplittableRandom r = Seeds.random(4);
        for (int i = 0; i < n; i++) {
            OrbitParamsType type = TYPES[1 + r.nextInt(3)];
            PositionAngleType angle = ANGLES[r.nextInt(3)];
            double[] y = new double[6], d = new double[6];
            type.mapOrbitToArray(type.convertType(PropagationParity.orbit(r, start, MU)), angle, y, d);
            // for angles after many turns, Orekit's iterations do not always converge
            if (r.nextInt(4) == 0) y[5] += 1e6 * r.nextDouble(-1, 1);
            if (i == 0) {
                type = OrbitParamsType.CIRCULAR;
                angle = PositionAngleType.MEAN;
                y = new double[] {2.1155718679004144E7, -0.6330440549481962, -0.17321837400077814, -5.89572863292593, -5.006396096285038, -422278.51925925864};
            }
            try { type.mapOrbitToArray(Track.alone(type, y, angle, start), angle, y, d); } catch (RuntimeException e) { continue; }
            double change = Math.pow(10, -7 - 10 * r.nextDouble());
            d[5] += i == 0 ? 1e-7 : change;
            Orbit o = type.mapArrayToOrbit(y, d, angle, start, MU, GCRF);
            Row row = new Row(type, angle, false, true, MU, y, d, null);
            if (i == 0) converted(count, "wound up", List.of(new Both(o, row)), OrbitParamsType.EQUINOCTIAL, PositionAngleType.TRUE, 0);
            converted(count, "orbit " + i, List.of(new Both(o, row)), TYPES[r.nextInt(4)], ANGLES[r.nextInt(3)], r.nextInt(2) * 1000 * r.nextDouble());
        }
        count.report("orbits that other forces hardly change");
    }

    static Use use(SplittableRandom r, int most) { return new Use(1 + r.nextInt(most), r.nextInt(3), r.nextInt(3) == 0 ? 0 : 0.005); }

    static void states(int n, AbsoluteDate start, OrbitParamsType type) {
        Count count = new Count();
        SplittableRandom r = Seeds.random(type == null ? 77 : 11 + type.ordinal());
        for (int i = 0; i < n; i++) {
            int size = 2 + r.nextInt(8);
            Track t = new Track(r, start, size, type == null ? OrbitParamsType.CARTESIAN : type, r.nextInt(4) > 0);
            if (!t.ordered()) continue;
            double turn = Math.pow(10, -2 * r.nextDouble()) / t.step;
            AngularCoordinates motion = new AngularCoordinates(AttitudeParity.rotation(r), CollisionParity.vector(r, 3 * turn), CollisionParity.vector(r, turn / t.step));
            List<AngularCoordinates> attitudes = t.dates.stream().map(d -> motion.shiftedBy(d.durationFrom(start))
                .addOffset(new AngularCoordinates(new Rotation(Vector3D.PLUS_J, 0.05 * r.nextDouble(), RotationConvention.VECTOR_OPERATOR)))).toList();
            double[] masses = r.doubles(size, 500, 1000).toArray();
            double[][] extra = IntStream.range(0, size).mapToObj(k -> r.doubles(3, -1, 1).toArray()).toArray(double[][]::new);
            Use path = use(r, size), mass = r.nextInt(4) == 0 ? null : use(r, size), attitude = r.nextInt(4) == 0 ? null : new Use(2 + r.nextInt(size - 1), r.nextInt(3), 0.005),
                other = r.nextInt(4) == 0 ? null : use(r, size);
            double threshold = r.nextInt(3) == 0 ? 0 : 0.005;
            List<PVCoordinates> places = t.orbits.stream().map(o -> (PVCoordinates) o.orbit.getPVCoordinates()).toList();
            List<SpacecraftState> samples = IntStream.range(0, size).mapToObj(k -> {
                AbsoluteDate d = t.dates.get(k);
                Attitude a = new Attitude(GCRF, new TimeStampedAngularCoordinates(d, attitudes.get(k)));
                SpacecraftState s = type == null ? new SpacecraftState(new AbsolutePVCoordinates(GCRF, d, places.get(k)), a) : new SpacecraftState(t.orbits.get(k).orbit, a);
                return s.withMass(masses[k]).addAdditionalData("two", new double[] {extra[k][0], extra[k][1]}).addAdditionalStateDerivative("rate", extra[k][2]);
            }).toList();
            var orekit = new SpacecraftStateInterpolator(path.points(), threshold, GCRF,
                type == null ? null : new OrbitHermiteInterpolator(path.points(), path.threshold(), GCRF, FILTERS[path.derivatives()]),
                type != null ? null : new AbsolutePVCoordinatesHermiteInterpolator(path.points(), path.threshold(), GCRF, FILTERS[path.derivatives()]),
                mass == null ? null : new TimeStampedDoubleHermiteInterpolator(mass.points(), mass.threshold()),
                attitude == null ? null : new AttitudeInterpolator(GCRF, new TimeStampedAngularCoordinatesHermiteInterpolator(attitude.points(), attitude.threshold(), TURNS[attitude.derivatives()])),
                other == null ? null : new TimeStampedDoubleHermiteInterpolator(other.points(), other.threshold()));
            List<AbsoluteDate> dates = t.wanted(r, 6);
            State[] got = RustInterpolation.states(new Samples(t.dates, type == null ? null : t.rows(), places, masses, attitudes, extra), threshold, path, mass, attitude, other, dates);
            for (int k = 0; k < dates.size(); k++) {
                AbsoluteDate date = dates.get(k);
                double[] want = count.tried(k, type == null ? 23 : 38, () -> {
                    SpacecraftState s = orekit.interpolate(date, samples);
                    double[] where = type == null ? RustInterpolation.array(s.getAbsPVA().getPVCoordinates()) : numbers(s.getOrbit());
                    return join(new double[] {s.getMass()}, RustInterpolation.array(s.getAttitude().getOrientation()),
                        other == null ? new double[3] : join(s.getAdditionalState("two"), s.getAdditionalStateDerivative("rate")), where);
                });
                State g = got[k];
                count.compare((type == null ? "places " : type + " ") + i + ", " + path + " of " + size + ", mass " + mass + ", attitude " + attitude + ", other " + other + ", date " + date.durationFrom(start), want,
                    join(new double[] {g.mass()}, g.attitude(), other == null && !Double.isNaN(g.mass()) ? new double[3] : g.extra(), type == null ? RustInterpolation.array(g.place()) : numbers(g.orbit())));
            }
            count.reasons("states " + i);
        }
        count.report("states with " + (type == null ? "positions" : type + " orbits"));
    }

    /** Local frames, inertial and turning, or any kind of elements. */
    static Representation about(SplittableRandom r) {
        LOFType[] local = LOFType.values();
        return r.nextInt(3) == 0 ? new Representation(local[r.nextInt(local.length)]) : new Representation(TYPES[r.nextInt(4)], ANGLES[r.nextInt(3)]);
    }

    static RealMatrix matrix(SplittableRandom r, Representation about, OrbitParamsType type) {
        double s = Math.pow(10, 3 * r.nextDouble());
        boolean angles = about.frame() == null && about.type() != OrbitParamsType.CARTESIAN;
        return CollisionParity.matrix(r, angles ? new double[] {s, s / 7e6, s / 7e6, s / 7e6, s / 7e6, s / 7e6} : new double[] {s, s, s, s / 1000, s / 1000, s / 1000});
    }

    static StateCovariance covariance(RealMatrix m, AbsoluteDate date, Representation about) { return CollisionParity.covariance(m, date, about); }

    static void covariances(int n, AbsoluteDate start, boolean blend) {
        Count count = new Count();
        SplittableRandom r = Seeds.random(blend ? 5 : 6);
        for (int i = 0; i < n; i++) {
            int size = 2 + r.nextInt(6), step = blend ? r.nextInt(6) - 1 : RustInterpolation.HERMITE;
            if (step == -1 && blend) step = RustInterpolation.QUADRATIC;
            OrbitParamsType type = TYPES[r.nextInt(4)];
            Track t = new Track(r, start, size, type, r.nextInt(4) > 0);
            if (!t.ordered()) continue;
            Use path = new Use(2 + r.nextInt(size - 1), r.nextInt(3), 0.005), nodes = blend ? new Use(2, 0, 0) : use(r, path.points() + (r.nextInt(20) == 0 ? 1 : 0));
            Representation from = about(r), to = about(r);
            RealMatrix[] m = IntStream.range(0, size).mapToObj(k -> matrix(r, from, type)).toArray(RealMatrix[]::new);
            List<TimeStampedPair<Orbit, StateCovariance>> samples = IntStream.range(0, size)
                .mapToObj(k -> new TimeStampedPair<>(t.orbits.get(k).orbit, covariance(m[k], t.dates.get(k), from))).toList();
            var orbits = new OrbitHermiteInterpolator(path.points(), path.threshold(), GCRF, FILTERS[path.derivatives()]);
            AbstractStateCovarianceInterpolator orekit;
            if (blend) {
                var weight = step == RustInterpolation.QUADRATIC ? SmoothStepFactory.getQuadratic() : SmoothStepFactory.getGeneralOrder(step);
                orekit = to.frame() != null ? new StateCovarianceBlender(weight, orbits, to.frame()) : new StateCovarianceBlender(weight, orbits, GCRF, to.type(), to.angle());
            } else {
                CartesianDerivativesFilter f = FILTERS[nodes.derivatives()];
                orekit = to.frame() != null ? new StateCovarianceKeplerianHermiteInterpolator(nodes.points(), nodes.threshold(), orbits, f, to.frame())
                    : new StateCovarianceKeplerianHermiteInterpolator(nodes.points(), nodes.threshold(), orbits, f, GCRF, to.type(), to.angle());
            }
            List<AbsoluteDate> dates = t.wanted(r, 4);
            Uncertain[] got = RustInterpolation.covariances(t.dates, t.rows(), m, from, to, step, nodes, path, dates);
            for (int k = 0; k < dates.size(); k++) {
                AbsoluteDate date = dates.get(k);
                double[] want = count.tried(k, 60, () -> {
                    TimeStampedPair<Orbit, StateCovariance> found = orekit.interpolate(date, samples);
                    return join(flat(found.getSecond().getMatrix()), numbers(found.getFirst()));
                });
                count.compare(type + " " + i + ", " + from + " to " + to + ", step " + step + ", " + nodes + ", orbits " + path + " of " + size + ", date " + date.durationFrom(start), want,
                    join(flat(got[k].covariance()), numbers(got[k].orbit())));
            }
            count.reasons((blend ? "blended covariances " : "covariances ") + i);
        }
        count.report(blend ? "blended covariances" : "covariances between two-body motions");
    }

    static void mapped(int n, AbsoluteDate start) {
        Count count = new Count();
        SplittableRandom r = Seeds.random(9);
        for (int i = 0; i < n; i++) {
            OrbitParamsType type = TYPES[r.nextInt(4)];
            Track t = new Track(r, start, 4, type, r.nextInt(8) > 0);
            Representation about = about(r);
            RealMatrix m = matrix(r, about, type);
            Mapped[] got = RustInterpolation.map(t.dates, t.rows(), m, about);
            var handler = new LinearKeplerianCovarianceHandler(covariance(m, start, about));
            handler.init(new SpacecraftState(t.orbits.getFirst().orbit), t.dates.getLast(), 1);
            boolean[] lost = new boolean[1];
            for (int k = 1; k < 4; k++) {
                SpacecraftState s = new SpacecraftState(t.orbits.get(k).orbit);
                double[] want = lost[0] ? tried(37, () -> { throw new IllegalStateException(); }) : count.tried(k, 37, () -> {
                    handler.handleStep(s);
                    StateCovariance c = handler.getStatesCovariances().getLast();
                    double[] now = flat(c.getMatrix());
                    return join(now, new double[] {Double.isNaN(now[0]) ? Double.NaN : about.frame() != null || about.type() == OrbitParamsType.CARTESIAN ? 0 : List.of(ANGLES).indexOf(c.getPositionAngleType())});
                });
                lost[0] |= Double.isNaN(want[0]);
                double[] now = flat(got[k].covariance());
                count.compare(type + " " + i + ", " + about + ", orbit " + k, want, join(now, new double[] {Double.isNaN(now[0]) ? Double.NaN : List.of(ANGLES).indexOf(got[k].angle())}));
            }
            count.reasons("covariances along trajectory " + i);
        }
        count.report("covariances along a trajectory");
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        java.nio.file.Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        // with "trees" only the covariances in frames of trees
        if (!List.of(args).contains("trees")) try (RustContext ctx = new RustContext(data)) {
            context = ctx;
            for (OrbitParamsType type : TYPES) orbits(n, start, type);
            corners(start);
            hardlyForced(4 * n, start);
            for (OrbitParamsType type : TYPES) states(n, start, type);
            states(n, start, null);
            covariances(n, start, true);
            covariances(n, start, false);
            mapped(2 * n, start);
        }
        try (OrbitCovariances covariances = new OrbitCovariances(data)) {
            covariances.between(n / 2, 3);
            covariances.followed(n, 4);
        }
        failures += BodyFramesParity.failures;
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
