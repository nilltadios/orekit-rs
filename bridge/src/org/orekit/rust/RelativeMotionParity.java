package org.orekit.rust;

import java.lang.foreign.MemorySegment;
import java.util.*;
import java.util.function.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.control.heuristics.lambert.LambertBoundaryVelocities;
import org.orekit.control.relative.RelativeManeuverComputer;
import org.orekit.control.relative.forced.*;
import org.orekit.control.relative.natural.*;
import org.orekit.control.relative.theories.*;
import org.orekit.forces.maneuvers.ImpulseManeuver;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.events.DateDetector;
import org.orekit.propagation.relative.AbstractRelativeProvider;
import org.orekit.propagation.relative.clohessywiltshire.*;
import org.orekit.propagation.relative.maneuver.*;
import org.orekit.propagation.relative.yamanakaankersen.*;
import org.orekit.rust.RustRelativeMotion.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.JAVA_DOUBLE;

/** Compares the motion of a chaser close to a target, its manoeuvres and the ways around the target with Orekit, bit for bit; then their speed. */
public final class RelativeMotionParity {
    static final double[] NONE = nan(6);
    static final LOFType[] LOFS = LOFType.values();
    static final OrbitParamsType[] SETS = OrbitParamsType.values();
    static final PositionAngleType[] ANGLES = PositionAngleType.values();
    static EnvironmentCheck c;

    static double[] nan(int n) { double[] a = new double[n]; Arrays.fill(a, Double.NaN); return a; }

    static double[] join(double[]... parts) { return Arrays.stream(parts).flatMapToDouble(Arrays::stream).toArray(); }

    static double[] values(PVCoordinates pv) { return join(pv.getPosition().toArray(), pv.getVelocity().toArray()); }

    /** Dates as doubles with the same bits. */
    static double[] dated(List<TimeStampedPVCoordinates> states) {
        return join(states.stream().map(s -> join(new double[] {s.getDate().getSeconds(), s.getDate().getAttoSeconds()}, values(s))).toArray(double[][]::new));
    }

    /** A target in any elements; `closed` leaves out hyperbolas and nearly parabolic orbits. */
    static Orbit target(int i, boolean closed) {
        OrbitParamsType set = SETS[c.random.nextInt(4)];
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e8, 1e9));
        while (true) {
            double[] e = set == OrbitParamsType.CARTESIAN ? ElementsParity.state(c.random, i) : ElementsParity.draw(set, c.random, i);
            Orbit o;
            try { o = ElementsParity.orbit(set, e, ANGLES[c.random.nextInt(3)], ElementsParity.MU, date); } catch (RuntimeException x) { i++; continue; }
            if (Double.isFinite(o.getPosition().getNorm()) && (!closed || o.getA() > 0 && o.getE() < 0.95)) return o;
            i++;
        }
    }

    /** The same orbit in other elements; a converted orbit of Orekit would keep the position from before. */
    static Orbit as(OrbitParamsType set, Orbit o) { return ElementsParity.orbit(set, ElementsParity.elements(set, o, PositionAngleType.TRUE), PositionAngleType.TRUE, o.getMu(), o.getDate()); }

    static Vector3D vector(double size) { return new Vector3D(c.uniform(-size, size), c.uniform(-size, size), c.random.nextInt(6) == 0 ? 0 : c.uniform(-size, size)); }
    static TimeStampedPVCoordinates chaser(AbsoluteDate date) { return new TimeStampedPVCoordinates(date, vector(1e4), vector(10)); }
    static LOFType axes() { return c.random.nextInt(3) == 0 ? LOFType.QSW : LOFS[c.random.nextInt(LOFS.length)]; }

    /** Orekit's answer, or NaN where it refuses. */
    static double[] attempt(int n, Supplier<double[]> f) {
        why = null;
        try { return f.get(); } catch (RuntimeException e) { why = e; return nan(n); }
    }

    /** What the last {@link #attempt} has caught. */
    private static RuntimeException why;

    /** Compares an exception of Orekit, if there is one, with the error that Rust has kept in a call just before. */
    static void judge(RuntimeException java, String what) {
        String unlike = java == null ? null : RustErrors.difference(java, null, "", false);
        if (unlike != null && c.failures++ < 40) System.out.println(what + ": " + unlike);
    }

    static AbstractRelativeProvider provider(Theory theory, Orbit target, TimeStampedPVCoordinates start, boolean inertial) {
        if (theory == Theory.CLOHESSY_WILTSHIRE) return inertial ? new ClohessyWiltshireProvider(target, start, target.getFrame()) : new ClohessyWiltshireProvider(target, start);
        return inertial ? new YamanakaAnkersenProvider(target, start, target.getFrame()) : new YamanakaAnkersenProvider(target, start);
    }

    /** Lists of rows, compared at the end. */
    static final class Rows {
        final List<double[]> want = new ArrayList<>(), got = new ArrayList<>();
        void add(double[] w, double[] g) {
            // a different number of values is a difference
            if (w.length != g.length) { w = new double[] {w.length}; g = new double[] {g.length}; }
            for (int i = 0; i < w.length; i++) { want.add(new double[] {w[i]}); got.add(new double[] {g[i]}); }
        }
        void compare(String name) { c.compare(name, want.size(), c.rows(got.size(), got::get), want::get); }
    }

    static void chasers(Theory theory, int n) {
        Rows rows = new Rows(), after = new Rows();
        int m = 10;
        for (int k = 0; k < n / m; k++) {
            Orbit target = target(k, k % 5 != 0);
            boolean inertial = k % 2 == 0;
            AbsoluteDate date = target.getDate().shiftedBy(k % 3 == 0 ? c.uniform(-1e4, 1e4) : 0);
            TimeStampedPVCoordinates start = chaser(date);
            if (inertial) {
                PVCoordinates pv = target.getPVCoordinates(date, target.getFrame());
                start = new TimeStampedPVCoordinates(date, pv.getPosition().add(start.getPosition()), pv.getVelocity().add(start.getVelocity()));
            }
            AbstractRelativeProvider java;
            Chaser rust;
            // Kepler's equation may have no solution that Orekit finds
            try { java = provider(theory, target, start, inertial); } catch (RuntimeException e) {
                try { new Chaser(theory, target, start, inertial); } catch (IllegalArgumentException x) { judge(e, "a chaser that is not there"); continue; }
                c.failures++;
                System.out.println("a chaser that Orekit refuses: " + target + " " + start + " " + e);
                continue;
            }
            rust = new Chaser(theory, target, start, inertial);
            rows.add(values(java.getInitialChaserPVTLof()), values(rust.start()));
            for (int pass = 0; pass < 2; pass++) {
                List<Orbit> orbits = new ArrayList<>();
                // the orbit of the target may change a little on the way, or be known in other elements
                while (orbits.size() < m) {
                    try {
                        Orbit o = target.shiftedBy(orbits.isEmpty() ? 0 : c.uniform(-3e4, 3e4));
                        orbits.add(orbits.size() % 3 == 1 && o.getE() < 1 ? as(SETS[c.random.nextInt(4)], o) : o);
                    } catch (RuntimeException e) { orbits.add(target); }
                }
                MemorySegment out = c.allocate(12L * m);
                rust.states(m, RustRelativeMotion.targets(c.arena, orbits), out, 1);
                AbstractRelativeProvider p = java;
                for (int i = 0; i < m; i++) {
                    SpacecraftState s = new SpacecraftState(orbits.get(i));
                    double[] got = new double[12];
                    MemorySegment.copy(out, JAVA_DOUBLE, 96L * i, got, 0, 12);
                    (pass == 0 ? rows : after).add(join(values(p.extractChaserPVT(s)), values(p.extractChaserPVT(s, target.getFrame()))), got);
                }
                if (pass == 1) break;
                // an impulse in the middle, in either direction of time
                Orbit there = orbits.get(c.random.nextInt(m));
                Vector3D change = vector(5);
                boolean forward = c.random.nextBoolean();
                var trigger = new DateDetector(there.getDate());
                AbstractRelativeManeuver<?> maneuver = theory == Theory.CLOHESSY_WILTSHIRE ? new ClohessyWiltshireManeuver(trigger, change, (ClohessyWiltshireProvider) java)
                    : new YamanakaAnkersenManeuver(trigger, change, (YamanakaAnkersenProvider) java);
                SpacecraftState s = new SpacecraftState(there);
                maneuver.init(s, there.getDate().shiftedBy(forward ? 10 : -10));
                maneuver.getHandler().resetState(maneuver, s.addAdditionalData(java.getName(), java.getAdditionalData(s)));
                rust.impulse(there, forward ? change : change.negate());
                after.add(values(java.getInitialChaserPVTLof()), values(rust.start()));
            }
        }
        rows.compare("chaser by " + theory);
        after.compare("chaser after an impulse by " + theory);
        if (n < 5000) return;
        Orbit target = target(3, true);
        TimeStampedPVCoordinates start = chaser(target.getDate());
        int k = 2000;
        List<Orbit> orbits = new ArrayList<>();
        for (int i = 0; i < k; i++) orbits.add(target.shiftedBy(i * 10));
        MemorySegment targets = RustRelativeMotion.targets(c.arena, orbits), out = c.allocate(12L * k);
        EnvironmentCheck.speed("chaser by " + theory, k, () -> {
            AbstractRelativeProvider java = provider(theory, target, start, false);
            double sum = 0;
            for (int i = 0; i < k; i++) sum += java.extractChaserPVT(new SpacecraftState(target.shiftedBy(i * 10)), target.getFrame()).getPosition().getX();
            if (sum == 0.1) throw new IllegalStateException();
        }, () -> new Chaser(theory, target, start, false).states(k, targets, out, 1));
    }

    static void rendezvous(Theory theory, int n) {
        Rows rows = new Rows();
        int m = 10, refused = 0;
        for (int k = 0; k < n / m; k++) {
            Orbit target = target(k, k % 5 != 0);
            LOFType axes = axes();
            List<TimeStampedPVCoordinates> ends = new ArrayList<>();
            for (int i = 0; i < m; i++) {
                AbsoluteDate from = target.getDate().shiftedBy(i == 0 ? 0 : c.uniform(-2e4, 2e4));
                ends.add(chaser(from));
                // no time at all, half of an orbit, or any
                ends.add(chaser(from.shiftedBy(i == 1 ? 0 : i == 2 && target.getA() > 0 ? target.getKeplerianPeriod() / 2 : c.uniform(-100, 2e4))));
            }
            List<Way> got = RustRelativeMotion.rendezvous(theory, target, axes, ends, 2);
            for (int i = 0; i < m; i++) {
                TimeStampedPVCoordinates from = ends.get(2 * i), to = ends.get(2 * i + 1);
                double[] want = attempt(6, () -> {
                    LambertBoundaryVelocities v = theory == Theory.CLOHESSY_WILTSHIRE ? ClohessyWiltshireRendezVous.computeRendezVous(from, to, axes, target)
                        : YamanakaAnkersenRendezVous.computeRendezVous(from, to, axes, target);
                    return join(v.getInitialVelocity().toArray(), v.getTerminalVelocity().toArray());
                });
                if (Double.isNaN(want[0])) {
                    refused++;
                    RuntimeException java = why;
                    if (RustRelativeMotion.rendezvous(theory, target, axes, List.of(from, to), 1).getFirst().leaving().isNaN()) judge(java, "a way between two places");
                }
                rows.add(want, join(got.get(i).leaving().toArray(), got.get(i).arriving().toArray()));
            }
        }
        rows.compare("ways between two places by " + theory + ", " + refused + " refused");
    }

    /** A path of any kind from both, or null if both refuse it. */
    static List<TimeStampedPVCoordinates> path(int k, Orbit target, ForcedMotion[] motion, Rows rows) {
        AbsoluteDate date = target.getDate().shiftedBy(k % 4 == 0 ? 0 : c.uniform(-1e4, 1e4));
        Supplier<ForcedMotion> java;
        Supplier<List<TimeStampedPVCoordinates>> rust;
        boolean odd = c.random.nextInt(12) == 0;
        switch (k % 4) {
            case 0 -> {
                Vector3D center = vector(500);
                double radius = odd ? 0 : c.uniform(1, 1000), i = k % 8 == 0 ? 0 : c.uniform(-3, 3), node = c.uniform(-4, 4), start = c.uniform(-7, 7), period = odd && k % 8 == 0 ? -1 : c.uniform(100, 2e4);
                int points = c.random.nextInt(odd ? 0 : 1, 14), turns = c.random.nextInt(odd ? 0 : 1, 4);
                boolean back = c.random.nextBoolean();
                double r = odd && c.random.nextBoolean() ? 3 : radius;
                java = () -> new CircularMotion(date, center, r, i, node, period, points, turns, start, back);
                rust = () -> RustRelativeMotion.circle(date, center, r, i, node, period, points, turns, start, back);
            }
            case 1 -> {
                int count = c.random.nextInt(odd ? 0 : 1, 12);
                TimeStampedPVCoordinates a = chaser(date), b = chaser(date.shiftedBy(c.uniform(100, 2e4)));
                LOFType axes = axes();
                java = () -> new LinearMotion(a, count, b, axes);
                rust = () -> RustRelativeMotion.line(a, count, b);
            }
            case 2 -> {
                double rate = target.getKeplerianMeanMotion(), high = c.uniform(-1000, 1000), low = high * switch (c.random.nextInt(8)) {
                    case 0 -> 1 - FastMath.pow(10, c.uniform(-14, -1)); case 1 -> -FastMath.pow(10, c.uniform(-2, 6)); case 2 -> 0; case 3 -> c.uniform(0.9, 1.1); default -> c.uniform(-5, 1); };
                int count = c.random.nextInt(odd ? 0 : 1, 5), iterations = c.random.nextInt(5) == 0 ? c.random.nextInt(1, 6) : 1000;
                double end = odd && c.random.nextBoolean() ? 0 : high, tolerance = c.random.nextBoolean() ? 1e-12 : 1e-5;
                java = () -> new TearDropMotion(rate, low, end, count, date).withTolerance(tolerance).withMaxIterations(iterations);
                rust = () -> RustRelativeMotion.drops(rate, low, end, count, date, tolerance, iterations);
            }
            default -> {
                List<TimeStampedPVCoordinates> places = new ArrayList<>();
                AbsoluteDate d = date;
                for (int i = c.random.nextInt(2, 9); i > 0; i--) { places.add(chaser(d)); d = d.shiftedBy(c.uniform(50, 5000)); }
                LOFType axes = axes();
                java = () -> new CustomMotion(places, axes);
                rust = () -> places.stream().map(p -> new TimeStampedPVCoordinates(p.getDate(), p.getPosition(), Vector3D.ZERO)).toList();
            }
        }
        List<TimeStampedPVCoordinates> want, got;
        RuntimeException refused = null;
        try { motion[0] = java.get(); want = motion[0].waypoints(); } catch (RuntimeException e) { want = null; refused = e; }
        try { got = rust.get(); } catch (IllegalArgumentException e) { got = null; judge(refused, "waypoints"); }
        rows.add(want == null ? NONE : dated(want), got == null ? NONE : dated(got));
        return want;
    }

    static void paths(int n) {
        Rows places = new Rows(), turned = new Rows(), impulses = new Rows();
        int refused = 0, unreachable = 0;
        for (int k = 0; k < n; k++) {
            Orbit target = target(k, true);
            ForcedMotion[] motion = new ForcedMotion[1];
            List<TimeStampedPVCoordinates> waypoints = path(k, target, motion, places);
            if (waypoints == null) { refused++; continue; }
            LOFType axes = (LOFType) motion[0].getLOF(), other = axes();
            double[] elsewhere = attempt(8 * waypoints.size(), () -> dated(motion[0].waypoints(other, target)));
            RuntimeException first = why;
            turned.add(elsewhere, attempt(8 * waypoints.size(), () -> dated(RustRelativeMotion.turn(target, axes, other, waypoints))));
            if (why != null) judge(first, "waypoints in other axes");
            Theory theory = Theory.values()[c.random.nextInt(2)];
            RPOTheory java = theory == Theory.CLOHESSY_WILTSHIRE ? new CWTheory(new ClohessyWiltshireProvider(target)) : new YATheory(new YamanakaAnkersenProvider(target));
            Vector3D velocity = vector(5);
            double[] want = attempt(6, () -> {
                List<RelativeManeuver> maneuvers = RelativeManeuverComputer.forcedManeuvers(velocity, other, target, java, motion[0]);
                var inertial = RelativeManeuverComputer.convertToImpulseManeuver(maneuvers, target.getFrame(), target, 300);
                double[][] all = new double[maneuvers.size()][];
                for (int i = 0; i < all.length; i++) all[i] = join(maneuvers.get(i).getDeltaV().toArray(), impulse(inertial.get(i)));
                return join(all);
            });
            RuntimeException second = why;
            double[] got = attempt(6, () -> join(RustRelativeMotion.maneuvers(theory, target, waypoints, axes, velocity, other).stream().map(i -> join(i.relative().toArray(), i.inertial().toArray())).toArray(double[][]::new)));
            if (why != null) judge(second, "impulses along waypoints");
            if (Double.isNaN(want[0])) unreachable++;
            impulses.add(want, got);
        }
        places.compare("waypoints, " + refused + " paths refused");
        turned.compare("waypoints in other axes");
        impulses.compare("impulses along waypoints, " + unreachable + " paths without");
    }

    static double[] impulse(ImpulseManeuver m) { return m.getImpulseProvider().getImpulse(null, true).toArray(); }

    static void around(int n) {
        Rows rows = new Rows();
        int refused = 0, undefined = 0;
        for (int k = 0; k < n; k++) {
            Orbit target = k % 2 == 0 ? target(k, true) : as(OrbitParamsType.KEPLERIAN, target(k, true));
            LOFType axes = axes();
            Supplier<NaturalCircumnavigation> java;
            Supplier<Orbit> rust;
            if (k % 2 == 0) {
                double distance = c.uniform(-5000, 5000), inclination = k % 4 == 0 ? 0 : c.uniform(-1.5, 1.5);
                AbsoluteDate date = target.getDate().shiftedBy(k % 3 == 0 ? 0 : c.uniform(-1e4, 1e4));
                java = () -> new CWNaturalCircumnavigation(target, date, distance, inclination);
                rust = () -> RustRelativeMotion.football(target, date, distance, inclination);
            } else {
                KeplerianOrbit t = (KeplerianOrbit) target;
                double b = c.uniform(k % 50 == 1 ? -5000 : 0, 5000), across = c.random.nextInt(5) == 0 ? 0 : c.uniform(-3000, 3000), along = c.uniform(-3000, 3000), drift = c.uniform(-2000, 2000);
                double phase = c.random.nextInt(5) == 0 ? c.random.nextInt(-4, 5) * FastMath.PI / 2 - t.getPeriapsisArgument() : c.uniform(-7, 7);
                java = () -> new CoEllipticNaturalCircumnavigation(t, b, across, along, drift, phase);
                rust = () -> RustRelativeMotion.coelliptic(t, b, across, along, drift, phase);
            }
            double[] want = attempt(18, () -> { var j = java.get(); return join(elements(j.getChaserOrbit()), values(j.getChaserOrbit().getPVCoordinates()), attempt(6, () -> values(j.getChaserRelativePVCoordinates(axes)))); });
            RuntimeException first = Double.isNaN(want[0]) ? why : null;
            double[] got = attempt(18, () -> {
                Orbit o = rust.get();
                return join(elements(o), values(o.getPVCoordinates()), attempt(6, () -> {
                    TimeStampedPVCoordinates near = new Chaser(Theory.CLOHESSY_WILTSHIRE, target, o.getPVCoordinates(), true).start();
                    return values(RustRelativeMotion.turn(target, LOFType.QSW, axes, List.of(near)).getFirst());
                }));
            });
            if (Double.isNaN(got[0])) judge(first, "an orbit around the target");
            if (Double.isNaN(want[0])) refused++; else if (Double.isNaN(want[6])) undefined++;
            rows.add(want, got);
        }
        rows.compare("orbits around the target, " + refused + " refused, " + undefined + " not a number");
    }

    static double[] elements(Orbit o) { return ElementsParity.elements(o.getType(), o, PositionAngleType.TRUE); }

    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 100_000;
        c = new EnvironmentCheck(args.length > 1 ? Long.parseLong(args[1]) : 9);
        for (Theory theory : Theory.values()) { chasers(theory, n); rendezvous(theory, n); }
        paths(n / 10);
        around(n / 10);
        System.out.println(RustErrors.compared());
        System.out.println(c.failures == 0 ? "ALL BIT-IDENTICAL" : c.failures + " VALUES DIFFER");
        System.exit(c.failures == 0 ? 0 : 1);
    }
}
