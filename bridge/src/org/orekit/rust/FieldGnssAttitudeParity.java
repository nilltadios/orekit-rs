package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.util.FastMath;
import org.orekit.attitudes.FieldAttitude;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.frames.*;
import org.orekit.gnss.attitude.GNSSAttitudeProvider;
import org.orekit.orbits.*;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FieldSpacecraftCases.Given;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustGnssAttitudes.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares the attitudes of navigation satellites at dates and on orbits with derivatives with Orekit bit for bit, the value and every derivative, for all types of numbers: most of them near noon and midnight
 * with the Sun close to the plane of the orbit, where satellites turn, and one after the other, since both sides remember the turns.
 */
public final class FieldGnssAttitudeParity {
    private static final MethodHandle ATTITUDES = Native.bind("orekit_rs_field_gnss_attitudes",
        FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = FieldSpacecraftCases.GIVEN, CHOICES = FieldSpacecraftCases.CHOICES;

    private final EnvironmentCheck c = new EnvironmentCheck(191);
    private final SplittableRandom r = c.random;
    private final FieldSpacecraftCases cases = new FieldSpacecraftCases(c);

    /** The attitude at a date for a satellite on an orbit. */
    private record Look(Orbit orbit, Given on, AbsoluteDate date, double[] shift) { }

    private <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, GNSSAttitudeProvider law, Look look, Frame to) {
        Results<T> r = new Results<>(kind);
        FieldSpacecraftState<T> s = FieldSpacecraftCases.read(kind, new Numbers<>(kind, look.on.x()), look.on);
        FieldAttitude<T> a = null;
        // exceptions of several kinds: no orbit, no place, no yaw, no root
        try { if (s != null) a = law.getAttitude(s.getOrbit(), FieldCoordinateCases.at(kind, look.date, kind.read(look.shift, 0)), to); } catch (RuntimeException e) { /* none */ }
        if (a == null) for (int i = 0; i < 10; i++) r.put(Double.NaN); else r.turn(a.getOrientation());
        return r.row(10);
    }

    private double[][] rust(RustFrameTree tree, RustEphemeris planets, FieldKind<?> kind, Law law, int[] frames, List<Look> looks) {
        int n = looks.size(), size = (GIVEN + 1) * kind.size;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment x = arena.allocate(JAVA_DOUBLE, (long) n * size), dates = arena.allocate(JAVA_LONG, 6L * n), choices = arena.allocate(JAVA_INT, (long) n * CHOICES), out = arena.allocate(JAVA_DOUBLE, 10L * n * kind.size);
            MemorySegment how = arena.allocate(24, 8);
            how.set(JAVA_INT, 0, law.kind().ordinal());
            how.set(JAVA_DOUBLE, 8, law.rate());
            how.set(JAVA_DOUBLE, 16, law.bias());
            for (int i = 0; i < n; i++) {
                Look l = looks.get(i);
                MemorySegment.copy(l.on.x(), 0, x, JAVA_DOUBLE, 8L * i * size, GIVEN * kind.size);
                MemorySegment.copy(l.shift, 0, x, JAVA_DOUBLE, 8L * (i * size + GIVEN * kind.size), kind.size);
                AbsoluteDate[] all = {l.on.date(), l.on.turned(), l.date};
                for (int k = 0; k < 3; k++) { dates.setAtIndex(JAVA_LONG, 6L * i + 2 * k, all[k].getSeconds()); dates.setAtIndex(JAVA_LONG, 6L * i + 2 * k + 1, all[k].getAttoSeconds()); }
                FieldSpacecraftCases.write(choices, i, l.on);
            }
            try { ATTITUDES.invokeExact(tree.handle, planets.handle, kind.code, how, arena.allocateFrom(JAVA_INT, frames), (long) n, x, dates, choices, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            return RustFrameTree.rows(out, n, 10 * kind.size);
        }
    }

    private void compare(FieldKind<?> kind, Kind block, RustFrameTree tree, RustEphemeris planets, List<Pair> inertial, List<Pair> all, Pair sun, int passes) {
        List<double[]> got = new ArrayList<>(), want = new ArrayList<>();
        int turning = 0, none = 0;
        for (int k = 0; k < passes; k++) {
            Law law = new Law(block, GnssAttitudeParity.rate(r), FastMath.toRadians(r.nextDouble() * 2 - 1));
            Pair in = inertial.get(r.nextInt(3) == 0 ? r.nextInt(inertial.size()) : 0), to = r.nextBoolean() ? in : all.get(r.nextInt(all.size())), on = r.nextInt(3) > 0 ? in : inertial.get(r.nextInt(inertial.size()));
            AbsoluteDate date = GnssAttitudeParity.epoch.shiftedBy(2.4e6 * r.nextDouble());
            double span = new double[] {600, 5400, 5400, 7200, 100000}[r.nextInt(5)];
            CartesianOrbit first = GnssAttitudeParity.orbit(r, date, GnssAttitudeParity.angle(r, 0.01, 0.1, 1, 1, 5, 5, 16, 16, 90), (r.nextInt(2) + 0.1 * (r.nextDouble() - 0.5)) * FastMath.PI);
            int n = 25, set = r.nextInt(4), angle = r.nextInt(3), way = r.nextInt(3) == 0 ? 0 : 2;
            boolean own = r.nextBoolean();
            List<AbsoluteDate> dates = new ArrayList<>(IntStream.range(0, n).mapToObj(i -> date.shiftedBy(span * (i / (double) n - 0.5 + 0.3 * r.nextDouble() / n))).toList());
            switch (r.nextInt(4)) { case 0 -> Collections.reverse(dates); case 1 -> Collections.shuffle(dates, Seeds.order(k)); default -> { } }
            double[] shift = cases.shift(kind);
            List<Look> looks = new ArrayList<>();
            for (AbsoluteDate d : dates) {
                CartesianOrbit there = own ? first.shiftedBy(d.durationFrom(date)) : first;
                if (on != inertial.getFirst()) there = (CartesianOrbit) there.inFrame(on.orekit());
                var turn = new TimeStampedAngularCoordinates(there.getDate(), org.hipparchus.geometry.euclidean.threed.Rotation.IDENTITY, org.hipparchus.geometry.euclidean.threed.Vector3D.ZERO, org.hipparchus.geometry.euclidean.threed.Vector3D.ZERO);
                looks.add(new Look(there, cases.given(kind, way, there.isElliptical() ? set : 0, angle, there, turn, 1000, 0, on, on, new int[6], shift, there.getDate()), d, r.nextInt(3) == 0 ? new double[kind.size] : shift));
            }
            // satellites in the plane of the Sun are asked where they were a revolution before, for which the ephemeris in Rust must be long enough
            if (looks.stream().anyMatch(l -> 2 * Math.PI / l.orbit.shiftedBy(l.date.durationFrom(l.orbit.getDate())).getPVCoordinates(in.orekit()).getAngularVelocity().getNorm() > 50 * 86400)) { k--; continue; }
            GNSSAttitudeProvider java = GnssAttitudeParity.provider(law, CelestialBodyFactory.getSun(), in.orekit()), usual = GnssAttitudeParity.provider(new Law(Kind.GENERIC, 0, 0), CelestialBodyFactory.getSun(), in.orekit());
            got.addAll(List.of(rust(tree, planets, kind, law, new int[] {in.rust(), sun.rust(), to.rust()}, looks)));
            for (Look l : looks) {
                double[] a = orekit(kind, java, l, to.orekit());
                want.add(a);
                if (Double.isNaN(a[0])) none++;
                else if (a[0] != orekit(kind, usual, l, to.orekit())[0]) turning++;
            }
        }
        c.compare(String.format("%s with %s; %,d of %,d not towards the Sun, %,d without an attitude", block, kind.name, turning, want.size(), none), want.size(), c.rows(want.size(), got::get), want::get);
    }

    public static void main(String[] args) throws Throwable {
        int passes = args.length > 0 ? Integer.parseInt(args[0]) : 60;
        FieldGnssAttitudeParity p = new FieldGnssAttitudeParity();
        var data = Setup.orekitData();
        GnssAttitudeParity.epoch = new AbsoluteDate(2024, 1, 10, TimeScalesFactory.getUTC());
        GnssAttitudeParity.sun = CelestialBodyFactory.getSun();
        AbsoluteDate start = GnssAttitudeParity.epoch;
        try (FrameTreeParity.World world = new FrameTreeParity.World(data, start.shiftedBy(-60 * 86400), start.shiftedBy(80 * 86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            List<Pair> all = new ArrayList<>(List.of(new Pair(GnssAttitudeParity.GCRF, RustFrameTree.GCRF)));
            for (int i = 0; i < 3; i++) all.add(FrameTreeParity.hang(p.r, tree, all.get(p.r.nextInt(all.size())), start.shiftedBy(p.r.nextDouble() * 2.5e6), "frame " + i));
            all.add(world.earth().stream().filter(k -> k.orekit().getName().contains("ITRF")).findFirst().orElseThrow().in(tree));
            Pair sun = new Pair(null, tree.body(world.ephemeris, new BodyFrame(Center.SOLAR_SYSTEM_BARYCENTER, Axes.ICRF)));
            List<Pair> inertial = all.stream().filter(f -> f.orekit().isPseudoInertial()).toList();
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) for (Kind block : Kind.values()) p.compare(kind, block, tree, world.ephemeris, inertial, all, sun, passes);
        }
        p.c.finish();
    }
}
