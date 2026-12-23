package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Less common forces for numerical propagation in GCRF, each named after the Orekit class that it stands for. They act after
 * those of {@link RustPropagation} and before manoeuvres, in the order given. Those that need the Sun or the Moon take them from the
 * ephemeris of the settings, and those that need space weather that of the settings.
 */
public final class RustForces {
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate_forces", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle ACCELERATIONS = Native.bind("orekit_rs_force_accelerations", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle INERTIAL = Native.bind("orekit_rs_inertial_forces", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    private RustForces() { }

    /** A flat side of a satellite: its area (m2), drag coefficient, share of the air that bounces off, and shares of light absorbed and reflected as by a mirror. */
    public record Panel(long[] code) implements RustEvents.Part {
        /** FixedPanel, with its normal in the axes of the satellite. */
        public static Panel fixed(Vector3D normal, boolean twoSided, double area, double drag, double lift, double absorption, double reflection) {
            return new Panel(RustEvents.code(0, normal, twoSided, area, drag, lift, absorption, reflection));
        }
        /** PointingPanel, which turns about an axis to look at a body. */
        public static Panel pointing(Vector3D axis, RustEphemeris.Body target, double area, double drag, double lift, double absorption, double reflection) {
            return new Panel(RustEvents.code(1, axis, target, true, area, drag, lift, absorption, reflection));
        }
        /** SlewingPanel, which turns about an axis at a rate (rad/s) and has the given normal at the date. */
        public static Panel slewing(Vector3D axis, double rate, AbsoluteDate date, Vector3D normal, double area, double drag, double lift, double absorption, double reflection) {
            return new Panel(RustEvents.code(2, axis, rate, date, normal, true, area, drag, lift, absorption, reflection));
        }
    }

    /** BoxAndSolarArraySpacecraft in its three forms, with the value of its global factor for drag or for light. */
    public record Panels(long[] code) implements RustEvents.Part {
        public static Panels of(double factor, List<Panel> panels) { return new Panels(RustEvents.code(0, factor, panels)); }
        /** A box with sides along the axes and a solar array that turns about an axis to the Sun. */
        public static Panels box(double factor, Vector3D sides, double array, Vector3D axis, double drag, double lift, double absorption, double reflection) {
            return new Panels(RustEvents.code(1, factor, sides, array, axis, Panel.fixed(Vector3D.PLUS_I, false, 1, drag, lift, absorption, reflection)));
        }
        /** A ball of a diameter out of an odd number of panels. */
        public static Panels ball(double factor, int n, double diameter, double drag, double lift, double absorption, double reflection) {
            return new Panels(RustEvents.code(2, factor, n, diameter, Panel.fixed(Vector3D.PLUS_I, false, 1, drag, lift, absorption, reflection)));
        }
    }

    /** What air pushes on. */
    public record Hull(long[] code) implements RustEvents.Part {
        /** IsotropicDrag with one coefficient. */
        public static Hull sphere(double area, double coefficient) { return new Hull(RustEvents.code(0, area, coefficient)); }
        public static Hull panels(Panels p) { return new Hull(RustEvents.code(3, p)); }
    }

    /** A model of the density of air. */
    public record Air(long[] code) implements RustEvents.Part {
        public static Air harrisPriester(double exponent) { return new Air(RustEvents.code(0, exponent)); }
        /** With the space weather of the settings. */
        public static Air nrlmsise00() { return new Air(RustEvents.code(1)); }
        /** JB2006 with constant activity: F10, S10, M10 and Y10, each with its mean, and ap. Y10 does not matter. */
        public static Air jb2006(double[] activity) { return new Air(activity(2, 9, activity)); }
        /** JB2008 with constant activity: the same, with the change of temperature by magnetic storms in place of ap. */
        public static Air jb2008(double[] activity) { return new Air(activity(3, 9, activity)); }
        /** JB2008 with activity from files, which must stay open as long as this is used. */
        public static Air jb2008(RustAirDensity.SolarIndices files) { return new Air(RustEvents.code(4, files.handle.address())); }
        /** DTM2000 with constant activity: flux, mean flux, and Kp over 3 and 24 hours. */
        public static Air dtm2000(double[] activity) { return new Air(activity(5, 4, activity)); }
        /** DTM2000 with the space weather of the settings. */
        public static Air dtm2000() { return new Air(RustEvents.code(6)); }
        /** SimpleExponentialAtmosphere. */
        public static Air exponential(double density, double altitude, double scale) { return new Air(RustEvents.code(7, density, altitude, scale)); }

        private static long[] activity(int id, int n, double[] x) {
            if (x.length != n) throw new IllegalArgumentException(n + " indices are needed");
            return LongStream.concat(LongStream.of(id), DoubleStream.of(x).mapToLong(Double::doubleToRawLongBits)).toArray();
        }
    }

    /** How a satellite reflects light. */
    public record Craft(long[] code) implements RustEvents.Part {
        /** IsotropicRadiationSingleCoefficient. */
        public static Craft sphere(double area, double reflection) { return new Craft(RustEvents.code(0, area, reflection)); }
        /** IsotropicRadiationClassicalConvention. */
        public static Craft classical(double area, double ca, double cs) { return new Craft(RustEvents.code(1, area, ca, cs)); }
        /** IsotropicRadiationCNES95Convention. */
        public static Craft cnes95(double area, double alpha, double tau) { return new Craft(RustEvents.code(2, area, alpha, tau)); }
        public static Craft panels(Panels p) { return new Craft(RustEvents.code(3, p)); }
    }

    /** A body that hides the Sun. */
    public record Hiding(long[] code) implements RustEvents.Part {
        /** An ellipsoid fixed in the Earth-fixed frame. */
        public static Hiding earth(double radius, double flattening) { return new Hiding(RustEvents.code(0, radius, flattening)); }
        /** A sphere around a body. */
        public static Hiding sphere(RustEphemeris.Body body, double radius) { return new Hiding(RustEvents.code(1, body, radius, 0.0)); }
        /** An ellipsoid that turns with the Moon. */
        public static Hiding moon(double radius, double flattening) { return new Hiding(RustEvents.code(2, radius, flattening)); }
    }

    /** Who hides the Sun, and how. */
    public record Shadow(long[] code) implements RustEvents.Part {
        /** The shadow in SolarRadiationPressure, first of the Earth and then of what addOccultingBody adds. */
        public static Shadow limbs(List<Hiding> bodies) { return new Shadow(RustEvents.code(0, bodies)); }
        /** ConicallyShadowedLightFluxModel. */
        public static Shadow cone(double sunRadius, double radius) { return new Shadow(RustEvents.code(1, radius, sunRadius)); }
        /** CylindricallyShadowedLightFluxModel. */
        public static Shadow cylinder(double radius) { return new Shadow(RustEvents.code(2, radius)); }
    }

    public record Force(long[] code) implements RustEvents.Part {
        /** LenseThirringRelativity. */
        public static Force lenseThirring(double gm) { return new Force(RustEvents.code(0, gm)); }
        /** DeSitterRelativity, given the attraction of the Sun. */
        public static Force deSitter(double gm) { return new Force(RustEvents.code(1, gm)); }
        /** J2OnlyPerturbation with a constant. */
        public static Force j2(double gm, double radius, double j2) { return new Force(RustEvents.code(2, gm, radius, j2)); }
        /** InertialForces with ICRF, around the barycentre of the solar system, for reference. */
        public static Force inertial() { return new Force(RustEvents.code(3)); }
        /** SolarRadiationPressure or RadiationPressureModel. The reference is a pressure times the square of the distance where it holds (N). */
        public static Force light(double reference, Shadow shadow, Search settings, Craft craft) {
            return new Force(RustEvents.code(4, reference, settings.maxCheck, settings.threshold, shadow, craft));
        }
        /** KnockeRediffusedForceModel. */
        public static Force rediffused(Craft craft, double radius, double resolution, AbsoluteDate reference) {
            return new Force(RustEvents.code(5, radius, resolution, reference, craft));
        }
        /** ECOM2, with its coefficients in the order of its parameters. */
        public static Force ecom2(int nD, int nB, double[] c, double radius) {
            return new Force(RustEvents.code(6, radius, waves(c, 2 * nB + 1, nD), c[2 * (nD + nB) + 2], waves(c, 0, nB)));
        }
        /** DragForce. */
        public static Force drag(Air air, Hull hull) { return new Force(RustEvents.code(7, air, hull)); }
        private static long[] waves(double[] c, int first, int n) {
            return RustEvents.code(c[first], IntStream.rangeClosed(1, n).mapToObj(i -> RustEvents.code(c[first + i], c[first + i + n])).toList());
        }
    }

    /** The less common forces on one satellite, and its attitude, which matters only for panels. */
    public record More(long[] code) implements RustEvents.Part {
        public static More of(RustManeuvers.Law law, List<Force> forces) {
            Rotation q = law.rotation();
            return new More(RustEvents.code(law.id(), q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), forces));
        }
        /** Without panels. */
        public static More of(List<Force> forces) { return of(new RustManeuvers.Law(0, Rotation.IDENTITY), forces); }
    }

    /** Longest time between checks for a shadow and the accuracy of its dates (s). */
    public record Search(double maxCheck, double threshold) {
        public static final Search LIMBS = new Search(60, 1e-7), CONE = LIMBS, CYLINDER = new Search(100, 1e-7);
    }

    /**
     * Propagates satellites.
     * @param maneuvers those of each job
     * @param forces those of each job
     */
    public static RustPropagation.Result run(RustContext c, RustPropagation.Settings set, List<RustPropagation.Job> jobs, List<List<RustManeuvers.Maneuver>> maneuvers,
        List<More> forces, List<AbsoluteDate> dates) {
        if (maneuvers.size() != jobs.size() || forces.size() != jobs.size()) throw new IllegalArgumentException("one list of manoeuvres and one of forces per job");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment engines = RustManeuvers.write(arena, maneuvers), code = arena.allocateFrom(JAVA_LONG, RustEvents.code(forces.toArray()));
            return RustPropagation.run(set, jobs, dates, (s, n, all, m, epochs, out, calls) -> (long) PROPAGATE.invokeExact(c.handle, s, n, all, m, epochs, out, calls,
                engines.byteSize() / RustManeuvers.SIZE, engines, code.byteSize() / 8, code));
        }
    }

    /** Acceleration by each force (second index) of each state (x, y, z, vx, vy, vz, mass) in GCRF. */
    public static Vector3D[][] accelerations(RustContext c, RustPropagation.Settings set, More forces, List<AbsoluteDate> dates, double[][] states) {
        int n = states.length, m = (int) forces.code[5];
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment code = arena.allocateFrom(JAVA_LONG, RustEvents.code(forces)), out = arena.allocate(24L * n * m, 8);
            long status = (long) ACCELERATIONS.invokeExact(c.handle, RustPropagation.write(arena, set), code.byteSize() / 8, code, (long) n, RustTles.epochs(arena, dates), rows(arena, states, 7), out);
            if (status != 0) throw new IllegalArgumentException("unknown force, or no ephemeris or space weather for it");
            Vector3D[][] a = new Vector3D[n][m];
            for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) a[i][j] = vector(out, i * m + j);
            return a;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** InertialForces with GCRF for reference, for states (x, y, z, vx, vy, vz) in the Earth-fixed frame. */
    public static Vector3D[] inertial(RustContext c, List<AbsoluteDate> dates, double[][] states) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(24L * states.length, 8);
            INERTIAL.invokeExact(c.handle, (long) states.length, RustTles.epochs(arena, dates), rows(arena, states, 6), out);
            return IntStream.range(0, states.length).mapToObj(i -> vector(out, i)).toArray(Vector3D[]::new);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static MemorySegment rows(Arena arena, double[][] rows, int size) {
        MemorySegment s = arena.allocate(8L * size * rows.length, 8);
        for (int i = 0; i < rows.length; i++) MemorySegment.copy(rows[i], 0, s, JAVA_DOUBLE, 8L * size * i, size);
        return s;
    }

    private static Vector3D vector(MemorySegment s, long i) { return new Vector3D(s.getAtIndex(JAVA_DOUBLE, 3 * i), s.getAtIndex(JAVA_DOUBLE, 3 * i + 1), s.getAtIndex(JAVA_DOUBLE, 3 * i + 2)); }
}
