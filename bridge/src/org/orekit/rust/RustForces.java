package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.forces.maneuvers.Control3DVectorCostType;
import org.orekit.orbits.OrbitParamsType;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.intervals.DateDetectionAdaptableIntervalFactory;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

import static java.lang.foreign.ValueLayout.*;

/**
 * Less common forces for numerical propagation in GCRF, given to it by {@link RustPropagation.Settings#with}, each named after the Orekit class that it stands for. They act after
 * those of {@link RustPropagation} and before manoeuvres, in the order given. Those that need the Sun or the Moon take them from the
 * ephemeris of the settings, and those that need space weather that of the settings.
 */
public final class RustForces {
    private static final MethodHandle ACCELERATIONS = Native.bind("orekit_rs_force_accelerations", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle DERIVATIVES = Native.bind("orekit_rs_force_derivatives", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle PARAMETERS = Native.bind("orekit_rs_force_parameters", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle NAMED = Native.bind("orekit_rs_named_parameters", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle INERTIAL = Native.bind("orekit_rs_inertial_forces", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    private static final MethodHandle SMALL = Native.bind("orekit_rs_small_impulse", FunctionDescriptor.of(JAVA_INT,
        JAVA_INT, ADDRESS, ADDRESS, JAVA_DOUBLE, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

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
        /** IsotropicDrag by IsotropicDragBuilder, with the limits of all coefficients. */
        public static Hull along(double area, double least, double most, List<Coefficient> coefficients) { return new Hull(RustEvents.code(4, area, least, most, coefficients)); }
        /** The same with some parameters changed. */
        public Hull with(List<Adjusted> parameters) { return new Hull(RustEvents.code(5, this, parameters)); }
    }

    /** A drag coefficient from one date to another, of which one or both may be infinite. */
    public record Coefficient(double value, AbsoluteDate from, AbsoluteDate to) implements RustEvents.Part {
        @Override public long[] code() { return RustEvents.code(value, from, to); }
    }

    /** How parameter k of a hull or of the size of an acceleration, in the order of Orekit, is instead. */
    public record Adjusted(int k, String name, boolean selected, double least, double most, double value) implements RustEvents.Part {
        public static Adjusted of(int k, ParameterDriver d) { return new Adjusted(k, d.getName(), d.isSelected(), d.getMinValue(), d.getMaxValue(), d.getValue()); }
        @Override public long[] code() { return RustEvents.code(k, name, selected, least, most, value); }
    }

    /** A model that takes the place of others before a date or after it, as addDragSensitiveValidBefore and the like do. */
    public record Change<T>(boolean before, AbsoluteDate date, T value) implements RustEvents.Part {
        @Override public long[] code() { return RustEvents.code(before, date, value); }
        static <T> List<Change<T>> after(List<Later<T>> later) { return later.stream().map(l -> new Change<>(false, l.date, l.value)).toList(); }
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
        /** NRLMSISE-00 with predicted activity, which must stay open as long as this is used. */
        public static Air nrlmsise00(RustEarthModels.Forecast predictions) { return new Air(RustEvents.code(8, predictions.handle.address())); }
        /** DTM2000 with predicted activity, which must stay open as long as this is used. */
        public static Air dtm2000(RustEarthModels.Forecast predictions) { return new Air(RustEvents.code(9, predictions.handle.address())); }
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
        public static Force j2(double gm, double radius, double j2) { return new Force(RustEvents.code(2, gm, radius, j2, 0.0)); }
        /** The same with another value at each date, given that at one and how it changes in a second, which is not zero. */
        public static Force j2(double gm, double radius, double j2, double rate, AbsoluteDate start) { return new Force(RustEvents.code(2, gm, radius, j2, rate, start)); }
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
        /** ECOM2, with its coefficients in the order of its parameters. For orbit determination, their reference values are 0. */
        public static Force ecom2(int nD, int nB, double[] c, double radius) { return ecom2(nD, nB, 0, c, radius); }
        /** The same if Orekit makes all coefficients with another first value. */
        public static Force ecom2(int nD, int nB, double value, double[] c, double radius) {
            return new Force(RustEvents.code(6, radius, value, waves(c, 2 * nB + 1, nD), c[2 * (nD + nB) + 2], waves(c, 0, nB)));
        }
        /** DragForce. */
        public static Force drag(Air air, Hull hull) { return new Force(RustEvents.code(7, air, false, hull)); }
        /** TimeSpanDragForce with UTC. */
        public static Force drag(Air air, Hull first, List<Later<Hull>> later) { return dragAlong(air, first, Change.after(later)); }
        /** The same with changes one after the other. */
        public static Force dragAlong(Air air, Hull first, List<Change<Hull>> changes) { return new Force(RustEvents.code(7, air, true, first, changes)); }
        /** Maneuver, with the attitude of the satellite or, unless it is null, another one. */
        public static Force engine(Trigger trigger, Thrust thrust, RustManeuvers.Law attitude) {
            return engine(trigger, thrust, attitude, null, null);
        }
        /** The same with the name of its propulsion model and that of its {@code DateBasedManeuverTriggers}, or null for parameters that only this engine has. */
        public static Force engine(Trigger trigger, Thrust thrust, RustManeuvers.Law attitude, String name, String dates) {
            List<Object> all = new ArrayList<>(List.of(8, trigger, thrust, attitude != null));
            if (attitude != null) all.add(law(attitude));
            for (String s : Arrays.asList(name, dates)) { all.add(s != null); if (s != null) all.add(s); }
            return new Force(RustEvents.code(all.toArray()));
        }
        /** ParametricAcceleration, or TimeSpanParametricAcceleration, along a direction in GCRF or in the axes of the satellite. */
        public static Force parametric(Vector3D direction, boolean inertial, Size first, List<Later<Size>> later) { return parametricAlong(direction, inertial, first, Change.after(later)); }
        /** The same with changes one after the other. */
        public static Force parametricAlong(Vector3D direction, boolean inertial, Size first, List<Change<Size>> changes) { return new Force(RustEvents.code(9, inertial ? 0 : 1, direction, first, changes)); }
        /** The same in the axes of another attitude. */
        public static Force parametric(Vector3D direction, RustManeuvers.Law attitude, Size first, List<Later<Size>> later) {
            return new Force(RustEvents.code(9, 2, direction, law(attitude), first, Change.after(later)));
        }
        private static long[] waves(double[] c, int first, int n) {
            return RustEvents.code(c[first], IntStream.rangeClosed(1, n).mapToObj(i -> RustEvents.code(c[first + i], c[first + i + n])).toList());
        }
    }

    /** A value that follows the one before at a date, as in a TimeSpanMap. */
    public record Later<T>(AbsoluteDate date, T value) implements RustEvents.Part {
        @Override public long[] code() { return RustEvents.code(date, value); }
    }

    /** The size (m/s2) of an empirical acceleration. Where Orekit takes null for the reference date, give the start of the propagation. */
    public record Size(long[] code) implements RustEvents.Part {
        /** PolynomialAccelerationModel, with the start of the names of its parameters. As in Orekit, this is not the polynomial with these coefficients, unless there is only one. */
        public static Size polynomial(String prefix, AbsoluteDate reference, double... parameters) { return new Size(RustEvents.code(0, prefix, reference, list(parameters))); }
        /** HarmonicAccelerationModel. */
        public static Size harmonic(String prefix, AbsoluteDate reference, double period, int multiple, double amplitude, double phase) {
            return new Size(RustEvents.code(1, prefix, reference, period, multiple, amplitude, phase));
        }
        /** The same with some parameters changed. */
        public Size with(List<Adjusted> parameters) { return new Size(RustEvents.code(5, this, parameters)); }
    }

    /** When an engine burns. Detectors cannot compare the satellite with others here, and their response does not matter. */
    public record Trigger(long[] code) implements RustEvents.Part {
        /** IntervalEventTrigger: while the measure is positive. */
        public static Trigger during(RustEvents.Detector d) { return new Trigger(RustEvents.code(0, d)); }
        /** StartStopEventsTrigger: from increasing events of the first detector to those of the second. */
        public static Trigger between(RustEvents.Detector start, RustEvents.Detector stop) { return new Trigger(RustEvents.code(1, start, stop)); }
        /** DateBasedManeuverTriggers, whose dates can be adjusted. */
        public static Trigger dates(AbsoluteDate start, AbsoluteDate stop) { return new Trigger(RustEvents.code(2, start, stop)); }
        /** TimeIntervalsManeuverTrigger. */
        public static Trigger during(List<TimeInterval> intervals) {
            var dates = intervals.stream().flatMap(i -> Stream.of(i.getStartDate(), i.getEndDate())).distinct().toArray(AbsoluteDate[]::new);
            var measures = intervals.stream().map(i -> RustEvents.Measure.between(i.getStartDate(), i.getEndDate())).toArray(RustEvents.Measure[]::new);
            return during(new RustEvents.Detector(RustEvents.Measure.or(measures), RustEvents.Interval.dates(DateDetectionAdaptableIntervalFactory.getMinGap(dates), List.of(dates)),
                DateDetector.DEFAULT_THRESHOLD, 100, RustEvents.Response.CONTINUE));
        }
    }

    /** PolynomialThrustSegment, or no thrust: the coefficients of each component (N) from the constant on. */
    public record Segment(long[] code) implements RustEvents.Part {
        public static final Segment NONE = new Segment(RustEvents.code(0));
        public static Segment of(AbsoluteDate reference, double[] x, double[] y, double[] z) { return new Segment(RustEvents.code(1, list(x), list(y), list(z), reference)); }
    }

    /** The thrust of an engine (N) and its specific impulse (s). */
    public record Thrust(long[] code) implements RustEvents.Part {
        /** BasicConstantThrustPropulsionModel. */
        public static Thrust basic(double thrust, double isp, Vector3D direction, Control3DVectorCostType cost) { return new Thrust(RustEvents.code(0, thrust, isp, direction, cost)); }
        /** ScaledConstantThrustPropulsionModel, with its three factors. */
        public static Thrust scaled(double thrust, double isp, Vector3D direction, Vector3D factors) { return new Thrust(RustEvents.code(1, thrust, isp, direction, factors)); }
        /** SphericalConstantThrustPropulsionModel, with its three parameters. */
        public static Thrust spherical(double isp, double thrust, double alpha, double delta) { return new Thrust(RustEvents.code(2, isp, thrust, alpha, delta)); }
        /** ProfileThrustPropulsionModel. */
        public static Thrust profile(double isp, Control3DVectorCostType cost, Segment first, List<Later<Segment>> later) { return new Thrust(RustEvents.code(3, isp, cost, first, later)); }
    }

    private static List<Double> list(double[] x) { return DoubleStream.of(x).boxed().toList(); }

    /** The less common forces on one satellite, and its attitude, which matters only for panels. */
    public record More(long[] code) implements RustEvents.Part {
        public static More of(RustManeuvers.Law law, List<Force> forces) {
            return new More(RustEvents.code(law(law), forces));
        }
        /** With laws that can follow each other, for one propagation. The detectors of the propagation and its manoeuvres with {@code Law.SATELLITE} see their attitude too. */
        public static More of(RustGuidance guidance, List<Force> forces) { return new More(RustEvents.code(-1, guidance.code, forces)); }
        /** The same where all parameters of one name have the same value and selection, as Orekit makes them when it is asked for matrices. */
        public More joined() { return new More(RustEvents.code(-2, this)); }
        /** With other values of the parameters of all forces than usual. */
        public More with(Values values) { return new More(RustEvents.code(-3, values, this)); }
        /** Without panels. */
        public static More of(List<Force> forces) { return of(new RustManeuvers.Law(0, Rotation.IDENTITY), forces); }
    }

    /**
     * What the parameters of all forces on a satellite are, those of {@link RustPropagation} included.
     * @param central the central attraction in the gravity field, relativity, solid tides, ocean tides and, a Newtonian attraction that is not that of the first orbit; NaN where it is the usual one
     * @param bodies the attraction of bodies that is not that of the ephemeris
     * @param drag the factor for all drag by the sphere of the job, or NaN for 1
     * @param light the same for the pressure of light
     * @param joined whether all parameters of one name have the same value, as Orekit makes them when it is asked for matrices, and also with {@code changes}
     * @param changes selections and values of the joined parameters
     */
    public record Values(double[] central, Map<RustEphemeris.Body, Double> bodies, double drag, double light, boolean joined, List<Named> changes) implements RustEvents.Part {
        public static final int GRAVITY = 0, RELATIVITY = 1, SOLID_TIDES = 2, OCEAN_TIDES = 3, NEWTONIAN = 4;
        /** The usual ones. */
        public static Values usual() { return new Values(new double[] {Double.NaN, Double.NaN, Double.NaN, Double.NaN, Double.NaN}, Map.of(), Double.NaN, Double.NaN, false, List.of()); }
        public Values join(List<Named> changes) { return new Values(central, bodies, drag, light, true, changes); }
        @Override public long[] code() { return RustEvents.code(central[0], central[1], central[2], central[3], central[4], bodies.entrySet().stream().map(b -> RustEvents.code(b.getKey(), b.getValue())).toList(), drag, light, joined, changes); }
    }

    /** Whether matrices have a column for the parameters of a name, and their value, or NaN if that stays. */
    public record Named(String name, boolean selected, double value) implements RustEvents.Part {
        @Override public long[] code() { return RustEvents.code(name, selected, value); }
    }

    /** A parameter and its number. */
    public record Known(RustPartials.Parameter parameter, long[] driver) { }

    /**
     * @param all the parameters of all forces in their order
     * @param columns those that matrices have a column for, in the order of the columns
     */
    public record Everything(List<Known> all, List<Known> columns) { }

    /** The parameters of all forces on one satellite, each as in {@link Described}. */
    public static Everything describe(RustContext c, RustPropagation.Settings set, RustPropagation.Job job, List<RustManeuvers.Maneuver> maneuvers) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment one = arena.allocate(RustPropagation.JOB, 8), burns = RustManeuvers.write(arena, List.of(maneuvers));
            RustPropagation.write(arena, job, one);
            long[] all;
            for (long room = 1 << 12; ; ) {
                MemorySegment out = arena.allocate(JAVA_LONG, room);
                long n = (long) NAMED.invokeExact(c.handle, RustPropagation.write(arena, set), one, (long) maneuvers.size(), burns, out, room);
                if (n < 0) throw new IllegalArgumentException("unknown force or manoeuvre, or no ephemeris or space weather for it");
                if (n <= room) { all = out.asSlice(0, 8 * n).toArray(JAVA_LONG); break; }
                room = n;
            }
            return everything(all);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Two lists as Rust gives them. */
    static Everything everything(long[] all) {
        int[] at = {0};
        return new Everything(known(all, at), known(all, at));
    }

    private static List<Known> known(long[] all, int[] at) {
        List<Known> list = new ArrayList<>();
        for (long n = all[at[0]++]; n > 0; n--) {
            var parameter = new RustPartials.Parameter((int) all[at[0]++]);
            int from = at[0];
            at[0] = driverEnd(all, from);
            list.add(new Known(parameter, Arrays.copyOfRange(all, from, at[0])));
        }
        return list;
    }

    /** Where a parameter ends that starts there: the name, six numbers, the selection, two dates, and a third one after a 1. */
    static int driverEnd(long[] all, int from) {
        int end = from + 1 + ((int) all[from] + 7) / 8 + 11;
        return end + 1 + (all[end] == 0 ? 0 : 2);
    }

    /** A name that starts there: how many bytes of UTF-8 it has, and then eight of them in each number. */
    static String name(long[] all, int from) {
        int n = (int) all[from];
        var bytes = java.nio.ByteBuffer.allocate((n + 7) / 8 * 8).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        for (int k = 0; k < bytes.capacity() / 8; k++) bytes.putLong(all[from + 1 + k]);
        return new String(bytes.array(), 0, n, java.nio.charset.StandardCharsets.UTF_8);
    }

    private static long[] law(RustManeuvers.Law law) {
        Rotation q = law.rotation();
        return RustEvents.code(law.id(), q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3());
    }

    /** Longest time between checks for a shadow and the accuracy of its dates (s). */
    public record Search(double maxCheck, double threshold) {
        public static final Search LIMBS = new Search(60, 1e-7), CONE = LIMBS, CYLINDER = new Search(100, 1e-7);
    }

    private static int count(More forces) {
        if (forces.code[0] < 0) throw new IllegalArgumentException("only for a satellite with one simple law");
        return (int) forces.code[5];
    }

    /**
     * The parameters of the forces of one satellite.
     * @param columns the selected ones in the order of the columns of matrices, and their names
     * @param drivers for each force how many it has, and what each is: name (as {@link RustEvents#code} writes it), reference, scale, least, largest and normalized value, selection, validity and, after a 1, the
     *     reference date; doubles as their bits
     */
    public record Described(List<RustPartials.Parameter> columns, List<String> names, long[] drivers) { }

    public static Described describe(RustContext c, RustPropagation.Settings set, More forces) {
        try (Arena arena = Arena.ofConfined()) {
            long[] all;
            for (long room = 1 << 12; ; ) {
                MemorySegment out = arena.allocate(JAVA_LONG, room);
                long n = (long) PARAMETERS.invokeExact(c.handle, RustPropagation.write(arena, set.with(List.of(forces))), out, room);
                if (n < 0) throw new IllegalArgumentException("unknown force, or no ephemeris or space weather for it");
                if (n <= room) { all = out.asSlice(0, 8 * n).toArray(JAVA_LONG); break; }
                room = n;
            }
            int count = (int) all[0], at = 1 + count;
            List<String> names = new ArrayList<>();
            for (int i = 0; i < count; i++) {
                int length = (int) all[at++];
                var bytes = java.nio.ByteBuffer.allocate((length + 7) / 8 * 8).order(java.nio.ByteOrder.LITTLE_ENDIAN);
                while (bytes.hasRemaining()) bytes.putLong(all[at++]);
                names.add(new String(bytes.array(), 0, length, java.nio.charset.StandardCharsets.UTF_8));
            }
            return new Described(Arrays.stream(all, 1, 1 + count).mapToObj(p -> new RustPartials.Parameter((int) p)).toList(), names, Arrays.copyOfRange(all, at, all.length));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Acceleration by each force (second index) of each state (x, y, z, vx, vy, vz, mass) in GCRF. */
    public static Vector3D[][] accelerations(RustContext c, RustPropagation.Settings set, More forces, List<AbsoluteDate> dates, double[][] states) {
        int n = states.length, m = count(forces);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(24L * n * m, 8);
            long status = (long) ACCELERATIONS.invokeExact(c.handle, RustPropagation.write(arena, set.with(List.of(forces))), (long) n, RustTles.epochs(arena, dates), rows(arena, states, 7), out);
            if (status != 0) throw new IllegalArgumentException("unknown force, or no ephemeris or space weather for it");
            Vector3D[][] a = new Vector3D[n][m];
            for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) a[i][j] = vector(out, i * m + j);
            return a;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Derivatives of these accelerations by state (first index) and force (second): 18 with respect to position and velocity, by rows for the components of the
     * acceleration, and then 3 for each parameter. NaN where they are not known.
     */
    public static double[][][] derivatives(RustContext c, RustPropagation.Settings set, More forces, List<AbsoluteDate> dates, double[][] states, List<RustPartials.Parameter> parameters) {
        int n = states.length, m = count(forces), size = 18 + 3 * parameters.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8L * size * n * m, 8);
            long status = (long) DERIVATIVES.invokeExact(c.handle, RustPropagation.write(arena, set.with(List.of(forces))), (long) n, RustTles.epochs(arena, dates), rows(arena, states, 7),
                (long) parameters.size(), arena.allocateFrom(JAVA_INT, parameters.stream().mapToInt(RustPartials.Parameter::id).toArray()), out);
            if (status == -5) throw new IllegalArgumentException(RustPropagation.NO_DERIVATIVES);
            if (status != 0) throw new IllegalArgumentException("unknown force or parameter, or no ephemeris or space weather for it");
            double[][][] d = new double[n][m][];
            for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) d[i][j] = out.asSlice(8L * size * (i * (long) m + j), 8L * size).toArray(JAVA_DOUBLE);
            return d;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** States with a small impulse, and derivatives of their six coordinates (second index) by the three components of the impulse and by its date (third index). */
    public record Changed(double[][] states, double[][][] derivatives) { }

    /**
     * SmallManeuverAnalyticalModel for states in GCRF: what an impulse changes in later states without it. Values that cannot be found are NaN.
     * @param elements those that are changed: KEPLERIAN, CIRCULAR or EQUINOCTIAL; Orekit usually takes the last, and the first for eccentricities from 0.9
     * @param state the satellite right before the impulse
     * @param attitude from GCRF to the axes of the impulse (m/s)
     * @param states x, y, z, vx, vy, vz, mass
     */
    public static Changed small(OrbitParamsType elements, AbsoluteDate date, PVCoordinates state, double mu, Rotation attitude, Vector3D deltaV, double isp,
        List<AbsoluteDate> dates, double[][] states) {
        int id = List.of(OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL).indexOf(elements), n = states.length;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(56L * n, 8), by = arena.allocate(192L * n, 8), q = arena.allocateFrom(JAVA_DOUBLE, attitude.getQ0(), attitude.getQ1(), attitude.getQ2(), attitude.getQ3());
            int status = (int) SMALL.invokeExact(id, RustTles.epochs(arena, List.of(date)), arena.allocateFrom(JAVA_DOUBLE, PropagationParity.values(state)), mu, q,
                arena.allocateFrom(JAVA_DOUBLE, deltaV.toArray()), isp, (long) n, RustTles.epochs(arena, dates), rows(arena, states, 7), out, by);
            if (status != 0) throw new IllegalArgumentException("these elements do not describe the state");
            double[][] with = new double[n][];
            double[][][] derivatives = new double[n][6][];
            for (int i = 0; i < n; i++) {
                with[i] = out.asSlice(56L * i, 56).toArray(JAVA_DOUBLE);
                for (int j = 0; j < 6; j++) derivatives[i][j] = by.asSlice(192L * i + 32L * j, 32).toArray(JAVA_DOUBLE);
            }
            return new Changed(with, derivatives);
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
