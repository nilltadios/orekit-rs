package org.orekit.rust;

import java.nio.file.*;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.polynomials.PolynomialFunction;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.errors.OrekitException;
import org.orekit.errors.OrekitIllegalArgumentException;
import org.orekit.forces.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.empirical.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.inertia.InertialForces;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.*;
import org.orekit.forces.maneuvers.trigger.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.orbits.*;
import org.orekit.propagation.sampling.OrekitStepInterpolator;
import org.orekit.propagation.*;
import org.hipparchus.ode.events.Action;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.StopOnEvent;
import org.orekit.rust.RustEvents.Detector;
import org.orekit.rust.RustEvents.Measure;
import org.orekit.rust.RustForces.*;
import org.orekit.rust.RustForces.Segment;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares the less common forces with Orekit, one at a time and in numerical propagation, bit for bit. */
public final class ForceParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    /** The size of the central body, which is another one than the Earth in {@link OtherFramesParity} only. */
    static double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING;
    static final double REFERENCE = 4.56e-6 * 149597870000.0 * 149597870000.0;
    static final int SAMPLES = 12;
    static AbsoluteDate DATE;
    static long failures = 0;
    /** With -Dcase=7 only that propagation of each kind. */
    static final int ONE = Integer.getInteger("case", -1);

    static CelestialBody sun, moon;
    static OneAxisEllipsoid earth;
    /** The same for attitudes. */
    static OneAxisEllipsoid ground;
    static CssiSpaceWeatherData weather;
    /** One for each thread, because it remembers the entries around the latest date. */
    static ThreadLocal<JB2008SpaceEnvironmentData> indices;
    static RustAirDensity.SolarIndices rustIndices;
    static MarshallSolarActivityFutureEstimation predictions;
    static RustEarthModels.Forecast rustPredictions;

    static void report(String name, long bad, long n, String more) {
        long signs = ForcePartialsParity.SIGNS.sumThenReset();
        if (signs > 0) more += String.format(", %,d zeros with the other sign in Orekit, which do not count", signs);
        failures += bad;
        System.out.printf("%-4s %s: %,d of %,d values differ%s%n", bad == 0 ? "PASS" : "FAIL", name, bad, n, more);
    }

    static double uniform(SplittableRandom r, double a, double b) { return a + (b - a) * r.nextDouble(); }

    /** One force for both sides. */
    record Both(String name, Force rust, ForceModel java, Air air) {
        Both(String name, Force rust, ForceModel java) { this(name, rust, java, null); }
        Both(Force rust, ForceModel java) { this("", rust, java); }
    }

    record Crafts(Craft rust, RadiationSensitive java) { }

    static Crafts craft(SplittableRandom r) {
        double area = uniform(r, 0.1, 30), a = r.nextDouble(), b = r.nextDouble();
        return switch (r.nextInt(5)) {
            case 3, 4 -> {
                Panelled p = panels(r);
                yield new Crafts(Craft.panels(p.rust), p.java);
            }
            case 0 -> new Crafts(Craft.sphere(area, 1 + a), new IsotropicRadiationSingleCoefficient(area, 1 + a));
            case 1 -> new Crafts(Craft.classical(area, a, b * (1 - a)), new IsotropicRadiationClassicalConvention(area, a, b * (1 - a)));
            default -> new Crafts(Craft.cnes95(area, a, b), new IsotropicRadiationCNES95Convention(area, a, b));
        };
    }

    /** Panels for both sides, with one factor for drag and light. */
    record Panelled(Panels rust, BoxAndSolarArraySpacecraft java) { }

    static Vector3D direction(SplittableRandom r) {
        return switch (r.nextInt(4)) { case 0 -> Vector3D.PLUS_J; case 1 -> Vector3D.MINUS_K; default -> new Vector3D(uniform(r, -1, 1), uniform(r, -1, 1), uniform(r, -1, 1)); };
    }

    static Panelled panels(SplittableRandom r) {
        double factor = r.nextBoolean() ? 1 : uniform(r, 0.5, 1.5), cd = uniform(r, 1.5, 3), lift = r.nextBoolean() ? 0 : r.nextDouble(), ca = r.nextDouble(), cs = r.nextDouble() * (1 - ca);
        Panelled p = switch (r.nextInt(4)) {
            case 0 -> {
                Vector3D sides = new Vector3D(uniform(r, 0.5, 4), uniform(r, 0.5, 4), uniform(r, 0.5, 4)), axis = direction(r);
                double array = r.nextInt(4) == 0 ? 0 : uniform(r, 1, 40);
                yield new Panelled(Panels.box(factor, sides, array, axis, cd, lift, ca, cs), new BoxAndSolarArraySpacecraft(sides.getX(), sides.getY(), sides.getZ(), sun, array, axis, cd, lift, ca, cs));
            }
            case 1 -> {
                int n = 2 * r.nextInt(30) + 1;
                double d = uniform(r, 0.3, 4);
                yield new Panelled(Panels.ball(factor, n, d, cd, lift, ca, cs), new BoxAndSolarArraySpacecraft(n, d, cd, lift, ca, cs));
            }
            default -> {
                List<RustForces.Panel> rust = new ArrayList<>();
                List<org.orekit.forces.Panel> java = new ArrayList<>();
                for (int i = r.nextInt(1, 6); i > 0; i--) {
                    double area = r.nextInt(6) == 0 ? 0 : uniform(r, 0.1, 20), a = r.nextDouble(), s = r.nextDouble() * (1 - a), c = uniform(r, 1.5, 3), l = r.nextDouble(), rate = uniform(r, -0.01, 0.01);
                    Vector3D axis = direction(r), normal = new Vector3D(uniform(r, -1, 1), uniform(r, -1, 1), 0.3);
                    boolean both = r.nextBoolean(), near = r.nextBoolean();
                    AbsoluteDate date = DATE.shiftedBy(uniform(r, -1e5, 1e5));
                    switch (r.nextInt(3)) {
                        case 0 -> { rust.add(RustForces.Panel.fixed(axis, both, area, c, l, a, s)); java.add(new FixedPanel(axis, area, both, c, l, a, s)); }
                        case 1 -> { rust.add(RustForces.Panel.pointing(axis, near ? RustEphemeris.Body.MOON : RustEphemeris.Body.SUN, area, c, l, a, s)); java.add(new PointingPanel(axis, near ? moon : sun, area, c, l, a, s)); }
                        default -> { rust.add(RustForces.Panel.slewing(axis, rate, date, normal, area, c, l, a, s)); java.add(new SlewingPanel(axis, rate, date, normal, area, c, l, a, s)); }
                    }
                }
                yield new Panelled(Panels.of(factor, rust), new BoxAndSolarArraySpacecraft(java));
            }
        };
        p.java.getDragParametersDrivers().get(0).setValue(factor);
        p.java.getRadiationParametersDrivers().get(0).setValue(factor);
        return p;
    }

    /** The same activity at all dates. */
    record Always(double[] x) implements JB2006InputParameters, JB2008InputParameters, DTM2000InputParameters {
        @Override public AbsoluteDate getMinDate() { return AbsoluteDate.PAST_INFINITY; }
        @Override public AbsoluteDate getMaxDate() { return AbsoluteDate.FUTURE_INFINITY; }
        @Override public double getF10(AbsoluteDate d) { return x[0]; }
        @Override public double getF10B(AbsoluteDate d) { return x[1]; }
        @Override public double getS10(AbsoluteDate d) { return x[2]; }
        @Override public double getS10B(AbsoluteDate d) { return x[3]; }
        @Override public double getXM10(AbsoluteDate d) { return x[4]; }
        @Override public double getXM10B(AbsoluteDate d) { return x[5]; }
        @Override public double getY10(AbsoluteDate d) { return x[6]; }
        @Override public double getY10B(AbsoluteDate d) { return x[7]; }
        @Override public double getAp(AbsoluteDate d) { return x[8]; }
        @Override public double getDSTDTC(AbsoluteDate d) { return x[8]; }
        @Override public double getInstantFlux(AbsoluteDate d) { return x[0]; }
        @Override public double getMeanFlux(AbsoluteDate d) { return x[1]; }
        @Override public double getThreeHourlyKP(AbsoluteDate d) { return x[2]; }
        @Override public double get24HoursKp(AbsoluteDate d) { return x[3]; }
    }

    static final List<String> MODELS = List.of("Harris-Priester", "NRLMSISE-00", "JB2006", "JB2008", "JB2008 from files", "DTM2000", "DTM2000 from space weather", "exponential", "NRLMSISE-00 with predictions", "DTM2000 with predictions");

    /** One atmosphere for both sides. */
    record Sky(Air rust, Atmosphere java) { }

    static Both drag(String model, Hull hull, DragSensitive java, SplittableRandom r) {
        Sky air = sky(model, r);
        return new Both(model, Force.drag(air.rust, hull), new DragForce(air.java, java), air.rust);
    }

    static Sky sky(String model, SplittableRandom r) {
        double[] nine = r.doubles(9, 70, 220).toArray(), four = {uniform(r, 70, 220), uniform(r, 70, 220), uniform(r, 0, 9), uniform(r, 0, 9)};
        double exponent = uniform(r, 2, 6), rho = uniform(r, 1e-13, 1e-10), h = uniform(r, 2e5, 5e5), scale = uniform(r, 3e4, 9e4);
        return switch (model) {
            case "Harris-Priester" -> new Sky(Air.harrisPriester(exponent), new HarrisPriester(sun, earth, exponent));
            case "NRLMSISE-00" -> new Sky(Air.nrlmsise00(), new NRLMSISE00(weather, sun, earth));
            case "JB2006" -> new Sky(Air.jb2006(nine), new JB2006(new Always(nine), sun, earth));
            case "JB2008" -> new Sky(Air.jb2008(nine), new JB2008(new Always(nine), sun, earth));
            case "JB2008 from files" -> new Sky(Air.jb2008(rustIndices), new JB2008(indices.get(), sun, earth));
            case "DTM2000" -> new Sky(Air.dtm2000(four), new DTM2000(new Always(four), sun, earth));
            case "DTM2000 from space weather" -> new Sky(Air.dtm2000(), new DTM2000(weather, sun, earth));
            case "NRLMSISE-00 with predictions" -> new Sky(Air.nrlmsise00(rustPredictions), new NRLMSISE00(predictions, sun, earth));
            case "DTM2000 with predictions" -> new Sky(Air.dtm2000(rustPredictions), new DTM2000(predictions, sun, earth));
            default -> new Sky(Air.exponential(rho, h, scale), new SimpleExponentialAtmosphere(earth, rho, h, scale));
        };
    }

    static AttitudeProvider law(SplittableRandom r) {
        return switch (r.nextInt(5)) {
            case 0 -> new FrameAlignedProvider(new Rotation(direction(r), uniform(r, -3, 3), RotationConvention.FRAME_TRANSFORM), GCRF);
            case 1 -> new NadirPointing(GCRF, ground);
            case 2 -> new BodyCenterPointing(GCRF, ground);
            default -> ManeuverParity.local(LOFType.values()[r.nextInt(LOFType.values().length)], r);
        };
    }

    /** The kinds of force below. */
    static final List<String> KINDS = List.of("Lense-Thirring", "de Sitter", "J2 only", "inertial forces", "sunlight with other bodies", "sunlight with the Moon's ellipsoid",
        "sunlight with a cone", "sunlight with a cylinder", "light from the Earth", "ECOM2", "drag on a sphere", "drag on panels",
        "drag that changes", "empirical acceleration", "empirical accelerations one after the other", "engine by events", "engine between events", "engine by dates", "engine with a profile");

    /** Whether spheres at the Moon always leave room for satellites around it. */
    static boolean smallMoon;

    static Both draw(String kind, SplittableRandom r, Around w) {
        Crafts craft = craft(r);
        var settings = r.nextBoolean() ? null : new EventDetectionSettings(uniform(r, 20, 90), FastMath.pow(10, uniform(r, -9, -4)), 100);
        return switch (kind) {
            case "Lense-Thirring" -> new Both(Force.lenseThirring(Constants.EIGEN5C_EARTH_MU), new LenseThirringRelativity(Constants.EIGEN5C_EARTH_MU, earth.getBodyFrame()));
            case "de Sitter" -> new Both(Force.deSitter(sun.getGM()), new DeSitterRelativity(CelestialBodyFactory.getEarth(), sun));
            case "J2 only" -> {
                double j2 = uniform(r, 1.0e-3, 1.2e-3);
                if (r.nextBoolean()) {
                    double rate = uniform(r, -1e-10, 1e-10);
                    yield new Both(Force.j2(Constants.EIGEN5C_EARTH_MU, RADIUS, j2, rate, DATE), new J2OnlyPerturbation(Constants.EIGEN5C_EARTH_MU, RADIUS, new TimeScalarFunction() {
                        public double value(AbsoluteDate date) { return j2 + rate * date.durationFrom(DATE); }
                        public <T extends CalculusFieldElement<T>> T value(FieldAbsoluteDate<T> date) { return date.getField().getZero().newInstance(value(date.toAbsoluteDate())); }
                    }, earth.getBodyFrame()));
                }
                yield new Both(Force.j2(Constants.EIGEN5C_EARTH_MU, RADIUS, j2), new J2OnlyPerturbation(Constants.EIGEN5C_EARTH_MU, RADIUS, j2, earth.getBodyFrame()));
            }
            case "inertial forces" -> new Both(Force.inertial(), new InertialForces(FramesFactory.getICRF()));
            case "sunlight with other bodies", "sunlight with the Moon's ellipsoid" -> {
                // sometimes a large or tiny Earth, and other bodies in any number
                double radius = r.nextInt(4) == 0 ? uniform(r, 1e5, 2e7) : RADIUS, dRef = r.nextBoolean() ? 149597870000.0 : 1.4e11, pRef = r.nextBoolean() ? 4.56e-6 : 4.5e-6;
                var body = new OneAxisEllipsoid(radius, FLATTENING, earth.getBodyFrame());
                var java = settings == null ? new SolarRadiationPressure(dRef, pRef, sun, body, craft.java) : new SolarRadiationPressure(dRef, pRef, sun, body, craft.java, settings);
                List<Hiding> all = new ArrayList<>(List.of(Hiding.earth(radius, FLATTENING)));
                if (kind.endsWith("ellipsoid")) {
                    double size = smallMoon ? uniform(r, 3e5, 1.7374e6) : uniform(r, 1.7e6, 1e7), flattening = smallMoon ? uniform(r, 0, 0.3) : 0.0012;
                    java.addOccultingBody(new OneAxisEllipsoid(size, flattening, moon.getBodyOrientedFrame()));
                    all.add(Hiding.moon(size, flattening));
                } else for (int n = r.nextInt(3); n > 0; n--) {
                    boolean near = r.nextInt(4) > 0;
                    // a satellite of the Moon would mostly fall into a larger one
                    double size = near ? w.in != null && (r.nextInt(3) > 0 || smallMoon) ? uniform(r, 3e5, 1.7374e6) : uniform(r, 1.7e6, 1e8) : uniform(r, 6e6, 1e10);
                    java.addOccultingBody(near ? moon : CelestialBodyFactory.getVenus(), size);
                    all.add(Hiding.sphere(near ? RustEphemeris.Body.MOON : RustEphemeris.Body.VENUS, size));
                }
                yield new Both(Force.light(pRef * dRef * dRef, Shadow.limbs(all), search(settings, Search.LIMBS), craft.rust), java);
            }
            case "sunlight with a cone" -> {
                double size = r.nextInt(3) == 0 ? uniform(r, 1e6, 3e9) : Constants.SUN_RADIUS;
                yield new Both(Force.light(REFERENCE, Shadow.cone(size, RADIUS), search(settings, Search.CONE), craft.rust), new RadiationPressureModel(settings == null
                    ? new ConicallyShadowedLightFluxModel(size, sun, RADIUS) : new ConicallyShadowedLightFluxModel(REFERENCE, size, sun, RADIUS, settings), craft.java));
            }
            case "sunlight with a cylinder" -> {
                // also about as wide as the orbit, so that a step leads from the day side into the shadow
                double radius = settings == null ? RADIUS : RADIUS * (1 + settings.getMaxCheckInterval().currentInterval(null, true) / 600);
                yield new Both(Force.light(REFERENCE, Shadow.cylinder(radius), search(settings, Search.CYLINDER), craft.rust), new RadiationPressureModel(settings == null
                    ? new CylindricallyShadowedLightFluxModel(sun, radius) : new CylindricallyShadowedLightFluxModel(REFERENCE, sun, radius, settings), craft.java));
            }
            case "light from the Earth" -> {
                double resolution = r.nextInt(8) == 0 ? 7 : FastMath.toRadians(uniform(r, 10, 40));
                yield new Both(Force.rediffused(craft.rust, RADIUS, resolution, new AbsoluteDate(1981, 12, 22, TimeScalesFactory.getUTC())),
                    new KnockeRediffusedForceModel(sun, craft.java, RADIUS, resolution));
            }
            case "ECOM2" -> {
                int nD = r.nextInt(4), nB = r.nextInt(4);
                double[] c = r.doubles(2 * (nD + nB) + 3, -1e-7, 1e-7).toArray();
                var java = new ECOM2(nD, nB, 0, sun, RADIUS);
                for (int i = 0; i < c.length; i++) java.getParametersDrivers().get(i).setValue(c[i]);
                yield new Both(Force.ecom2(nD, nB, c, RADIUS), java);
            }
            case "drag on a sphere" -> {
                double area = uniform(r, 0.1, 30), cd = uniform(r, 1.5, 3);
                yield drag(MODELS.get(r.nextInt(MODELS.size())), Hull.sphere(area, cd), new IsotropicDragBuilder(area).addDragCoeff(cd).build(), r);
            }
            case "drag on panels" -> {
                Panelled p = panels(r);
                yield drag(MODELS.get(r.nextInt(MODELS.size())), Hull.panels(p.rust), p.java, r);
            }
            case "drag that changes" -> {
                List<Later<Hull>> later = new ArrayList<>();
                List<DragSensitive> java = new ArrayList<>();
                Supplier<Hull> next = () -> {
                    if (r.nextBoolean()) { Panelled p = panels(r); java.add(p.java); return Hull.panels(p.rust); }
                    double area = uniform(r, 0.1, 30), cd = uniform(r, 1.5, 3);
                    java.add(new IsotropicDragBuilder(area).addDragCoeff(cd).build());
                    return Hull.sphere(area, cd);
                };
                Hull first = next.get();
                List<AbsoluteDate> dates = w.dates(r, r.nextInt(5));
                for (AbsoluteDate d : dates) later.add(new Later<>(d, next.get()));
                Both constant = drag(MODELS.get(r.nextInt(MODELS.size())), first, java.getFirst(), r);
                var force = new TimeSpanDragForce(((DragForce) constant.java).getAtmosphere(), java.getFirst());
                for (int i = 0; i < dates.size(); i++) force.addDragSensitiveValidAfter(java.get(i + 1), dates.get(i));
                yield new Both(constant.name, Force.drag(constant.air, first, later), force);
            }
            case "empirical acceleration", "empirical accelerations one after the other" -> {
                Vector3D u = direction(r);
                AttitudeProvider own = r.nextInt(3) == 0 ? w.law.apply(r) : null;
                boolean inertial = r.nextBoolean();
                Sized first = size(r, w, 0);
                List<AbsoluteDate> dates = kind.endsWith("other") ? w.dates(r, 1 + r.nextInt(4)) : List.of();
                List<Later<Size>> later = new ArrayList<>();
                ForceModel java;
                if (dates.isEmpty()) java = own == null ? new ParametricAcceleration(u, inertial, first.java) : new ParametricAcceleration(u, own, first.java);
                else {
                    var spans = own == null ? new TimeSpanParametricAcceleration(u, inertial, first.java) : new TimeSpanParametricAcceleration(u, own, first.java);
                    for (AbsoluteDate d : dates) { Sized s = size(r, w, later.size() + 1); later.add(new Later<>(d, s.rust)); spans.addAccelerationModelValidAfter(s.java, d); }
                    java = spans;
                }
                yield new Both(own == null ? Force.parametric(u, inertial, first.rust, later) : Force.parametric(u, RustManeuvers.Law.of(own, w.laws), first.rust, later), java);
            }
            case "engine by events", "engine between events", "engine by dates", "engine with a profile" -> {
                yield engine(trigger(kind, r, w), kind.endsWith("profile"), r, w);
            }
            default -> throw new IllegalArgumentException(kind);
        };
    }

    /** The propagation that a force is for, with the frame of a motion without a central body or null, the frame of the attitude laws, and those that detectors in a tree look from or null. */
    record Around(CartesianOrbit orbit, AbsoluteDate start, double length, LocalFramesParity.Pair in, Frame laws, java.util.function.Function<SplittableRandom, AttitudeProvider> law, List<EventParity.Looked> among) {
        Around(CartesianOrbit orbit, AbsoluteDate start, double length, LocalFramesParity.Pair in, Frame laws, java.util.function.Function<SplittableRandom, AttitudeProvider> law) { this(orbit, start, length, in, laws, law, null); }
        Around(CartesianOrbit orbit, AbsoluteDate start, double length) { this(orbit, start, length, null, GCRF, ForceParity::law); }
        /** Dates in order, sometimes with the start and the end. */
        List<AbsoluteDate> dates(SplittableRandom r, int n) {
            var all = new TreeSet<AbsoluteDate>();
            while (all.size() < n) all.add(switch (r.nextInt(8)) { case 0 -> start; case 1 -> start.shiftedBy(length); default -> start.shiftedBy(uniform(r, -0.1, 1.1) * length); });
            return List.copyOf(all);
        }
    }

    record Sized(Size rust, AccelerationModel java) { }

    /** The number makes the names of the parameters differ. */
    static Sized size(SplittableRandom r, Around w, int number) {
        // from the start of the propagation, for which Orekit takes null
        boolean start = w.orbit != null && r.nextInt(3) == 0;
        AbsoluteDate reference = start ? w.start : w.start.shiftedBy(uniform(r, -0.5, 1.5) * w.length);
        if (r.nextBoolean()) {
            double period = uniform(r, 1000, 9e4), a = uniform(r, -1e-5, 1e-5), phase = uniform(r, -3, 3);
            int multiple = r.nextInt(1, 5);
            var java = new HarmonicAccelerationModel("h" + number, start ? null : reference, period, multiple);
            java.getParametersDrivers().get(0).setValue(a);
            java.getParametersDrivers().get(1).setValue(phase);
            return new Sized(Size.harmonic("h" + number, reference, period, multiple, a, phase), java);
        }
        double[] c = new double[1 + r.nextInt(4)];
        for (int i = 0; i < c.length; i++) c[i] = uniform(r, -1e-5, 1e-5) / FastMath.pow(FastMath.abs(w.length), i);
        var java = new PolynomialAccelerationModel("p" + number, start ? null : reference, c.length - 1);
        for (int i = 0; i < c.length; i++) java.getParametersDrivers().get(i).setValue(c[i]);
        return new Sized(Size.polynomial("p" + number, reference, c), java);
    }

    record Triggered(String name, Trigger rust, ManeuverTriggers java) { }

    record Pushing(Thrust rust, PropulsionModel java) { }

    static Both engine(Triggered t, boolean profile, SplittableRandom r, Around w) {
        Pushing p = profile ? profile(r, w) : thrust(r);
        AttitudeProvider own = r.nextInt(3) == 0 ? null : w.law.apply(r);
        return new Both(t.name, Force.engine(t.rust, p.rust, own == null ? null : RustManeuvers.Law.of(own, w.laws)), new Maneuver(own, t.java, p.java));
    }

    /** Detectors that leave out some events of others. */
    private static final List<String> FILTERS = List.of("one direction", "enabled", EventParity.ENABLED_TURN);

    /** An engine that a detector starts or stops, and about when the satellite meets that detector. */
    record Met(Both engine, AbsoluteDate at) {
        /** The propagation is long enough to meet something. */
        static Met draw(SplittableRandom r, Around w) {
            // often filtered: Orekit asks filters with derivatives at the events alone
            boolean filtered = r.nextInt(3) == 0;
            while (true) {
                var d = filtered ? detector(r, w, FILTERS::contains) : detector(r, w);
                List<AbsoluteDate> dates = new ArrayList<>();
                var p = new KeplerianPropagator(w.orbit);
                p.addEventDetector(d.both().java().apply((s, detector, up) -> { dates.add(s.getDate()); return Action.CONTINUE; }));
                try { p.propagate(w.start.shiftedBy(w.length)); } catch (OrekitException | org.orekit.errors.OrekitIllegalArgumentException | MathRuntimeException e) { continue; }
                if (dates.isEmpty()) continue;
                AbsoluteDate at = dates.get(r.nextInt(dates.size()));
                return new Met(ForceParity.engine(switched(d, at, r, w), r.nextInt(4) == 0, r, w), at);
            }
        }

        /** Often with a start and a stop that are close to each other. */
        private static Triggered switched(EventParity.Asked d, AbsoluteDate at, SplittableRandom r, Around w) {
            double near = moment(r);
            AbsoluteDate before = at.shiftedBy(-near), after = at.shiftedBy(near);
            return switch (r.nextInt(6)) {
                case 0 -> new Triggered("from " + d.kind() + " until soon after it", Trigger.between(d.rust(), on(after)), new StartStopEventsTrigger<>(java(d), new DateDetector(after)));
                case 1 -> new Triggered("from soon before " + d.kind() + " to it", Trigger.between(on(before), d.rust()), new StartStopEventsTrigger<>(new DateDetector(before), java(d)));
                case 2 -> new Triggered("from " + d.kind() + " to the same", Trigger.between(d.rust(), d.rust()), new StartStopEventsTrigger<>(java(d), java(d)));
                case 3 -> { var b = detector(r, w); yield new Triggered("from " + d.kind() + " to " + b.kind(), Trigger.between(d.rust(), b.rust()), new StartStopEventsTrigger<>(java(d), java(b))); }
                default -> new Triggered("while " + d.kind(), Trigger.during(d.rust()), new IntervalEventTrigger<>(java(d)));
            };
        }
    }

    /** From a millisecond to half a minute. */
    static double moment(SplittableRandom r) { return FastMath.pow(10, uniform(r, -3, 1.5)); }

    /** Any detector that numerical propagation and engines allow. */
    static EventParity.Asked detector(SplittableRandom r, Around w) { return detector(r, w, k -> !k.equals("position angle") && !k.equals("later or earlier")); }

    private static EventParity.Asked detector(SplittableRandom r, Around w, java.util.function.Predicate<String> wanted) {
        List<String> kinds = EventParity.KINDS.keySet().stream().filter(wanted).toList();
        var s = new EventParity.Satellite(EventParity.Motion.NUMERICAL, null, new KeplerianOrbit(w.orbit), w.in, w.among);
        kinds = kinds.stream().filter(k -> EventParity.allowed(s, k)).toList();
        while (true) try { return EventParity.asked(r, s, List.of(), w.start, w.start.shiftedBy(w.length), kinds.get(r.nextInt(kinds.size()))); }
        catch (IllegalArgumentException e) { /* it compares with another satellite */ }
    }

    static org.orekit.propagation.events.EventDetector java(EventParity.Asked a) {
        var d = a.both().java().apply(new StopOnEvent());
        return a.world().satellite().in() == null && a.world().satellite().among() == null ? d : FreeEventParity.patient(d);
    }

    static Triggered trigger(String kind, SplittableRandom r, Around w) {
        if (kind.equals("engine by events")) {
            var d = detector(r, w);
            return new Triggered("while " + d.kind(), Trigger.during(d.rust()), new IntervalEventTrigger<>(java(d)));
        }
        if (kind.equals("engine between events")) {
            if (r.nextInt(3) == 0) {
                AbsoluteDate a = w.dates(r, 1).getFirst(), b = w.dates(r, 1).getFirst();
                return new Triggered("between dates", Trigger.between(on(a), on(b)), new StartStopEventsTrigger<>(new DateDetector(a), new DateDetector(b)));
            }
            var a = detector(r, w);
            var b = detector(r, w);
            return new Triggered("from " + a.kind() + " to " + b.kind(), Trigger.between(a.rust(), b.rust()), new StartStopEventsTrigger<>(java(a), java(b)));
        }
        List<AbsoluteDate> dates = w.dates(r, 2 * r.nextInt(1, 4));
        List<TimeInterval> intervals = IntStream.range(0, dates.size() / 2).mapToObj(i -> TimeInterval.of(dates.get(2 * i), dates.get(2 * i + 1))).toList();
        return new Triggered("in intervals", Trigger.during(intervals), TimeIntervalsManeuverTrigger.of(intervals));
    }

    static Detector on(AbsoluteDate d) { return new Detector(Measure.dates(1, List.of(d)), 1e10, 1e-10, 100); }

    static Pushing thrust(SplittableRandom r) {
        // seldom so much that the propellant runs out
        double thrust = r.nextInt(10) == 0 ? 0 : FastMath.pow(10, uniform(r, -3, r.nextInt(12) == 0 ? 2.5 : 1)), isp = uniform(r, 200, 3000);
        Vector3D u = direction(r);
        return switch (r.nextInt(3)) {
            case 0 -> {
                var cost = Control3DVectorCostType.values()[r.nextInt(4)];
                yield new Pushing(Thrust.basic(thrust, isp, u, cost), new BasicConstantThrustPropulsionModel(thrust, isp, u, cost, "basic"));
            }
            case 1 -> {
                Vector3D f = new Vector3D(uniform(r, -0.5, 1.5), uniform(r, 0.5, 1.5), 1);
                var java = new ScaledConstantThrustPropulsionModel(thrust, isp, u, "scaled");
                for (int i = 0; i < 3; i++) java.getParametersDrivers().get(i).setValue(f.toArray()[i]);
                yield new Pushing(Thrust.scaled(thrust, isp, u, f), java);
            }
            default -> {
                double alpha = uniform(r, -4, 4), delta = uniform(r, -1.5, 1.5);
                var java = new SphericalConstantThrustPropulsionModel(isp, 1, u, "spherical");
                double[] x = {thrust, alpha, delta};
                for (int i = 0; i < 3; i++) java.getParametersDrivers().get(i).setValue(x[i]);
                yield new Pushing(Thrust.spherical(isp, thrust, alpha, delta), java);
            }
        };
    }

    static Pushing profile(SplittableRandom r, Around w) {
        double isp = uniform(r, 200, 3000);
        var cost = Control3DVectorCostType.values()[r.nextInt(4)];
        var java = new TimeSpanMap<ThrustVectorProvider>(null);
        List<Segment> rust = new ArrayList<>();
        List<AbsoluteDate> dates = w.dates(r, r.nextInt(5));
        for (int k = 0; k <= dates.size(); k++) {
            AbsoluteDate reference = w.start.shiftedBy(uniform(r, 0, 1) * w.length);
            double[][] c = Stream.generate(() -> r.doubles(1 + r.nextInt(4), -2, 2).toArray()).limit(3).toArray(double[][]::new);
            for (double[] x : c) for (int i = 0; i < x.length; i++) x[i] /= FastMath.pow(FastMath.abs(w.length), i);
            boolean none = r.nextInt(3) == 0;
            rust.add(none ? Segment.NONE : Segment.of(reference, c[0], c[1], c[2]));
            var segment = none ? null : new PolynomialThrustSegment(reference, new PolynomialFunction(c[0]), new PolynomialFunction(c[1]), new PolynomialFunction(c[2]));
            if (k == 0) java = new TimeSpanMap<>(segment); else java.addValidAfter(segment, dates.get(k - 1), false);
        }
        List<Later<Segment>> later = IntStream.range(0, dates.size()).mapToObj(k -> new Later<>(dates.get(k), rust.get(k + 1))).toList();
        return new Pushing(Thrust.profile(isp, cost, rust.getFirst(), later), new ProfileThrustPropulsionModel(java, isp, cost, "profile"));
    }

    /** What small impulses change in later states, and the derivatives of that. */
    static void small(RustContext ctx, OrbitParamsType set, int cases) {
        SplittableRandom r = Seeds.random(set.ordinal());
        long[] bad = new long[2];
        int states = 40, failed = 0;
        for (int c = 0; c <= cases; c++) {
            CartesianOrbit o = PropagationParity.orbit(r, DATE.shiftedBy(uniform(r, 0, 1e6)), Constants.EIGEN5C_EARTH_MU);
            // the last one above the equator, where not all elements have derivatives
            if (c == cases) o = new CartesianOrbit(new PVCoordinates(new Vector3D(206014.17340670925, -6770948.72670211, 0), new Vector3D(7685.47660610593, 202.78733587134403, 0)), GCRF, DATE, Constants.EIGEN5C_EARTH_MU);
            AttitudeProvider law = law(r);
            Attitude attitude = new Attitude(o.getDate(), GCRF, law.getAttitudeRotation(o, o.getDate(), GCRF), Vector3D.ZERO, Vector3D.ZERO);
            Vector3D dv = direction(r).scalarMultiply(FastMath.pow(10, uniform(r, -3, 1)));
            double isp = uniform(r, 200, 3000);
            var java = new SmallManeuverAnalyticalModel(new SpacecraftState(o, attitude), set, dv, isp);
            List<AbsoluteDate> dates = new ArrayList<>();
            double[][] in = new double[states][];
            List<SpacecraftState> later = new ArrayList<>();
            for (int i = 0; i < states; i++) {
                AbsoluteDate d = i == 0 ? o.getDate() : o.getDate().shiftedBy(uniform(r, -2e4, 1e5));
                PVCoordinates pv = o.shiftedBy(d.durationFrom(o.getDate())).getPVCoordinates();
                CartesianOrbit there = new CartesianOrbit(new PVCoordinates(pv.getPosition().add(new Vector3D(uniform(r, -1e3, 1e3), direction(r))), pv.getVelocity()), GCRF, d, o.getMu());
                double mass = uniform(r, 100, 1000);
                dates.add(d);
                in[i] = values(there, mass);
                later.add(new SpacecraftState(there).withMass(mass));
            }
            var reasons = new RustErrors.Reasons();
            var got = RustForces.small(set, o.getDate(), o.getPVCoordinates(), o.getMu(), attitude.getRotation(), dv, isp, dates, in);
            for (int i = 0; i < states; i++) {
                double[] want = ElementsParity.nan(7);
                double[][] by = new double[6][4];
                try {
                    want = ManeuverParity.result(java.apply(later.get(i)));
                    java.getJacobian(later.get(i).getOrbit(), PositionAngleType.values()[r.nextInt(3)], by);
                } catch (OrekitException | MathRuntimeException e) {
                    reasons.add(Double.isNaN(want[0]) ? i : states + i, e);
                    // what was written until then means nothing
                    for (double[] row : by) Arrays.fill(row, Double.NaN);
                    failed++;
                }
                for (int j = 0; j < 7; j++) if (!MathParity.same(want[j], got.states()[i][j])) bad[0]++;
                for (int j = 0; j < 6; j++) for (int k = 0; k < 4; k++) if (!MathParity.same(by[j][k], got.derivatives()[i][j][k])) bad[1]++;
            }
            bad[0] += reasons.compare("small impulse " + c + " in " + set + " elements", ctx);
        }
        if (set != OrbitParamsType.KEPLERIAN) for (int c = 0; c < 50; c++) {
            // these elements cannot describe a hyperbola
            var p = new PVCoordinates(direction(r).scalarMultiply(uniform(r, 7e6, 4e7)), direction(r).scalarMultiply(uniform(r, 1.2e4, 2e4)));
            var s = new SpacecraftState(new CartesianOrbit(p, GCRF, DATE, Constants.EIGEN5C_EARTH_MU));
            Vector3D dv = direction(r);
            RuntimeException none = null;
            boolean refused = false;
            try { new SmallManeuverAnalyticalModel(s, set, dv, 300); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) { none = e; }
            try { RustForces.small(set, DATE, p, Constants.EIGEN5C_EARTH_MU, s.getAttitude().getRotation(), dv, 300, List.of(), new double[0][]); } catch (IllegalArgumentException e) { refused = true; }
            String difference = (none != null) != refused ? "only one side refuses it" : refused ? RustErrors.difference(none, ctx, true) : null;
            if (difference != null) { bad[0]++; System.out.println("  small impulse on a hyperbola in " + set + " elements: " + difference); }
        }
        report("small impulse in " + set + " elements", bad[0], 7L * states * (cases + 1), String.format(" (%d fail in Orekit)", failed));
        report("small impulse in " + set + " elements, derivatives", bad[1], 24L * states * (cases + 1), "");
    }

    static Search search(EventDetectionSettings s, Search usual) {
        return s == null ? usual : new Search(s.getMaxCheckInterval().currentInterval(null, true), s.getThreshold());
    }

    /** Orbits, and places where the Earth hides the Sun in part, near the axis of its shadow or on the day side. */
    static CartesianOrbit state(SplittableRandom r, int i) {
        AbsoluteDate date = DATE.shiftedBy(uniform(r, -80, 80) * 86400);
        CartesianOrbit o = PropagationParity.orbit(r, date, Constants.EIGEN5C_EARTH_MU);
        if (i % 4 == 0) return o;
        Vector3D s = sun.getPosition(date, GCRF), axis = s.normalize(), aside = new Vector3D(1, axis.orthogonal(), uniform(r, -2, 2), Vector3D.crossProduct(axis, axis.orthogonal())).normalize();
        double behind = i % 4 == 1 ? uniform(r, 0, 1e7) : i % 4 == 2 ? FastMath.pow(10, uniform(r, 6, 9.5)) : -uniform(r, 0, 1e7);
        // the edges of umbra and penumbra
        double inner = RADIUS - behind * (Constants.SUN_RADIUS - RADIUS) / s.getNorm(), outer = RADIUS + behind * (Constants.SUN_RADIUS + RADIUS) / s.getNorm();
        double off = i % 3 == 0 ? uniform(r, 0, 1.2 * outer) : uniform(r, inner - 3e4, outer + 3e4);
        Vector3D p = new Vector3D(-behind, axis, off, aside);
        return p.getNorm() < 6.3e6 ? o : new CartesianOrbit(new PVCoordinates(p, o.getVelocity()), GCRF, date, o.getMu());
    }

    static double[] values(Orbit o, double mass) { double[] v = Arrays.copyOf(PropagationParity.values(o.getPVCoordinates()), 7); v[6] = mass; return v; }

    static long differences(Vector3D want, Vector3D got) {
        double[] a = want.toArray(), b = got.toArray();
        return IntStream.range(0, 3).filter(j -> !MathParity.same(a[j], b[j])).count();
    }

    /** Not a number where Orekit refuses, inside a body or for two bodies at one place. */
    static Vector3D acceleration(ForceModel force, SpacecraftState s) {
        try { return force.acceleration(s, force.getParameters()); } catch (OrekitException | MathRuntimeException e) { return Vector3D.NaN; }
    }

    /** Each force alone. */
    static void accelerations(RustContext ctx, RustPropagation.Settings settings, int forces, int states) {
        for (String kind : KINDS) {
            if (kind.startsWith("engine")) continue;
            int n = kind.equals("light from the Earth") ? states / 10 : states;
            SplittableRandom seeds = Seeds.random(KINDS.indexOf(kind));
            long[] bad = new long[3];
            seeds.longs(forces).parallel().forEach(seed -> {
                SplittableRandom r = Seeds.random(seed);
                Both both = draw(kind, r, new Around(null, DATE.shiftedBy(-80 * 86400), 160 * 86400));
                AttitudeProvider law = law(r);
                List<CartesianOrbit> orbits = IntStream.range(0, n).mapToObj(i -> state(r, i)).toList();
                double mass = uniform(r, 1, 5000);
                Vector3D[][] got = RustForces.accelerations(ctx, settings, More.of(RustManeuvers.Law.of(law), List.of(both.rust)), orbits.stream().map(Orbit::getDate).toList(), orbits.stream().map(o -> values(o, mass)).toArray(double[][]::new));
                long wrong = 0, zero = 0, none = 0;
                for (int i = 0; i < n; i++) {
                    CartesianOrbit o = orbits.get(i);
                    Attitude attitude = new Attitude(o.getDate(), GCRF, law.getAttitudeRotation(o, o.getDate(), GCRF), Vector3D.ZERO, Vector3D.ZERO);
                    Vector3D want = acceleration(both.java, new SpacecraftState(o, attitude).withMass(mass));
                    long d = differences(want, got[i][0]);
                    if (d > 0 && wrong == 0) synchronized (bad) { if (bad[0] == 0) System.out.println("     " + both.name + ": want " + want + " got " + got[i][0]); }
                    wrong += d;
                    if (want.getNorm() == 0) zero++; else if (want.isNaN()) none++;
                }
                synchronized (bad) { bad[0] += wrong; bad[1] += zero; bad[2] += none; }
            });
            report("acceleration, " + kind, bad[0], 3L * n * forces, String.format(" (%,d are zero, %,d not a number)", bad[1], bad[2]));
        }
    }

    /** A satellite that sees the Sun partly behind both the Earth and another body, whose size is chosen for that. */
    static void overlaps(RustContext ctx, RustPropagation.Settings settings, int n) {
        SplittableRandom r = Seeds.random(3);
        long bad = 0, both = 0;
        for (int i = 0; i < n; i++) {
            CartesianOrbit o = state(r, 4 * i + 1);
            Vector3D p = o.getPosition(), s = sun.getPosition(o.getDate(), GCRF).subtract(p), m = moon.getPosition(o.getDate(), GCRF).subtract(p);
            double angle = Vector3D.angle(s, m) + uniform(r, -1.2, 1.2) * Constants.SUN_RADIUS / s.getNorm();
            if (angle > 1.4) continue;
            double size = m.getNorm() * FastMath.sin(angle);
            var java = new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(1, 1));
            java.addOccultingBody(moon, size);
            Force rust = Force.light(REFERENCE, Shadow.limbs(List.of(Hiding.earth(RADIUS, FLATTENING), Hiding.sphere(RustEphemeris.Body.MOON, size))), Search.LIMBS, Craft.sphere(1, 1));
            SpacecraftState state = new SpacecraftState(o).withMass(1);
            Vector3D want = acceleration(java, state);
            bad += differences(want, RustForces.accelerations(ctx, settings, More.of(List.of(rust)), List.of(o.getDate()), new double[][] {values(o, 1)})[0][0]);
            double lit = Double.isNaN(want.getX()) ? 0 : java.getLightingRatio(state);
            if (lit > 0 && lit != 1) both++;
        }
        report("sunlight past two bodies at once", bad, 3L * n, String.format(" (%,d states see a part of the Sun)", both));
    }

    static void turning(RustContext ctx, int n) {
        SplittableRandom r = Seeds.random(4);
        Frame body = earth.getBodyFrame();
        var java = new InertialForces(GCRF);
        List<AbsoluteDate> dates = new ArrayList<>();
        double[][] states = new double[n][];
        Vector3D[] want = new Vector3D[n];
        for (int i = 0; i < n; i++) {
            CartesianOrbit o = PropagationParity.orbit(r, DATE.shiftedBy(uniform(r, -80, 80) * 86400), Constants.EIGEN5C_EARTH_MU);
            var pv = GCRF.getTransformTo(body, o.getDate()).transformPVCoordinates(o.getPVCoordinates());
            dates.add(o.getDate());
            states[i] = PropagationParity.values(pv);
            want[i] = java.acceleration(new SpacecraftState(new AbsolutePVCoordinates(body, o.getDate(), pv)), new double[0]);
        }
        Vector3D[] got = RustForces.inertial(ctx, dates, states);
        report("inertial forces in the Earth-fixed frame", IntStream.range(0, n).mapToLong(i -> differences(want[i], got[i])).sum(), 3L * n, "");
    }

    static void propagation(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, OrbitParamsType set, PositionAngleType angle, int cases) {
        long[] seeds = Seeds.random(10 + set.ordinal()).longs(cases).toArray();
        long[] bad = new long[4];
        IntStream.range(0, cases).parallel().filter(i -> ONE < 0 || i == ONE).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            AbsoluteDate start = DATE.shiftedBy(r.nextDouble() * 1e6);
            CartesianOrbit o = PropagationParity.orbit(r, start, field.getMu());
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            double length = (i % 3 == 0 ? -1 : 1) * uniform(r, 1000, 6e4);
            AbsoluteDate end = start.shiftedBy(length);
            Around around = new Around(o, start, length);
            // one kind after the other, and others with it; half of the satellites also have the usual forces
            List<String> kinds = new ArrayList<>(List.of(KINDS.get(i % KINDS.size())));
            for (int n = r.nextInt(3); n > 0; n--) kinds.add(r.nextInt(kinds.size() + 1), KINDS.get(r.nextInt(KINDS.size())));
            List<Both> forces = kinds.stream().map(k -> draw(k, r, around)).toList();
            boolean usual = r.nextBoolean();
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, usual ? 1 + 20 * r.nextDouble() : 0, 1.3, 0, 0);
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(end);

            var p = PropagationParity.java(o, tol, usual ? earth.getBodyFrame() : null, field);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            if (usual) p.addForceModel(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
            for (Both b : forces) p.addForceModel(b.java);
            AttitudeProvider law = law(r);
            p.setAttitudeProvider(law);
            double[][] want = new double[SAMPLES + 1][];
            EphemerisGenerator generator = p.getEphemerisGenerator();
            String reason = "";
            // an engine that a detector switches can hold the satellite where it switches, so that it goes on and off every microsecond, on both sides
            int[] steps = {0};
            p.getMultiplexer().add((OrekitStepInterpolator step) -> { if (++steps[0] > 100_000) throw new ManeuverParity.Endless(); });
            try {
                want[SAMPLES] = ManeuverParity.result(p.propagate(end));
                var ephemeris = generator.getGeneratedEphemeris();
                for (int k = 0; k < SAMPLES; k++) want[k] = ManeuverParity.result(ephemeris.propagate(dates.get(k)));
            } catch (ManeuverParity.Endless e) { synchronized (bad) { bad[3]++; } return;
            } catch (RuntimeException e) { reason = " (" + e.getMessage() + ")"; for (int k = 0; k <= SAMPLES; k++) want[k] = ElementsParity.nan(7); }
            var settings = settings(planets, usual ? gravity : null, field.getMu()).integrating(set, angle, false);
            var got = RustPropagation.run(ctx, settings.with(List.of(More.of(RustManeuvers.Law.of(law), forces.stream().map(Both::rust).toList()))), List.of(job), dates);
            synchronized (bad) {
                long before = bad[0];
                for (int k = 0; k <= SAMPLES; k++) for (int j = 0; j < 7; j++) if (!MathParity.same(want[k][j], k == SAMPLES ? got.last()[0][j] : got.sampled()[0][k][j])) bad[0]++;
                if (bad[0] > before && bad[1]++ < 3) System.out.printf("     case %d, %s " + forces.stream().map(Both::name).toList() + ": %.3f s, want %s%s got %s%n", i, kinds, length, Arrays.toString(want[SAMPLES]), reason, Arrays.toString(got.last()[0]));
                if (Double.isNaN(want[SAMPLES][0])) bad[2]++;
            }
        });
        report(String.format("%s with %s angle, %d satellites", set, angle, cases), bad[0], 7L * (SAMPLES + 1) * (cases - bad[3]), String.format(" (%d fail in Orekit, %d with over 100,000 steps left out)", bad[2], bad[3]));
    }

    /**
     * Orbits that enter the Earth, where it has no limb: Orekit ends such propagations when it looks for the shadow, also for {@link ECOM2}, whose acceleration does not need it. No other force
     * would end them.
     */
    static void entering(RustContext ctx, RustEphemeris planets, double mu, int cases) {
        List<String> kinds = KINDS.stream().filter(k -> k.startsWith("sunlight") || k.equals("ECOM2")).toList();
        long[] seeds = Seeds.random(5).longs(cases).toArray();
        long[] bad = new long[2];
        IntStream.range(0, cases).parallel().filter(i -> ONE < 0 || i == ONE).forEach(i -> {
            SplittableRandom r = Seeds.random(seeds[i]);
            AbsoluteDate start = DATE.shiftedBy(r.nextDouble() * 1e6);
            double low = uniform(r, 5.8e6, 6.5e6), high = uniform(r, 7e6, 2e7), length = (r.nextBoolean() ? 1 : -1) * uniform(r, 1000, 2e4);
            var o = new CartesianOrbit(new KeplerianOrbit((low + high) / 2, (high - low) / (high + low), 3 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), FastMath.PI + uniform(r, -1, 1), PositionAngleType.MEAN, GCRF, start, mu));
            var set = OrbitParamsType.values()[r.nextInt(OrbitParamsType.values().length)];
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.01 : 10).getTolerances(o, set, PositionAngleType.TRUE);
            AbsoluteDate end = start.shiftedBy(length);
            // also the force that the settings of a propagation have
            boolean usual = i % 4 == 1;
            Both force = usual ? null : draw(kinds.get(i % 2 == 0 ? kinds.size() - 1 : r.nextInt(kinds.size())), r, new Around(o, start, length));
            double area = usual ? 1 + 20 * r.nextDouble() : 0;
            var p = PropagationParity.java(o, tol, null, null);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(PositionAngleType.TRUE);
            p.addForceModel(usual ? new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(area, 1.3)) : force.java);
            AttitudeProvider law = law(r);
            p.setAttitudeProvider(law);
            double[] want;
            try { want = ManeuverParity.result(p.propagate(end)); } catch (RuntimeException e) { want = ElementsParity.nan(7); }
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, area, 1.3, 0, 0);
            double[] got = RustPropagation.run(ctx, settings(planets, null, mu).integrating(set, PositionAngleType.TRUE, false).with(List.of(More.of(RustManeuvers.Law.of(law), usual ? List.of() : List.of(force.rust)))), List.of(job), List.of()).last()[0];
            long wrong = 0;
            for (int j = 0; j < 7; j++) if (!MathParity.same(want[j], got[j])) wrong++;
            synchronized (bad) {
                if (wrong > 0 && bad[0] == 0) System.out.printf("     case %d, %s in %s: %.3f s, want %s got %s%n", i, usual ? "usual" : force.name, set, length, Arrays.toString(want), Arrays.toString(got));
                bad[0] += wrong;
                if (Double.isNaN(want[0])) bad[1]++;
            }
        });
        report("sunlight on orbits that enter the Earth", bad[0], 7L * cases, String.format(" (%d of %d propagations fail in Orekit)", bad[1], cases));
    }

    static RustWeather rustWeather;

    static RustPropagation.Settings settings(RustEphemeris planets, RustGravity gravity, double mu) {
        return new RustPropagation.Settings(gravity, planets, Set.of(), false, rustWeather, 4, mu, RADIUS, FLATTENING, 0.001, 1000, false, 1);
    }

    /** A comparison in the world above. */
    interface Comparison { void run(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, RustGravity gravity) throws Exception; }

    static void compare(Comparison comparison) throws Exception {
        Path data = Setup.orekitData();
        DATE = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        sun = CelestialBodyFactory.getSun();
        moon = CelestialBodyFactory.getMoon();
        earth = ground = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false), "exact ITRF"));
        EventParity.frames();
        EventParity.epoch = DATE;
        var field = GravityFieldFactory.getConstantNormalizedProvider(8, 8, DATE);
        Path sol = data.resolve("Space-Environment-Data/SOLFSMY.TXT"), dtc = data.resolve("Space-Environment-Data/DTCFILE.TXT");
        weather = new CssiSpaceWeatherData(new DataSource(Setup.weather(data).toFile()), TimeScalesFactory.getUTC());
        indices = ThreadLocal.withInitial(() -> new JB2008SpaceEnvironmentData(new DataSource(sol.toFile()), new DataSource(dtc.toFile()), TimeScalesFactory.getUTC()));
        Path marshall = Path.of(System.getProperty("orekit.repo"), "src/test/resources/atmosphere/Jan2011F10.txt");
        predictions = new MarshallSolarActivityFutureEstimation(new DataSource(marshall.toFile()), MarshallSolarActivityFutureEstimation.StrengthLevel.STRONG, TimeScalesFactory.getUTC());
        try (RustContext ctx = new RustContext(data); RustWeather w = new RustWeather(ctx, Setup.weather(data));
             var predicted = new RustEarthModels.Forecast(ctx, RustEarthModels.Forecast.Strength.STRONG, Files.readAllBytes(marshall)); var files = new RustAirDensity.SolarIndices(ctx, sol, dtc); RustGravity gravity = new RustGravity(field, DATE);
             RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), java.util.EnumSet.allOf(RustEphemeris.Body.class), DATE.shiftedBy(-90 * 86400), DATE.shiftedBy(90 * 86400))) {
            rustWeather = w;
            rustIndices = files;
            rustPredictions = predicted;
            try { comparison.run(ctx, planets, field, gravity); } catch (Exception e) {
                e.printStackTrace();
                System.out.println("THE COMPARISON FAILED");
                System.out.flush();
                // other threads still use what would be closed now
                Runtime.getRuntime().halt(1);
            }
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        compare((ctx, planets, field, gravity) -> {
            var settings = settings(planets, null, field.getMu());
            if (ONE < 0) accelerations(ctx, settings, cases / 5, 400);
            overlaps(ctx, settings, 20 * cases);
            entering(ctx, planets, field.getMu(), 2 * cases);
            turning(ctx, 4000);
            for (var set : List.of(OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL)) small(ctx, set, cases);
            propagation(ctx, planets, field, gravity, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, cases);
            propagation(ctx, planets, field, gravity, OrbitParamsType.EQUINOCTIAL, PositionAngleType.ECCENTRIC, cases);
            propagation(ctx, planets, field, gravity, OrbitParamsType.CIRCULAR, PositionAngleType.MEAN, cases / 2);
            propagation(ctx, planets, field, gravity, OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE, cases / 2);
        });
    }
}
