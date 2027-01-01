package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.ode.nonstiff.DormandPrince853FieldIntegrator;
import org.hipparchus.util.MathArrays;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.semianalytical.dsst.FieldDSSTPropagator;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.propagation.semianalytical.dsst.utilities.AuxiliaryElements;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares the factors of short-period terms that Orekit gives by their names (getCoefficients of ShortPeriodTerms and FieldShortPeriodTerms, setSelectedCoefficients of a propagator), bit for bit, for all averaged
 * forces, drag and sunlight with derivatives among them, and osculating and mean states with derivatives (computeOsculatingState and computeMeanState of FieldDSSTPropagator). Arguments: satellites for each set of forces, and any second one for drag and sunlight alone.
 */
public final class ShortPeriodParity {
    private static final MethodHandle ROOM = Native.bind("orekit_rs_short_period_room", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle PLAIN = Native.bind("orekit_rs_short_periods", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIELD = Native.bind("orekit_rs_field_short_periods", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle PUSHED = Native.bind("orekit_rs_field_averaged_push", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int TEXT = room(0), MOST = room(1), GIVEN = 8;
    private static final Frame GCRF = FramesFactory.getGCRF();
    private static final AttitudeProvider LAW = new FrameAlignedProvider(GCRF);

    private static int room(int what) { try { return (int) (long) ROOM.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    private final EnvironmentCheck c = new EnvironmentCheck(515);
    private final SplittableRandom r = c.random;
    private long values, bad, refused;
    private String first = "";

    private void unlike(String where, double want, double got) {
        values++;
        if (Double.doubleToLongBits(want) != Double.doubleToLongBits(got) && bad++ == 0) first = "; first: " + where + ": " + got + " for " + want;
    }

    /** Compares factors with those that Rust wrote. */
    private void compare(String where, Map<String, double[]> want, long count, MemorySegment text, MemorySegment out, int size) {
        if (want == null || count < 0) {
            refused++;
            if (want != null || count >= 0) unlike(where + (want == null ? " only in Rust" : " only in Orekit"), 0, 1);
            return;
        }
        byte[] bytes = text.toArray(JAVA_BYTE);
        int end = 0;
        while (end < bytes.length && bytes[end] != 0) end++;
        String[] names = end == 0 ? new String[0] : new String(bytes, 0, end, StandardCharsets.US_ASCII).split("\n");
        if (names.length != count || !Set.of(names).equals(want.keySet())) { unlike(where + " has other names: " + Arrays.toString(names) + " for " + want.keySet(), 0, 1); return; }
        for (int i = 0; i < names.length; i++) {
            double[] w = want.get(names[i]);
            for (int k = 0; k < w.length; k++) unlike(where + " " + names[i] + " value " + k, w[k], out.getAtIndex(JAVA_DOUBLE, (long) i * w.length + k));
        }
    }

    private void report(String name) {
        c.expect(name + String.format(": %,d values, %,d differ%s (%,d refused)", values, bad, first, refused), bad == 0 && values > 0);
        values = bad = refused = 0;
        first = "";
    }

    /** The factors at a date for one to six dates, as of the models themselves. */
    private void plain(RustContext context, MeanElementsParity.World world, String name, int n) {
        var set = world.settings(name);
        for (int i = 0; i < n; i++) try (Arena arena = Arena.ofConfined()) {
            Mean m = MeanElementsParity.random(r, world.date().shiftedBy(1e6 * r.nextDouble()));
            Job job = MeanElementsParity.job(r, m, 1, new double[2][7], name);
            int points = 1 + r.nextInt(6);
            List<Mean> all = new ArrayList<>(List.of(m));
            double step = c.uniform(-1, 1) * 1e5;
            for (int k = 1; k < points; k++) {
                double[] e = m.elements().clone();
                for (int j = 0; j < 6; j++) e[j] = j == 5 ? 6 * r.nextDouble() : e[j] * (1 + 1e-3 * (r.nextDouble() - 0.5));
                all.add(new Mean(m.date().shiftedBy(k * step), e, m.mass()));
            }
            AbsoluteDate date = m.date().shiftedBy(c.uniform(0, 1) * (points - 1) * step);
            Map<String, double[]> want = null;
            RuntimeException why = null;
            try {
                want = new HashMap<>();
                var states = all.stream().map(x -> new SpacecraftState(MeanElementsParity.orbit(x)).withMass(x.mass())).toArray(SpacecraftState[]::new);
                for (DSSTForceModel f : world.models(name, job)) {
                    f.registerAttitudeProvider(LAW);
                    var terms = f.initializeShortPeriodTerms(new AuxiliaryElements(states[0].getOrbit(), 1), PropagationType.OSCULATING, f.getParameters());
                    f.updateShortPeriodTerms(f.getParameters(), states);
                    for (ShortPeriodTerms t : terms) want.putAll(t.getCoefficients(date, Set.of()));
                }
            } catch (RuntimeException e) { want = null; why = e; }
            MemorySegment text = arena.allocate(TEXT), out = arena.allocate(JAVA_DOUBLE, 6L * MOST), given = arena.allocate(72L * points, 8);
            for (int k = 0; k < points; k++) {
                MemorySegment.copy(RustTles.epochs(arena, List.of(all.get(k).date())), 0, given, 72L * k, 16);
                MemorySegment.copy(all.get(k).elements(), 0, given, JAVA_DOUBLE, 72L * k + 16, 6);
                given.set(JAVA_DOUBLE, 72L * k + 64, all.get(k).mass());
            }
            long count;
            try { count = (long) PLAIN.invokeExact(context.handle, set.write(arena), RustMeanElements.writeJobs(arena, List.of(job)), (long) points, given, RustTles.epochs(arena, List.of(date)), text, out); } catch (Throwable e) { throw RustTroposphere.wrap(e); }
            compare("satellite " + i, want, count, text, out, 1);
            String other = why == null || count >= 0 ? null : RustErrors.difference(why, context, false);
            if (other != null) unlike("satellite " + i + other, 0, 1);
        }
        report("factors with " + name);
    }

    private static final double RATE = Constants.WGS84_EARTH_ANGULAR_VELOCITY;

    private static List<DSSTForceModel> models(List<Integer> kinds, Frame ground, UnnormalizedSphericalHarmonicsProvider field, double mu) {
        return kinds.stream().map(k -> switch (k) {
            case 0 -> new DSSTZonal(ground, field);
            case 1 -> new DSSTZonal(field);
            case 2 -> new DSSTTesseral(ground, RATE, field);
            case 3 -> new DSSTJ2SquaredClosedForm(new ZeisModel(), field);
            case 4 -> new DSSTThirdBody(CelestialBodyFactory.getSun(), mu);
            default -> new DSSTThirdBody(CelestialBodyFactory.getMoon(), mu);
        }).toList();
    }

    private static <T extends CalculusFieldElement<T>> void describe(Results<T> r, FieldSpacecraftState<T> s) {
        var o = s.getOrbit();
        T[] y = MathArrays.buildArray(r.kind.field, 6), d = MathArrays.buildArray(r.kind.field, 6);
        var angle = o instanceof PositionAngleBased<?> p ? p.getCachedPositionAngleType() : PositionAngleType.MEAN;
        o.getType().mapOrbitToArray(o, angle, y, d);
        r.all.addAll(Arrays.asList(y));
        r.all.addAll(Arrays.asList(d));
    }

    /** Drag or sunlight for both sides, in the settings of Rust. */
    record Push(String name, java.util.function.Supplier<DSSTForceModel> java, RustPropagation.Settings settings) { }

    private Push push(RustPropagation.Settings settings, double mu, boolean light, String drag) {
        ForceParity.Both both;
        java.util.function.Supplier<DSSTForceModel> java;
        if (light) {
            var craft = ForceParity.craft(r);
            both = new ForceParity.Both(RustForces.Force.light(149597870000.0 * 149597870000.0 * 4.56e-6, RustForces.Shadow.limbs(List.of(RustForces.Hiding.earth(ForceParity.RADIUS, ForceParity.FLATTENING))), RustForces.Search.LIMBS, craft.rust()), null);
            java = () -> new DSSTSolarRadiationPressure(CelestialBodyFactory.getSun(), ForceParity.earth, craft.java(), mu);
        } else {
            both = ForceParity.draw(drag, r, null);
            var force = (org.orekit.forces.drag.DragForce) both.java();
            java = () -> new DSSTAtmosphericDrag(force, mu);
        }
        return new Push(light ? "sunlight" : drag, java, settings.with(List.of(RustForces.More.of(RustManeuvers.Law.of(LAW), List.of(both.rust())))));
    }

    /** The same frame, which keeps what it gave for the latest date: the averages ask it some hundred times for each. */
    private static Frame remembered(Frame f) {
        if (f.getParent() == null) return f;
        TransformProvider given = f.getTransformProvider();
        return new Frame(remembered(f.getParent()), new TransformProvider() {
            private final Object[] dates = new Object[3], transforms = new Object[3];
            @SuppressWarnings("unchecked")
            private <R> R kept(int kind, Object at, java.util.function.Supplier<R> make) {
                if (at != dates[kind]) { transforms[kind] = make.get(); dates[kind] = at; }
                return (R) transforms[kind];
            }
            public Transform getTransform(AbsoluteDate d) { return given.getTransform(d); }
            public StaticTransform getStaticTransform(AbsoluteDate d) { return given.getStaticTransform(d); }
            public <T extends CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> d) { return kept(0, d, () -> given.getTransform(d)); }
            public <T extends CalculusFieldElement<T>> FieldStaticTransform<T> getStaticTransform(FieldAbsoluteDate<T> d) { return kept(1, d, () -> given.getStaticTransform(d)); }
            public <T extends CalculusFieldElement<T>> FieldKinematicTransform<T> getKinematicTransform(FieldAbsoluteDate<T> d) { return kept(2, d, () -> given.getKinematicTransform(d)); }
        }, f.getName(), f.isPseudoInertial());
    }

    private <T extends CalculusFieldElement<T>> void field(RustContext context, RustEphemeris planets, Frame itrf, RustContext exact, UnnormalizedSphericalHarmonicsProvider field, AbsoluteDate near, FieldKind<T> kind, int n, List<Push> pushes, double mu) {
        MemorySegment states = c.allocate(24L * n * kind.size);
        double[][] want = new double[n][];
        for (int i = 0; i < n; i++) try (Arena arena = Arena.ofConfined(); RustFrameTree tree = new RustFrameTree(exact)) {
            int ground = tree.earth(exact, RustEarthFrames.Name.ITRF.ordinal());
            Push push = pushes.isEmpty() ? null : pushes.get(i);
            Mean m = MeanElementsParity.random(r, near.shiftedBy(1e6 * r.nextDouble()));
            int set = r.nextInt(4), angle = r.nextInt(3);
            List<Integer> kinds = i % 8 < 6 ? List.of(i % 8) : IntStream.range(0, 6).filter(k -> k != 1 && r.nextBoolean()).boxed().toList();
            int grid = MeanElementsParity.grid(r);
            double span = c.uniform(-3, 3) * (push == null ? 86400 : 10000), shift = r.nextInt(3) == 0 ? 0 : c.uniform(-100, 100);
            var orbit = FieldOrbitCases.SETS[set].convertType(MeanElementsParity.orbit(m));
            double[] e = new double[6], x = new double[GIVEN * kind.size], given = new double[GIVEN];
            orbit.getType().mapOrbitToArray(orbit, FieldOrbitCases.ANGLES[angle], e, null);
            given[0] = shift;
            System.arraycopy(e, 0, given, 1, 6);
            given[7] = m.mass();
            for (int j = 0; j < GIVEN; j++) for (int s = 0; s < kind.size; s++) x[j * kind.size + s] = s == 0 ? given[j] : r.nextInt(5) == 0 ? 0 : c.uniform(-1, 1) * (Math.abs(given[j]) + 1e-3);
            java.util.function.Supplier<List<DSSTForceModel>> acting = () -> push == null ? models(kinds, itrf, field, mu) : List.of(push.java.get());
            Results<T> o = new Results<>(kind);
            Numbers<T> in = new Numbers<>(kind, x);
            FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, m.date(), in.next());
            T[] y = in.some(6);
            T mass = in.next();
            FieldSpacecraftState<T> state = FieldOrbitCases.orNull(() -> new FieldSpacecraftState<>(FieldOrbitCases.SETS[set].mapArrayToOrbit(y, null, FieldOrbitCases.ANGLES[angle], at, kind.field.getZero().newInstance(mu), GCRF)).withMass(mass));
            for (boolean toMean : new boolean[] {false, true}) FieldOrbitCases.orNothing(o, 12, () -> {
                if (state == null) throw new OrekitException(org.hipparchus.exception.LocalizedCoreFormats.INTERNAL_ERROR);
                describe(o, toMean ? FieldDSSTPropagator.computeMeanState(state, LAW, acting.get()) : FieldDSSTPropagator.computeOsculatingState(state, LAW, acting.get()));
            });
            want[i] = o.row(24);
            Map<String, double[]> factors = null;
            if (state != null) try {
                var how = new DormandPrince853FieldIntegrator<>(kind.field, 100, 432000, new double[] {1.0, 1e-7, 1e-7, 1e-7, 1e-7, 1e-7, 1e-3}, DoubleStream.generate(() -> 1e-12).limit(7).toArray());
                var p = new FieldDSSTPropagator<T>(how, PropagationType.OSCULATING, LAW);
                acting.get().forEach(p::addForceModel);
                p.setInitialState(state, PropagationType.MEAN);
                p.setSelectedCoefficients(Set.of());
                if (grid > 0) p.setInterpolationGridToFixedNumberOfPoints(grid); else if (grid < 0) p.setInterpolationGridToMaxTimeGap(kind.field.getZero().newInstance(-grid));
                var end = p.propagate(at.shiftedBy(span));
                factors = new HashMap<>();
                for (var entry : end.getAdditionalDataValues().getData()) factors.put(entry.getKey(), kind.row(Arrays.asList((T[]) entry.getValue())));
            } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e1) { factors = null; }
            MemorySegment text = arena.allocate(TEXT), out = arena.allocate(JAVA_DOUBLE, 6L * MOST * kind.size), numbers = arena.allocate(JAVA_INT, kinds.size() + 1);
            for (int k = 0; k < kinds.size(); k++) numbers.setAtIndex(JAVA_INT, k, kinds.get(k));
            long count;
            try {
                if (push != null) count = (long) PUSHED.invokeExact(context.handle, RustPropagation.write(arena, push.settings), tree.handle, planets.handle, ground, mu, kind.code, set, angle, RustTles.epochs(arena, List.of(m.date())), span, grid,
                    arena.allocateFrom(JAVA_DOUBLE, x), states.asSlice(8L * 24 * kind.size * i, 8L * 24 * kind.size), text, out);
                else count = (long) FIELD.invokeExact(tree.handle, planets.handle, ground, RustMeanElements.write(arena, field, near), RATE, mu, kind.code, (long) kinds.size(), numbers, set, angle, RustTles.epochs(arena, List.of(m.date())), span, grid,
                    arena.allocateFrom(JAVA_DOUBLE, x), states.asSlice(8L * 24 * kind.size * i, 8L * 24 * kind.size), text, out);
            } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            if (count == -2) c.expect("the force is understood", false);
            compare("satellite " + i + " with " + (push == null ? kinds : push.name), factors, count, text, out, kind.size);
        }
        String with = pushes.isEmpty() ? "" : pushes.getFirst().name.startsWith("drag") ? " with drag" : " with sunlight";
        report("factors after a propagation" + with + ", " + kind.name);
        c.compare("osculating and mean states" + with + ", " + kind.name, n, states, i -> want[i]);
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 12;
        boolean pushed = args.length > 1;
        var data = Setup.orekitData();
        ShortPeriodParity p = new ShortPeriodParity();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        if (!pushed) try (FrameTreeParity.World world = new FrameTreeParity.World(data, date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
            RustContext context = world.context(IERSConventions.IERS_2010, false);
            var parts = new EarthFramesParity.Exact(IERSConventions.IERS_2010, false, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));
            Frame itrf = world.exact(FramesFactory.getITRF(IERSConventions.IERS_2010, true), parts);
            var body = new Frame(GCRF, new ExactEarth(false), "exact ITRF");
            var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, body);
            try (RustContext ctx = new RustContext(data)) {
                var forces = MeanElementsParity.World.of(date, earth, world.ephemeris, new RustWeather(ctx, Setup.weather(data)));
                for (String name : List.of("zonal 2", "zonal 8", "Moon", "Sun", "tesseral 4x4", "tesseral 8x8", "sunlight", "Harris-Priester drag", "NRLMSISE-00 drag", "all 8x8", "all 4x4 with own values")) p.plain(ctx, forces, name, n);
            }
            var field = GravityFieldFactory.getConstantUnnormalizedProvider(5, 5, date);
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.field(context, world.ephemeris, itrf, context, field, date, kind, n, List.of(), MeanElementsParity.MU);
        }
        ForceParity.compare((ctx, planets, field, gravity) -> {
            try (FrameTreeParity.World world = new FrameTreeParity.World(data, date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400))) {
                RustContext context = world.context(IERSConventions.IERS_2010, false);
                var parts = new EarthFramesParity.Exact(IERSConventions.IERS_2010, false, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true));
                Frame itrf = remembered(world.exact(FramesFactory.getITRF(IERSConventions.IERS_2010, true), parts));
                ForceParity.earth = ForceParity.ground = new OneAxisEllipsoid(ForceParity.RADIUS, ForceParity.FLATTENING, itrf);
                double mu = field.getMu();
                var settings = ForceParity.settings(world.ephemeris, gravity, mu);
                for (boolean light : new boolean[] {true, false}) for (FieldKind<?> kind : FieldOrbitParity.kinds())
                    p.field(ctx, world.ephemeris, itrf, context, null, date, kind, n / 2 + 1, IntStream.range(0, n / 2 + 1).mapToObj(i -> p.push(settings, mu, light, r(i))).toList(), mu);
            }
            p.c.finish();
        });
    }

    private static String r(int i) { return i % 2 == 0 ? "drag on a sphere" : "drag on panels"; }
}
