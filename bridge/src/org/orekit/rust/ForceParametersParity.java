package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.RealMatrix;
import org.hipparchus.util.FastMath;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.forces.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.empirical.*;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.frames.Frame;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.ForcePartialsParity.Names;
import org.orekit.rust.RustForces.*;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.ForceParity.*;

/**
 * Compares forces whose parameters change over time with Orekit, bit for bit: drag with a sequence of coefficients, and drag and empirical accelerations by time spans. What the parameters are, accelerations,
 * propagations, and state transition matrices with a column for each selected parameter.
 */
public final class ForceParametersParity {
    private static final int SAMPLES = 6;
    private static final String CENTRAL = org.orekit.forces.gravity.NewtonianAttraction.CENTRAL_ATTRACTION_COEFFICIENT;

    /** A model with parameters for both sides; {@code java} is null if Orekit refuses to make it. */
    record Model<R, J>(R rust, J java) { }

    /** Draws forces for one satellite, of which not more than 16 parameters are selected. */
    static final class Drawn {
        final SplittableRandom r;
        final Around w;
        final ParametersParity.Kinds kinds;
        int left = 14;

        Drawn(SplittableRandom r, Around w, ParametersParity.Kinds kinds) { this.r = r; this.w = w; this.kinds = kinds; }

        /** Changes some of the parameters. Names are only taken once for each model, but by several models and forces. */
        List<Adjusted> adjust(List<ParameterDriver> drivers) {
            List<Adjusted> all = new ArrayList<>();
            Set<String> names = drivers.stream().map(ParameterDriver::getName).collect(Collectors.toCollection(HashSet::new));
            // sometimes the first two have names that UTF-8 and UTF-16 sort differently
            boolean two = drivers.size() > 1 && left > 1 && r.nextInt(12) == 0;
            for (int k = 0; k < drivers.size(); k++) {
                ParameterDriver d = drivers.get(k);
                if (two && k < 2) {
                    d.setName(k == 0 ? "\uff5e" : "\ud835\udefc");
                    names.add(d.getName());
                    d.setSelected(true);
                    left--;
                    all.add(Adjusted.of(k, d));
                    continue;
                }
                if (r.nextInt(3) == 0) continue;
                String name = List.of("x", "y", "z", DragSensitive.LIFT_RATIO, DragSensitive.DRAG_COEFFICIENT, "\uff5e", "\ud835\udefc").get(r.nextInt(7));
                if (r.nextInt(6) == 0 && names.add(name)) { d.setName(name); kinds.count("another name"); }
                if (left > 0 && r.nextInt(3) == 0) { d.setSelected(true); left--; }
                boolean drag = d.getScale() == 0.125;
                double value = drag ? uniform(r, 0.5, 3.5) : uniform(r, -1e-5, 1e-5);
                if (r.nextInt(4) == 0) {
                    double a = value - (drag ? 0.5 : 1e-6) * r.nextDouble(), b = value + (drag ? 0.5 : 1e-6) * r.nextDouble();
                    if (a <= d.getMaxValue() && b >= FastMath.max(a, d.getMinValue())) { d.setMinValue(FastMath.max(a, d.getMinValue())); d.setMaxValue(b); kinds.count("limits"); }
                }
                if (r.nextInt(2) == 0) d.setValue(r.nextInt(5) == 0 ? 10 * value : value);
                all.add(Adjusted.of(k, d));
            }
            return all;
        }

        /** Some are whole seconds, whose names have only zeros as decimals. */
        AbsoluteDate date() {
            AbsoluteDate date = w.dates(r, 1).getFirst();
            return date.getAttoSeconds() % 8 == 0 ? date.shiftedBy(new TimeOffset(0L, -date.getAttoSeconds())) : date;
        }

        Model<Hull, DragSensitive> hull() {
            if (r.nextInt(4) == 0) {
                Panelled p = panels(r);
                return new Model<>(Hull.panels(p.rust()).with(adjust(p.java().getDragParametersDrivers())), p.java());
            }
            double area = uniform(r, 0.1, 30);
            if (r.nextInt(5) == 0) {
                double cd = uniform(r, 1.5, 3);
                var java = new IsotropicDragBuilder(area).addDragCoeff(cd).build();
                return new Model<>(Hull.sphere(area, cd).with(adjust(java.getDragParametersDrivers())), java);
            }
            boolean limited = r.nextInt(4) == 0;
            double least = limited ? uniform(r, 0, 2) : Double.NEGATIVE_INFINITY, most = limited ? uniform(r, 2, 3) : Double.POSITIVE_INFINITY;
            var builder = limited ? new IsotropicDragBuilder(area, least, most) : new IsotropicDragBuilder(area);
            List<Coefficient> all = new ArrayList<>();
            if (r.nextInt(5) > 0) all.add(new Coefficient(uniform(r, 1.5, 3), AbsoluteDate.PAST_INFINITY, AbsoluteDate.FUTURE_INFINITY));
            for (int n = 1 + r.nextInt(4); n > 0; n--) {
                AbsoluteDate a = date(), b = date();
                AbsoluteDate from = r.nextInt(6) == 0 ? AbsoluteDate.PAST_INFINITY : a.isBefore(b) ? a : b, to = r.nextInt(6) == 0 ? AbsoluteDate.FUTURE_INFINITY : a.isBefore(b) ? b : a;
                all.add(new Coefficient(uniform(r, 1.5, 3), from, to));
            }
            Hull rust = Hull.along(area, least, most, all);
            try {
                for (Coefficient c : all) builder.addDragCoeff(c.value(), c.from(), c.to());
                IsotropicDrag java = builder.build();
                kinds.count("one coefficient in a sequence", java.getDragParametersDrivers().size() == 2);
                kinds.count("coefficients along time", java.getDragParametersDrivers().size() > 2);
                return new Model<>(rust.with(adjust(java.getDragParametersDrivers())), java);
            } catch (OrekitException e) { return new Model<>(rust, null); }
        }

        Model<Size, AccelerationModel> size() {
            String prefix = r.nextBoolean() ? "a" : "b";
            AbsoluteDate reference = w.start().shiftedBy(uniform(r, -0.5, 1.5) * w.length());
            if (r.nextBoolean()) {
                double period = uniform(r, 1000, 9e4), a = uniform(r, -1e-5, 1e-5), phase = uniform(r, -3, 3);
                int multiple = r.nextInt(1, 5);
                var java = new HarmonicAccelerationModel(prefix, reference, period, multiple);
                java.getParametersDrivers().get(0).setValue(a);
                java.getParametersDrivers().get(1).setValue(phase);
                return new Model<>(Size.harmonic(prefix, reference, period, multiple, a, phase).with(adjust(java.getParametersDrivers())), java);
            }
            double[] c = new double[1 + r.nextInt(3)];
            for (int i = 0; i < c.length; i++) c[i] = uniform(r, -1e-5, 1e-5) / FastMath.pow(FastMath.abs(w.length()), i);
            var java = new PolynomialAccelerationModel(prefix, reference, c.length - 1);
            for (int i = 0; i < c.length; i++) java.getParametersDrivers().get(i).setValue(c[i]);
            return new Model<>(Size.polynomial(prefix, reference, c).with(adjust(java.getParametersDrivers())), java);
        }

        Model<Force, ForceModel> force() {
            boolean along = r.nextInt(3) > 0;
            int changes = along ? r.nextInt(5) : 0;
            if (r.nextInt(3) > 0) {
                Sky air = sky(MODELS.get(r.nextInt(8) == 0 ? r.nextInt(MODELS.size()) : r.nextBoolean() ? 0 : MODELS.indexOf("exponential")), r);
                Model<Hull, DragSensitive> first = hull();
                if (first.java == null) return new Model<>(Force.drag(air.rust(), first.rust), null);
                if (!along) { kinds.count("drag"); return new Model<>(Force.drag(air.rust(), first.rust), new DragForce(air.java(), first.java)); }
                var java = new TimeSpanDragForce(air.java(), first.java);
                List<Change<Hull>> all = new ArrayList<>();
                for (int n = 0; n < changes; n++) {
                    Model<Hull, DragSensitive> next = hull();
                    boolean before = r.nextInt(3) == 0;
                    AbsoluteDate date = date();
                    all.add(new Change<>(before, date, next.rust));
                    if (next.java == null) return new Model<>(Force.dragAlong(air.rust(), first.rust, all), null);
                    if (before) java.addDragSensitiveValidBefore(next.java, date); else java.addDragSensitiveValidAfter(next.java, date);
                }
                kinds.count("drag by spans of time");
                return new Model<>(Force.dragAlong(air.rust(), first.rust, all), java);
            }
            Vector3D u = direction(r);
            boolean inertial = r.nextBoolean();
            Model<Size, AccelerationModel> first = size();
            if (!along) { kinds.count("empirical"); return new Model<>(Force.parametricAlong(u, inertial, first.rust, List.of()), new ParametricAcceleration(u, inertial, first.java)); }
            var java = new TimeSpanParametricAcceleration(u, inertial, first.java);
            List<Change<Size>> all = new ArrayList<>();
            for (int n = 0; n < changes; n++) {
                Model<Size, AccelerationModel> next = size();
                boolean before = r.nextInt(3) == 0;
                AbsoluteDate date = date();
                all.add(new Change<>(before, date, next.rust));
                if (before) java.addAccelerationModelValidBefore(next.java, date); else java.addAccelerationModelValidAfter(next.java, date);
            }
            kinds.count("empirical by spans of time");
            return new Model<>(Force.parametricAlong(u, inertial, first.rust, all), java);
        }
    }

    /** What the parameters of all forces are, as {@link RustForces#describe} gives them. */
    static long[] drivers(List<ForceModel> forces) {
        return forces.stream().flatMapToLong(f -> {
            var all = f.getParametersDrivers();
            return LongStream.concat(LongStream.of(all.size()), all.stream().flatMapToLong(d -> Arrays.stream(RustEvents.code(d.getName(), d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue(), d.getValue(), d.getNormalizedValue(),
                d.isSelected(), d.getValidity().getStartDate(), d.getValidity().getEndDate(), d.getReferenceDate() != null))));
        }).toArray();
    }

    /** Orekit's force, or not a number where it stops with an error. */
    static double[] acceleration(ForceModel f, SpacecraftState s) {
        try { return f.acceleration(s, f.getParameters()).toArray(); } catch (OrekitException | OrekitIllegalArgumentException e) { return new double[] {Double.NaN, Double.NaN, Double.NaN}; }
    }

    /**
     * The same attitudes, but with a rate of zero where Orekit finds none and would stop (F75 in docs/UPSTREAM-FINDINGS.md): no force here needs the rate, and the port goes on.
     * {@code still} is told of it.
     */
    record Calm(AttitudeProvider law, Runnable still) implements AttitudeProvider {
        private void check(OrekitException e) {
            Throwable cause = e.getCause() == null ? e : e.getCause();
            if (Arrays.stream(cause.getStackTrace()).noneMatch(s -> s.getMethodName().equals("inverseCrossProducts"))) throw e;
            still.run();
        }
        @Override public Attitude getAttitude(PVCoordinatesProvider at, AbsoluteDate date, Frame frame) {
            try { return law.getAttitude(at, date, frame); } catch (OrekitException e) {
                check(e);
                return new Attitude(date, frame, law.getAttitudeRotation(at, date, frame), Vector3D.ZERO, Vector3D.ZERO);
            }
        }
        @Override public <T extends CalculusFieldElement<T>> FieldAttitude<T> getAttitude(FieldPVCoordinatesProvider<T> at, FieldAbsoluteDate<T> date, Frame frame) {
            try { return law.getAttitude(at, date, frame); } catch (OrekitException e) {
                check(e);
                var zero = FieldVector3D.getZero(date.getField());
                return new FieldAttitude<>(date, frame, law.getAttitudeRotation(at, date, frame), zero, zero);
            }
        }
        @Override public Rotation getAttitudeRotation(PVCoordinatesProvider at, AbsoluteDate date, Frame frame) { return law.getAttitudeRotation(at, date, frame); }
        @Override public <T extends CalculusFieldElement<T>> FieldRotation<T> getAttitudeRotation(FieldPVCoordinatesProvider<T> at, FieldAbsoluteDate<T> date, Frame frame) {
            return law.getAttitudeRotation(at, date, frame);
        }
        @Override public Stream<EventDetector> getEventDetectors() { return law.getEventDetectors(); }
        @Override public Stream<EventDetector> getEventDetectors(List<ParameterDriver> drivers) { return law.getEventDetectors(drivers); }
        @Override public <T extends CalculusFieldElement<T>> Stream<FieldEventDetector<T>> getFieldEventDetectors(Field<T> field) { return law.getFieldEventDetectors(field); }
        @Override public <T extends CalculusFieldElement<T>> Stream<FieldEventDetector<T>> getFieldEventDetectors(Field<T> field, List<ParameterDriver> drivers) { return law.getFieldEventDetectors(field, drivers); }
        @Override public List<ParameterDriver> getParametersDrivers() { return law.getParametersDrivers(); }
    }

    /** States and derivatives at the end and at some dates; not a number if Orekit stops with an error. */
    static double[][] java(NumericalPropagator p, AbsoluteDate end, List<AbsoluteDate> dates, MatricesHarvester h, List<String> names) {
        int size = 7 + (h == null ? 0 : 36 + 6 * names.size());
        double[][] want = new double[SAMPLES + 1][];
        try {
            java.util.function.Function<SpacecraftState, double[]> values = s -> {
                double[] v = Arrays.copyOf(ManeuverParity.result(s), size);
                if (h == null) return v;
                RealMatrix m = h.getStateTransitionMatrix(s), by = names.isEmpty() ? null : h.getParametersJacobian(s);
                for (int i = 0; i < 6; i++) {
                    for (int j = 0; j < 6; j++) v[7 + 6 * i + j] = m.getEntry(i, j);
                    for (int k = 0; k < names.size(); k++) v[43 + 6 * k + i] = by.getEntry(i, k);
                }
                return v;
            };
            var generator = p.getEphemerisGenerator();
            want[0] = values.apply(p.propagate(end));
            var ephemeris = generator.getGeneratedEphemeris();
            for (int k = 0; k < SAMPLES; k++) want[k + 1] = values.apply(ephemeris.propagate(dates.get(k)));
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) {
            if (ONE >= 0) System.out.println("     Orekit: " + e.getMessage());
            for (int k = 0; k <= SAMPLES; k++) want[k] = ElementsParity.nan(size);
        }
        return want;
    }

    static final class Counts {
        final long[] bad = new long[5], all = new long[5];
        synchronized boolean add(int part, long wrong, long n) { bad[part] += wrong; all[part] += n; return wrong > 0 && bad[part] == wrong; }
    }

    static NumericalPropagator propagator(CartesianOrbit o, double[][] tol, boolean usual, NormalizedSphericalHarmonicsProvider field, AttitudeProvider law, List<ForceModel> forces, OrbitParamsType set) {
        var p = PropagationParity.java(o, tol, usual ? earth.getBodyFrame() : null, field);
        p.setOrbitParamsType(set);
        p.setPositionAngleType(PositionAngleType.MEAN);
        p.setAttitudeProvider(law);
        p.setInitialState(new SpacecraftState(o, law.getAttitude(o, o.getDate(), GCRF)).withMass(500));
        for (ForceModel f : forces) p.addForceModel(f);
        return p;
    }

    static void run(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, int cases) {
        var kinds = new ParametersParity.Kinds("drag", "drag by spans of time", "empirical", "empirical by spans of time", "one coefficient in a sequence", "coefficients along time", "another name", "limits", "refused by both", "a name with a whole second", "columns in another order by UTF-8",
            "accelerations where there is no coefficient", "propagations that fail in both", "backwards", "with a name of several forces", "with other values once joined", "with central attraction", "with the change of the density by formulas");
        Counts counts = new Counts();
        long[] seeds = Seeds.random(90).longs(cases).toArray();
        IntStream.range(0, cases).parallel().filter(i -> ONE < 0 || i == ONE).forEach(i -> {
            var own = new ParametersParity.Kinds();
            SplittableRandom r = Seeds.random(seeds[i]);
            AbsoluteDate start = DATE.shiftedBy(r.nextDouble() * 1e6);
            CartesianOrbit o = PropagationParity.orbit(r, start, field.getMu());
            double length = (i % 2 == 0 ? -1 : 1) * uniform(r, 1000, 2e4);
            AbsoluteDate end = start.shiftedBy(length);
            Drawn drawn = new Drawn(r, new Around(o, start, length), own);
            List<Model<Force, ForceModel>> forces = new ArrayList<>();
            for (int n = 1 + r.nextInt(3); n > 0; n--) forces.add(drawn.force());
            AttitudeProvider drawnLaw = law(r);
            boolean[] still = {false};
            AttitudeProvider law = new Calm(drawnLaw, () -> still[0] = true);
            boolean usual = r.nextInt(4) == 0;
            List<ForceModel> java = forces.stream().map(Model::java).toList();
            More more = More.of(RustManeuvers.Law.of(drawnLaw), forces.stream().map(Model::rust).toList());
            var set = List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.EQUINOCTIAL, OrbitParamsType.CIRCULAR, OrbitParamsType.KEPLERIAN).get(r.nextInt(4));
            var settings = settings(planets, usual ? gravity : null, field.getMu()).integrating(set, PositionAngleType.MEAN, false);
            String what = "     case " + i + ", " + java.stream().map(f -> f == null ? "refused" : f.getClass().getSimpleName()).toList();
            if (java.contains(null)) {
                boolean refused = false;
                try { RustForces.describe(ctx, settings, more); } catch (IllegalArgumentException e) { refused = true; }
                if (counts.add(0, refused ? 0 : 1, 1)) System.out.println(what + ": only Orekit refuses this");
                own.count("refused by both");
                synchronized (kinds) { kinds.add(own); }
                return;
            }
            // what the parameters are, and the accelerations with them, also at the dates of changes
            var before = RustForces.describe(ctx, settings, more);
            long[] want = drivers(java);
            if (counts.add(0, Arrays.equals(want, before.drivers()) ? 0 : 1, want.length)) System.out.println(what + ": parameters " + Arrays.toString(want) + " got " + Arrays.toString(before.drivers()));
            List<CartesianOrbit> orbits = IntStream.range(0, 40).mapToObj(k -> new CartesianOrbit(PropagationParity.orbit(r, start, field.getMu()).getPVCoordinates(), GCRF, drawn.date(), field.getMu())).toList();
            Vector3D[][] got = RustForces.accelerations(ctx, settings, more, orbits.stream().map(Orbit::getDate).toList(), orbits.stream().map(x -> values(x, 500)).toArray(double[][]::new));
            for (int k = 0; k < orbits.size(); k++) for (int j = 0; j < java.size(); j++) {
                var x = orbits.get(k);
                double[] a = acceleration(java.get(j), new SpacecraftState(x, new Attitude(x.getDate(), GCRF, law.getAttitudeRotation(x, x.getDate(), GCRF), Vector3D.ZERO, Vector3D.ZERO)).withMass(500)), b = got[k][j].toArray();
                own.count("accelerations where there is no coefficient", Double.isNaN(a[0]));
                if (counts.add(1, IntStream.range(0, 3).filter(c -> !MathParity.same(a[c], b[c])).count(), 3)) System.out.println(what + ": acceleration by " + j + " want " + Arrays.toString(a) + " got " + Arrays.toString(b));
            }

            // propagations, first without matrices, since asking for them changes the parameters
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(r.nextBoolean() ? 0.1 : 10).getTolerances(o, set, PositionAngleType.MEAN);
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), 500, tol, end, 0, 0, 0, 0);
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(end);
            double[][] alone = java(propagator(o, tol, usual, field, law, java, set), end, dates, null, null);
            var states = RustPropagation.run(ctx, settings.with(List.of(more)), List.of(job), dates);
            long wrong = 0;
            for (int k = 0; k <= SAMPLES; k++) for (int j = 0; j < 7; j++) if (!MathParity.same(alone[k][j], k == 0 ? states.last()[0][j] : states.sampled()[0][k - 1][j])) wrong++;
            if (counts.add(2, wrong, 7 * (SAMPLES + 1))) System.out.println(what + ": propagation over " + length + " s, want " + Arrays.toString(alone[0]) + " got " + Arrays.toString(states.last()[0]));

            var p = propagator(o, tol, usual, field, law, java, set);
            boolean central = r.nextInt(4) == 0;
            for (ForceModel f : p.getAllForceModels()) for (ParameterDriver d : f.getParametersDrivers()) if (d.getName().equals(CENTRAL)) d.setSelected(central);
            MatricesHarvester h = p.setupMatricesComputation("stm", null, null);
            List<String> names = h.getJacobiansColumnsNames();
            double[][] full = java(p, end, dates, h, names);
            var after = RustForces.describe(ctx, settings, more.joined());
            long[] joined = drivers(java);
            boolean same = Arrays.equals(joined, after.drivers()) && names.stream().filter(n -> !n.equals(CENTRAL)).toList().equals(after.names());
            if (counts.add(0, same ? 0 : 1, joined.length + names.size())) System.out.println(what + ": joined parameters " + names + " " + Arrays.toString(joined) + " got " + after.names() + " " + Arrays.toString(after.drivers()));
            if (!same) return;
            List<Parameter> parameters = names.stream().map(n -> n.equals(CENTRAL) ? Parameter.CENTRAL_ATTRACTION : after.columns().get(after.names().indexOf(n))).toList();
            var by = RustPartials.run(ctx, settings.with(List.of(more.joined())), List.of(job), dates, parameters);
            int size = 36 + 6 * names.size(), first = -1;
            long[] parts = new long[2];
            for (int k = 0; k <= SAMPLES; k++) for (int j = 0; j < 7 + size; j++) {
                double x = j >= 7 ? by.tangents()[0][size * k + j - 7] : k == 0 ? by.states().last()[0][j] : by.states().sampled()[0][k - 1][j];
                if (j < 7 ? !MathParity.same(full[k][j], x) : ForcePartialsParity.differ(full[k][j], x)) { parts[j < 7 ? 0 : 1]++; if (first < 0) first = j; }
            }
            if (counts.add(3, parts[0], 7 * (SAMPLES + 1)) | counts.add(4, parts[1], size * (SAMPLES + 1L)))
                System.out.printf("%s: matrices over %.0f s in %s by %s, first %d: want %s got %s%n", what, length, set, names, first, Arrays.toString(full[0]), Arrays.toString(by.states().last()[0]) + Arrays.toString(Arrays.copyOf(by.tangents()[0], size)));
            own.count("propagations that fail in both", Double.isNaN(alone[0][0]) && Double.isNaN(states.last()[0][0]));
            own.count("backwards", length < 0);
            own.count("where Orekit finds no rate of the attitude (F75)", still[0]);
            own.count("a name with a whole second", java.stream().flatMap(f -> f.getParametersDrivers().stream()).anyMatch(d -> d.getName().endsWith(".000")));
            own.count("with central attraction", central);
            own.count("columns in another order by UTF-8", names.contains("\uff5e") && names.contains("\ud835\udefc"));
            own.count("with other values once joined", !Arrays.equals(want, joined));
            own.count("with the change of the density by formulas", Names.byFormulas(java, names, false));
            own.count("with a name of several forces", java.stream().mapToLong(f -> f.getParametersDrivers().size()).sum() > java.stream().flatMap(f -> f.getParametersDrivers().stream()).map(ParameterDriver::getName).distinct().count());
            synchronized (kinds) { kinds.add(own); }
        });
        String[] parts = {"parameters", "accelerations", "propagations", "propagations with matrices", "matrices and columns"};
        for (int k = 0; k < parts.length; k++) report(parts[k] + String.format(", %d satellites", cases), counts.bad[k], counts.all[k], "");
        boolean all = cases < 200 || ONE >= 0 || kinds.all();
        System.out.println((all ? "PASS" : "FAIL") + " kinds of cases: " + kinds);
        if (!all) failures++;
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        compare((ctx, planets, field, gravity) -> run(ctx, planets, field, gravity, cases));
    }
}
