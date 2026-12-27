package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.*;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.forces.*;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.forces.maneuvers.*;
import org.orekit.forces.maneuvers.propulsion.*;
import org.orekit.forces.maneuvers.trigger.DateBasedManeuverTriggers;
import org.orekit.forces.radiation.*;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.frames.Frame;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.rust.ForceParity.*;
import org.orekit.rust.ForcePartialsParity.Names;
import org.orekit.rust.RustEvents.Limit;
import org.orekit.rust.RustForces.More;
import org.orekit.rust.RustPartials.Parameter;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.DoubleArrayDictionary;
import org.orekit.utils.drivers.ParameterDriver;

import static org.orekit.rust.ForceParity.*;

/**
 * Compares state transition matrices with Orekit, bit for bit, where they include the mass, start from any matrix and any columns, and with derivatives by the dates and durations of
 * burns and by many parameters: for all kinds of forces, and burns wherever a search for their start or stop could go wrong.
 */
public final class BurnPartialsParity {
    private static final int SAMPLES = 8;
    private static int one = ONE;
    private static final String[] TIMINGS = {"_START", "_STOP", "_MEDIAN", "_DURATION"};

    /** Which of the four dates and durations of one burn to ask for: now and then those that Orekit refuses together. */
    private static final int[] SETS = {1, 2, 3, 4, 8, 12, 1, 2, 3, 4, 8, 12, 0, 0, 3, 12, 5, 11};

    private record Engine(RustManeuvers.Maneuver rust, Maneuver java) { }

    private static List<String> timing(SplittableRandom r, Names names, String burn, java.util.function.Function<Limit, Parameter> id) {
        int set = r.nextInt(12) == 0 ? SETS[r.nextInt(SETS.length)] : SETS[r.nextInt(16)];
        List<String> chosen = new ArrayList<>();
        for (int k = 0; k < 4; k++) if ((set >> k & 1) != 0) {
            names.ids.put(burn + TIMINGS[k], id.apply(Limit.values()[k]));
            chosen.add(burn + TIMINGS[k]);
        }
        return chosen;
    }

    private static String shape(AttitudeProvider law) { return law instanceof LofOffset l ? "in " + l.getLof() : law instanceof NadirPointing ? "down" : law instanceof GroundPointing ? "to the Earth" : "fixed"; }

    static void select(Collection<ForceModel> forces, List<String> chosen) {
        for (ForceModel f : forces) for (ParameterDriver d : f.getParametersDrivers()) if (chosen.contains(d.getName())) d.setSelected(true);
    }

    /** When a step starts and ends (s after the start of the propagation), as the integrator knows it. */
    private static double[] times(org.orekit.propagation.sampling.OrekitStepInterpolator steps) {
        try {
            var field = steps.getClass().getDeclaredField("mathInterpolator");
            field.setAccessible(true);
            var exact = (org.hipparchus.ode.sampling.ODEStateInterpolator) field.get(steps);
            return new double[] {exact.getPreviousState().getTime(), exact.getCurrentState().getTime()};
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** Numbers of the size that derivatives of variables have: rows and columns of positions, or of a semi-major axis, and of the others. */
    private static double entry(SplittableRandom r) { return r.nextInt(12) == 0 ? 0 : (r.nextDouble() - 0.5) * Math.pow(10, r.nextInt(-3, 4)); }

    private static void propagation(RustContext ctx, RustEphemeris planets, NormalizedSphericalHarmonicsProvider field, RustGravity gravity, OrbitParamsType set, PositionAngleType angle, int cases, long series) {
        long[] seeds = Seeds.random(700 + set.ordinal() + 10 * series).longs(cases).toArray();
        // values and differences of: states, matrices with and without the mass, parameters, dates of burns, last states without matrices
        long[] bad = new long[6], all = new long[6], how = new long[11];
        IntStream.range(0, cases).parallel().filter(i -> one < 0 || i == one).forEach(i -> {
            SplittableRandom r = new SplittableRandom(seeds[i]);
            AbsoluteDate start = DATE.shiftedBy(r.nextDouble() * 1e6);
            CartesianOrbit o = PropagationParity.orbit(r, start, field.getMu());
            double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 4 < 2 ? 0.01 : 10).getTolerances(o, set, angle);
            double length = r.nextInt(30) == 0 ? 0 : (i % 3 == 0 ? -1 : 1) * uniform(r, 1000, 2e4), startMass = uniform(r, 100, 2000);
            AbsoluteDate end = start.shiftedBy(length);
            Around around = new Around(o, start, length == 0 ? 5000 : length);
            boolean mass = i % 2 == 0, many = i % 8 < 2, usual = r.nextInt(3) == 0, files = !usual || r.nextBoolean();
            AttitudeProvider law = law(r);
            List<Both> forces = new ArrayList<>();
            var job = new RustPropagation.Job(start, o.getPVCoordinates(), startMass, tol, end, usual ? 1 + 20 * r.nextDouble() : 0, 1.3, usual ? 1 + 5 * r.nextDouble() : 0, 2.2);

            var p = PropagationParity.java(o, tol, usual ? earth.getBodyFrame() : null, field, usual ? PropagationParity.extra(field.getMu()) : new ForceModel[0]);
            p.setOrbitParamsType(set);
            p.setPositionAngleType(angle);
            p.setAttitudeProvider(law);
            // Orekit converts derivatives by the type of the orbit that it returns: without a step, that is the one given
            Orbit first = length == 0 ? set.convertType(o) : o;
            p.setInitialState(new SpacecraftState(first, law.getAttitude(first, start, GCRF)).withMass(startMass));
            if (usual) {
                p.addForceModel(new SolarRadiationPressure(sun, earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
                p.addForceModel(new DragForce(files ? new NRLMSISE00(weather, sun, earth) : new HarrisPriester(sun, earth), new IsotropicDragBuilder(job.dragArea()).addDragCoeff(job.dragCoefficient()).build()));
            }
            Names names = new Names();
            for (ForceModel f : p.getAllForceModels()) names.add(-1, f);
            List<String> timed = new ArrayList<>(), kinds = new ArrayList<>();
            for (int n = i % 4 == 3 ? 1 + r.nextInt(2) : r.nextInt(many ? 4 : 2); n > 0; n--) {
                String kind = ForcePartialsParity.KNOWN.get(r.nextInt(ForcePartialsParity.KNOWN.size()));
                if (!files && kind.startsWith("drag")) continue;
                Both both = kind.endsWith("events") && r.nextBoolean() ? Met.draw(r, around).engine() : ForceParity.draw(kind, r, around);
                if (r.nextInt(4) == 0) {
                    String name = "engine " + n;
                    AbsoluteDate[] s = ManeuverParity.span(ManeuverParity.PLACES[r.nextInt(ManeuverParity.PLACES.length)], r, start, length, null);
                    AbsoluteDate from = s[0].isBefore(s[1]) ? s[0] : s[1], to = s[0].isBefore(s[1]) ? s[1] : s[0];
                    var interval = RustEvents.Driven.of(from, from.shiftedBy(to.durationFrom(from))).now().detector();
                    Pushing thrust = thrust(r);
                    AttitudeProvider own = r.nextBoolean() ? null : law(r);
                    kind = "engine by dates" + (own == null ? "" : " " + shape(own));
                    both = new Both(RustForces.Force.engine(RustForces.Trigger.during(interval), thrust.rust(), own == null ? null : RustManeuvers.Law.of(own)),
                        new Maneuver(own, new DateBasedManeuverTriggers(name, from, to.durationFrom(from)), thrust.java()));
                    if (!names.fits(both.java())) continue;
                    int number = forces.size();
                    timed.addAll(timing(r, names, name, limit -> Parameter.timingOf(number, limit)));
                }
                if (!names.fits(both.java())) continue;
                names.add(forces.size(), both.java());
                p.addForceModel(both.java());
                forces.add(both);
                kinds.add(kind);
            }
            List<Engine> burns = new ArrayList<>();
            List<AbsoluteDate> edges = new ArrayList<>();
            AbsoluteDate latest = null;
            for (int k = 0, n = i % 4 == 3 ? 0 : 1 + r.nextInt(3); k < n; k++) {
                String place = r.nextInt(3) == 0 ? "inside" : ManeuverParity.PLACES[r.nextInt(ManeuverParity.PLACES.length)], name = "burn " + k;
                AbsoluteDate[] s = ManeuverParity.span(place, r, start, length, latest);
                latest = s[1];
                AbsoluteDate from = s[0].isBeforeOrEqualTo(s[1]) ? s[0] : s[1], to = from == s[0] ? s[1] : s[0];
                double duration = to.durationFrom(from), thrust = r.nextInt(20) == 0 ? 0 : Math.pow(10, 4 * r.nextDouble() - 1.5), isp = 200 + 3000 * r.nextDouble();
                if (place.equals("negative duration")) { from = to; duration = -duration; }
                Vector3D direction = ManeuverParity.vector(r);
                AttitudeProvider override = ManeuverParity.override(r, ground, GCRF);
                var cost = r.nextInt(3) > 0 ? Control3DVectorCostType.TWO_NORM : Control3DVectorCostType.values()[r.nextInt(4)];
                var rust = RustManeuvers.Maneuver.burn(from, duration, thrust, isp, direction, RustManeuvers.Law.of(override == null ? law : override), cost);
                var java = new Maneuver(override, new DateBasedManeuverTriggers(name, from, duration), new BasicConstantThrustPropulsionModel(thrust, isp, direction, cost, name));
                burns.add(new Engine(override == null ? rust.inOwnAttitude() : rust, java));
                edges.addAll(List.of(from, from.shiftedBy(duration)));
                names.add(java.getPropulsionModel().getParametersDrivers().get(0), Parameter.thrust(k));
                int number = k;
                p.addForceModel(java);
                kinds.add("burn " + place + (override == null ? "" : " " + shape(override)));
                timed.addAll(timing(r, names, name, limit -> Parameter.timing(number, limit)));
            }
            List<AbsoluteDate> dates = new ArrayList<>(r.doubles(SAMPLES - 1).sorted().mapToObj(x -> start.shiftedBy(x * length)).toList());
            dates.add(end);
            int next = 0;
            for (AbsoluteDate d : edges) if (next < SAMPLES - 2 && d.durationFrom(start) * length > 0 && end.durationFrom(d) * length > 0) dates.set(next++, d);
            dates.sort(length > 0 ? Comparator.naturalOrder() : Comparator.reverseOrder());

            names.ids.keySet().removeAll(timed);
            List<String> chosen = names.choose(r, many ? 60 : r.nextInt(6));
            for (String t : timed) chosen.add(r.nextInt(chosen.size() + 1), t);
            for (Engine e : burns) for (ParameterDriver d : e.java.getParametersDrivers()) if (timed.contains(d.getName()))
                names.ids.put(d.getName(), Parameter.timing(burns.indexOf(e), Limit.valueOf(d.getName().substring(d.getName().lastIndexOf('_') + 1))));
            for (int k = 0; k < forces.size(); k++) if (forces.get(k).java() instanceof Maneuver m && m.getManeuverTriggers() instanceof DateBasedManeuverTriggers)
                for (ParameterDriver d : m.getManeuverTriggers().getParametersDrivers()) names.ids.put(d.getName(), Parameter.timingOf(k, Limit.valueOf(d.getName().substring(d.getName().lastIndexOf('_') + 1))));

            int dim = mass ? 7 : 6, size = dim * (dim + chosen.size());
            double[] matrix = null, columns = null;
            // without a matrix Orekit takes one without the mass
            if (mass || r.nextInt(3) > 0) {
                boolean any = r.nextBoolean();
                matrix = new double[dim * dim];
                for (int j = 0; j < matrix.length; j++) matrix[j] = any ? entry(r) : j % (dim + 1) == 0 ? 1 : 0;
            }
            if (r.nextInt(3) == 0) columns = r.doubles(dim * chosen.size()).map(x -> x < 0.1 ? 0 : (x - 0.5) * 100).toArray();

            double[][] want = new double[SAMPLES + 1][];
            double[] at = dates.stream().mapToDouble(d -> d.durationFrom(start)).toArray();
            String reason = "";
            try {
                select(p.getAllForceModels(), chosen);
                RealMatrix from = null;
                if (matrix != null) { from = MatrixUtils.createRealMatrix(dim, dim); for (int j = 0; j < matrix.length; j++) from.setEntry(j / dim, j % dim, matrix[j]); }
                DoubleArrayDictionary given = null;
                if (columns != null) { given = new DoubleArrayDictionary(); for (int k = 0; k < chosen.size(); k++) given.put(chosen.get(k), Arrays.copyOfRange(columns, dim * k, dim * (k + 1))); }
                MatricesHarvester h = p.setupMatricesComputation("stm", from, given);
                java.util.function.Function<SpacecraftState, double[]> values = s -> {
                    double[] v = new double[7 + size];
                    System.arraycopy(ManeuverParity.result(s), 0, v, 0, 7);
                    RealMatrix m = h.getStateTransitionMatrix(s), by = chosen.isEmpty() ? null : h.getParametersJacobian(s);
                    if (m.getRowDimension() != dim) throw new IllegalStateException("matrix of another size");
                    for (int a = 0; a < dim; a++) {
                        for (int b = 0; b < dim; b++) v[7 + dim * a + b] = m.getEntry(a, b);
                        for (int k = 0; k < chosen.size(); k++) v[7 + dim * (dim + k) + a] = by.getEntry(a, h.getJacobiansColumnsNames().indexOf(chosen.get(k)));
                    }
                    return v;
                };
                // not from an ephemeris, which has wrong derivatives by the dates of burns (F344 in docs/UPSTREAM-FINDINGS.md); where steps meet, what counts is the state after an event
                p.getMultiplexer().add(steps -> {
                    // dates are rounded to attoseconds, which is too much for a burn that ends when the propagation starts
                    double[] times = times(steps);
                    for (int k = 0; k < SAMPLES; k++) if ((at[k] - times[0]) * length >= 0 && (times[1] - at[k]) * length >= 0) want[k + 1] = values.apply(steps.getInterpolatedState(dates.get(k)));
                });
                SpacecraftState last = p.propagate(end);
                want[0] = values.apply(last);
                if (length == 0) {
                    // the very orbit that was given, and Rust was given the position and velocity that it was made from
                    if (last.getOrbit() != first) throw new IllegalStateException("another orbit without a step");
                    System.arraycopy(PropagationParity.values(o.getPVCoordinates()), 0, want[0], 0, 6);
                }
            } catch (OrekitException | OrekitIllegalArgumentException | OrekitInternalError | MathRuntimeException e) {
                if (one >= 0) e.printStackTrace(System.out);
                // where a law has no turning rate the port goes on (F75)
                if (Arrays.stream((e.getCause() == null ? e : e.getCause()).getStackTrace()).anyMatch(s -> s.getMethodName().equals("inverseCrossProducts"))) { synchronized (bad) { how[9]++; } return; }
                reason = " (" + e.getMessage() + ")";
                for (int k = 0; k <= SAMPLES; k++) want[k] = ElementsParity.nan(7 + size);
            }
            var settings = new RustPropagation.Settings(usual ? gravity : null, planets, usual ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), usual, files ? rustWeather : null, 4, field.getMu(),
                RADIUS, FLATTENING, 0.001, 1000, false, 1).integrating(set, angle, false).with(List.of(More.of(RustManeuvers.Law.of(law), forces.stream().map(Both::rust).toList())));
            boolean lost = Arrays.stream(want).anyMatch(row -> row != null && ForcePartialsParity.lost(row));
            final RustPartials.Later got;
            try { got = RustPartials.runFrom(ctx, settings, List.of(job), List.of(burns.stream().map(Engine::rust).toList()), dates, chosen.stream().map(names.ids::get).toList(),
                new RustPartials.Start(mass, matrix == null ? null : new double[][] {matrix}, columns == null ? null : new double[][] {columns})); } catch (IllegalArgumentException e) {
                // some fail in Orekit before it can lose anything: the comparison has no files for engines that look at the magnetic field
                if (e.getMessage().equals(RustPropagation.NO_DERIVATIVES) && (lost || Double.isNaN(want[0][0]))) { synchronized (bad) { how[lost ? 10 : 0]++; } return; }
                throw new IllegalStateException("case " + i + " " + kinds + " " + chosen + " " + law.getClass() + forces.stream().map(Both::name).toList(), e); }
            if (lost) throw new IllegalStateException("case " + i + " " + kinds + ": Orekit loses the derivatives, and the port does not say so");
            long[] wrong = new long[6], count = new long[6];
            int wrongest = -1;
            long moved = 0;
            // without time to pass Orekit takes no step that could have samples
            for (int k = 0; k <= SAMPLES && (length != 0 || k == 0 || want[k] != null); k++) for (int j = 0; j < 7 + size; j++) {
                double value = j >= 7 ? got.tangents()[0][k][j - 7] : k == 0 ? got.states().last()[0][j] : got.states().sampled()[0][k - 1][j];
                boolean column = j >= 7 + dim * dim, date = column && timed.contains(chosen.get((j - 7) / dim - dim));
                int part = j < 7 ? 0 : date ? 4 : column ? 3 : mass ? 1 : 2;
                count[part]++;
                if (date && k == 0 && want[k][j] != 0 && !Double.isNaN(want[k][j])) moved++;
                if (PartialsParity.differ(want[k][j], value)) {
                    wrong[part]++;
                    if (wrongest < 0) wrongest = j;
                    if (one >= 0) System.out.printf("row %d column %d%s: want %s got %s%n", k, j, column ? " " + chosen.get((j - 7) / dim - dim) : "", want[k][j], value);
                }
            }
            // the states do not depend on whether there are matrices, unless Orekit refuses the parameters
            if (length != 0 && !reason.contains("inconsistent")) {
                double[] plain = RustManeuvers.run(ctx, settings, List.of(job), List.of(burns.stream().map(Engine::rust).toList()), List.of()).last()[0];
                for (int j = 0; j < 7; j++) {
                    count[5]++;
                    if (!PartialsParity.differ(want[0][j], plain[j])) continue;
                    wrong[5]++;
                    if (wrongest < 0) wrongest = j;
                    if (one >= 0) System.out.printf("without matrices, value %d: want %s got %s%n", j, want[0][j], plain[j]);
                }
            }
            synchronized (bad) {
                for (int k = 0; k < 6; k++) { bad[k] += wrong[k]; all[k] += count[k]; }
                if (Double.isNaN(want[0][0])) { if (reason.contains("INCONSISTENT") || reason.contains("inconsistent")) how[1]++; else how[0]++; }
                if (chosen.size() > 16) how[2]++;
                if (Names.byFormulas(p.getAllForceModels(), chosen, mass)) how[3]++;
                if (moved > 0) how[4]++;
                if (matrix != null || columns != null) how[5]++;
                if (!timed.isEmpty()) how[7]++;
                if (length == 0) how[8]++;
                if (wrongest >= 0 && how[6]++ < Integer.getInteger("show", 4)) System.out.printf("     case %d, %s %s, %s: %.3f s%s%s, parameters %s, start %s %s: %s differ, first %d, got %s want %s%s%n", i, kinds, forces.stream().map(Both::name).toList(), shape(law), length,
                    usual ? ", usual forces" : "", mass ? ", mass" : "", chosen, matrix != null, columns != null, timed.stream().filter(t -> { int c = 7 + dim * (dim + chosen.indexOf(t)); return IntStream.range(0, SAMPLES + 1).anyMatch(k -> want[k] != null && IntStream.range(c, c + dim).anyMatch(j -> PartialsParity.differ(want[k][j], got.tangents()[0][k][j - 7]))); }).toList() + Arrays.toString(wrong), wrongest, got.states().last()[0][0], want[0][0], reason);
            }
        });
        String[] what = {"states", "matrices with the mass", "matrices without", "parameters", "dates and durations of burns", "last states of propagations without matrices"};
        for (int k = 0; k < 6; k++) report(String.format("%s in %s with %s angle, %d satellites", what[k], set, angle, cases), bad[k], all[k],
            k > 0 ? "" : String.format(" (%d fail in Orekit, %d more for the turning of a law, %d for dates that it refuses together, %d refused since Orekit loses the derivatives, %d with more than 16 parameters, %d with the change of the density by formulas, %d start from other derivatives, %d end where they start; %d of %d have derivatives by dates that are not zero)",
                how[0], how[9], how[1], how[10], how[2], how[3], how[5], how[8], how[4], how[7]));
    }

    public static void main(String[] args) throws Exception {
        // arguments: number of satellites, number of the random series, and perhaps the only satellite to run
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 200;
        long series = args.length > 1 ? Long.parseLong(args[1]) : 0;
        if (args.length > 2) one = Integer.parseInt(args[2]);
        compare((ctx, planets, field, gravity) -> {
            // attitudes with their rates take the Earth from dates with derivatives, as in FreeManeuverParity
            ground = new OneAxisEllipsoid(RADIUS, FLATTENING, new Frame(GCRF, new ExactEarth(false, true), "exact ITRF"));
            propagation(ctx, planets, field, gravity, OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, cases, series);
            propagation(ctx, planets, field, gravity, OrbitParamsType.EQUINOCTIAL, PositionAngleType.ECCENTRIC, cases, series);
            propagation(ctx, planets, field, gravity, OrbitParamsType.CIRCULAR, PositionAngleType.MEAN, cases, series);
            propagation(ctx, planets, field, gravity, OrbitParamsType.KEPLERIAN, PositionAngleType.TRUE, cases, series);
        });
    }
}
