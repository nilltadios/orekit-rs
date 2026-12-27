package org.orekit.rust;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.function.Consumer;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.data.DataContext;
import org.orekit.forces.ForceModel;
import org.orekit.forces.drag.*;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.forces.radiation.*;
import org.orekit.frames.FramesFactory;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.FreeMotionParity.Trip;
import org.orekit.rust.LocalFramesParity.Pair;
import org.orekit.rust.RustBodyFrames.Center;
import org.orekit.rust.RustFreeMotion.*;
import org.orekit.rust.RustThreeBody.Constraint;
import org.orekit.rust.ThreeBodyParity.Case;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

/** Multiple shooting in GCRF. The initial patches are drawn without asking either propagator, even for arcs that cannot be followed. */
final class EarthShooting {
    enum Model { FIELD, SUNLIGHT, HARRIS, NRLMSISE, SOLID, OCEAN, ALL }

    /** The same tide fields as in PartialsParity, without interpolation. */
    record Fields(PartialsParity.World w, RustEphemeris planets, RustGravity gravity, NormalizedSphericalHarmonicsProvider field,
                  NormalizedSphericalHarmonicsProvider solid, NormalizedSphericalHarmonicsProvider ocean, RustTides land, RustTides sea, RustTides both) {

        Trip trip(SplittableRandom r, Model model, AbsoluteDate start, AbsoluteDate end, PVCoordinates pv) {
            boolean all = model == Model.ALL, light = all || model == Model.SUNLIGHT;
            boolean msis = model == Model.NRLMSISE || all && r.nextBoolean(), drag = all || model == Model.HARRIS || msis;
            double mu = field.getMu(), precision = r.nextDouble(0.001, 0.1);
            var job = new RustPropagation.Job(start, pv, r.nextDouble(100, 2000), FreeMotionParity.tolerances(precision, precision * 0.001, 0), end,
                light ? r.nextDouble(1, 100) : 0, r.nextDouble(1, 2), drag ? r.nextDouble(1, 60) : 0, r.nextDouble(1, 4));
            List<Pull> pulls = all ? List.of(FreeManeuverParity.pull(Kind.ABSOLUTE, Center.EARTH), FreeManeuverParity.pull(Kind.THIRD, Center.SUN)) : List.of();
            List<ForceModel> more = new ArrayList<>();
            if (all || model == Model.FIELD) more.add(new HolmesFeatherstoneAttractionModel(w.exact.itrf, field));
            if (all) {
                more.add(new ThirdBodyAttraction(CelestialBodyFactory.getMoon()));
                more.add(new Relativity(mu));
            }
            if (light) more.add(new SolarRadiationPressure(CelestialBodyFactory.getSun(), w.earth, new IsotropicRadiationSingleCoefficient(job.area(), job.reflection())));
            if (drag) more.add(new DragForce(msis ? w.msis : w.harris, new IsotropicDragBuilder(job.dragArea()).addDragCoeff(job.dragCoefficient()).build()));
            if (all || model == Model.SOLID) more.add(new HolmesFeatherstoneAttractionModel(w.exact.itrf, solid));
            if (all || model == Model.OCEAN) more.add(new HolmesFeatherstoneAttractionModel(w.exact.itrf, ocean));
            var set = new RustPropagation.Settings(all || model == Model.FIELD ? gravity : null, planets, all ? Set.of(RustEphemeris.Body.MOON) : Set.of(), all, msis ? w.weather : null,
                4, mu, PartialsParity.RADIUS, PartialsParity.FLATTENING, 0.001, r.nextDouble(30, 500), false, 1, all ? both : model == Model.SOLID ? land : model == Model.OCEAN ? sea : null);
            return new Trip(new Pair(FramesFactory.getGCRF(), FreeMotionParity.GCRF), new Motion(FreeMotionParity.GCRF, Double.NaN, null, pulls), more, null, set, job);
        }
    }

    static Case compare(RustContext ctx, List<Trip> trips, Consumer<NumericalPropagator> prepare, List<Patch> patches, List<Constraint> fixed, List<Constraint> wanted,
                        double length, double time, double tolerance, int iterations) {
        List<Arc> arcs = trips.stream().map(t -> new Arc(t.set(), t.motion(), t.job())).toList();
        return FreeMotionParity.shooting(trips, prepare, patches, fixed, wanted, length, time, tolerance, iterations,
            () -> RustFreeMotion.shoot(ctx, arcs, patches, fixed, wanted, length, time, tolerance, iterations));
    }

    /** A straight line for a force on its own, a two-body orbit for all together. */
    static Case one(Fields f, SplittableRandom r, Model model, int i) {
        AbsoluteDate start = f.w.date.shiftedBy(1e6 * r.nextDouble());
        CartesianOrbit orbit = PropagationParity.orbit(r, start, f.field.getMu());
        PVCoordinates line = new PVCoordinates(orbit.getPosition(), orbit.getVelocity());
        double span = (i % 2 == 0 ? 1 : -1) * r.nextDouble(1, model == Model.ALL ? 5000 : 600);
        Trip t = f.trip(r, model, start, start.shiftedBy(span), line);
        int n = r.nextInt(1, 5);
        List<Patch> patches = new ArrayList<>();
        for (int k = 0; k <= n; k++) {
            double dt = span * k / n;
            PVCoordinates pv = model == Model.ALL ? orbit.shiftedBy(dt).getPVCoordinates() : line.shiftedBy(dt);
            Vector3D p = pv.getPosition().add(new Vector3D(r.nextDouble(100), ShapesParity.unit(r)));
            patches.add(new Patch(start.shiftedBy(dt), new PVCoordinates(p, pv.getVelocity()), r.nextDouble(50, 3000)));
        }
        return compare(f.w.ctx, Collections.nCopies(n, t), p -> { }, patches, List.of(), List.of(), 1e7, 1000, 1e-10, 4);
    }

    /** Above the sunlit side of the Earth, low enough for drag, with a burn across the join. */
    static Case low(Fields f, boolean forward) {
        AbsoluteDate start = f.w.date;
        double step = forward ? 40 : -40;
        var sun = CelestialBodyFactory.getSun().getPosition(start, FramesFactory.getGCRF()).normalize();
        var pv = new PVCoordinates(sun.scalarMultiply(6.65e6), sun.orthogonal().scalarMultiply(7750));
        var orbit = new CartesianOrbit(pv, FramesFactory.getGCRF(), start, f.field.getMu());
        Trip t = f.trip(Seeds.random(forward ? 751 : 752), Model.ALL, start, start.shiftedBy(2 * step), pv);
        var law = new org.orekit.attitudes.FrameAlignedProvider(t.frame().orekit());
        var engine = FreeManeuverParity.engine(start.shiftedBy(forward ? 20 : -60), 40, 12, 300, Vector3D.PLUS_I, null, law, t.frame(),
            org.orekit.forces.maneuvers.Control3DVectorCostType.TWO_NORM);
        var forces = new ArrayList<>(t.others());
        forces.add(new LenseThirringRelativity(f.field.getMu(), f.w.exact.itrf));
        forces.add(engine.burn());
        var more = RustForces.More.of(List.of(RustForces.Force.lenseThirring(f.field.getMu())));
        Trip arc = new Trip(t.frame(), t.motion().with(FreeMotionParity.GCRF, List.of(engine.rust())), forces, null, t.set().with(List.of(more)), t.job());
        List<Patch> patches = new ArrayList<>();
        for (int k = 0; k <= 2; k++) patches.add(new Patch(start.shiftedBy(k * step), orbit.shiftedBy(k * step).getPVCoordinates(), 400 + 70 * k));
        return compare(f.w.ctx, List.of(arc, arc), p -> { }, patches, List.of(), List.of(), 1e7, 1000, 0, 1);
    }

    /** The almost radial motion has a well-defined rotation. Finding its rate can fail when the transverse velocity becomes very small (F75). */
    static Case radial(Fields f, int i) {
        AbsoluteDate start = f.w.date.shiftedBy(1000 * i), end = start.shiftedBy(i % 2 == 0 ? 10.0 : -10.0);
        var pv = new PVCoordinates(new Vector3D(7e6, 0, 0), new Vector3D(5000, Math.pow(10, -i), 0));
        Trip t = f.trip(Seeds.random(381L + i), Model.FIELD, start, end, pv);
        var law = new org.orekit.attitudes.BodyCenterPointing(t.frame().orekit(), f.w.earth);
        var more = RustForces.More.of(RustManeuvers.Law.of(law), List.of());
        Trip arc = new Trip(t.frame(), t.motion(), t.others(), t.system(), t.set().with(List.of(more)), t.job());
        return compare(f.w.ctx, List.of(arc), p -> p.setAttitudeProvider(law), List.of(new Patch(start, pv, 200), new Patch(end, pv, 200)), List.of(), List.of(), 1e7, 1000, 1e-10, 1);
    }

    /** An arc from a correction in FreePartialsParity. The interpolation of a rejected step goes deep underground (F290). */
    static Case entry(Fields f, int span) {
        AbsoluteDate start = f.w.date.shiftedBy(324822.13716518815), end = start.shiftedBy(span);
        var pv = new PVCoordinates(new Vector3D(-271142.05329483724, -1134696.719121638, -6911136.767253507),
                                   new Vector3D(-4997.671080571237, 6454.7441660156455, 2564.14756939316));
        var job = new RustPropagation.Job(start, pv, 1000, FreeMotionParity.tolerances(0.1, 1e-4, 0), end, 0, 0, 1.0898444102525318, 2.2);
        var set = new RustPropagation.Settings(f.gravity, f.planets, Set.of(), false, f.w.weather, 4, f.field.getMu(), PartialsParity.RADIUS, PartialsParity.FLATTENING, 0.001, 1000, false, 1);
        var pulls = List.of(FreeManeuverParity.pull(Kind.RELATIVE, Center.EARTH), FreeManeuverParity.pull(Kind.THIRD, Center.SUN));
        var motion = new Motion(FreeMotionParity.GCRF, Double.NaN, null, pulls);
        Trip t = new Trip(new Pair(FramesFactory.getGCRF(), FreeMotionParity.GCRF), motion, List.of(new HolmesFeatherstoneAttractionModel(f.w.exact.itrf, f.field),
            new DragForce(f.w.msis, new IsotropicDragBuilder(job.dragArea()).addDragCoeff(job.dragCoefficient()).build())), null, set, job);
        return compare(f.w.ctx, List.of(t), p -> { }, List.of(new Patch(start, pv, 1000), new Patch(end, pv, 1000)), List.of(), List.of(), 1e7, 1000, 0, 1);
    }

    /** Each arc has its own force, coefficients, tolerances and steps. Some searches must return their last correction, even when it is far from a solution. */
    static Case changing(Fields f, SplittableRandom r, int i) {
        int n = i % 23 == 9 ? 10 : r.nextInt(2, 6);
        AbsoluteDate start = f.w.date.shiftedBy(1e6 * r.nextDouble());
        CartesianOrbit orbit = PropagationParity.orbit(r, start, f.field.getMu());
        List<Trip> trips = new ArrayList<>();
        List<Patch> patches = new ArrayList<>();
        List<Constraint> fixed = new ArrayList<>(), wanted = new ArrayList<>();
        double dt = 0;
        for (int k = 0; k <= n; k++) {
            AbsoluteDate date = start.shiftedBy(dt);
            PVCoordinates pv = orbit.shiftedBy(dt).getPVCoordinates();
            Vector3D p = pv.getPosition().add(new Vector3D(r.nextDouble(300), ShapesParity.unit(r)));
            patches.add(new Patch(date, new PVCoordinates(p, pv.getVelocity()), r.nextDouble(50, 3000)));
            if (k == n) break;
            dt += (i % 2 == 0 ? 1 : -1) * r.nextDouble(1, 120);
            Model model = Model.values()[(i + k) % Model.values().length];
            trips.add(f.trip(r, model, date, start.shiftedBy(dt), pv));
        }
        fixed.add(new Constraint(i % 3 == 0 ? 0 : n, -1, 0));
        if (i % 3 == 1) for (int k = 0; k < n; k++) fixed.add(new Constraint(k, -1, 0));
        if (i % 4 != 0) fixed.add(new Constraint(r.nextInt(n + 1), r.nextInt(6), 0));
        if (i % 4 == 2) fixed.add(new Constraint(0, 3, 0));
        int patch = r.nextInt(n + 1), component = r.nextInt(6);
        double value = ThreeBodyParity.flat(patches.get(patch).pv())[component];
        wanted.add(new Constraint(patch, component, value + r.nextDouble()));
        if (i % 5 == 0) wanted.add(new Constraint(patch, component, value - 0.1));
        // A zero tolerance makes every iteration count. A large one returns the original patches with their original masses.
        double tolerance = switch (i % 8) { case 0, 1, 2 -> 0; case 3 -> 1e6; default -> 1e-10; };
        int iterations = switch (i % 8) { case 0 -> 0; case 1 -> 1; case 2 -> 2; default -> 4; };
        return limited(i, f.w.ctx, trips, p -> { }, patches, fixed, wanted, r.nextDouble(1e6, 1e8), r.nextDouble(100, 1e4), tolerance, iterations);
    }

    /** A correction can turn a minute into thousands of years. Compare every patch at the last complete correction in that case. */
    static Case limited(int i, RustContext ctx, List<Trip> trips, Consumer<NumericalPropagator> prepare, List<Patch> patches, List<Constraint> fixed, List<Constraint> wanted,
                        double length, double time, double tolerance, int iterations) {
        List<FreePartialsParity.Limit> limits = new ArrayList<>();
        try {
            return compare(ctx, trips, p -> {
                prepare.accept(p);
                var limit = new FreePartialsParity.Limit(5000);
                limits.add(limit);
                p.getMultiplexer().add(limit);
            }, patches, fixed, wanted, length, time, tolerance, iterations);
        } catch (IllegalStateException e) {
            if (!(e.getCause() instanceof FreeMotionParity.Slow)) throw e;
            int completed = limits.getFirst().starts - 1;
            if (completed <= 0 || completed >= iterations) throw new IllegalStateException("unexpected propagation limit in case " + i, e);
            Case c = compare(ctx, trips, prepare, patches, fixed, wanted, length, time, tolerance, completed);
            System.out.println("     case " + i + " compared after " + completed + " corrections, the next arc exceeds the propagation limits");
            return c;
        }
    }

    /** The second arc starts below the Harris-Priester table or inside the shadowing body. */
    static Case refused(Fields f, SplittableRandom r, int i) {
        double step = (i % 2 == 0 ? 1 : -1) * r.nextDouble(10, 60);
        List<Trip> trips = new ArrayList<>();
        List<Patch> patches = new ArrayList<>();
        AbsoluteDate start = f.w.date.shiftedBy(1e6 * r.nextDouble());
        for (int k = 0; k <= 2; k++) {
            AbsoluteDate date = start.shiftedBy(k * step);
            double radius = k != 1 ? 7e6 : i % 4 < 2 ? 6.42e6 : 6e6;
            PVCoordinates pv = new PVCoordinates(new Vector3D(radius, ShapesParity.unit(r)), new Vector3D(7600, ShapesParity.unit(r)));
            patches.add(new Patch(date, pv, 800));
            if (k < 2) trips.add(f.trip(r, k == 0 ? Model.FIELD : i % 4 < 2 ? Model.HARRIS : Model.SUNLIGHT, date, date.shiftedBy(step), pv));
        }
        Case c = compare(f.w.ctx, trips, p -> { }, patches, List.of(), List.of(), 1e7, 1000, 1e-10, 1);
        if (c.orekit().length != 1) throw new IllegalStateException("expected Orekit to refuse the second arc");
        return c;
    }

    static void run(PartialsParity.World w, RustEphemeris planets, RustGravity g, NormalizedSphericalHarmonicsProvider field, RustTides solid, int n) throws Exception {
        double ae = field.getAe(), mu = field.getMu();
        var land = new RustTides.Solid(true, true);
        var sea = new RustTides.Ocean(w.oceanFile, 10, 8, true);
        try (var ocean = new RustTides(ae, mu, null, sea); var both = new RustTides(ae, mu, land, sea)) {
            var fields = new Fields(w, planets, g, field, w.exact.solid(ae, mu, land), w.exact.ocean(ae, mu, 10, 8, true, DataContext.getDefault().getGravityFields()), solid, ocean, both);
            List<Case> radial = new ArrayList<>();
            for (int i = 0; i < 12; i++) radial.add(radial(fields, i));
            ThreeBodyParity.compare("multiple shooting, almost radial motion", radial);
            ThreeBodyParity.compare("multiple shooting, low sunlit arcs with thrust", List.of(low(fields, true), low(fields, false)));
            List<Callable<Case>> failures = new ArrayList<>(), changed = new ArrayList<>();
            for (int i = 0; i < 4 + n / 4; i++) {
                int k = i;
                failures.add(() -> refused(fields, Seeds.random(8009L * k + 8), k));
            }
            for (int i = 0; i < 8 + 4 * n; i++) {
                int k = i;
                changed.add(() -> changing(fields, Seeds.random(8009L * k + 9), k));
            }
            ThreeBodyParity.compare("multiple shooting, second arc below the atmosphere or inside Earth", FreeMotionParity.run(failures));
            ThreeBodyParity.compare("multiple shooting, different forces on successive arcs", FreeMotionParity.run(changed));
            List<Case> entries = new ArrayList<>();
            for (int span = 198; span <= 210; span++) entries.add(entry(fields, span));
            ThreeBodyParity.compare("multiple shooting, re-entry with NRLMSISE-00", entries);
            if (n == 0) { report(); return; }
            for (Model model : Model.values()) {
                List<Callable<Case>> cases = new ArrayList<>();
                for (int i = 0; i < n; i++) {
                    int k = i;
                    cases.add(() -> one(fields, Seeds.random(5_000_003L * k + 61 + model.ordinal()), model, k));
                }
                ThreeBodyParity.compare("multiple shooting near the Earth, " + model, FreeMotionParity.run(cases));
            }
        }
        report();
    }

    static void report() {
        System.out.println("     steps with an infinite force that Orekit alone would not get over (F290): " + ForceEstimationParity.Steady.saved.sum());
    }
}
