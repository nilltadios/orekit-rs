package org.orekit.rust;

import java.util.*;
import java.util.function.Supplier;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.rust.AttitudeParity.*;
import org.orekit.rust.EstimationParity.Case;
import org.orekit.rust.RustAttitudes.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;

/** Times what the other programs leave out, on one thread: attitudes, and orbits determined from measurements by least squares and by filters. Both use the exact frame of the Earth. */
public final class RestBench {
    private static void show(String what, String unit, double scale, TleBench.Job java, TleBench.Job rust) throws Throwable {
        double[] t = TleBench.inTurn(() -> PiecesBench.seconds(java), () -> PiecesBench.seconds(rust));
        System.out.printf("%s, 1 thread: Orekit %.3f, Rust %.3f %s, %.1fx%n", what, t[0] * scale, t[1] * scale, unit, t[0] / t[1]);
    }

    private static void attitudes(RustContext ctx, AbsoluteDate date) throws Throwable {
        int n = 400;
        Frame gcrf = AttitudeParity.GCRF;
        var earth = new OneAxisEllipsoid(AttitudeParity.RADIUS, AttitudeParity.FLATTENING, AttitudeParity.itrf = new Frame(gcrf, new ExactEarth(false), "exact ITRF"));
        CelestialBody sun = CelestialBodyFactory.getSun();
        var r = new SplittableRandom(5);
        List<TimeStampedPVCoordinates> states = new ArrayList<>(), bodies = new ArrayList<>();
        List<AbsoluteDate> dates = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            states.add(AttitudeParity.state(r, i, date, false));
            dates.add(states.get(i).getDate());
            bodies.add(sun.getPVCoordinates(dates.get(i), gcrf));
        }
        var offset = AttitudeParity.offset(LOFType.LVLH_CCSDS, r);
        var nadir = new NadirPointing(gcrf, earth);
        var laws = new LinkedHashMap<String, Both>();
        laws.put("local orbital frame", new Both(Law.local(LOFType.LVLH_CCSDS, offset.getOffset()), offset));
        laws.put("towards the centre of the Earth", new Both(Law.towards(Target.CENTRE), new BodyCenterPointing(gcrf, earth)));
        laws.put("towards the nadir", new Both(Law.towards(Target.NADIR), nadir));
        laws.put("yaw compensation towards the nadir", new Both(Law.compensated(Target.NADIR), new YawCompensation(gcrf, nadir)));
        laws.put("yaw steering towards the nadir, with the Sun given to Rust", new Both(Law.steered(Target.NADIR, Vector3D.PLUS_I), new YawSteering(gcrf, nadir, sun, Vector3D.PLUS_I)));
        for (var law : laws.entrySet()) show("attitude, " + law.getKey(), "us", 1e6 / n,
            () -> { for (int i = 0; i < n; i++) law.getValue().java().getAttitude(new Known(states.get(i)), dates.get(i), gcrf).getOrientation(); },
            () -> RustAttitudes.attitudes(ctx, law.getValue().rust(), AttitudeParity.RADIUS, AttitudeParity.FLATTENING, dates, states, bodies));
    }

    private static void fits(RustContext ctx, AbsoluteDate start) throws Throwable {
        var earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, new Frame(AttitudeParity.GCRF, new ExactEarth(false), "exact ITRF"));
        CorrectionParity.open(ctx, earth, start);
        Moving.open(Setup.orekitData(), earth, start.shiftedBy(-10 * 86400), start.shiftedBy(30 * 86400));
        for (int degree : new int[] {0, 12}) {
            var field = degree == 0 ? null : GravityFieldFactory.getConstantNormalizedProvider(degree, degree, start);
            double mu = degree == 0 ? 3.986004418e14 : field.getMu();
            String name = degree == 0 ? "two-body" : "gravity 12x12";
            try (RustGravity g = degree == 0 ? null : new RustGravity(field, start)) {
                var settings = new RustPropagation.Settings(g, null, Set.of(), false, null, 4, mu, Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 300, false, 1);
                var r = new SplittableRandom(7);
                List<Case> cases = new ArrayList<>();
                Supplier<List<ForceModel>> forces = () -> EstimationParity.forces(name, earth, field, mu, 0, 0);
                while (cases.size() < 2) try { cases.add(EstimationParity.make(r, cases.size(), start, mu, earth, forces.get(), 0)); } catch (OrekitException e) { }
                show("least squares, " + name, "ms per fit", 1e3 / cases.size(), () -> { for (Case c : cases) EstimationParity.orekit(c, forces.get()); }, () -> { for (Case c : cases) EstimationParity.rust(ctx, settings, c, 0); });
                for (boolean unscented : new boolean[] {false, true}) show((unscented ? "unscented" : "extended") + " filter with smoother, " + name, "ms per run", 1e3 / cases.size(),
                    () -> { for (Case c : cases) EstimationParity.orekitFilter(c, forces.get(), unscented); },
                    () -> { for (Case c : cases) {
                        var seen = c.rust().subList(0, c.filtered(unscented));
                        var job = EstimationParity.job(settings, c, 0);
                        var model = EstimationParity.model(settings, c);
                        if (c.growing() == null) RustEstimation.smooth(ctx, settings, job, model, seen, unscented ? c.spread() : null, c.covariance(), c.noise());
                        else RustEstimation.smooth(ctx, settings, job, model, seen, unscented ? c.spread() : null, c.covariance(), c.growing());
                    } });
            }
        }
    }

    public static void main(String[] args) throws Throwable {
        Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        try (RustContext ctx = new RustContext(Setup.orekitData())) {
            if (args.length == 0 || args[0].equals("attitudes")) attitudes(ctx, date);
            if (args.length == 0 || args[0].equals("fits")) fits(ctx, date);
        }
        System.exit(0);
    }
}
