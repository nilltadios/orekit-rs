package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Compares gravity accelerations and whole numerical propagations with Orekit, bit for bit. */
public final class PropagationParity {
    static CartesianOrbit orbit(SplittableRandom r, AbsoluteDate date, double mu) {
        double perigee = 6.378e6 + 250e3 + r.nextDouble() * (r.nextInt(3) == 0 ? 3e7 : 1e6), e = r.nextInt(3) == 0 ? r.nextDouble() * 0.7 : r.nextDouble() * 0.01;
        return new CartesianOrbit(new KeplerianOrbit(perigee / (1 - e), e, r.nextDouble() * 3.1, r.nextDouble() * 6, r.nextDouble() * 6, r.nextDouble() * 6,
            PositionAngleType.MEAN, FramesFactory.getGCRF(), date, mu));
    }

    /** Orekit's own propagation; body is the Earth-fixed frame, or null for two-body motion. */
    static PVCoordinates java(CartesianOrbit o, double[][] tol, AbsoluteDate end, Frame body, NormalizedSphericalHarmonicsProvider field, ForceModel... more) {
        NumericalPropagator p = new NumericalPropagator(new DormandPrince853Integrator(0.001, 1000, tol[0], tol[1]));
        p.setOrbitParamsType(OrbitParamsType.CARTESIAN);
        if (body != null) p.addForceModel(new HolmesFeatherstoneAttractionModel(body, field));
        for (ForceModel m : more) p.addForceModel(m);
        p.setInitialState(new SpacecraftState(o).withMass(500));
        return p.propagate(end).getPVCoordinates();
    }

    static ForceModel[] extra(double mu) {
        return new ForceModel[] {new ThirdBodyAttraction(CelestialBodyFactory.getMoon()), new ThirdBodyAttraction(CelestialBodyFactory.getSun()), new Relativity(mu)};
    }

    public static void main(String[] args) throws Throwable {
        int sats = args.length > 0 ? Integer.parseInt(args[0]) : 48, points = 4000;
        Path data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        long failures = 0;
        try (RustContext ctx = new RustContext(data); Arena arena = Arena.ofConfined()) {
            for (int[] size : new int[][] {{2, 0}, {8, 8}, {20, 10}, {50, 50}, {120, 120}, {240, 240}}) {
                var field = GravityFieldFactory.getConstantNormalizedProvider(size[0], size[1], date);
                var model = new HolmesFeatherstoneAttractionModel(FramesFactory.getGCRF(), field);
                SplittableRandom r = new SplittableRandom(size[0]);
                MemorySegment p = arena.allocate(JAVA_DOUBLE, 3L * points), a = arena.allocate(JAVA_DOUBLE, 3L * points);
                for (int i = 0; i < points; i++) {
                    double lat = i % 5 == 0 ? Math.PI / 2 - r.nextDouble() * 1e-3 : r.nextDouble() * Math.PI - Math.PI / 2;
                    double[] v = new Vector3D(6.4e6 + r.nextDouble() * (i % 3 == 0 ? 4e7 : 2e6), new Vector3D(r.nextDouble() * 6.28, lat)).toArray();
                    for (int j = 0; j < 3; j++) p.setAtIndex(JAVA_DOUBLE, 3L * i + j, v[j]);
                }
                long bad = 0;
                try (RustGravity g = new RustGravity(field, date)) {
                    g.acceleration(points, p, a);
                    for (int i = 0; i < points; i++) {
                        double[] want = model.gradient(date, new Vector3D(p.getAtIndex(JAVA_DOUBLE, 3L * i), p.getAtIndex(JAVA_DOUBLE, 3L * i + 1), p.getAtIndex(JAVA_DOUBLE, 3L * i + 2)), field.getMu());
                        for (int j = 0; j < 3; j++) if (!MathParity.same(want[j], a.getAtIndex(JAVA_DOUBLE, 3L * i + j))) bad++;
                    }
                }
                failures += bad;
                System.out.printf("%-4s gravity %dx%d: %,d positions, %,d values differ%n", bad == 0 ? "PASS" : "FAIL", size[0], size[1], points, bad);
            }
            Frame body = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
            for (int degree : new int[] {0, 8, 36, 12}) {
                boolean more = degree == 12; // also Moon, Sun and relativity
                var field = degree == 0 ? null : GravityFieldFactory.getConstantNormalizedProvider(degree, degree, date);
                double mu = degree == 0 ? 3.986004418e14 : field.getMu();
                SplittableRandom r = new SplittableRandom(degree);
                List<RustGravity.Job> jobs = new ArrayList<>();
                List<CartesianOrbit> orbits = new ArrayList<>();
                for (int i = 0; i < sats; i++) {
                    CartesianOrbit o = orbit(r, date.shiftedBy(r.nextDouble() * 1e6), mu);
                    double[][] tol = ToleranceProvider.getDefaultToleranceProvider(i % 2 == 0 ? 0.01 : 10).getTolerances(o, OrbitParamsType.CARTESIAN);
                    double days = (i % 3 == 0 ? -1 : 1) * r.nextDouble() * (degree == 0 ? 5 : 1);
                    orbits.add(o);
                    jobs.add(new RustGravity.Job(o.getDate(), o.getPVCoordinates(), 500, tol, o.getDate().shiftedBy(days * 86400)));
                }
                PVCoordinates[] want = new PVCoordinates[sats];
                IntStream.range(0, sats).parallel().forEach(i -> want[i] = java(orbits.get(i), jobs.get(i).tolerances(), jobs.get(i).end(), degree == 0 ? null : body, field, more ? extra(mu) : new ForceModel[0]));
                RustGravity g = degree == 0 ? null : new RustGravity(field, date);
                RustEphemeris planets = more ? new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), date.shiftedBy(-90 * 86400), date.shiftedBy(90 * 86400)) : null;
                var forces = new RustGravity.Forces(g, planets, more ? EnumSet.of(RustEphemeris.Body.MOON, RustEphemeris.Body.SUN) : Set.of(), more);
                double[][] got = RustGravity.propagate(ctx, forces, mu, jobs, 0.001, 1000, false, 8);
                if (g != null) g.close();
                if (planets != null) planets.close();
                long bad = 0;
                double worst = 0;
                for (int i = 0; i < sats; i++) {
                    double[] w = {want[i].getPosition().getX(), want[i].getPosition().getY(), want[i].getPosition().getZ(),
                        want[i].getVelocity().getX(), want[i].getVelocity().getY(), want[i].getVelocity().getZ()};
                    for (int j = 0; j < 6; j++) if (w[j] != got[i][j]) { bad++; worst = Math.max(worst, Math.abs(w[j] - got[i][j])); }
                }
                failures += bad;
                System.out.printf("%-4s propagation, %s: %d satellites forward and backward, %,d force evaluations, %,d values differ%s%n", bad == 0 ? "PASS" : "FAIL",
                    degree == 0 ? "two-body" : "gravity " + degree + "x" + degree + (more ? ", Moon, Sun, relativity" : ""), sats, (long) got[sats][0], bad, bad == 0 ? "" : ", worst " + worst);
            }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
