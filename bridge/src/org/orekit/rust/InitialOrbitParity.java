package org.orekit.rust;

import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.estimation.iod.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.rust.RustInitialOrbit.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares first orbits from three observations with Orekit, bit for bit. */
public final class InitialOrbitParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = Constants.EIGEN5C_EARTH_MU;

    static double[] orekit(Three t) {
        AbsoluteDate[] d = t.dates();
        Vector3D[] s = t.seen(), o = t.observers();
        double[] out = new double[10];
        Arrays.fill(out, Double.NaN);
        try {
            Orbit orbit = switch (t.method()) {
                case LAMBERT -> new IodLambert(MU).estimate(GCRF, t.posigrade(), t.revolutions(), s[0], d[0], s[1], d[1]);
                case GIBBS -> new IodGibbs(MU).estimate(GCRF, s[0], d[0], s[1], d[1], s[2], d[2]);
                case HERRICK_GIBBS -> new IodHerrickGibbs(MU).estimate(GCRF, s[0], d[0], s[1], d[1], s[2], d[2]);
                case LAPLACE -> new IodLaplace(MU).estimate(GCRF, new PVCoordinates(o[0], o[1], o[2]), d[0], s[0], d[1], s[1], d[2], s[2]);
                case GAUSS -> new IodGauss(MU).estimate(GCRF, o[0], d[0], s[0], o[1], d[1], s[1], o[2], d[2], s[2]);
                case GOODING -> {
                    var gooding = new IodGooding(MU);
                    Orbit found = gooding.estimate(GCRF, o[0], o[1], o[2], s[0], d[0], s[1], d[1], s[2], d[2], IodGooding.defaultRangeGuesses(GCRF, MU, d[0], d[1], d[2]), t.revolutions(), t.posigrade());
                    out[6] = gooding.getRange1();
                    out[7] = gooding.getRange2();
                    out[8] = gooding.getRange3();
                    out[9] = gooding.getIterationCount();
                    yield found;
                }
            };
            System.arraycopy(PropagationParity.values(orbit.getPVCoordinates()), 0, out, 0, 6);
        } catch (RuntimeException e) { }
        return out;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20_000;
        Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        long failures = 0;
        for (Method method : Method.values()) {
            SplittableRandom r = Seeds.random(method.ordinal());
            List<Three> all = new ArrayList<>();
            List<PVCoordinates> truth = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                AbsoluteDate middle = start.shiftedBy(1e6 * r.nextDouble());
                CartesianOrbit orbit = PropagationParity.orbit(r, middle, MU);
                double period = orbit.getKeplerianPeriod();
                // Gibbs wants wide arcs, the others short ones, Gooding both
                double arc = period * (method == Method.LAMBERT ? (i % 2 == 0 ? 1 : 6) * r.nextDouble() : method == Method.GIBBS ? 0.02 + 0.4 * r.nextDouble() : method == Method.GOODING ? Math.pow(10, -2.5 * r.nextDouble()) * (i % 5 == 0 ? 3 : 0.5) : 0.02 * r.nextDouble());
                AbsoluteDate[] dates = {middle.shiftedBy(-arc * (0.3 + r.nextDouble())), middle, middle.shiftedBy(arc * (0.3 + r.nextDouble()))};
                // an observer that turns with the Earth, below the satellite; some are elsewhere, and some observations are bad
                Vector3D up = i % 7 == 0 ? new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5) : orbit.getPosition().add(new Vector3D(3e6 * (r.nextDouble() - 0.5), 3e6 * (r.nextDouble() - 0.5), 3e6 * (r.nextDouble() - 0.5)));
                Vector3D site = up.normalize().scalarMultiply(6.37e6 + 4000 * r.nextDouble()), spin = new Vector3D(0, 0, 7.292115e-5);
                Vector3D[] seen = new Vector3D[3], observers = new Vector3D[3];
                double noise = i % 3 == 0 ? 0 : Math.pow(10, -2 - 5 * r.nextDouble());
                for (int k = 0; k < 3; k++) {
                    double angle = spin.getZ() * dates[k].durationFrom(middle);
                    observers[k] = new org.hipparchus.geometry.euclidean.threed.Rotation(Vector3D.PLUS_K, angle, org.hipparchus.geometry.euclidean.threed.RotationConvention.VECTOR_OPERATOR).applyTo(site);
                    Vector3D p = orbit.shiftedBy(dates[k].durationFrom(middle)).getPosition();
                    seen[k] = method.ordinal() < 2 || method == Method.LAMBERT ? p : p.subtract(observers[k]).normalize();
                    seen[k] = seen[k].add(new Vector3D(noise * seen[k].getNorm(), new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5)));
                }
                if (method == Method.LAPLACE) observers = new Vector3D[] {site, spin.crossProduct(site), spin.crossProduct(spin.crossProduct(site))};
                if (i % 100 == 99) dates[2] = dates[1];
                if (method == Method.LAMBERT && i % 50 == 7) { var other = dates[0]; dates[0] = dates[1]; dates[1] = other; }
                int turns = (int) (dates[method == Method.LAMBERT ? 1 : 2].durationFrom(dates[0]) / period);
                if (method == Method.LAMBERT && i % 3 == 0 && turns > 0) turns--;
                all.add(new Three(method, dates, seen, observers, i % 10 == 3 ? turns + 1 : turns, orbit.getPVCoordinates().getMomentum().getZ() > 0 ^ i % 10 == 4));
                truth.add(orbit.getPVCoordinates());
            }
            double[][] got = RustInitialOrbit.find(MU, all);
            long bad = 0, none = 0, close = 0;
            for (int i = 0; i < n; i++) {
                double[] want = orekit(all.get(i));
                if (Double.isNaN(want[0])) none++;
                else if (new Vector3D(want[3], want[4], want[5]).distance(truth.get(i).getVelocity()) < 0.02 * truth.get(i).getVelocity().getNorm()) close++;
                for (int j = 0; j < (Double.isNaN(want[0]) ? 6 : 10); j++) {
                    double x = want[j], y = got[i][j];
                    if (Double.doubleToLongBits(x) != Double.doubleToLongBits(y) && bad++ < 5) System.out.printf("  %s %d, value %d: Orekit %s, Rust %s%n", method, i, j, x, y);
                }
            }
            System.out.printf("%-4s %s: %,d orbits, %,d values differ (no orbit in %,d, velocity within 2%% in %,d)%n", bad == 0 ? "PASS" : "FAIL", method, n, bad, none, close);
            failures += bad;
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
