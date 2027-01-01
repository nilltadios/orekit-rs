package org.orekit.rust;

import java.util.*;
import java.util.stream.IntStream;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.ToleranceProvider;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Times one-day numerical propagations: Orekit with its usual Earth frame, Orekit with the exact one, and Rust (exact). */
public final class PropagationBench {
    public static void main(String[] args) throws Throwable {
        var data = Setup.orekitData();
        double dP = args.length > 0 ? Double.parseDouble(args[0]) : 1;
        int sats = 16, cores = Runtime.getRuntime().availableProcessors();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        Frame usual = FramesFactory.getITRF(IERSConventions.IERS_2010, true), exact = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        try (RustContext ctx = new RustContext(data)) {
            for (int degree : new int[] {8, 36, 120}) {
                var field = GravityFieldFactory.getConstantNormalizedProvider(degree, degree, date);
                SplittableRandom r = new SplittableRandom(1);
                List<CartesianOrbit> orbits = new ArrayList<>();
                List<RustPropagation.Job> jobs = new ArrayList<>();
                for (int i = 0; i < sats; i++) {
                    CartesianOrbit o = new CartesianOrbit(new KeplerianOrbit(6.778e6 + r.nextDouble() * 1e6, 0.001, r.nextDouble() * 3, r.nextDouble() * 6, r.nextDouble() * 6,
                        r.nextDouble() * 6, PositionAngleType.MEAN, FramesFactory.getGCRF(), date, field.getMu()));
                    orbits.add(o);
                    jobs.add(new RustPropagation.Job(date, o.getPVCoordinates(), 500, ToleranceProvider.getDefaultToleranceProvider(dP).getTolerances(o, OrbitParamsType.CARTESIAN), date.shiftedBy(86400)));
                }
                double[] t = new double[4];
                double[] apart = {0, 0};
                try (RustGravity g = new RustGravity(field, date)) {
                    double[][] got = RustPropagation.run(ctx, RustPropagation.Settings.of(g, field.getMu(), false, cores), jobs, List.of()).last();
                    TleBench.Job orekit = () -> { for (int k = 0; k < 2; k++) {
                        Frame body = k == 0 ? usual : exact;
                        PVCoordinates[] pv = new PVCoordinates[sats];
                        TleBench.Job run = () -> IntStream.range(0, sats).parallel().forEach(i -> pv[i] = PropagationParity.java(orbits.get(i), jobs.get(i).tolerances(), jobs.get(i).end(), body, field));
                        // let the JVM finish compiling: at least three runs and three seconds
                        long begin = System.nanoTime();
                        for (int i = 0; i < 3 || System.nanoTime() - begin < 3e9; i++) run.run();
                        long s = System.nanoTime(); run.run(); t[k] = (System.nanoTime() - s) * 1e-6 / sats;
                        for (int i = 0; i < sats; i++) {
                            double d = pv[i].getPosition().subtract(new org.hipparchus.geometry.euclidean.threed.Vector3D(got[i][0], got[i][1], got[i][2])).getNorm();
                            if (k == 1 && d != 0) throw new IllegalStateException("results differ");
                            if (k == 0) apart[0] = Math.max(apart[0], d);
                        }
                    } };
                    TleBench.Job ours = () -> {
                        t[2] = TleBench.seconds(() -> RustPropagation.run(ctx, RustPropagation.Settings.of(g, field.getMu(), false, cores), jobs, List.of()).last()) * 1e3 / sats;
                        t[3] = TleBench.seconds(() -> RustPropagation.run(ctx, RustPropagation.Settings.of(g, field.getMu(), true, cores), jobs, List.of()).last()) * 1e3 / sats;
                    };
                    (TleBench.TURNED ? ours : orekit).run();
                    (TleBench.TURNED ? orekit : ours).run();
                    double[][] fast = RustPropagation.run(ctx, RustPropagation.Settings.of(g, field.getMu(), true, cores), jobs, List.of()).last();
                    for (int i = 0; i < sats; i++) apart[1] = Math.max(apart[1], Math.hypot(fast[i][0] - got[i][0], Math.hypot(fast[i][1] - got[i][1], fast[i][2] - got[i][2])));
                }
                System.out.printf("gravity %3dx%-3d ms per satellite-day on %d threads: Orekit usual %.2f, exact %.2f; Rust exact %.2f (%.1fx Orekit exact), fast %.2f (%.1fx Orekit usual)%n",
                    degree, degree, cores, t[0], t[1], t[2], t[1] / t[2], t[3], t[0] / t[3]);
                System.out.printf("                distance from the exact result after a day, tolerance %s m: Orekit usual %.1e m, Rust fast %.1e m%n", dP, apart[0], apart[1]);
            }
        }
        System.exit(0);
    }
}
