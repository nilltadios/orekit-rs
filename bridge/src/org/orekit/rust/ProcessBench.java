package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.ToleranceProvider;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** One task per process, so that tools/bench-process.sh can measure the memory and CPU of the whole process. */
public final class ProcessBench {
    public static void main(String[] args) throws Throwable {
        Path data = Setup.orekitData();
        TimeScale utc = TimeScalesFactory.getUTC();
        int threads = Integer.getInteger("threads", 1);
        System.setProperty("java.util.concurrent.ForkJoinPool.common.parallelism", "" + (threads - 1)); // the calling thread works too
        AbsoluteDate epoch = new AbsoluteDate(2024, 3, 1, utc);
        switch (args[0]) {
            case "make-tles" -> {
                SplittableRandom r = new SplittableRandom(7);
                List<String> lines = new ArrayList<>();
                for (int i = 0; i < Integer.parseInt(args[2]); i++) {
                    TLE t = Satellites.random(i % 10 == 0 ? 4 : i % 10 == 1 ? 5 : 1, r, utc, epoch); // mostly low orbits, as in the real catalogue
                    lines.add(t.getLine1()); lines.add(t.getLine2());
                }
                Files.write(Path.of(args[1]), lines);
            }
            case "tles-orekit", "tles-bridge" -> {
                List<String> l = Files.readAllLines(Path.of(args[1]));
                List<TLE> tles = new ArrayList<>();
                for (int i = 0; i < l.size(); i += 2) tles.add(new TLE(l.get(i), l.get(i + 1), utc));
                int n = tles.size(), m = 1440;
                List<AbsoluteDate> dates = new ArrayList<>();
                for (int i = 0; i < m; i++) dates.add(tles.get(0).getDate().shiftedBy(60.0 * i));
                double total = 0;
                if (args[0].equals("tles-orekit")) {
                    Frame teme = FramesFactory.getTEME(), itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
                    Transform[] t = new Transform[m];
                    IntStream.range(0, m).parallel().forEach(i -> t[i] = teme.getTransformTo(itrf, dates.get(i)));
                    double[] sums = IntStream.range(0, n).parallel().mapToDouble(i -> {
                        TLEPropagator p = TLEPropagator.selectExtrapolator(tles.get(i));
                        double s = 0;
                        for (int j = 0; j < m; j++) {
                            PVCoordinates pv = t[j].transformPVCoordinates(p.getPVCoordinates(dates.get(j)));
                            Vector3D x = pv.getPosition(), v = pv.getVelocity();
                            s = s + x.getX() + x.getY() + x.getZ() + v.getX() + v.getY() + v.getZ();
                        }
                        return s;
                    }).toArray();
                    for (double s : sums) total += s;
                } else try (RustContext ctx = new RustContext(data); Arena arena = Arena.ofConfined()) {
                    MemorySegment e = RustTles.epochs(arena, dates);
                    int batch = 64;
                    MemorySegment t = arena.allocate(56L * m, 8);
                    RustFrames.transforms(ctx, RustFrames.Change.TEME_TO_ITRF, m, e, t, threads);
                    MemorySegment out = arena.allocate(48L * batch * m, 8);
                    for (int i = 0; i < n; i += batch) {
                        List<TLE> part = tles.subList(i, Math.min(n, i + batch));
                        try (RustTles r = new RustTles(ctx, part)) { r.propagate(e, m, out, threads); }
                        RustFrames.apply(t, m, part.size(), out, threads);
                        for (int k = 0; k < part.size(); k++) {
                            double s = 0;
                            for (int j = 0; j < 6 * m; j++) s += out.getAtIndex(JAVA_DOUBLE, 6L * m * k + j);
                            total += s;
                        }
                    }
                }
                System.out.printf("%d points, checksum %.6e%n", (long) n * m, total);
            }
            case "orbits-orekit", "orbits-bridge", "partials-orekit", "partials-bridge" -> {
                boolean partials = args[0].startsWith("partials"); // with the state transition matrix
                var field = GravityFieldFactory.getConstantNormalizedProvider(36, 36, epoch);
                SplittableRandom r = new SplittableRandom(1);
                List<CartesianOrbit> orbits = new ArrayList<>();
                List<RustPropagation.Job> jobs = new ArrayList<>();
                for (int i = 0; i < Integer.parseInt(args[1]); i++) {
                    CartesianOrbit o = new CartesianOrbit(new KeplerianOrbit(6.778e6 + r.nextDouble() * 1e6, 0.001, r.nextDouble() * 3, r.nextDouble() * 6, r.nextDouble() * 6,
                        r.nextDouble() * 6, PositionAngleType.MEAN, FramesFactory.getGCRF(), epoch, field.getMu()));
                    orbits.add(o);
                    jobs.add(new RustPropagation.Job(epoch, o.getPVCoordinates(), 500, ToleranceProvider.getDefaultToleranceProvider(1).getTolerances(o, OrbitParamsType.CARTESIAN), epoch.shiftedBy(3 * 86400)));
                }
                double total = 0;
                if (args[0].endsWith("orekit")) {
                    Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
                    double[] x = IntStream.range(0, orbits.size()).parallel().mapToDouble(i -> {
                        if (partials) {
                            var p = PropagationParity.java(orbits.get(i), jobs.get(i).tolerances(), itrf, field);
                            var h = p.setupMatricesComputation("stm", null, null);
                            return h.getStateTransitionMatrix(p.propagate(jobs.get(i).end())).getEntry(0, 0);
                        }
                        return PropagationParity.java(orbits.get(i), jobs.get(i).tolerances(), jobs.get(i).end(), itrf, field).getPosition().getX();
                    }).toArray();
                    for (double v : x) total += v;
                } else try (RustContext ctx = new RustContext(data); RustGravity g = new RustGravity(field, epoch)) {
                    var settings = RustPropagation.Settings.of(g, field.getMu(), true, threads);
                    if (partials) for (double[] m : RustPartials.run(ctx, settings, jobs, List.of(), List.of()).tangents()) total += m[0];
                    else for (double[] y : RustPropagation.run(ctx, settings, jobs, List.of()).last()) total += y[0];
                }
                System.out.printf("%d satellites, checksum %.6e%n", jobs.size(), total);
            }
            default -> throw new IllegalArgumentException(args[0]);
        }
    }
}
