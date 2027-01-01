package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.stream.IntStream;
import org.orekit.frames.*;
import org.orekit.rust.RustEarthFrames.Name;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Times exact changes of frame for every IERS convention (no ocean tides), and local orbital frames, in both languages. */
public final class EarthFramesBench {
    interface Work { Transform at(int i); }

    static void report(String what, int n, Work java, java.util.function.IntConsumer rust, MemorySegment out) throws Throwable {
        double[] sink = new double[n];
        int cores = Runtime.getRuntime().availableProcessors();
        java.util.function.IntConsumer one = i -> sink[i] = java.at(i).getRotation().getQ0();
        double[] single = TleBench.inTurn(() -> TleBench.seconds(() -> { for (int i = 0; i < n; i++) one.accept(i); }), () -> TleBench.seconds(() -> rust.accept(1)));
        double[] all = TleBench.inTurn(() -> TleBench.seconds(() -> IntStream.range(0, n).parallel().forEach(one)), () -> TleBench.seconds(() -> rust.accept(cores)));
        double j1 = single[0], r1 = single[1], jn = all[0], rn = all[1];
        for (int i = 0; i < n; i++) if (sink[i] != out.getAtIndex(JAVA_DOUBLE, (long) RustEarthFrames.SIZE * i)) throw new IllegalStateException(what + ": results differ at " + i);
        System.out.printf("%-32s 1 thread: Java %8.3f, Rust %7.3f us (%.1fx) | %d threads: Java %7.3f, Rust %6.3f us (%.1fx)%n",
            what, j1 / n * 1e6, r1 / n * 1e6, j1 / r1, cores, jn / n * 1e6, rn / n * 1e6, jn / rn);
    }

    public static void main(String[] args) throws Throwable {
        var data = Setup.orekitData();
        int n = 2000;
        List<AbsoluteDate> dates = new ArrayList<>();
        for (int i = 0; i < n; i++) dates.add(new AbsoluteDate(2024, 1, 1, TimeScalesFactory.getUTC()).shiftedBy(60.0 * i));
        Frame gcrf = FramesFactory.getGCRF();
        try (Arena arena = Arena.ofShared()) {
            MemorySegment e = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_DOUBLE, (long) RustEarthFrames.SIZE * n);
            for (IERSConventions c : IERSConventions.values()) {
                Map<Integer, Frame> frames = EarthFramesParity.corrected(c, true);
                var exact = new EarthFramesParity.Exact(c, false, FramesFactory.getEOPHistory(c, true));
                frames.values().forEach(exact::prepare);
                try (RustContext ctx = RustEarthFrames.context(data, c, false)) {
                    for (Name to : new Name[] {Name.TOD, Name.ITRF_EQUINOX, Name.ITRF}) {
                        Frame f = frames.get(to.ordinal());
                        report(c.name().substring(5) + " GCRF to " + to, n, i -> exact.transform(gcrf, f, dates.get(i)), t -> RustEarthFrames.transforms(ctx, 0, to.ordinal(), n, e, out, t), out);
                    }
                }
            }
            for (boolean accelerated : new boolean[] {false, true}) {
                SplittableRandom r = new SplittableRandom(1);
                PVCoordinates[] states = new PVCoordinates[n];
                MemorySegment in = arena.allocate(JAVA_DOUBLE, 9L * n);
                for (int i = 0, k = 0; i < n; i++) {
                    // Orekit has no local frame for a satellite that moves straight up
                    do states[i] = LofParity.state(r, k++, accelerated); while (states[i].getMomentum().getNorm() == 0);
                    var s = new org.hipparchus.geometry.euclidean.threed.Vector3D[] {states[i].getPosition(), states[i].getVelocity(), states[i].getAcceleration()};
                    for (int j = 0; j < 9; j++) in.setAtIndex(JAVA_DOUBLE, 9L * i + j, s[j / 3].toArray()[j % 3]);
                }
                AbsoluteDate d = dates.get(0);
                // the Rust side of this one always runs on one thread
                report("TNW, acceleration " + (accelerated ? "known" : "unknown"), n, i -> LOFType.TNW.transformFromInertial(d, states[i]), t -> RustEarthFrames.local(null, LOFType.TNW, n, in, out), out);
            }
        }
    }
}
