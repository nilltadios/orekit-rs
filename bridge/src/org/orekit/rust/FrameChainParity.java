package org.orekit.rust;

import java.util.*;
import org.orekit.frames.*;
import org.orekit.orbits.Orbit;
import org.orekit.rust.FrameTreeParity.Pair;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

/**
 * Compares changes to frames that ask each other in long chains with Orekit: each follows an orbit that is given in the one before, sits at its origin, or turns with it.
 * Orekit needs a thread with much stack for them, and the port makes one for itself. Argument: the longest chain.
 */
public final class FrameChainParity {
    public static void main(String[] args) throws Throwable {
        int most = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        Throwable[] failed = new Throwable[1];
        Thread t = new Thread(null, () -> { try { chains(most); } catch (Throwable e) { failed[0] = e; } }, "chains", 1L << 32);
        t.start();
        t.join();
        if (failed[0] != null) throw failed[0];
    }

    /** Asks the port on a thread with as much stack as Java usually gives, 1 MB, not with the 4 GB that Orekit needs here. Without room the process ends. */
    static void compare(BodyFramesParity.Table[] tables, RustFrameTree tree, Pair from, Pair to, List<AbsoluteDate> dates) {
        FrameTreeParity.compare(tables, d -> {
            double[][][] rows = new double[1][][];
            Thread usual = new Thread(null, () -> rows[0] = tree.transforms(d, from.rust(), to.rust(), dates), "usual", 1L << 20);
            usual.start();
            try { usual.join(); } catch (InterruptedException e) { throw new IllegalStateException(e); }
            return rows[0];
        }, from, to, dates);
    }

    static void chains(int most) throws Throwable {
        SplittableRandom r = Seeds.random(43);
        var tables = MovingFramesParity.tables();
        LOFType[] axes = LOFType.values();
        try (RustContext context = new RustContext(Setup.orekitData())) {
            for (int length : new int[] {49, 50, 51, 52, 300, most / 3, most}) try (RustFrameTree tree = new RustFrameTree(context)) {
                Pair root = new Pair(FramesFactory.getGCRF(), 0), last = root, side = root;
                AbsoluteDate start = AbsoluteDate.J2000_EPOCH.shiftedBy(1e8 * r.nextDouble());
                for (int i = 0; i < length; i++) {
                    String name = "frame " + i;
                    // sometimes below a frame beside the chain, which is asked for too
                    Pair parent = r.nextInt(10) == 0 ? side : root;
                    Pair next = switch (r.nextInt(4)) {
                        case 0, 1 -> {
                            Orbit orbit = FrameTreeParity.orbit(r, last.orekit().isPseudoInertial() ? last.orekit() : root.orekit(), start);
                            if (orbit.getFrame() != last.orekit()) yield turned(tree, parent, last, name);
                            yield new Pair(new ExtendedPositionProviderAdapter(parent.orekit(), FrameTreeParity.extended(orbit), name), tree.atOrbit(parent.rust(), null, last.rust(), orbit, name));
                        }
                        case 2 -> new Pair(new ExtendedPositionProviderAdapter(parent.orekit(), new FrameAdapter(last.orekit()), name), tree.atOrigin(parent.rust(), null, last.rust(), name));
                        default -> turned(tree, parent, last, name);
                    };
                    if (r.nextInt(20) == 0) {
                        Orbit orbit = FrameTreeParity.orbit(r, root.orekit(), start);
                        LOFType lof = axes[r.nextInt(axes.length)];
                        side = new Pair(new LocalOrbitalFrame(root.orekit(), lof, orbit, "beside"), tree.atOrbit(0, lof, 0, orbit, "beside"));
                    }
                    last = next;
                }
                List<AbsoluteDate> dates = List.of(start, start.shiftedBy(1000 * r.nextDouble()));
                compare(tables, tree, root, last, dates);
                compare(tables, tree, last, root, dates);
                System.out.println("a chain of " + length + " frames");
            }
        }
        MovingFramesParity.compare(tables, "long chains");
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(BodyFramesParity.failures == 0 ? 0 : 1);
    }

    private static Pair turned(RustFrameTree tree, Pair parent, Pair axes, String name) {
        return new Pair(new Frame(parent.orekit(), new AngularTransformProvider(parent.orekit(), axes.orekit()), name, true), tree.turned(parent.rust(), axes.rust(), name, true));
    }
}
