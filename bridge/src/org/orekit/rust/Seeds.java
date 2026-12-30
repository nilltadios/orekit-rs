package org.orekit.rust;

import java.util.*;

/** The random numbers of the comparisons: always the same ones, and others with seed=N among the arguments of tools/java.sh. */
final class Seeds {
    /** Whether these are other numbers than usual; then the comparisons take no timings. */
    static final boolean OTHER = Long.getLong("orekit.seed") != null;
    private static final long SHIFT = 0x2545F4914F6CDD1DL * Long.getLong("orekit.seed", 0);

    private Seeds() { }

    /** With -Dorekit.odd=true some comparisons also get numbers that no use has: see {@link #odd}. */
    static final boolean ODD = Boolean.getBoolean("orekit.odd");
    private static final double[] STRANGE = {0.0, -0.0, 1, -1, Math.nextUp(1.0), Math.nextDown(1.0), 0.5, 2, 1e-300, Double.MIN_VALUE, -Double.MIN_VALUE, Double.MIN_NORMAL, Double.MAX_VALUE, -Double.MAX_VALUE,
        Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Math.PI, -Math.PI, Math.nextUp(Math.PI), Math.PI / 2, 2 * Math.PI, 1e-17, 1e-12, 1e-6, 7e6, -7e6, 1e10, 1e22, 1e150, -1e160, 0.999999};

    /** What is not a number, an infinity, one of the smallest or largest numbers, one next to a limit, another size or any bits in place of a number, four times in ten. */
    static double strange(SplittableRandom r, double usual) {
        return switch (r.nextInt(10)) { case 0, 1 -> STRANGE[r.nextInt(STRANGE.length)]; case 2 -> usual * Math.pow(10, r.nextInt(-20, 21)); case 3 -> Double.longBitsToDouble(r.nextLong()); default -> usual; };
    }

    /** The same number, and with -Dorekit.odd=true once in twenty times a strange one. Without that it draws nothing, so the usual random numbers stay. */
    static double odd(SplittableRandom r, double usual) { return ODD && r.nextInt(20) == 0 ? strange(r, usual) : usual; }
    static org.hipparchus.geometry.euclidean.threed.Vector3D odd(SplittableRandom r, org.hipparchus.geometry.euclidean.threed.Vector3D v) {
        return ODD ? new org.hipparchus.geometry.euclidean.threed.Vector3D(odd(r, v.getX()), odd(r, v.getY()), odd(r, v.getZ())) : v;
    }

    static SplittableRandom random(long usual) { return new SplittableRandom(usual + SHIFT); }

    /** For {@link Collections#shuffle}. */
    static Random order(long usual) { return new Random(usual + SHIFT); }
}
