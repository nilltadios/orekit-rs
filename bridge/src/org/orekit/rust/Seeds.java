package org.orekit.rust;

import java.util.*;

/** The random numbers of the comparisons: always the same ones, and others with seed=N among the arguments of tools/java.sh. */
final class Seeds {
    /** Whether these are other numbers than usual; then the comparisons take no timings. */
    static final boolean OTHER = Long.getLong("orekit.seed") != null;
    private static final long SHIFT = 0x2545F4914F6CDD1DL * Long.getLong("orekit.seed", 0);

    private Seeds() { }

    static SplittableRandom random(long usual) { return new SplittableRandom(usual + SHIFT); }

    /** For {@link Collections#shuffle}. */
    static Random order(long usual) { return new Random(usual + SHIFT); }
}
