package org.orekit.rust;

import java.lang.invoke.*;
import java.util.concurrent.atomic.LongAdder;

/**
 * How much a comparison has asked and compared, for tools/compare-far.sh: with -Dorekit.count=true the last line says it, otherwise nothing is counted.
 * Most comparisons print how many values they compare. Those that do not, because they look at whole lists of events or texts, count them here.
 */
final class Counted {
    private static final boolean ON = Boolean.getBoolean("orekit.count");
    private static final LongAdder CALLS = new LongAdder(), VALUES = new LongAdder();

    static {
        if (ON) Runtime.getRuntime().addShutdownHook(new Thread(() -> System.out.printf("COUNTED %,d calls of the library%s%n", CALLS.sum(), VALUES.sum() == 0 ? "" : String.format(", %,d values compared", VALUES.sum()))));
    }

    private Counted() { }

    private static void call() { CALLS.increment(); }

    /** So many numbers, dates or words have been compared. */
    static void values(long n) { if (ON) VALUES.add(n); }

    /** The same function of the library, which counts its calls. */
    static MethodHandle calls(MethodHandle function) {
        if (!ON) return function;
        try { return MethodHandles.foldArguments(function, MethodHandles.lookup().findStatic(Counted.class, "call", MethodType.methodType(void.class))); }
        catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }
}
