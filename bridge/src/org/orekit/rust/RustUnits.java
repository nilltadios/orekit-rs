package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;

import static java.lang.foreign.ValueLayout.*;

/** Units read and combined by Rust. */
public final class RustUnits {
    private static final MethodHandle UNITS = Native.bind("orekit_rs_units", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, JAVA_INT, JAVA_INT, JAVA_DOUBLE));

    private RustUnits() { }

    /**
     * Two units, their product and quotient, the first to a power, and a value converted from the first to the second: a line for each, {@code none} for what does
     * not exist. For a unit: its scale, the value in SI units and back, the name of the SI unit, and the powers of mass, length, time, current and angle.
     */
    public static String text(String a, String b, int numerator, int denominator, double value) {
        byte[] x = a.getBytes(StandardCharsets.UTF_8), y = b.getBytes(StandardCharsets.UTF_8);
        try (Arena arena = Arena.ofConfined()) {
            return new String(RustCcsds.take((MemorySegment) UNITS.invokeExact(arena.allocateFrom(JAVA_BYTE, x), (long) x.length, arena.allocateFrom(JAVA_BYTE, y), (long) y.length, numerator, denominator, value)), StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
