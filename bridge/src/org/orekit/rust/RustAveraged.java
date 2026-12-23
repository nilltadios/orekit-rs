package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.orekit.forces.gravity.potential.UnnormalizedSphericalHarmonicsProvider;
import org.orekit.rust.RustInterpolation.Row;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** Mean elements by a theory, and the osculating orbits they belong to: the counterpart of Orekit's package {@code propagation.conversion.averaging}. */
public final class RustAveraged {
    private static final MethodHandle CONVERT = Native.bind("orekit_rs_averaged",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    /** In the order of the Rust side. The elements are those of Orekit's {@code toArray}: Keplerian, circular, Keplerian in TEME, and equinoctial. */
    public enum Theory { BROUWER_LYDDANE, ECKSTEIN_HECHLER, SGP4, DSST_6X0 }

    private RustAveraged() { }

    /** Osculating x, y, z, vx, vy, vz for mean elements; not numbers where Orekit throws. {@code field} is null for SGP4. */
    public static double[][] toOsculating(RustContext c, Theory theory, UnnormalizedSphericalHarmonicsProvider field, List<AbsoluteDate> dates, List<double[]> elements) {
        return convert(c, theory, field, 0, 0, dates, elements, null);
    }

    /** Mean elements for osculating orbits, which must be in TEME for SGP4; not numbers where Orekit throws. */
    public static double[][] toMean(RustContext c, Theory theory, UnnormalizedSphericalHarmonicsProvider field, double tolerance, int limit, List<AbsoluteDate> dates, List<Row> orbits) {
        return convert(c, theory, field, tolerance, limit, dates, Collections.nCopies(dates.size(), new double[6]), orbits);
    }

    private static double[][] convert(RustContext c, Theory theory, UnnormalizedSphericalHarmonicsProvider field, double tolerance, int limit, List<AbsoluteDate> dates, List<double[]> elements, List<Row> orbits) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = arena.allocate(48L * n, 8);
            for (int i = 0; i < n; i++) MemorySegment.copy(elements.get(i), 0, all, JAVA_DOUBLE, 48L * i, 6);
            MemorySegment gravity = field == null ? MemorySegment.NULL : RustMeanElements.write(arena, field, dates.getFirst());
            MemorySegment given = orbits == null ? MemorySegment.NULL : RustInterpolation.write(arena, orbits);
            int status = (int) CONVERT.invokeExact(c.handle, theory.ordinal(), gravity, tolerance, limit, (long) n, RustTles.epochs(arena, dates), all, given);
            if (status != 0) throw new IllegalArgumentException("this theory needs a field of a higher degree");
            return IntStream.range(0, n).mapToObj(i -> all.asSlice(48L * i, 48).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }
}
