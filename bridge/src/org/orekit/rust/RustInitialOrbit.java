package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** First orbits from three observations: the counterpart of {@code IodGibbs}, {@code IodHerrickGibbs}, {@code IodLaplace}, {@code IodGauss}, {@code IodGooding}, and {@code IodLambert} for the first two of them. */
public final class RustInitialOrbit {
    private static final MethodHandle FIND = Native.bind("orekit_rs_initial_orbits", FunctionDescriptor.ofVoid(JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle HERRICK_GIBBS = Native.bind("orekit_rs_field_herrick_gibbs", FunctionDescriptor.ofVoid(JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final int SIZE = 48 + 18 * 8 + 16;

    private RustInitialOrbit() { }

    /** The order matches the Rust side. */
    public enum Method { GIBBS, HERRICK_GIBBS, LAPLACE, GAUSS, GOODING, LAMBERT }

    /**
     * All vectors are in one inertial frame.
     * @param seen positions of the satellite for the first two methods, otherwise the directions to it
     * @param observers positions of the observer; for LAPLACE its position, velocity and acceleration at the second date; not used by the first two methods
     * @param revolutions full ones between the first and last date, for GOODING, or the first two for LAMBERT, as {@code posigrade}
     */
    public record Three(Method method, AbsoluteDate[] dates, Vector3D[] seen, Vector3D[] observers, int revolutions, boolean posigrade) { }

    /** Velocities at the second date by {@code IodHerrickGibbs} with derivatives, given for each triple of dates what these are shifted by and three positions. */
    static double[][] herrickGibbs(double mu, FieldKind<?> kind, AbsoluteDate[][] dates, double[][] x) {
        int n = dates.length;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 3L * n * kind.size);
            HERRICK_GIBBS.invokeExact(mu, kind.code, (long) n, RustTles.epochs(arena, Arrays.stream(dates).flatMap(Arrays::stream).toList()), arena.allocateFrom(JAVA_DOUBLE, Arrays.stream(x).flatMapToDouble(Arrays::stream).toArray()), out);
            return RustFrameTree.rows(out, n, 3 * kind.size);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Position and velocity at the second date, for LAMBERT at the first one, then for GOODING three distances from the observer and the number of iterations; not numbers where there is no orbit. */
    public static double[][] find(double mu, List<Three> all) {
        int n = all.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate((long) SIZE * n, 8), out = arena.allocate(80L * n, 8);
            MemorySegment dates = RustTles.epochs(arena, all.stream().flatMap(t -> Arrays.stream(t.dates)).toList());
            for (int i = 0; i < n; i++) {
                Three t = all.get(i);
                MemorySegment o = in.asSlice((long) SIZE * i, SIZE);
                MemorySegment.copy(dates, 48L * i, o, 0, 48);
                for (int k = 0; k < 3; k++) {
                    MemorySegment.copy(t.seen[k].toArray(), 0, o, JAVA_DOUBLE, 48 + 24 * k, 3);
                    MemorySegment.copy(t.observers[k].toArray(), 0, o, JAVA_DOUBLE, 120 + 24 * k, 3);
                }
                MemorySegment.copy(new int[] {t.method.ordinal(), t.posigrade ? 1 : 0, t.revolutions}, 0, o, JAVA_INT, 192, 3);
            }
            FIND.invokeExact(mu, (long) n, in, out);
            double[][] result = new double[n][];
            for (int i = 0; i < n; i++) result[i] = out.asSlice(80L * i, 80).toArray(JAVA_DOUBLE);
            return result;
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }
}
