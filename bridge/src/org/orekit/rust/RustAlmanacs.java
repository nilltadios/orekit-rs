package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.propagation.analytical.gnss.data.GLONASSAlmanac;
import org.orekit.propagation.analytical.intelsat.IntelsatElevenElements;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Satellites from short sets of elements: the counterparts of {@code GLONASSAnalyticalPropagator} and {@code IntelsatElevenElementsPropagator}. */
public final class RustAlmanacs {
    private static final MethodHandle GLONASS = Native.bind("orekit_rs_glonass_almanacs", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle INTELSAT = Native.bind("orekit_rs_intelsat", FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private RustAlmanacs() { }

    /**
     * Positions, velocities and accelerations by satellite and date.
     * @param inertial whether they are wanted in GCRF instead of ITRF
     */
    public static PVCoordinates[][] glonass(RustContext c, List<GLONASSAlmanac> almanacs, List<AbsoluteDate> dates, boolean inertial) {
        int n = almanacs.size(), m = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(72L * n, 8), out = arena.allocate(72L * n * m, 8), epochs = RustTles.epochs(arena, dates);
            for (int i = 0; i < n; i++) {
                GLONASSAlmanac a = almanacs.get(i);
                DateComponents day = day(a);
                MemorySegment.copy(new int[] {day.getYear(), day.getMonth(), day.getDay()}, 0, in, JAVA_INT, 72L * i, 3);
                MemorySegment.copy(new double[] {a.getTime(), a.getLambda(), a.getDeltaI(), a.getPa(), a.getE(), a.getDeltaT(), a.getDeltaTDot()}, 0, in, JAVA_DOUBLE, 72L * i + 16, 7);
            }
            GLONASS.invokeExact(c.handle, (long) n, in, (long) m, epochs, change(arena, c, m, epochs, inertial), out);
            return places(out, n, m);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** An almanac as src/ffi/propagator.rs reads it. */
    static long[] code(GLONASSAlmanac a) {
        DateComponents day = day(a);
        return RustEvents.code(day.getYear(), day.getMonth(), day.getDay(), a.getTime(), a.getLambda(), a.getDeltaI(), a.getPa(), a.getE(), a.getDeltaT(), a.getDeltaTDot());
    }

    /** The day of an almanac, which Orekit gives only as part of the date, in Moscow. */
    private static DateComponents day(GLONASSAlmanac a) {
        return a.getDate().getComponents(TimeScalesFactory.getGLONASS()).getDate();
    }

    /** The state, then longitude and latitude (degrees) and distance (m), each with rate and acceleration. */
    public record Place(PVCoordinates state, double[] longitude, double[] latitude, double[] distance) { }

    /** Where satellites are, by satellite and date, in GCRF if {@code inertial}, else in ITRF. */
    public static Place[][] intelsat(RustContext c, List<IntelsatElevenElements> elements, List<AbsoluteDate> dates, boolean inertial) {
        int n = elements.size(), m = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(104L * n, 8), out = arena.allocate(72L * n * m, 8), polar = arena.allocate(72L * n * m, 8), epochs = RustTles.epochs(arena, dates);
            for (int i = 0; i < n; i++) {
                IntelsatElevenElements e = elements.get(i);
                MemorySegment.copy(RustTles.epochs(arena, List.of(e.getEpoch())), 0, in, 104L * i, 16);
                MemorySegment.copy(new double[] {e.getLm0(), e.getLm1(), e.getLm2(), e.getLonC(), e.getLonC1(), e.getLonS(), e.getLonS1(), e.getLatC(), e.getLatC1(), e.getLatS(), e.getLatS1()},
                    0, in, JAVA_DOUBLE, 104L * i + 16, 11);
            }
            INTELSAT.invokeExact((long) n, in, (long) m, epochs, change(arena, c, m, epochs, inertial), out, polar);
            PVCoordinates[][] states = places(out, n, m);
            Place[][] all = new Place[n][m];
            for (int i = 0; i < n; i++) for (int k = 0; k < m; k++) {
                double[][] p = new double[3][];
                for (int j = 0; j < 3; j++) p[j] = polar.asSlice(72L * (i * m + k) + 24 * j, 24).toArray(JAVA_DOUBLE);
                all[i][k] = new Place(states[i][k], p[0], p[1], p[2]);
            }
            return all;
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** How to come to GCRF at each date, if that is wanted. */
    private static MemorySegment change(Arena arena, RustContext c, int m, MemorySegment epochs, boolean inertial) {
        if (!inertial) return MemorySegment.NULL;
        MemorySegment t = arena.allocate(56L * m, 8);
        RustFrames.transforms(c, RustFrames.Change.ITRF_TO_GCRF, m, epochs, t, 1);
        return t;
    }

    private static PVCoordinates[][] places(MemorySegment s, int n, int m) {
        PVCoordinates[][] out = new PVCoordinates[n][m];
        for (int i = 0; i < n * m; i++) {
            double[] x = s.asSlice(72L * i, 72).toArray(JAVA_DOUBLE);
            out[i / m][i % m] = new PVCoordinates(new Vector3D(x[0], x[1], x[2]), new Vector3D(x[3], x[4], x[5]), new Vector3D(x[6], x[7], x[8]));
        }
        return out;
    }
}
