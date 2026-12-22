package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.hipparchus.linear.*;
import org.orekit.frames.LOFType;
import org.orekit.orbits.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Covariances of many satellites: propagation and changes of variables and local orbital frames, as {@code StateCovariance} does. */
public final class RustCovariance {
    static final MethodHandle CONVERT = Native.bind("orekit_rs_covariances", FunctionDescriptor.of(JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_DOUBLE, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    static final OrbitParamsType[] SETS = {OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL};
    static final PositionAngleType[] ANGLES = {PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE};

    private RustCovariance() { }

    /** What a covariance is about: orbital parameters in the inertial frame of the orbit, or, with {@code frame} not null, position and velocity in that frame. */
    public record Representation(OrbitParamsType type, PositionAngleType angle, LOFType frame) {
        public Representation(OrbitParamsType type, PositionAngleType angle) { this(type, angle, null); }
        public Representation(LOFType frame) { this(OrbitParamsType.CARTESIAN, PositionAngleType.TRUE, frame); }

        MemorySegment write(Arena arena) {
            byte[] name = frame == null ? new byte[0] : frame.name().getBytes(StandardCharsets.UTF_8);
            MemorySegment s = arena.allocate(24, 8), text = arena.allocate(name.length + 1);
            MemorySegment.copy(name, 0, text, JAVA_BYTE, 0, name.length);
            s.set(JAVA_INT, 0, List.of(SETS).indexOf(type));
            s.set(JAVA_INT, 4, List.of(ANGLES).indexOf(angle));
            s.set(JAVA_LONG, 8, name.length);
            s.set(ADDRESS, 16, text);
            return s;
        }
    }

    /**
     * @param states positions and velocities after propagation. A zero acceleration stands for the attraction of the central body.
     * @param transitions state transition matrices about the variables of {@code from}, or null to convert only
     * @return converted covariances, NaN where Orekit throws
     */
    public static RealMatrix[] convert(List<? extends PVCoordinates> states, double mu, Representation from, Representation to, RealMatrix[] transitions, RealMatrix[] covariances) {
        int n = states.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment places = arena.allocate(JAVA_DOUBLE, 9L * n), matrices = write(arena, covariances);
            for (int i = 0; i < n; i++) {
                PVCoordinates s = states.get(i);
                double[][] v = {s.getPosition().toArray(), s.getVelocity().toArray(), s.getAcceleration().toArray()};
                for (int j = 0; j < 9; j++) places.setAtIndex(JAVA_DOUBLE, 9L * i + j, v[j / 3][j % 3]);
            }
            MemorySegment steps = transitions == null ? MemorySegment.NULL : write(arena, transitions);
            long failed = (long) CONVERT.invokeExact((long) n, places, mu, from.write(arena), to.write(arena), steps, matrices);
            if (failed < 0) throw new IllegalArgumentException("unknown frame");
            RealMatrix[] out = new RealMatrix[n];
            for (int i = 0; i < n; i++) {
                double[][] m = new double[6][6];
                for (int j = 0; j < 36; j++) m[j / 6][j % 6] = matrices.getAtIndex(JAVA_DOUBLE, 36L * i + j);
                out[i] = new Array2DRowRealMatrix(m, false);
            }
            return out;
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static MemorySegment write(Arena arena, RealMatrix[] all) {
        MemorySegment s = arena.allocate(JAVA_DOUBLE, 36L * all.length);
        for (int i = 0; i < all.length; i++) for (int j = 0; j < 36; j++) s.setAtIndex(JAVA_DOUBLE, 36L * i + j, all[i].getEntry(j / 6, j % 6));
        return s;
    }
}
