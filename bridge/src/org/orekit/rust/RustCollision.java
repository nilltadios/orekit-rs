package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.linear.RealMatrix;
import org.orekit.frames.encounter.EncounterLOFType;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.ssa.collision.shorttermencounter.probability.twod.ShortTermEncounter2DPOCMethodType;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Probabilities that two satellites collide in a short encounter: the counterpart of {@code ShortTermEncounter2DDefinition} and the {@code ShortTermEncounter2DPOCMethod}s. */
public final class RustCollision {
    private static final MethodHandle COLLIDE = Native.bind("orekit_rs_collisions", FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    /** The order matches the Rust side. */
    public static final List<ShortTermEncounter2DPOCMethodType> METHODS = List.of(ShortTermEncounter2DPOCMethodType.ALFANO_2005, ShortTermEncounter2DPOCMethodType.ALFRIEND_1999,
        ShortTermEncounter2DPOCMethodType.ALFRIEND_1999_MAX, ShortTermEncounter2DPOCMethodType.CHAN_1997, ShortTermEncounter2DPOCMethodType.LAAS_2015, ShortTermEncounter2DPOCMethodType.PATERA_2005);
    private static final int SIZE = 8 * (18 + 72 + 1);

    private RustCollision() { }

    /** Both satellites when they are closest, in one inertial frame, with 6x6 covariances; a zero acceleration stands for the attraction of the central body. */
    public record Pair(PVCoordinates first, RealMatrix firstCovariance, PVCoordinates second, RealMatrix secondCovariance, double radius) { }

    /**
     * Position of the second satellite in the plane of the collision and the standard deviations, along the principal axes; then value, lower and upper limit
     * for each of the {@link #METHODS}. Not numbers where Orekit throws.
     */
    public static double[][] probabilities(double mu, EncounterLOFType plane, Representation first, Representation second, List<Pair> pairs) {
        int n = pairs.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate((long) SIZE * n, 8), out = arena.allocate(176L * n, 8);
            for (int i = 0; i < n; i++) {
                Pair p = pairs.get(i);
                long at = (long) SIZE * i;
                for (PVCoordinates pv : new PVCoordinates[] {p.first, p.second}) for (var v : List.of(pv.getPosition(), pv.getVelocity(), pv.getAcceleration())) {
                    MemorySegment.copy(v.toArray(), 0, in, JAVA_DOUBLE, at, 3);
                    at += 24;
                }
                for (RealMatrix m : new RealMatrix[] {p.firstCovariance, p.secondCovariance}) for (int j = 0; j < 6; j++) {
                    MemorySegment.copy(m.getRow(j), 0, in, JAVA_DOUBLE, at, 6);
                    at += 48;
                }
                in.set(JAVA_DOUBLE, at, p.radius);
            }
            if ((int) COLLIDE.invokeExact(mu, plane.ordinal(), first.write(arena), second.write(arena), (long) n, in, out) != 0) throw new IllegalArgumentException("unknown frame");
            return IntStream.range(0, n).mapToObj(i -> out.asSlice(176L * i, 176).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }
}
