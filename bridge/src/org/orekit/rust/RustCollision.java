package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.RealMatrix;
import org.orekit.frames.encounter.EncounterLOFType;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.ssa.collision.shorttermencounter.probability.twod.ShortTermEncounter2DPOCMethodType;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Probabilities that two satellites collide in a short encounter: the counterpart of {@code ShortTermEncounter2DDefinition} and the {@code ShortTermEncounter2DPOCMethod}s. */
public final class RustCollision {
    private static final MethodHandle COLLIDE = Native.bind("orekit_rs_collisions", FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle ENCOUNTERS = Native.bind("orekit_rs_encounters", FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_INT, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MESSAGE = Native.bind("orekit_rs_ccsds_encounter", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, ADDRESS, ADDRESS));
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
            MemorySegment in = write(arena, pairs), out = arena.allocate(176L * n, 8);
            if ((int) COLLIDE.invokeExact(mu, plane.ordinal(), first.write(arena), second.write(arena), (long) n, in, out) != 0) throw new IllegalArgumentException("unknown frame");
            return IntStream.range(0, n).mapToObj(i -> out.asSlice(176L * i, 176).toArray(JAVA_DOUBLE)).toArray(double[][]::new);
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /**
     * Two satellites that pass each other: position of the second one in the plane of the collision and the standard deviations, which is what a probability method of one's own starts from
     * (as in {@code AbstractShortTermEncounter2DPOCMethod}); distance (m), square of the Mahalanobis distance, and Coppola's duration of the encounter (s); probability by Patera with a limit
     * for the evaluations of its integral; the matrix that takes vectors in the inertial frame to the plane, before the axes there are turned. Not numbers where Orekit throws.
     */
    public record Encounter(double x, double y, double sigmaX, double sigmaY, double missDistance, double squaredMahalanobisDistance, double duration, double patera, double[][] projection) {
        private static Encounter read(MemorySegment s, long i) {
            double[] v = s.asSlice(112 * i, 112).toArray(JAVA_DOUBLE);
            return new Encounter(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], new double[][] {Arrays.copyOfRange(v, 8, 11), Arrays.copyOfRange(v, 11, 14)});
        }
    }

    /** @param zeroThreshold covariance (m²) up to which the axes in the plane are taken for the principal ones */
    public static List<Encounter> encounters(double mu, EncounterLOFType plane, Representation first, Representation second, double zeroThreshold, int evaluations, List<Pair> pairs) {
        int n = pairs.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(112L * n, 8);
            if ((int) ENCOUNTERS.invokeExact(mu, plane.ordinal(), first.write(arena), second.write(arena), zeroThreshold, evaluations, (long) n, write(arena, pairs), out) != 0)
                throw new IllegalArgumentException("unknown frame");
            return IntStream.range(0, n).mapToObj(i -> Encounter.read(out, i)).toList();
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** An encounter with the positions and velocities of both objects, in the inertial frame of the message, or GCRF if that turns with the Earth. */
    public record Message(Encounter encounter, PVCoordinates first, PVCoordinates second) { }

    /** The encounter of a conjunction data message, or null for another message, or if it does not give what is needed or gives the objects in different inertial frames. */
    public static Message encounter(RustContext context, RustCcsds message, EncounterLOFType plane, double radius, double zeroThreshold, int evaluations) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(112, 8), states = arena.allocate(96, 8);
            if ((int) MESSAGE.invokeExact(context.handle, message.handle, plane.ordinal(), radius, zeroThreshold, evaluations, out, states) != 0) return null;
            double[] s = states.toArray(JAVA_DOUBLE);
            return new Message(Encounter.read(out, 0), new PVCoordinates(new Vector3D(s[0], s[1], s[2]), new Vector3D(s[3], s[4], s[5])),
                new PVCoordinates(new Vector3D(s[6], s[7], s[8]), new Vector3D(s[9], s[10], s[11])));
        } catch (RuntimeException e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static MemorySegment write(Arena arena, List<Pair> pairs) {
        int n = pairs.size();
        MemorySegment in = arena.allocate((long) SIZE * n, 8);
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
        return in;
    }
}
