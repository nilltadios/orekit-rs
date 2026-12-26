package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** How large impulses are: the counterparts of ImpulseProvider and of the package control.heuristics. */
public final class RustImpulses {
    /** Numbers of an aim: its kind and up to twelve more, see src/ffi/aims.rs. */
    static final int NUMBERS = 13;

    private static final long SIZE = 16 + 8 * (6 + 1 + NUMBERS + 1) + 8;
    private static final MethodHandle AIMS = bind("orekit_rs_aims"), AXES = bind("orekit_rs_mean_axes");
    private static MethodHandle bind(String name) { return Native.bind(name, FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS)); }

    private RustImpulses() { }

    /**
     * A satellite with an impulse, in GCRF or TEME.
     * @param speed (m/s) only for {@link #meanAxes}
     */
    public record Place(AbsoluteDate date, PVCoordinates state, double mu, boolean inTeme, boolean forward, Aim aim, double speed) { }

    /** The change of velocity (m/s) in the satellite frame by each impulse, or null where it cannot be computed. */
    public static List<Vector3D> impulses(RustContext c, List<Place> all) {
        return run(AIMS, 4, c, all).stream().map(x -> x[3] == 0 ? null : new Vector3D(x[0], x[1], x[2])).toList();
    }

    /** The mean semi-major axis (m) that each satellite has with another speed in the same direction, and its derivative by the speed; null where there is none. */
    public static List<double[]> meanAxes(RustContext c, List<Place> all) {
        return run(AXES, 3, c, all).stream().map(x -> x[2] == 0 ? null : Arrays.copyOf(x, 2)).toList();
    }

    private static List<double[]> run(MethodHandle what, int width, RustContext c, List<Place> all) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(SIZE * all.size(), 8), out = arena.allocate(8L * width * all.size(), 8);
            for (int i = 0; i < all.size(); i++) {
                Place p = all.get(i);
                MemorySegment o = in.asSlice(SIZE * i, SIZE);
                o.set(JAVA_LONG, 0, p.date.getSeconds());
                o.set(JAVA_LONG, 8, p.date.getAttoSeconds());
                Vector3D x = p.state.getPosition(), v = p.state.getVelocity();
                MemorySegment.copy(new double[] {x.getX(), x.getY(), x.getZ(), v.getX(), v.getY(), v.getZ(), p.mu}, 0, o, JAVA_DOUBLE, 16, 7);
                MemorySegment.copy(p.aim.numbers, 0, o, JAVA_DOUBLE, 72, NUMBERS);
                o.set(JAVA_DOUBLE, 72 + 8 * NUMBERS, p.speed);
                o.set(JAVA_INT, 80 + 8 * NUMBERS, p.inTeme ? 1 : 0);
                o.set(JAVA_INT, 84 + 8 * NUMBERS, p.forward ? 1 : 0);
            }
            what.invokeExact(c.handle, (long) all.size(), in, out);
            List<double[]> found = new ArrayList<>();
            for (int i = 0; i < all.size(); i++) found.add(out.asSlice(8L * width * i, 8L * width).toArray(JAVA_DOUBLE));
            return found;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** What an impulse is to do, in the satellite frame. The ones that depend on the state are not undone in a propagation backward, as in Orekit. */
    public record Aim(double[] numbers) implements RustEvents.Part {
        private static Aim of(double... numbers) { return new Aim(Arrays.copyOf(numbers, NUMBERS)); }

        /** ImpulseProvider.of: this change of velocity (m/s), which a propagation backward undoes. */
        public static Aim of(Vector3D deltaV) { return of(0, deltaV.getX(), deltaV.getY(), deltaV.getZ()); }
        /** OsculatingSmaChangeImpulseProvider, with the largest size (m/s), which may be infinite. */
        public static Aim semiMajorAxis(double most, double wanted) { return of(1, most, wanted); }
        /** CircularizingImpulseProvider. */
        public static Aim circular(double most) { return of(2, most); }
        /** RelativeManeuver: the satellite goes on as before, and this changes the velocity (m/s) of a chaser that {@link RustRelativeMotion#escort} carries along, in the axes of its theory. */
        public static Aim chaser(int number, Vector3D deltaV) { return of(7, number, deltaV.getX(), deltaV.getY(), deltaV.getZ()); }
        /** MeanSmaChangeImpulseProvider with a FixedPointConverter. */
        public static Aim meanSemiMajorAxis(double most, double wanted, Mean mean) {
            double[] all = Arrays.copyOf(new double[] {3 + mean.theory.ordinal(), most, wanted, mean.tolerance, mean.limit, mean.damping}, NUMBERS);
            System.arraycopy(mean.field, 0, all, 6, mean.field.length);
            return new Aim(all);
        }

        @Override public long[] code() { return Arrays.stream(numbers).mapToLong(Double::doubleToRawLongBits).toArray(); }
    }

    /** What defines mean elements: BrouwerLyddaneTheory, EcksteinHechlerTheory, TLETheory with its usual template, and DSSTTheory with DSSTZonal alone, whose axis is that of the frame. */
    public enum Theory { BROUWER_LYDDANE, ECKSTEIN_HECHLER, SGP4, DSST }

    /**
     * How they are found.
     * @param field reference radius, central attraction and un-normalized C20 to C60, or nothing for SGP4
     */
    public record Mean(Theory theory, double[] field, double tolerance, int limit, double damping) {
        /** The usual settings of FixedPointConverter. */
        public Mean(Theory theory, double... field) { this(theory, field, 1.0e-12, 100, 1.0); }
        public Mean { if (field.length != (theory == Theory.SGP4 ? 0 : 7)) throw new IllegalArgumentException("a radius, an attraction and five coefficients are needed"); }
    }
}
