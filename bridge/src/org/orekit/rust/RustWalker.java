package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.orbits.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Constellations of satellites spread evenly around the Earth: the counterpart of {@code WalkerConstellation}. */
public record RustWalker(int t, int p, int f, WalkerConstellation.Pattern pattern) {
    /** A place in the constellation. */
    public record Slot(int plane, double satellite) { }
    /** The orbit in a slot: elements of the kind of the reference orbit with the wanted kind of angle, or position and velocity again, and position and velocity. */
    public record Built(double[] elements, PVCoordinates pv) { }

    private static final MethodHandle WALKER = Native.bind("orekit_rs_walker",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    /** Orbits in some slots given that in a known one; in contrast to Orekit, that of the known slot is computed too if it is wanted. */
    public List<Built> build(Slot known, Orbit orbit, PositionAngleType type, List<Slot> slots) {
        double[] elements = new double[6];
        orbit.getType().mapOrbitToArray(orbit, type, elements, null);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(16L * slots.size(), 8), out = arena.allocate(96L * slots.size(), 8), from = arena.allocate(16, 8);
            write(from, 0, known);
            for (int i = 0; i < slots.size(); i++) write(in, 16L * i, slots.get(i));
            int status = (int) WALKER.invokeExact(t, p, f, pattern == WalkerConstellation.Pattern.STAR ? 1 : 0, orbit.getMu(), RustElements.id(orbit.getType()), RustElements.id(type), from,
                arena.allocateFrom(JAVA_DOUBLE, elements), (long) slots.size(), in, out);
            if (status != 0) throw new IllegalArgumentException("the satellites cannot be shared out evenly");
            List<Built> all = new ArrayList<>();
            for (int i = 0; i < slots.size(); i++) {
                double[] x = out.asSlice(96L * i, 96).toArray(JAVA_DOUBLE);
                all.add(new Built(Arrays.copyOf(x, 6), new PVCoordinates(new Vector3D(x[6], x[7], x[8]), new Vector3D(x[9], x[10], x[11]))));
            }
            return all;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static void write(MemorySegment to, long at, Slot s) {
        to.set(JAVA_DOUBLE, at, s.satellite);
        to.set(JAVA_INT, at + 8, s.plane);
    }
}
