package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.RealMatrix;
import org.orekit.rust.RustCovariance.Representation;
import org.orekit.rust.RustInterpolation.*;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/**
 * An orbit known over a span of time: the counterpart of {@code Ephemeris}, of the ephemeris that a numerical propagator generates, of
 * {@code AggregateBoundedPropagator} and of {@code AdapterPropagator} with {@code J2DifferentialEffect}. What it is made of may be closed before it.
 */
public final class RustStored implements AutoCloseable {
    private static final MethodHandle FLIGHT = Native.bind("orekit_rs_stored_flight", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle TABLE = Native.bind("orekit_rs_stored_table", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle CHAIN = Native.bind("orekit_rs_stored_chain", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle ADAPTED = Native.bind("orekit_rs_stored_adapted", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle SPAN = Native.bind("orekit_rs_stored_span", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_stored_states", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle COVARIANCES = Native.bind("orekit_rs_stored_covariances", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_stored_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final long CHANGE = 456;
    final MemorySegment handle;

    private interface Make { MemorySegment run(Arena arena) throws Throwable; }

    private RustStored(Make make) {
        try (Arena arena = Arena.ofConfined()) { handle = make.run(arena); } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
        if (handle.address() == 0) throw new IllegalArgumentException("Orekit refuses these states, or cannot propagate them");
    }

    /** Propagates numerically, keeping all steps. */
    public static RustStored flight(RustContext c, RustPropagation.Settings set, RustPropagation.Job job, List<RustManeuvers.Maneuver> maneuvers) {
        return new RustStored(arena -> {
            MemorySegment all = RustManeuvers.write(arena, List.of(maneuvers));
            MemorySegment[] made = new MemorySegment[1];
            RustPropagation.run(set, List.of(job), List.of(), (s, n, jobs, m, epochs, out, calls) -> {
                made[0] = (MemorySegment) FLIGHT.invokeExact(c.handle, s, jobs, (long) maneuvers.size(), all);
                return 0;
            });
            return made[0];
        });
    }

    /** Covariances for the states of a table; see {@link RustInterpolation#covariances}. */
    public record Covariances(RealMatrix[] matrices, Representation from, Representation to, int step, Use nodes, Use path) { }

    /**
     * States between which is interpolated as by {@link RustInterpolation#states}; other values than orbits, masses and attitudes are left out.
     * @param covariances or null
     */
    public static RustStored table(Samples s, double threshold, Use path, Use mass, Use attitude, Covariances covariances) {
        return new RustStored(arena -> {
            MemorySegment c = MemorySegment.NULL;
            if (covariances != null) {
                c = arena.allocate(48, 8);
                c.set(ADDRESS, 0, RustCovariance.write(arena, covariances.matrices));
                c.set(ADDRESS, 8, covariances.from.write(arena));
                c.set(ADDRESS, 16, covariances.to.write(arena));
                c.set(ADDRESS, 24, RustInterpolation.write(arena, covariances.nodes));
                c.set(ADDRESS, 32, RustInterpolation.write(arena, covariances.path));
                c.set(JAVA_LONG, 40, covariances.step);
            }
            return (MemorySegment) TABLE.invokeExact(RustInterpolation.write(arena, s), RustInterpolation.write(arena, path, mass, attitude), threshold, c);
        });
    }

    /** Each part is used from its earliest date until that of the next one; the attitudes are those of the parts. */
    public static RustStored chain(List<RustStored> parts) {
        return new RustStored(arena -> {
            MemorySegment all = arena.allocate(ADDRESS, parts.size());
            for (int i = 0; i < parts.size(); i++) all.setAtIndex(ADDRESS, i, parts.get(i).handle);
            return (MemorySegment) CHAIN.invokeExact((long) parts.size(), all);
        });
    }

    /**
     * A small change of an orbit at a date: the orbits without and with it, or with {@code with} null an impulse (m/s, in the frame of the orbit).
     * @param before whether the effect applies to earlier dates too
     * @param radius of the Earth (m), as in the gravity field with {@code mu} and {@code j2}
     */
    public record Change(AbsoluteDate date, Row without, Row with, Vector3D impulse, boolean before, double radius, double mu, double j2) { }

    /** This orbit with the drift by J2 that each change causes. */
    public RustStored with(List<Change> changes) {
        return new RustStored(arena -> {
            MemorySegment all = write(arena, changes);
            return (MemorySegment) ADAPTED.invokeExact(handle, (long) changes.size(), all);
        });
    }

    static MemorySegment write(Arena arena, List<Change> changes) {
        MemorySegment all = arena.allocate(CHANGE * changes.size(), 8);
        for (int i = 0; i < changes.size(); i++) {
            Change c = changes.get(i);
            MemorySegment o = all.asSlice(CHANGE * i, CHANGE);
            MemorySegment.copy(RustTles.epochs(arena, List.of(c.date)), 0, o, 0, 16);
            MemorySegment.copy(RustInterpolation.write(arena, List.of(c.without, c.with == null ? c.without : c.with)), 0, o, 16, 2 * RustInterpolation.ROW);
            double[] v = c.impulse == null ? new double[3] : c.impulse.toArray();
            MemorySegment.copy(new double[] {v[0], v[1], v[2], c.radius, c.mu, c.j2}, 0, o, JAVA_DOUBLE, 400, 6);
            o.set(JAVA_INT, 448, c.before ? 1 : 0);
            o.set(JAVA_INT, 452, c.with == null ? 1 : 0);
        }
        return all;
    }

    /** The earliest and the latest date. */
    public AbsoluteDate[] span() {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(32, 8);
            SPAN.invokeExact(handle, out);
            return new AbsoluteDate[] {date(out, 0), date(out, 16)};
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static AbsoluteDate date(MemorySegment s, long at) {
        return new AbsoluteDate(AbsoluteDate.ARBITRARY_EPOCH, new org.orekit.time.TimeOffset(s.get(JAVA_LONG, at), s.get(JAVA_LONG, at + 8)).subtract(AbsoluteDate.ARBITRARY_EPOCH));
    }

    /** State at a date; the orbit has no type and the rest is not a number where Orekit throws. */
    public record State(Row orbit, double mass, double massRate, double[] attitude) { }

    public State[] at(List<AbsoluteDate> dates) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment rows = arena.allocate(RustInterpolation.ROW * n, 8), others = arena.allocate(JAVA_DOUBLE, 12L * n);
            long failed = (long) STATES.invokeExact(handle, (long) n, RustTles.epochs(arena, dates), rows, others);
            Row[] orbits = RustInterpolation.read(rows, n);
            State[] out = new State[n];
            for (int i = 0; i < n; i++)
                out[i] = new State(orbits[i], others.getAtIndex(JAVA_DOUBLE, 12L * i), others.getAtIndex(JAVA_DOUBLE, 12L * i + 1), RustInterpolation.doubles(others, 96L * i + 16, 10));
            return out;
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** Covariances of a table, not numbers where there are none or Orekit throws. */
    public RealMatrix[] covariances(List<AbsoluteDate> dates) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 36L * n);
            long failed = (long) COVARIANCES.invokeExact(handle, (long) n, RustTles.epochs(arena, dates), out);
            RealMatrix[] all = new RealMatrix[n];
            for (int i = 0; i < n; i++) all[i] = RustInterpolation.matrix(out, i);
            return all;
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
