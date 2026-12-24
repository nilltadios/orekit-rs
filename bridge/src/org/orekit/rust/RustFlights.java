package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.forces.maneuvers.Control3DVectorCostType;
import org.orekit.orbits.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements;
import org.orekit.rust.RustEvents.*;
import org.orekit.time.*;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/**
 * Satellites on analytical models whose states change on the way: KeplerianPropagator, BrouwerLyddanePropagator, EcksteinHechlerPropagator, TLEPropagator and
 * GNSSPropagator with resetInitialState, resetIntermediateState, ImpulseManeuver and event handlers that change the state. Two-line elements move in TEME, navigation
 * satellites in GCRF or EME2000, the others in the inertial frame of their states.
 */
public final class RustFlights implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_flights_new", FunctionDescriptor.of(ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle OF_TLES = Native.bind("orekit_rs_flights_of_tles", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle OF_MESSAGES = Native.bind("orekit_rs_flights_of_messages", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle FREE = Native.bind("orekit_rs_flights_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle RESET = Native.bind("orekit_rs_flights_reset", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_flights_states", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle RUN = Native.bind("orekit_rs_flights_run",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle MATRICES = Native.bind("orekit_rs_flights_matrices",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final long ROW = 184;

    /** What a new state replaces: everything, or what comes after or before its date up to the next change. */
    public enum How { INITIAL, FORWARD, BACKWARD }

    final MemorySegment handle;
    final int size;

    private RustFlights(MemorySegment handle, int size) { this.handle = handle; this.size = size; }

    /** @param mu central attraction of the motion from the initial states; later states bring their own */
    public static RustFlights keplerian(List<SpacecraftState> states, double mu) { return make(0, states, new double[] {0, mu, 0, 0, 0, 0, 0}, null); }

    /** @param m2 drag coefficients (rad/s²), or null for none */
    public static RustFlights brouwerLyddane(List<SpacecraftState> states, double radius, double mu, double c20, double c30, double c40, double c50, double[] m2) {
        return make(1, states, new double[] {radius, mu, c20, c30, c40, c50, 0}, m2);
    }

    public static RustFlights ecksteinHechler(List<SpacecraftState> states, double radius, double mu, double c20, double c30, double c40, double c50, double c60) {
        return make(2, states, new double[] {radius, mu, c20, c30, c40, c50, c60}, null);
    }

    public static RustFlights of(RustTles tles, double[] masses) {
        if (masses.length != tles.size) throw new IllegalArgumentException("one mass per satellite");
        try (Arena arena = Arena.ofConfined()) {
            return new RustFlights((MemorySegment) OF_TLES.invokeExact(tles.handle, arena.allocateFrom(JAVA_DOUBLE, masses)), masses.length);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** @param eme2000 whether the states are in EME2000 instead of GCRF; events need GCRF */
    public static RustFlights of(List<? extends GNSSOrbitalElements<?>> messages, double[] masses, boolean eme2000) {
        if (masses.length != messages.size()) throw new IllegalArgumentException("one mass per satellite");
        try (Arena arena = Arena.ofConfined()) {
            var h = (MemorySegment) OF_MESSAGES.invokeExact((long) masses.length, RustGnss.messages(arena, messages), arena.allocateFrom(JAVA_DOUBLE, masses), eme2000 ? 1 : 0);
            if (h.address() == 0) throw new IllegalArgumentException("a message is not valid");
            return new RustFlights(h, masses.length);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static RustFlights make(int theory, List<SpacecraftState> states, double[] field, double[] m2) {
        int n = states.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment status = arena.allocate(JAVA_INT, n);
            var h = (MemorySegment) NEW.invokeExact(theory, arena.allocateFrom(JAVA_DOUBLE, field), (long) n, rows(arena, states), arena.allocateFrom(JAVA_DOUBLE, m2 == null ? new double[n] : m2), status);
            if (h.address() == 0) throw new IllegalArgumentException("rejected: " + IntStream.range(0, n).filter(i -> status.getAtIndex(JAVA_INT, i) != 0).mapToObj(i -> i + " " + reason(status.getAtIndex(JAVA_INT, i))).toList());
            return new RustFlights(h, n);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Null for a state that is no orbit. */
    private static RustAnalytical.Status reason(int status) { return status < 0 ? null : RustAnalytical.Status.values()[status]; }

    private static MemorySegment rows(Arena arena, List<SpacecraftState> states) {
        MemorySegment out = arena.allocate(ROW * states.size(), 8);
        for (int i = 0; i < states.size(); i++) {
            MemorySegment s = out.asSlice(ROW * i, ROW);
            Orbit o = states.get(i).getOrbit();
            double[] values = new double[6], rates = new double[6];
            PositionAngleType kind = o instanceof PositionAngleBased<?> p ? p.getCachedPositionAngleType() : PositionAngleType.MEAN;
            o.getType().mapOrbitToArray(o, kind, values, rates);
            s.set(JAVA_LONG, 0, o.getDate().getSeconds());
            s.set(JAVA_LONG, 8, o.getDate().getAttoSeconds());
            MemorySegment.copy(values, 0, s, JAVA_DOUBLE, 16, 6);
            MemorySegment.copy(rates, 0, s, JAVA_DOUBLE, 64, 6);
            s.set(JAVA_DOUBLE, 112, o.getMu());
            s.set(JAVA_DOUBLE, 120, states.get(i).getMass());
            double[] motion = motion(o);
            MemorySegment.copy(motion, 0, s, JAVA_DOUBLE, 128, 6);
            s.set(JAVA_INT, 176, List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL).indexOf(o.getType()));
            s.set(JAVA_INT, 180, List.of(PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE).indexOf(kind));
        }
        return out;
    }

    /** The position and velocity that an orbit keeps besides its elements; NaN if Orekit cannot compute them. */
    private static double[] motion(Orbit o) {
        try { return KeplerParity.state(o.getPVCoordinates()); }
        catch (org.orekit.errors.OrekitException | org.hipparchus.exception.MathRuntimeException e) { double[] none = new double[6]; Arrays.fill(none, Double.NaN); return none; }
    }

    /**
     * Gives satellites new states, one after the other: resetInitialState, or resetIntermediateState forwards or backwards. The states must be in the frame of the satellites.
     * @return OK, or why a state was refused and changed nothing; null if it is no orbit
     */
    public RustAnalytical.Status[] reset(RustContext context, int[] satellites, How[] how, List<SpacecraftState> states) {
        int n = satellites.length;
        if (how.length != n || states.size() != n) throw new IllegalArgumentException("lists of different length");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment status = arena.allocate(JAVA_INT, n);
            RESET.invokeExact(context.handle, handle, (long) n, arena.allocateFrom(JAVA_LONG, IntStream.of(satellites).asLongStream().toArray()),
                arena.allocateFrom(JAVA_INT, Stream.of(how).mapToInt(How::ordinal).toArray()), rows(arena, states), status);
            var out = new RustAnalytical.Status[n];
            for (int i = 0; i < n; i++) {
                if (status.getAtIndex(JAVA_INT, i) == -2) throw new IndexOutOfBoundsException(satellites[i]);
                out[i] = reason(status.getAtIndex(JAVA_INT, i));
            }
            return out;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Fills out with x, y, z, vx, vy, vz, mass per (satellite, date), dates from RustTles.epochs; NaN where a model does not reach. */
    public void states(RustContext context, MemorySegment dates, long m, MemorySegment out, int threads) {
        if (dates.byteSize() < 16 * m || out.byteSize() < 56 * m * size) throw new IllegalArgumentException("buffer too small");
        try { STATES.invokeExact(context.handle, handle, m, dates, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Fills out with the derivatives of position and velocity by those of the initial state, as a new harvester of Orekit gives them, for each satellite at its own m
     * dates; resetIntermediateState and impulses do not change them, except for navigation satellites.
     * @param columns 6; 7 with the derivatives by M2 (Brouwer-Lyddane) or B* last; 21 with those by the parameters of navigation satellites
     * @return for each satellite, whether it has a model, or why not
     */
    public RustAnalytical.Status[] matrices(RustContext context, int columns, MemorySegment dates, long m, MemorySegment out, int threads) {
        if (dates.byteSize() < 16 * size * m || out.byteSize() < 48L * columns * size * m) throw new IllegalArgumentException("buffer too small");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment status = arena.allocate(JAVA_INT, size);
            if ((int) MATRICES.invokeExact(context.handle, handle, columns, m, dates, out, status, threads) != 0) throw new IllegalArgumentException("a satellite without these parameters");
            return RustMatrices.status(status);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** What an event does to the state, where its detector would otherwise stop the propagation. */
    public record Effect(long[] code) implements Part {
        /** The propagation stops. */
        public static final Effect NONE = new Effect(RustEvents.code(0));
        /** The satellite goes on from the state it has, which the model takes as a new one: Action.RESET_DERIVATIVES. */
        public static final Effect RESTART = new Effect(RustEvents.code(1));
        /** Adds to position, velocity and mass in the frame of the satellite: a handler that returns such a state on a CartesianOrbit. */
        public static Effect add(Vector3D position, Vector3D velocity, double mass) { return new Effect(RustEvents.code(2, position, velocity, mass)); }
        /** ImpulseManeuver; attitude overrides the one of the scene unless it is null. */
        public static Effect impulse(Vector3D deltaV, double isp, Control3DVectorCostType cost, RustManeuvers.Law attitude) {
            if (attitude == null) return new Effect(RustEvents.code(3, deltaV, isp, cost, false));
            Rotation q = attitude.rotation();
            return new Effect(RustEvents.code(3, deltaV, isp, cost, true, attitude.id(), q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()));
        }
    }

    public record Watch(Detector detector, Effect effect) implements Part {
        @Override public long[] code() { return RustEvents.code(detector, effect); }
    }

    /** Where a satellite is at the end; NaN if the propagation broke down at that date. */
    public record End(AbsoluteDate date, PVCoordinates state, double mass) { }
    /** The events of each satellite in the order they were met, and where they are at the end. */
    public record Flown(List<Event> events, List<End> ends) { }

    /**
     * Propagates every satellite, forwards or backwards, and changes its state at the events: propagate(start, target) or propagate(target) of Orekit's analytical
     * propagators. The changes stay, and the next propagation starts where this one ended.
     * @param watches the detectors of each satellite, in the order in which they are added to Orekit's propagator
     * @param from null to go on from where the satellites are
     * @param fast interpolate precession-nutation; false gives Orekit's results bit for bit (with exact frames)
     */
    public Flown run(Scene scene, List<List<Watch>> watches, List<AbsoluteDate> from, List<AbsoluteDate> to, boolean fast, int threads) {
        if (watches.size() != size || to.size() != size || from != null && from.size() != size) throw new IllegalArgumentException("lists of different length");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment count = arena.allocate(JAVA_LONG), ends = arena.allocate(72L * size, 8);
            long[] code = watches.stream().flatMapToLong(w -> LongStream.of(RustEvents.code(w))).toArray();
            MemorySegment starts = from == null ? MemorySegment.NULL : RustTles.epochs(arena, from);
            var found = (MemorySegment) RUN.invokeExact(scene.context().handle, handle, RustEvents.watcher(arena, scene, code), starts,
                RustTles.epochs(arena, to), fast ? 1 : 0, ends, threads, count);
            return new Flown(RustEvents.take(found, count), IntStream.range(0, size).mapToObj(i -> {
                MemorySegment e = ends.asSlice(72L * i, 72);
                double[] s = e.asSlice(16).toArray(JAVA_DOUBLE);
                return new End(new AbsoluteDate(new TimeOffset(e.get(JAVA_LONG, 0), e.get(JAVA_LONG, 8))), new PVCoordinates(new Vector3D(s[0], s[1], s[2]), new Vector3D(s[3], s[4], s[5])), s[6]);
            }).toList());
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
