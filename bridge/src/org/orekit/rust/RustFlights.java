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
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Satellites on analytical models whose states change on the way: KeplerianPropagator, BrouwerLyddanePropagator, EcksteinHechlerPropagator, TLEPropagator and
 * GNSSPropagator with resetInitialState, resetIntermediateState, ImpulseManeuver and event handlers that change the state. Two-line elements move in TEME, navigation
 * satellites in GCRF or EME2000, the others in the inertial frame of their states.
 */
public final class RustFlights implements AutoCloseable {
    private static final MethodHandle CORRECT = Native.bind("orekit_rs_flights_correct", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle NEW = Native.bind("orekit_rs_flights_new", FunctionDescriptor.of(ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle OF_TLES = Native.bind("orekit_rs_flights_of_tles", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle OF_MESSAGES = Native.bind("orekit_rs_flights_of_messages", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle WITH_EFFECTS = Native.bind("orekit_rs_flights_with_effects", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle JOINED = Native.bind("orekit_rs_flights_joined", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_flights_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle RESET = Native.bind("orekit_rs_flights_reset", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_flights_states", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle RUN = Native.bind("orekit_rs_flights_run",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle MATRICES = Native.bind("orekit_rs_flights_matrices",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final long ROW = 232;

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

    /** A small effect that is added to the motion of a satellite. */
    public sealed interface SmallEffect permits SmallImpulse, Drift { }

    /**
     * SmallManeuverAnalyticalModel.
     * @param state the satellite at the date of the impulse, in its frame
     * @param elements the ones that are changed, or null for those that Orekit chooses
     * @param deltaV in the frame of the state
     */
    public record SmallImpulse(SpacecraftState state, OrbitParamsType elements, Vector3D deltaV, double isp) implements SmallEffect { }

    /**
     * J2DifferentialEffect.
     * @param state the satellite before the change, whose drift is compared
     * @param change what changes the orbit, or null if it changes to the orbit of
     * @param with an orbit at the same date
     * @param before whether the effect holds before the date of the change too
     */
    public record Drift(SpacecraftState state, SmallImpulse change, Orbit with, boolean before, double radius, double mu, double j2) implements SmallEffect { }

    private static final List<OrbitParamsType> SETS = List.of(OrbitParamsType.CARTESIAN, OrbitParamsType.KEPLERIAN, OrbitParamsType.CIRCULAR, OrbitParamsType.EQUINOCTIAL);

    /**
     * AdapterPropagator: the same satellites, each with small effects that are added to its motion in this order. They are copies, so that later changes of these satellites do not
     * change them.
     */
    public RustFlights withEffects(List<List<SmallEffect>> effects) {
        if (effects.size() != size) throw new IllegalArgumentException("one list per satellite");
        int n = effects.stream().mapToInt(List::size).sum(), k = 0;
        long row = 24 + 2 * ROW + 56;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(row * n, 8), refused = arena.allocate(JAVA_LONG);
            for (int i = 0; i < size; i++) for (SmallEffect e : effects.get(i)) {
                MemorySegment s = out.asSlice(row * k++, row);
                SmallImpulse impulse = e instanceof Drift d ? d.change : (SmallImpulse) e;
                SpacecraftState state = e instanceof Drift d ? d.state : impulse.state;
                s.set(JAVA_LONG, 0, i);
                s.set(JAVA_INT, 8, e instanceof SmallImpulse ? 0 : impulse == null ? 1 : 2);
                s.set(JAVA_INT, 12, impulse == null || impulse.elements == null ? -1 : SETS.indexOf(impulse.elements));
                MemorySegment.copy(rows(arena, List.of(state)), 0, s, 24, ROW);
                if (impulse != null) MemorySegment.copy(new double[] {impulse.deltaV.getX(), impulse.deltaV.getY(), impulse.deltaV.getZ(), impulse.isp}, 0, s, JAVA_DOUBLE, 24 + 2 * ROW, 4);
                if (e instanceof Drift d) {
                    s.set(JAVA_LONG, 16, d.before ? 1 : 0);
                    if (impulse == null) MemorySegment.copy(rows(arena, List.of(state), List.of(d.with)), 0, s, 24 + ROW, ROW);
                    MemorySegment.copy(new double[] {d.radius, d.mu, d.j2}, 0, s, JAVA_DOUBLE, 56 + 2 * ROW, 3);
                }
            }
            var h = (MemorySegment) WITH_EFFECTS.invokeExact(handle, (long) n, out, refused);
            if (h.address() == 0) throw new IllegalArgumentException("effect " + refused.get(JAVA_LONG, 0) + " cannot be computed");
            return new RustFlights(h, size);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A satellite as it is now, from one date to another. */
    public record Stretch(RustFlights flights, int satellite, AbsoluteDate start, AbsoluteDate end) { }

    /** The first and last date of all parts of a satellite, as AggregateBoundedPropagator gives them. */
    public record Dates(AbsoluteDate start, AbsoluteDate end) { }

    /**
     * AggregateBoundedPropagator over what the propagators' getEphemerisGenerator gives: satellites that follow the parts one after the other. Their states cannot be changed.
     * @param dates gets the first and last date of each one, unless null
     */
    public static RustFlights joined(List<List<Stretch>> parts, List<Dates> dates) {
        int n = parts.size(), k = 0;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment rows = arena.allocate(48L * parts.stream().mapToInt(List::size).sum(), 8), spans = arena.allocate(32L * n, 8);
            for (List<Stretch> own : parts) for (Stretch p : own) {
                MemorySegment row = rows.asSlice(48L * k++, 48);
                row.set(ADDRESS, 0, p.flights.handle);
                row.set(JAVA_LONG, 8, p.satellite);
                MemorySegment.copy(RustTles.epochs(arena, List.of(p.start, p.end)), 0, row, 16, 32);
            }
            var h = (MemorySegment) JOINED.invokeExact((long) n, arena.allocateFrom(JAVA_LONG, parts.stream().mapToLong(List::size).toArray()), rows, spans);
            if (h.address() == 0) throw new IllegalArgumentException("a satellite without parts, or with parts in different frames");
            for (int i = 0; dates != null && i < n; i++) dates.add(new Dates(date(spans, 32L * i), date(spans, 32L * i + 16)));
            return new RustFlights(h, n);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static AbsoluteDate date(MemorySegment s, long at) { return new AbsoluteDate(new TimeOffset(s.get(JAVA_LONG, at), s.get(JAVA_LONG, at + 8))); }

    /** Null for a state that is no orbit. */
    private static RustAnalytical.Status reason(int status) { return status < 0 ? null : RustAnalytical.Status.values()[status]; }

    static MemorySegment rows(Arena arena, List<SpacecraftState> states) { return rows(arena, states, states.stream().map(SpacecraftState::getOrbit).toList()); }

    private static MemorySegment rows(Arena arena, List<SpacecraftState> states, List<Orbit> orbits) {
        MemorySegment out = arena.allocate(ROW * states.size(), 8);
        for (int i = 0; i < states.size(); i++) {
            MemorySegment s = out.asSlice(ROW * i, ROW);
            Orbit o = orbits.get(i);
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
            MemorySegment.copy(equinoctial(o), 0, s, JAVA_DOUBLE, 176, 6);
            s.set(JAVA_INT, 224, SETS.indexOf(o.getType()));
            s.set(JAVA_INT, 228, List.of(PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE).indexOf(kind));
        }
        return out;
    }

    /** What a CartesianOrbit keeps of the EquinoctialOrbit that it was made from, and from which Orekit makes elements again; NaN if there is nothing but position and velocity. */
    private static double[] equinoctial(Orbit o) {
        double[] none = new double[6];
        Arrays.fill(none, Double.NaN);
        if (o.getType() != OrbitParamsType.CARTESIAN || !(o.getE() < 1)) return none;
        try {
            double[] kept = longitude(o), plain = longitude(new CartesianOrbit(o.getPVCoordinates(), o.getFrame(), o.getMu()));
            return Arrays.equals(kept, plain) ? none : kept;
        } catch (org.orekit.errors.OrekitException e) { return none; } // it was not made from any, and Orekit cannot make them
    }

    private static double[] longitude(Orbit o) {
        return new double[] {o.getEquinoctialEx(), o.getEquinoctialEy(), o.getLv(), o.getEquinoctialExDot(), o.getEquinoctialEyDot(), o.getLvDot()};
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
        public static Effect impulse(Vector3D deltaV, double isp, Control3DVectorCostType cost, RustManeuvers.Law attitude) { return impulse(RustImpulses.Aim.of(deltaV), isp, cost, attitude); }
        /** The same with a size that may depend on the state. */
        public static Effect impulse(RustImpulses.Aim aim, double isp, Control3DVectorCostType cost, RustManeuvers.Law attitude) {
            if (attitude == null) return new Effect(RustEvents.code(3, aim, isp, cost, false));
            Rotation q = attitude.rotation();
            return new Effect(RustEvents.code(3, aim, isp, cost, true, attitude.id(), q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()));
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
    public Flown run(Scene scene, List<List<Watch>> watches, List<AbsoluteDate> from, List<AbsoluteDate> to, boolean fast, int threads) { return run(scene, watches, from, to, fast, threads, new long[0]); }

    /** A law that works in the frames of a tree, for a flight whose states are in the frame with this number there, and laws of single impulses, by the numbers of their detectors. */
    public record Facing(RustFrameTree tree, int frame, RustFramedAttitudes.Law law, Map<Integer, RustFramedAttitudes.Law> impulses) { }

    /** With the attitude at the end as seen from the frame of the flight. */
    public record Faced(Flown flown, AngularCoordinates attitude) { }

    /** The same for the only satellite here, whose attitude is that of the law and not the one of the scene. */
    public Faced run(Scene scene, List<Watch> watches, AbsoluteDate from, AbsoluteDate to, Facing facing) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment attitude = arena.allocate(80, 8);
            long[] own = facing.impulses.entrySet().stream().flatMapToLong(e -> LongStream.of(RustEvents.code(e.getKey(), e.getValue()))).toArray();
            Flown flown = run(scene, List.of(watches), from == null ? null : List.of(from), List.of(to), false, 1,
                RustEvents.code(facing.tree.handle.address(), facing.frame, facing.law, facing.impulses.size(), own, attitude.address()));
            double[] a = attitude.toArray(JAVA_DOUBLE);
            return new Faced(flown, new AngularCoordinates(new Rotation(a[0], a[1], a[2], a[3], false), new Vector3D(a[4], a[5], a[6]), new Vector3D(a[7], a[8], a[9])));
        }
    }

    private Flown run(Scene scene, List<List<Watch>> watches, List<AbsoluteDate> from, List<AbsoluteDate> to, boolean fast, int threads, long[] rest) {
        if (watches.size() != size || to.size() != size || from != null && from.size() != size) throw new IllegalArgumentException("lists of different length");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment count = arena.allocate(JAVA_LONG), ends = arena.allocate(72L * size, 8);
            long[] code = LongStream.concat(watches.stream().flatMapToLong(w -> LongStream.of(RustEvents.code(w))), LongStream.of(rest)).toArray();
            MemorySegment starts = from == null ? MemorySegment.NULL : RustTles.epochs(arena, from);
            var found = (MemorySegment) RUN.invokeExact(scene.context().handle, handle, RustEvents.watcher(arena, scene, code), starts,
                RustTles.epochs(arena, to), fast ? 1 : 0, ends, threads, count);
            return new Flown(RustEvents.take(found, count), IntStream.range(0, size).mapToObj(i -> {
                MemorySegment e = ends.asSlice(72L * i, 72);
                double[] s = e.asSlice(16).toArray(JAVA_DOUBLE);
                return new End(date(e, 0), new PVCoordinates(new Vector3D(s[0], s[1], s[2]), new Vector3D(s[3], s[4], s[5])), s[6]);
            }).toList());
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Two positions to join in the frame of a satellite, with a guess of the velocity at the first one.
     * @param mu central attraction of its initial state
     */
    public record Joining(AbsoluteDate start, Vector3D from, Vector3D velocity, double mass, double mu, AbsoluteDate end, Vector3D to) { }

    /**
     * Gives each satellite the velocity that leads it to the wanted position, with {@code LambertDifferentialCorrector}; see {@link RustControl#correct}.
     * @param watches as for {@link #run}: impulses on the way, and events that may stop the satellite
     */
    public List<RustControl.Corrected> correct(Scene scene, List<List<Watch>> watches, List<Joining> jobs, RustControl.Correcting how) {
        if (watches.size() != size || jobs.size() != size) throw new IllegalArgumentException("lists of different length");
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(120L * size, 8), rows = arena.allocate(RustControl.Corrected.SIZE * size, 8);
            for (int i = 0; i < size; i++) {
                Joining j = jobs.get(i);
                MemorySegment.copy(RustTles.epochs(arena, List.of(j.start, j.end)), 0, in, 120L * i, 32);
                double[] rest = new double[11];
                System.arraycopy(j.from.toArray(), 0, rest, 0, 3);
                System.arraycopy(j.to.toArray(), 0, rest, 3, 3);
                System.arraycopy(j.velocity.toArray(), 0, rest, 6, 3);
                rest[9] = j.mass;
                rest[10] = j.mu;
                MemorySegment.copy(rest, 0, in, JAVA_DOUBLE, 120L * i + 32, 11);
            }
            long[] code = watches.stream().flatMapToLong(w -> LongStream.of(RustEvents.code(w))).toArray();
            if ((int) CORRECT.invokeExact(scene.context().handle, handle, RustEvents.watcher(arena, scene, code), in, how.write(arena), rows) != 0) throw new IllegalArgumentException("these detectors cannot be used here");
            return RustControl.Corrected.read(rows);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
