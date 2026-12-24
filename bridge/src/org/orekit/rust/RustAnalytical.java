package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import org.orekit.orbits.*;
import org.orekit.propagation.PropagationType;

import static java.lang.foreign.ValueLayout.*;

/** A list of orbits following the Brouwer-Lyddane or Eckstein-Hechler model in Rust, with the positions, velocities and
 * mean elements of BrouwerLyddanePropagator and EcksteinHechlerPropagator. */
public final class RustAnalytical implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_analytical_new", FunctionDescriptor.of(ADDRESS, JAVA_INT, JAVA_INT, ADDRESS,
        JAVA_DOUBLE, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle FREE = Native.bind("orekit_rs_analytical_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_analytical_states",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final PositionAngleType[] KINDS = {PositionAngleType.MEAN, PositionAngleType.ECCENTRIC, PositionAngleType.TRUE};

    /** Why an orbit has no model, in the order Rust numbers them; OK if it has one. */
    public enum Status { OK, BELOW_REFERENCE_RADIUS, TOO_ECCENTRIC, NOT_CONVERGED, ALMOST_EQUATORIAL, ALMOST_CRITICAL_INCLINATION, NOT_ELLIPTIC,
        CONIC_MISMATCH, NEGATIVE_ECCENTRICITY, ANOMALY_OUT_OF_RANGE, ECCENTRIC_LATITUDE, SINGULAR, FIXED }

    /** Mean elements: a, e, i, argument of perigee, node, anomaly (Brouwer-Lyddane), or a, ex, ey, i, node, latitude
     * argument (Eckstein-Hechler); the last one is of the given type. */
    public record Mean(Status status, double[] elements, PositionAngleType type) { }

    final MemorySegment handle;
    private final Mean[] mean;

    /** @param m2 drag coefficient (rad/s²) of every orbit, or null for none */
    public static RustAnalytical brouwerLyddane(List<? extends Orbit> orbits, PropagationType type, double radius, double mu,
            double c20, double c30, double c40, double c50, double[] m2, int threads) {
        return new RustAnalytical(0, orbits, type, new double[] {radius, mu, c20, c30, c40, c50, 0}, m2, 0, -1, threads);
    }

    public static RustAnalytical ecksteinHechler(List<? extends Orbit> orbits, PropagationType type, double radius, double mu,
            double c20, double c30, double c40, double c50, double c60, int threads) {
        return new RustAnalytical(1, orbits, type, new double[] {radius, mu, c20, c30, c40, c50, c60}, null, 0, -1, threads);
    }

    /** @param limit largest number of iterations for mean elements, negative for the usual tolerance and limit */
    RustAnalytical(int theory, List<? extends Orbit> orbits, PropagationType type, double[] field, double[] m2, double tolerance, int limit, int threads) {
        int n = orbits.size();
        mean = new Mean[n];
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(88L * n, 8), out = arena.allocate(48L * n, 8), kinds = arena.allocate(JAVA_INT, n), status = arena.allocate(JAVA_INT, n);
            for (int i = 0; i < n; i++) {
                Orbit o = orbits.get(i);
                double[] e = new double[8];
                PositionAngleType kind;
                if (theory == 0) {
                    KeplerianOrbit k = (KeplerianOrbit) OrbitParamsType.KEPLERIAN.convertType(o);
                    kind = k.getCachedPositionAngleType();
                    OrbitParamsType.KEPLERIAN.mapOrbitToArray(k, kind, e, null);
                } else {
                    CircularOrbit c = (CircularOrbit) OrbitParamsType.CIRCULAR.convertType(o);
                    kind = c.getCachedPositionAngleType();
                    OrbitParamsType.CIRCULAR.mapOrbitToArray(c, kind, e, null);
                }
                e[6] = o.getMu();
                e[7] = m2 == null ? 0 : m2[i];
                MemorySegment.copy(e, 0, in, JAVA_DOUBLE, 88L * i, 8);
                in.set(JAVA_LONG, 88L * i + 64, o.getDate().getSeconds());
                in.set(JAVA_LONG, 88L * i + 72, o.getDate().getAttoSeconds());
                in.set(JAVA_LONG, 88L * i + 80, List.of(KINDS).indexOf(kind));
            }
            handle = (MemorySegment) NEW.invokeExact(theory, type == PropagationType.MEAN ? 0 : 1, arena.allocateFrom(JAVA_DOUBLE, field), tolerance, limit, (long) n,
                in, out, kinds, status, threads);
            if (handle.address() == 0) throw new IllegalStateException();
            for (int i = 0; i < n; i++)
                mean[i] = new Mean(Status.values()[status.getAtIndex(JAVA_INT, i)], out.asSlice(48L * i, 48).toArray(JAVA_DOUBLE), KINDS[kinds.getAtIndex(JAVA_INT, i)]);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Mean elements of an orbit at its own date, or why it was rejected. */
    public Mean mean(int orbit) { return mean[orbit]; }

    /** Fills out with x, y, z, vx, vy, vz per (orbit, date), dates from RustTles.epochs; returns how many states are NaN. */
    public long states(MemorySegment dates, long m, MemorySegment out, int threads) {
        if (dates.byteSize() < 16 * m || out.byteSize() < 48 * m * mean.length) throw new IllegalArgumentException("buffer too small");
        try { return (long) STATES.invokeExact(handle, m, dates, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
