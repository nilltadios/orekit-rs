package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** A gravity field held by Rust, and numerical propagation (Dormand-Prince 8(5,3), Cartesian, GCRF) with it. */
public final class RustGravity implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_gravity_new",
        FunctionDescriptor.of(ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_gravity_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle ACCELERATION = Native.bind("orekit_rs_gravity_acceleration",
        FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle PROPAGATE = Native.bind("orekit_rs_propagate", FunctionDescriptor.of(JAVA_LONG,
        ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_INT, JAVA_INT, ADDRESS));
    final MemorySegment handle;

    /** Copies the coefficients as they are at the given date. */
    public RustGravity(NormalizedSphericalHarmonicsProvider field, AbsoluteDate date) {
        int degree = field.getMaxDegree(), order = field.getMaxOrder();
        var harmonics = field.onDate(date);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment cs = arena.allocate(JAVA_DOUBLE, 2L * (order + 1) * (degree + 1));
            long i = 0;
            for (int m = 0; m <= order; m++) for (int n = Math.max(2, m); n <= degree; n++) {
                cs.setAtIndex(JAVA_DOUBLE, i++, harmonics.getNormalizedCnm(n, m));
                cs.setAtIndex(JAVA_DOUBLE, i++, harmonics.getNormalizedSnm(n, m));
            }
            handle = (MemorySegment) NEW.invokeExact((long) degree, (long) order, field.getAe(), field.getMu(), cs);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    public void acceleration(long n, MemorySegment positions, MemorySegment out) {
        if (positions.byteSize() < 24 * n || out.byteSize() < 24 * n) throw new IllegalArgumentException("buffer too small");
        try { ACCELERATION.invokeExact(handle, n, positions, out); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** One satellite to propagate, with the tolerances Orekit would use. */
    public record Job(AbsoluteDate start, PVCoordinates pv, double mass, double[][] tolerances, AbsoluteDate end) { }

    /** Forces besides the central attraction; null or empty parts are left out. */
    public record Forces(RustGravity gravity, RustEphemeris ephemeris, Set<RustEphemeris.Body> bodies, boolean relativity) {
        public static Forces of(RustGravity gravity) { return new Forces(gravity, null, Set.of(), false); }
    }

    /**
     * Results as x, y, z, vx, vy, vz, mass; NaN where the propagation failed. The last entry holds the number of force evaluations.
     * @param fast interpolate precession-nutation; false gives Orekit's results bit for bit (with exact frames)
     */
    public static double[][] propagate(RustContext c, Forces forces, double mu, List<Job> jobs, double minStep, double maxStep, boolean fast, int threads) {
        int n = jobs.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment s = arena.allocate(200L * n, 8), calls = arena.allocate(JAVA_LONG);
            for (int i = 0; i < n; i++) {
                Job j = jobs.get(i);
                MemorySegment o = s.asSlice(200L * i, 200);
                AbsoluteDate[] d = {j.start, j.end};
                for (int k = 0; k < 2; k++) { o.setAtIndex(JAVA_LONG, 2 * k, d[k].getSeconds()); o.setAtIndex(JAVA_LONG, 2 * k + 1, d[k].getAttoSeconds()); }
                double[] p = j.pv.getPosition().toArray(), v = j.pv.getVelocity().toArray();
                for (int k = 0; k < 3; k++) { o.setAtIndex(JAVA_DOUBLE, 4 + k, p[k]); o.setAtIndex(JAVA_DOUBLE, 7 + k, v[k]); }
                o.setAtIndex(JAVA_DOUBLE, 10, j.mass);
                for (int k = 0; k < 7; k++) { o.setAtIndex(JAVA_DOUBLE, 11 + k, j.tolerances[0][k]); o.setAtIndex(JAVA_DOUBLE, 18 + k, j.tolerances[1][k]); }
            }
            MemorySegment field = forces.gravity == null ? MemorySegment.NULL : forces.gravity.handle;
            MemorySegment planets = forces.ephemeris == null ? MemorySegment.NULL : forces.ephemeris.handle;
            long failed = (long) PROPAGATE.invokeExact(c.handle, field, planets, RustEphemeris.bits(forces.bodies), forces.relativity ? 1 : 0, mu, (long) n, s, minStep, maxStep, fast ? 1 : 0, threads, calls);
            double[][] out = new double[n + 1][];
            for (int i = 0; i < n; i++) out[i] = s.asSlice(200L * i + 32, 56).toArray(JAVA_DOUBLE);
            out[n] = new double[] {calls.get(JAVA_LONG, 0)};
            return out;
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
