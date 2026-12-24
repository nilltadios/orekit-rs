package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.hipparchus.linear.*;
import org.orekit.frames.LOFType;
import org.orekit.orbits.*;
import org.orekit.propagation.PropagationType;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Covariances of many satellites: propagation and changes of variables and local orbital frames, as {@code StateCovariance} does. */
public final class RustCovariance {
    static final MethodHandle CONVERT = Native.bind("orekit_rs_covariances", FunctionDescriptor.of(JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_DOUBLE, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle ANALYTICAL = Native.bind("orekit_rs_analytical_covariances", FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS,
        ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle TLES = Native.bind("orekit_rs_tles_covariances", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle GNSS = Native.bind("orekit_rs_gnss_covariances", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS,
        ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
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

    /** Covariances at the start of orbits: what they are about, there and after propagation, and what to convert them to then, which can be the same. */
    public record Reference(RealMatrix[] covariances, Representation about, Representation to) {
        /** Rotating frames need the acceleration of the model, which is only that of the central body in two-body motion and for two-line elements. */
        private void inertial() {
            for (Representation r : List.of(about, to)) if (r.frame != null && !r.frame.isQuasiInertial()) throw new IllegalArgumentException("only inertial local orbital frames: " + r.frame);
        }
    }

    /**
     * Fills out with the covariances of each orbit at its m dates (those of RustTles.epochs), by rows, NaN where Orekit throws: like {@code StateCovarianceMatrixProvider} on the propagator, with the
     * reference at its start. All dates of the first orbit come first.
     * @param type whether the orbits are mean or osculating ones; two-body motion ignores it
     * @param orbits from {@code getInitialState()} of the propagators
     * @param m2 drag coefficient (rad/s²) of every orbit for Brouwer-Lyddane, or null for none
     * @return for each orbit, whether it has a model, or why not
     */
    public static RustAnalytical.Status[] along(RustMatrices.Theory theory, RustMatrices.Field field, PropagationType type, List<? extends Orbit> orbits, double[] m2, Reference reference,
            MemorySegment dates, long m, MemorySegment out, int threads) {
        long n = orbits.size();
        check(reference, n, dates, m, out);
        if (theory != RustMatrices.Theory.KEPLER) reference.inertial();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(136 * n, 8), status = arena.allocate(JAVA_INT, n), f = RustMatrices.write(arena, field);
            for (int i = 0; i < n; i++) {
                Orbit o = orbits.get(i);
                PositionAngleType angle = switch (o) {
                    case KeplerianOrbit k -> k.getCachedPositionAngleType(); case CircularOrbit c -> c.getCachedPositionAngleType(); case EquinoctialOrbit e -> e.getCachedPositionAngleType(); default -> PositionAngleType.TRUE;
                };
                double[] elements = new double[6];
                if (o.getType() != OrbitParamsType.CARTESIAN) o.getType().mapOrbitToArray(o, angle, elements, null);
                // it may have kept those it was made from
                else if (o.getA() > 0) OrbitParamsType.EQUINOCTIAL.mapOrbitToArray(o, PositionAngleType.TRUE, elements, null);
                else java.util.Arrays.fill(elements, Double.NaN);
                MemorySegment at = in.asSlice(136L * i, 136);
                at.set(JAVA_INT, 0, List.of(SETS).indexOf(o.getType()));
                at.set(JAVA_INT, 4, List.of(ANGLES).indexOf(angle));
                MemorySegment.copy(elements, 0, at, JAVA_DOUBLE, 8, 6);
                PVCoordinates pv = o.getPVCoordinates();
                MemorySegment.copy(pv.getPosition().toArray(), 0, at, JAVA_DOUBLE, 56, 3);
                MemorySegment.copy(pv.getVelocity().toArray(), 0, at, JAVA_DOUBLE, 80, 3);
                at.set(JAVA_DOUBLE, 104, o.getMu());
                at.set(JAVA_DOUBLE, 112, m2 == null ? 0 : m2[i]);
                at.set(JAVA_LONG, 120, o.getDate().getSeconds());
                at.set(JAVA_LONG, 128, o.getDate().getAttoSeconds());
            }
            int code = (int) ANALYTICAL.invokeExact(theory.ordinal(), type == PropagationType.OSCULATING ? 1 : 0, f, n, in, m, dates, reference.about.write(arena), reference.to.write(arena),
                write(arena, reference.covariances), out, status, threads);
            if (code != 0) throw new IllegalArgumentException("unknown frame");
            return RustMatrices.status(status);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** The same for two-line elements, from their epoch, in TEME. */
    public static RustAnalytical.Status[] along(RustTles tles, Reference reference, MemorySegment dates, long m, MemorySegment out, int threads) {
        check(reference, tles.size, dates, m, out);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment status = arena.allocate(JAVA_INT, tles.size);
            int code = (int) TLES.invokeExact(tles.handle, m, dates, reference.about.write(arena), reference.to.write(arena), write(arena, reference.covariances), out, status, threads);
            if (code != 0) throw new IllegalArgumentException("unknown frame");
            return RustMatrices.status(status);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    /** The same for navigation satellites, from the reference date of each message of {@link RustGnss#messages}, in EME2000 or GCRF. */
    public static RustAnalytical.Status[] along(RustContext context, MemorySegment messages, boolean eme2000, Reference reference, MemorySegment dates, long m, MemorySegment out, int threads) {
        long n = messages.byteSize() / RustGnss.BROADCAST;
        check(reference, n, dates, m, out);
        reference.inertial();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment status = arena.allocate(JAVA_INT, n);
            int code = (int) GNSS.invokeExact(context.handle, n, messages, eme2000 ? 1 : 0, m, dates, reference.about.write(arena), reference.to.write(arena), write(arena, reference.covariances), out, status, threads);
            if (code != 0) throw new IllegalArgumentException("unknown frame or message");
            return RustMatrices.status(status);
        } catch (RuntimeException | Error e) { throw e; } catch (Throwable e) { throw new IllegalStateException(e); }
    }

    private static void check(Reference reference, long n, MemorySegment dates, long m, MemorySegment out) {
        if (reference.covariances.length != n || dates.byteSize() < 16 * n * m || out.byteSize() < 288 * n * m) throw new IllegalArgumentException("buffer too small");
    }

    private static MemorySegment write(Arena arena, RealMatrix[] all) {
        MemorySegment s = arena.allocate(JAVA_DOUBLE, 36L * all.length);
        for (int i = 0; i < all.length; i++) for (int j = 0; j < 36; j++) s.setAtIndex(JAVA_DOUBLE, 36L * i + j, all[i].getEntry(j / 6, j % 6));
        return s;
    }
}
