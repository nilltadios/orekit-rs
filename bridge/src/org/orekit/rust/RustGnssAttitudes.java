package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Attitudes of navigation satellites, with their turns at noon and midnight, relative to GCRF. */
public final class RustGnssAttitudes {
    private static final MethodHandle LAW = Native.bind("orekit_rs_gnss_attitude_law", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS));
    private static final MethodHandle ATTITUDES = Native.bind("orekit_rs_gnss_attitudes",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    private RustGnssAttitudes() { }

    /** In the order of the Rust side. */
    public enum Kind { GENERIC, GPS_IIA, GPS_IIF, GPS_IIR, GLONASS, GALILEO, BEIDOU_GEO, BEIDOU_MEO }

    /** A model with its yaw rate (rad/s) and bias (rad), as far as it has them. */
    public record Law(Kind kind, double rate, double bias) {
        /** The usual model for a type of satellite, such as {@code SatelliteType.getName()}, or null if there is none. */
        public static Law of(String type, int prn) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment name = arena.allocateFrom(JAVA_BYTE, type.getBytes(StandardCharsets.UTF_8)), out = arena.allocate(24, 8);
                if ((int) LAW.invokeExact(name, name.byteSize(), prn, out) != 0) return null;
                return new Law(Kind.values()[out.get(JAVA_INT, 0)], out.get(JAVA_DOUBLE, 8), out.get(JAVA_DOUBLE, 16));
            } catch (Throwable t) { throw new IllegalStateException(t); }
        }
    }

    /**
     * The attitudes of one satellite at some dates, in this order, as from one Orekit provider. Not a number where Orekit fails.
     * @param planets with the Sun, for the dates and a day around them
     * @param orbits for each date the orbit on which the satellite moves around it, in GCRF
     */
    public static AngularCoordinates[] attitudes(RustEphemeris planets, Law law, double mu, List<AbsoluteDate> dates, List<TimeStampedPVCoordinates> orbits) {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment l = arena.allocate(24, 8), in = arena.allocate(88L * n, 8), out = arena.allocate(80L * n, 8);
            l.set(JAVA_INT, 0, law.kind.ordinal());
            l.set(JAVA_DOUBLE, 8, law.rate);
            l.set(JAVA_DOUBLE, 16, law.bias);
            MemorySegment starts = RustTles.epochs(arena, orbits.stream().map(TimeStampedPVCoordinates::getDate).toList());
            for (int i = 0; i < n; i++) {
                MemorySegment.copy(starts, 16L * i, in, 88L * i, 16);
                TimeStampedPVCoordinates s = orbits.get(i);
                Vector3D[] state = {s.getPosition(), s.getVelocity(), s.getAcceleration()};
                for (int k = 0; k < 3; k++) MemorySegment.copy(state[k].toArray(), 0, in, JAVA_DOUBLE, 88L * i + 16 + 24 * k, 3);
            }
            if ((int) ATTITUDES.invokeExact(planets.handle, l, mu, (long) n, RustTles.epochs(arena, dates), in, out) != 0) throw new IllegalArgumentException("unknown law");
            AngularCoordinates[] result = new AngularCoordinates[n];
            for (int i = 0; i < n; i++) {
                double[] v = out.asSlice(80L * i, 80).toArray(JAVA_DOUBLE);
                result[i] = new AngularCoordinates(new Rotation(v[0], v[1], v[2], v[3], false), new Vector3D(v[4], v[5], v[6]), new Vector3D(v[7], v[8], v[9]));
            }
            return result;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
