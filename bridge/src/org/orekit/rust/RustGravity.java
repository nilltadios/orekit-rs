package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** A gravity field held by Rust. */
public final class RustGravity implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_gravity_new",
        FunctionDescriptor.of(ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_gravity_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle ACCELERATION = Native.bind("orekit_rs_gravity_acceleration",
        FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle READ = Native.bind("orekit_rs_gravity_read",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle VARYING = Native.bind("orekit_rs_varying_gravity_new",
        FunctionDescriptor.of(ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle FREE_VARYING = Native.bind("orekit_rs_varying_gravity_free", FunctionDescriptor.ofVoid(ADDRESS));
    final MemorySegment handle;

    /** Fully normalized coefficients: C and S alternate, by order and then degree from max(2, order). */
    public record Coefficients(int degree, int order, double ae, double mu, double[] cs) { }

    /** Formats of files, in the order of the Rust side. EGM files do not say which constants they are for: those of EGM96 or of WGS 84. */
    public enum Format { ICGEM, SHM, GRGS, EGM, EGM_WGS84, SHA }

    /** Reads an ICGEM file up to a degree and order, with time-varying terms taken at the given date. */
    public static Coefficients read(byte[] file, int degree, int order, AbsoluteDate date) { return read(Format.ICGEM, file, degree, order, date); }

    /** The same for any format. */
    public static Coefficients read(Format format, byte[] file, int degree, int order, AbsoluteDate date) { return read(format, file, degree, order, date, true, false, null); }

    /** The same, with or without normalization, with zeros for coefficients that the file does not have if they may be missing, and strictly or like Orekit. */
    public static Coefficients read(Format format, byte[] file, int degree, int order, AbsoluteDate date, boolean normalized, boolean missing, RustReading how) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment size = arena.allocateFrom(JAVA_LONG, degree, order), constants = arena.allocate(JAVA_DOUBLE, 2), cs = arena.allocate(JAVA_DOUBLE, 2L * (order + 1) * (degree + 1));
            MemorySegment message = arena.allocate(400), length = arena.allocate(JAVA_LONG);
            int status = (int) READ.invokeExact(format.ordinal(), arena.allocateFrom(JAVA_BYTE, file), (long) file.length, RustTles.epochs(arena, java.util.List.of(date)),
                size, constants, cs, message, message.byteSize(), length, (missing ? 1 : 0) + (normalized ? 0 : 2), RustReading.handle(how));
            if (status != 0) throw new IllegalArgumentException(new String(message.asSlice(0, length.get(JAVA_LONG, 0)).toArray(JAVA_BYTE), java.nio.charset.StandardCharsets.UTF_8));
            return new Coefficients((int) size.getAtIndex(JAVA_LONG, 0), (int) size.getAtIndex(JAVA_LONG, 1), constants.getAtIndex(JAVA_DOUBLE, 0), constants.getAtIndex(JAVA_DOUBLE, 1), cs.toArray(JAVA_DOUBLE));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A field that changes with time as its file says, without normalization: the counterpart of {@code GravityFields.getUnnormalizedProvider}. For {@link RustMeanElements}. */
    public static final class Varying implements AutoCloseable {
        final MemorySegment handle;

        /** Reads a file up to a degree and order. */
        public Varying(Format format, byte[] file, int degree, int order) { this(format, file, degree, order, false, null); }

        /** The same, with zeros for coefficients that the file does not have if they may be missing, and strictly or like Orekit. */
        public Varying(Format format, byte[] file, int degree, int order, boolean missing, RustReading how) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment message = arena.allocate(400), length = arena.allocate(JAVA_LONG);
                handle = (MemorySegment) VARYING.invokeExact(format.ordinal(), arena.allocateFrom(JAVA_BYTE, file), (long) file.length, (long) degree, (long) order, message, message.byteSize(), length, missing ? 1 : 0, RustReading.handle(how));
                if (handle.address() == 0) throw new IllegalArgumentException(new String(message.asSlice(0, length.get(JAVA_LONG, 0)).toArray(JAVA_BYTE), java.nio.charset.StandardCharsets.UTF_8));
            } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
        }

        @Override public void close() { try { FREE_VARYING.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
    }

    public RustGravity(Coefficients k) {
        try (Arena arena = Arena.ofConfined()) {
            handle = (MemorySegment) NEW.invokeExact((long) k.degree, (long) k.order, k.ae, k.mu, arena.allocateFrom(JAVA_DOUBLE, k.cs));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Copies the coefficients as they are at the given date. */
    public RustGravity(NormalizedSphericalHarmonicsProvider field, AbsoluteDate date) { this(copy(field, date)); }

    static Coefficients copy(NormalizedSphericalHarmonicsProvider field, AbsoluteDate date) {
        int degree = field.getMaxDegree(), order = field.getMaxOrder(), i = 0;
        var harmonics = field.onDate(date);
        double[] cs = new double[2 * (order + 1) * (degree + 1)];
        for (int m = 0; m <= order; m++) for (int n = Math.max(2, m); n <= degree; n++) {
            cs[i++] = harmonics.getNormalizedCnm(n, m);
            cs[i++] = harmonics.getNormalizedSnm(n, m);
        }
        return new Coefficients(degree, order, field.getAe(), field.getMu(), cs);
    }

    public void acceleration(long n, MemorySegment positions, MemorySegment out) {
        if (positions.byteSize() < 24 * n || out.byteSize() < 24 * n) throw new IllegalArgumentException("buffer too small");
        try { ACCELERATION.invokeExact(handle, n, positions, out); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
