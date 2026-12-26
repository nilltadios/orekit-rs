package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;

import static java.lang.foreign.ValueLayout.*;

/** The Earth's magnetic field in one year, for many points at a time. */
public final class RustMagneticField implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_magnetic_new", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_magnetic_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle FIELD = Native.bind("orekit_rs_magnetic_field", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_DOUBLE));
    private static final MethodHandle FIELD_FREE = Native.bind("orekit_rs_magnetic_field_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle AT = Native.bind("orekit_rs_magnetic", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    final MemorySegment handle;

    private RustMagneticField(MemorySegment handle) { this.handle = handle; }

    /** North, east and down parts of the field (T), inclination, declination, total and horizontal intensity: 7 doubles per point. */
    public void at(long n, MemorySegment points, MemorySegment out, int threads) {
        RustTroposphere.check(n, points, 3); RustTroposphere.check(n, out, 7);
        try { AT.invokeExact(handle, n, points, out, threads); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    @Override public void close() { try { FIELD_FREE.invokeExact(handle); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** The models of a file like WMM.COF or IGRF.COF. */
    public static final class Models implements AutoCloseable {
        final MemorySegment handle;

        public Models(Path file) throws IOException { this(Files.readAllBytes(file), file.toString(), null); }

        /** A file read strictly, or as {@code how} says. */
        public Models(byte[] text, String file, RustReading how) throws IOException {
            try (Arena arena = Arena.ofConfined()) {
                handle = (MemorySegment) NEW.invokeExact(arena.allocateFrom(JAVA_BYTE, text), (long) text.length, RustReading.handle(how));
            } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            if (handle.address() == 0) throw new IOException("cannot read magnetic field models from " + file);
        }

        /** The field in a year with decimals (see GeoMagneticField.getDecimalYear). */
        public RustMagneticField in(double year) {
            MemorySegment field;
            try { field = (MemorySegment) FIELD.invokeExact(handle, year); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            if (field.address() == 0) throw new IllegalArgumentException("no magnetic field model for " + year);
            return new RustMagneticField(field);
        }

        @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }
    }
}
