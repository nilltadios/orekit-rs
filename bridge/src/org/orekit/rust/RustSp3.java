package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;

import static java.lang.foreign.ValueLayout.*;

/** Precise GNSS orbits and clocks read and interpolated in Rust, with the results of SP3Parser and its propagators. */
public final class RustSp3 implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_sp3_new", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle FREE = Native.bind("orekit_rs_sp3_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle SATELLITES = Native.bind("orekit_rs_sp3_satellites", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_sp3_states",
        FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle WRITE = Native.bind("orekit_rs_sp3_write", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS));
    private final MemorySegment handle;
    private final RustContext context;
    /** Satellite names in the order of the file. */
    public final List<String> satellites;

    public RustSp3(RustContext context, byte[] file) throws IOException {
        this.context = context;
        List<String> names = new ArrayList<>();
        try (Arena arena = Arena.ofConfined()) {
            handle = (MemorySegment) NEW.invokeExact(context.handle, arena.allocateFrom(JAVA_BYTE, file), (long) file.length);
            if (handle.address() != 0) {
                long n = (long) SATELLITES.invokeExact(handle, MemorySegment.NULL);
                MemorySegment ids = arena.allocate(3 * n + 1);
                n = (long) SATELLITES.invokeExact(handle, ids);
                for (long i = 0; i < n; i++) names.add(new String(ids.asSlice(3 * i, 3).toArray(JAVA_BYTE), java.nio.charset.StandardCharsets.US_ASCII).trim());
            }
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IOException("cannot parse the SP3 file");
        satellites = List.copyOf(names);
    }

    /**
     * Interpolates one satellite at n dates.
     * @param out 11 values per date: Earth-fixed position (m), clock offset (s), velocity, clock rate, acceleration; NaN
     * where the file has no data
     */
    public void states(int satellite, int samples, long n, MemorySegment epochs, MemorySegment out) {
        if (epochs.byteSize() < 16 * n || out.byteSize() < 88 * n) throw new IllegalArgumentException("buffer too small");
        try { STATES.invokeExact(handle, (long) satellite, (long) samples, n, epochs, out); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * The file with the bytes of Orekit's SP3Writer, without correlations and additional parameters.
     * @throws IOException if the header does not fit the data
     */
    public byte[] write() throws IOException {
        try { return RustCcsds.take((MemorySegment) WRITE.invokeExact(context.handle, handle)); } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
