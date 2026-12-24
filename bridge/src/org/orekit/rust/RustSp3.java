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
    private static final MethodHandle SPLICE = Native.bind("orekit_rs_sp3_splice", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS));
    private final MemorySegment handle;
    private final RustContext context;
    /** Satellite names in the order of the file. */
    public final List<String> satellites;

    public RustSp3(RustContext context, byte[] file) throws IOException { this(context, read(context, file)); }

    private RustSp3(RustContext context, MemorySegment handle) {
        this.context = context;
        this.handle = handle;
        List<String> names = new ArrayList<>();
        try (Arena arena = Arena.ofConfined()) {
            long n = (long) SATELLITES.invokeExact(handle, MemorySegment.NULL);
            MemorySegment ids = arena.allocate(3 * n + 1);
            n = (long) SATELLITES.invokeExact(handle, ids);
            for (long i = 0; i < n; i++) names.add(new String(ids.asSlice(3 * i, 3).toArray(JAVA_BYTE), java.nio.charset.StandardCharsets.US_ASCII).trim());
        } catch (Throwable t) { throw new IllegalStateException(t); }
        satellites = List.copyOf(names);
    }

    private static MemorySegment read(RustContext context, byte[] file) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            return found((MemorySegment) NEW.invokeExact(context.handle, arena.allocateFrom(JAVA_BYTE, file), (long) file.length), "cannot parse the SP3 file");
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static MemorySegment found(MemorySegment handle, String error) throws IOException {
        if (handle.address() == 0) throw new IOException(error);
        return handle;
    }

    /** One file from several that follow each other, as SP3.splice, but refused if dates of a satellite would come twice. */
    public static RustSp3 splice(RustContext context, List<RustSp3> files) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment all = arena.allocate(ADDRESS, files.size());
            for (int i = 0; i < files.size(); i++) all.setAtIndex(ADDRESS, i, files.get(i).handle);
            return new RustSp3(context, found((MemorySegment) SPLICE.invokeExact((long) files.size(), all), "the SP3 files cannot be joined"));
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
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
