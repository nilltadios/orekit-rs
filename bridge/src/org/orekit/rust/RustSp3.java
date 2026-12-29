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
    private static final MethodHandle FRAME = Native.bind("orekit_rs_sp3_frame", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle PLACED = Native.bind("orekit_rs_sp3_placed",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, JAVA_LONG, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MOVED = Native.bind("orekit_rs_sp3_moved", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT));
    private static final MethodHandle CLOCKS = Native.bind("orekit_rs_sp3_clocks", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle HEADER = Native.bind("orekit_rs_sp3_header", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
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

    /** The frame that the file names in a tree; as in Orekit, the Earth orientation is to have tides. */
    public int frame(RustFrameTree tree, RustEphemerisFile.Sources from) {
        return tree.checked(RustFrameTree.call(arena -> (int) FRAME.invokeExact(handle, tree.handle, (long) from.contexts().size(), from.earths(arena))));
    }

    /** States of a satellite in a frame of the tree, as {@link RustNames#states}, from coordinates in the frame {@code from}. */
    public double[][] states(RustFrameTree tree, int from, int satellite, int samples, double mu, int to, RustNames.Wanted what, List<org.orekit.time.AbsoluteDate> dates) {
        return RustFrameTree.call(arena -> {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 9L * dates.size());
            tree.checked((int) PLACED.invokeExact(handle, tree.handle, from, (long) satellite, (long) samples, mu, to, what.ordinal(), (long) dates.size(), RustTles.epochs(arena, dates), out));
            return RustNames.rows(out, dates.size(), 9);
        });
    }

    /**
     * The file from one frame of a tree in another one, as SP3.changeFrame.
     * @param year of the realization of ITRF by which the file names its frame, 0 for GCRF, 1 for EME2000
     */
    public RustSp3 moved(RustFrameTree tree, int from, int to, int year) {
        try { return new RustSp3(context, found((MemorySegment) MOVED.invokeExact(handle, tree.handle, from, to, year), "unknown realization")); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Bias, rate and acceleration of the clock of a satellite at some dates, as from its {@code extractClockModel}; not numbers where there is none. */
    public double[][] clocks(int satellite, int points, List<org.orekit.time.AbsoluteDate> dates) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(24L * dates.size() + 8, 8);
            CLOCKS.invokeExact(handle, (long) satellite, (long) points, (long) dates.size(), RustTles.epochs(arena, dates), out);
            double[][] rows = new double[dates.size()][];
            for (int i = 0; i < rows.length; i++) rows[i] = out.asSlice(24L * i, 24).toArray(JAVA_DOUBLE);
            return rows;
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** What the header says as text, and name and text of a file after {@code NsgfV00Filter}, if it is for that name; see {@code src/ffi/names.rs}. */
    public String header(String name, byte[] text) {
        try (Arena arena = Arena.ofConfined()) {
            byte[] n = name.getBytes(java.nio.charset.StandardCharsets.UTF_8);
            return new String(RustCcsds.take((MemorySegment) HEADER.invokeExact(handle, arena.allocateFrom(JAVA_BYTE, n), (long) n.length, arena.allocateFrom(JAVA_BYTE, text), (long) text.length)), java.nio.charset.StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
