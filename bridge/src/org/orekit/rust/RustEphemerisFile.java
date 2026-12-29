package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import org.orekit.time.AbsoluteDate;
import java.util.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Ephemeris files read and interpolated in Rust, with the results of OemParser, CPFParser, STKEphemerisFileParser and IIRVParser and
 * of the propagators made from their files.
 */
public final class RustEphemerisFile implements AutoCloseable {
    public enum Format { OEM, CPF, STK, IIRV }

    /** Frame of interpolated states: that of the file, or one of the exact Rust frames (IERS 2010). */
    public enum Target { FILE, GCRF, ITRF }

    /** A satellite and the numbers of its segments. */
    public record Satellite(String id, int[] segments) { }

    /**
     * A segment: dates as pairs of seconds and attoseconds, number of points, points used for one interpolation, highest
     * derivative used, number of covariances, and name of the frame.
     */
    public record Segment(long[] start, long[] stop, int points, long samples, int derivatives, int covariances, String frame) { }

    private static final MethodHandle NEW = Native.bind("orekit_rs_ephemeris_file_new",
        FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle IIRV = Native.bind("orekit_rs_iirv_new",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_ephemeris_file_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle TEXT = Native.bind("orekit_rs_ephemeris_file_text",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle WRITE = Native.bind("orekit_rs_ephemeris_file_write",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle SEGMENT = Native.bind("orekit_rs_ephemeris_file_segment", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle POINTS = Native.bind("orekit_rs_ephemeris_file_points", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle COVARIANCES = Native.bind("orekit_rs_ephemeris_file_covariances", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_ephemeris_file_states",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FRAME = Native.bind("orekit_rs_ephemeris_file_frame", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle PLACED = Native.bind("orekit_rs_ephemeris_file_placed",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));

    private final RustContext context;
    private final AbsoluteDate mission;
    private final MemorySegment handle;
    public final List<Satellite> satellites;
    public final List<Segment> segments;

    /**
     * Reads a file. For the frames of Orekit's CPF files, the context has to include tides.
     * @param setting degree of interpolation for OEM segments that give none (usually 1), or number of points for one
     * interpolation in a CPF (usually 10), or year of the first vector in an IIRV; not used for STK
     * @throws IOException if the file is malformed or needs something that is not supported; the message says which
     */
    public RustEphemerisFile(RustContext context, Format format, byte[] file, int setting) throws IOException { this(context, format, file, setting, null); }

    /** Reads a file; the dates of an OEM may count from that of a mission, see RustCcsds. */
    public RustEphemerisFile(RustContext context, Format format, byte[] file, int setting, AbsoluteDate mission) throws IOException { this(context, format, file, setting, mission, null); }

    /** The same, read as {@code how} says; strictly if it is {@code null}. Only an OEM knows both ways: the others are read like Orekit in any case. */
    public RustEphemerisFile(RustContext context, Format format, byte[] file, int setting, AbsoluteDate mission, RustReading how) throws IOException {
        this(context, read(context, format, file, setting, mission, how), mission);
    }

    private static MemorySegment read(RustContext context, Format format, byte[] file, int setting, AbsoluteDate mission, RustReading how) throws IOException {
        return made((arena, message, length) -> (MemorySegment) NEW.invokeExact(context.handle, format.ordinal(), setting, RustCcsds.date(arena, mission), arena.allocateFrom(JAVA_BYTE, file), (long) file.length,
            message, message.byteSize(), length, RustReading.handle(how)));
    }

    private interface Maker { MemorySegment make(Arena arena, MemorySegment message, MemorySegment length) throws Throwable; }

    private static MemorySegment made(Maker maker) throws IOException {
        String error = null;
        MemorySegment handle;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment message = arena.allocate(400), length = arena.allocate(JAVA_LONG);
            handle = maker.make(arena, message, length);
            if (handle.address() == 0) error = new String(message.asSlice(0, length.get(JAVA_LONG, 0)).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (error != null) throw new IOException(error);
        return handle;
    }

    /**
     * An IIRV message of n states, with the settings and the satellite of this one, as from IIRVBuilder.
     * @param points as from {@link #points}, in the frame that the settings name
     */
    public RustEphemerisFile withStates(long n, MemorySegment points) throws IOException {
        if (points.byteSize() < 88 * n) throw new IllegalArgumentException("buffer too small");
        return new RustEphemerisFile(context, made((arena, message, length) -> (MemorySegment) IIRV.invokeExact(context.handle, handle, points, n, message, message.byteSize(), length)), null);
    }

    /** Takes over a file that was already read. */
    RustEphemerisFile(RustContext context, MemorySegment handle, AbsoluteDate mission) {
        this.context = context;
        this.mission = mission;
        this.handle = handle;
        List<Satellite> sats = new ArrayList<>();
        List<Segment> segs = new ArrayList<>();
        try (Arena arena = Arena.ofConfined()) {
            for (String id; (id = text(0, sats.size())) != null; ) sats.add(new Satellite(id, Arrays.stream(text(1, sats.size()).split(" ")).filter(n -> !n.isEmpty()).mapToInt(Integer::parseInt).toArray()));
            MemorySegment info = arena.allocate(JAVA_LONG, 8);
            while ((int) SEGMENT.invokeExact(handle, (long) segs.size(), info) != 0) {
                long[] v = info.toArray(JAVA_LONG);
                segs.add(new Segment(new long[] {v[0], v[1]}, new long[] {v[2], v[3]}, (int) v[4], v[5], (int) v[6], (int) v[7], text(2, segs.size())));
            }
        } catch (Throwable t) { throw new IllegalStateException(t); }
        satellites = List.copyOf(sats);
        segments = List.copyOf(segs);
    }

    MemorySegment handle() { return handle; }

    private String text(int what, long i) {
        try (Arena arena = Arena.ofConfined()) {
            for (long room = 200; ; ) {
                MemorySegment out = arena.allocate(room);
                long n = (long) TEXT.invokeExact(handle, what, i, out, room);
                if (n < 0) return null;
                if (n <= room) return new String(out.asSlice(0, n).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
                room = n;
            }
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Header values of a CPF separated by blanks, first line of an STK file, or settings and satellites of an IIRV between bars. */
    public String header() { return text(3, 0); }

    /** Leap second flags of the points of a CPF in one line, then its comments. */
    public String remarks() { return text(4, 0); }

    /**
     * Writes an OEM with the bytes of Orekit's OemWriter.
     * @throws IOException if the message lacks something mandatory
     */
    public byte[] write(RustCcsds.Style style) throws IOException { return write(style.ordinal()); }

    /**
     * Writes a CPF or an IIRV with the bytes of Orekit's writers.
     * @param all whether velocities are written in a CPF, or the start of the message with every vector in an IIRV
     */
    public byte[] write(boolean all) throws IOException { return write(all ? 1 : 0); }

    /** An IIRV for people to read, with a slash after each part, as {@code IIRVVector.toHumanReadableLines}. */
    public String readable() throws IOException { return new String(write(2), StandardCharsets.UTF_8); }

    private byte[] write(int format) throws IOException {
        long points = segments.stream().mapToLong(Segment::points).sum(), covariances = segments.stream().mapToLong(Segment::covariances).sum();
        long n;
        String message = null;
        for (long room = 1000L * (1 + segments.size()) + 260 * points + 1000 * covariances; ; room = n) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment out = arena.allocate(room), length = arena.allocate(JAVA_LONG);
                n = (long) WRITE.invokeExact(context.handle, handle, format, RustCcsds.date(arena, mission), out, room, length);
                if (n >= 0 && n <= room) return out.asSlice(0, n).toArray(JAVA_BYTE);
                if (n < 0) message = new String(out.asSlice(0, length.get(JAVA_LONG, 0)).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
            } catch (Throwable t) { throw new IllegalStateException(t); }
            if (n < 0) throw new IOException(message);
        }
    }

    /** Points of a segment, 88 bytes each: seconds and attoseconds of the date, position (m), velocity, acceleration. */
    public MemorySegment points(Arena arena, int segment) {
        MemorySegment out = arena.allocate(88L * segments.get(segment).points(), 8);
        try { POINTS.invokeExact(handle, (long) segment, out); } catch (Throwable t) { throw new IllegalStateException(t); }
        return out;
    }

    /** Covariances of a segment, 304 bytes each: seconds and attoseconds of the date, 6 rows of 6 values (m, m/s). */
    public MemorySegment covariances(Arena arena, int segment) {
        MemorySegment out = arena.allocate(304L * segments.get(segment).covariances(), 8);
        try { COVARIANCES.invokeExact(handle, (long) segment, out); } catch (Throwable t) { throw new IllegalStateException(t); }
        return out;
    }

    /**
     * Interpolates a satellite at n dates, each in the segment that started last.
     * @param out 9 values per date: position (m), velocity, acceleration; NaN where the file has no data. Accelerations are
     * only given in the frame of the file.
     */
    public void states(int satellite, Target target, long n, MemorySegment epochs, MemorySegment out) { states(satellite, -1, target, n, epochs, out); }

    /** Interpolates in one segment only. */
    public void segmentStates(int segment, Target target, long n, MemorySegment epochs, MemorySegment out) { states(0, segment, target, n, epochs, out); }

    private void states(long satellite, long segment, Target target, long n, MemorySegment epochs, MemorySegment out) {
        if (epochs.byteSize() < 16 * n || out.byteSize() < 72 * n) throw new IllegalArgumentException("buffer too small");
        int error;
        try { error = (int) STATES.invokeExact(context.handle, handle, satellite, segment, target.ordinal(), n, epochs, out); } catch (Throwable t) { throw new IllegalStateException(t); }
        if (error == 1) throw new IllegalArgumentException("too few points for the interpolation");
        if (error == 2) throw new IllegalArgumentException("the frame of the file cannot be converted");
    }

    /** What frames that files name are made of: Earth orientations, of which the first with the right conventions is used, and an ephemeris, which may be null where the Sun is not needed. */
    public record Sources(List<RustContext> contexts, RustEphemeris ephemeris) {
        MemorySegment earths(Arena arena) {
            MemorySegment all = arena.allocate(ADDRESS, contexts.size());
            for (int i = 0; i < contexts.size(); i++) all.setAtIndex(ADDRESS, i, contexts.get(i).handle);
            return all;
        }
        MemorySegment bodies() { return ephemeris == null ? MemorySegment.NULL : ephemeris.handle; }
    }

    /** The frame of a segment of a CPF, STK file or IIRV in a tree. As in Orekit, the Earth orientation is to have tides for a CPF, and none for an IIRV. */
    public int frame(RustFrameTree tree, Sources from, int segment) {
        return tree.checked(RustFrameTree.call(arena -> (int) FRAME.invokeExact(handle, tree.handle, (long) from.contexts.size(), from.earths(arena), from.bodies(), (long) segment)));
    }

    /** States of a satellite, or with {@code alone} of one segment, of such a file in a frame of the tree, as {@link RustNames#states}. */
    public double[][] states(RustFrameTree tree, Sources from, boolean alone, int i, double mu, int to, RustNames.Wanted what, List<org.orekit.time.AbsoluteDate> dates) {
        return RustFrameTree.call(arena -> {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 9L * dates.size());
            tree.checked((int) PLACED.invokeExact(handle, tree.handle, (long) from.contexts.size(), from.earths(arena), from.bodies(), alone ? 1 : 0, (long) i, mu, to, what.ordinal(), (long) dates.size(),
                RustTles.epochs(arena, dates), out));
            return RustNames.rows(out, dates.size(), 9);
        });
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
