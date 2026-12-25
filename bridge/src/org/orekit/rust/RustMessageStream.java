package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Orbit and attitude ephemerides written as OEM, OCM or AEM in Rust with the bytes of Orekit: piece by piece while they are computed, like StreamingOemWriter,
 * StreamingOcmWriter and StreamingAemWriter, or whole from files, like EphemerisOemWriter, EphemerisOcmWriter and AttitudeWriter. Header and metadata come
 * from another message, the template: from its first segment, or from the metadata of an OCM and of its first trajectory, if it has one. The date of the mission is that of the template. After an error the message is lost.
 */
public final class RustMessageStream implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_stream_new",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_stream_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle START = Native.bind("orekit_rs_stream_start", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle POINTS = Native.bind("orekit_rs_stream_points", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_INT));
    private static final MethodHandle ATTITUDES = Native.bind("orekit_rs_stream_attitudes", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle END = Native.bind("orekit_rs_stream_end", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle TAKE = Native.bind("orekit_rs_stream_take", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle CLOSE = Native.bind("orekit_rs_stream_close", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle WHOLE = Native.bind("orekit_rs_stream_whole",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_DOUBLE));

    private MemorySegment handle;

    /**
     * Starts a message of data that are computed.
     * @param radius equatorial radius (m) of the ellipsoid for geodetic coordinates in an OCM, else NaN
     */
    public RustMessageStream(RustContext context, RustCcsds template, RustCcsds.Style style, double radius, double flattening) throws IOException {
        this(context, template, style, radius, flattening, null, null);
    }

    /** Starts a message of data from a file, of which these are the first and last date; it has other bytes than one of data that are computed. */
    public RustMessageStream(RustContext context, RustCcsds template, RustCcsds.Style style, double radius, double flattening, AbsoluteDate first, AbsoluteDate last) throws IOException {
        String error = null;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment message = arena.allocate(400), length = arena.allocate(JAVA_LONG);
            MemorySegment dates = first == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_LONG, first.getSeconds(), first.getAttoSeconds(), last.getSeconds(), last.getAttoSeconds());
            handle = (MemorySegment) NEW.invokeExact(context.handle, template.handle(), style.ordinal(), arena.allocateFrom(JAVA_DOUBLE, radius, flattening), template.mission(arena), dates, message, message.byteSize(), length);
            if (handle.address() == 0) error = new String(message.asSlice(0, length.get(JAVA_LONG, 0)).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (error != null) throw new IOException(error);
    }

    private static void check(MemorySegment error) throws IOException { if (error.address() != 0) RustCcsds.take(error); }

    private static MemorySegment bytes(Arena arena, String text) { return text == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_BYTE, text.getBytes(StandardCharsets.UTF_8)); }

    /**
     * Starts a segment, or a trajectory in an OCM.
     * @param frame name of the frame of the data in messages, such as EME2000; null for that of the template, which is not allowed for attitudes
     * @param mu gravitational parameter (m³/s²) for orbital elements in an OCM
     */
    public void start(String frame, AbsoluteDate start, AbsoluteDate stop, double mu) throws IOException { start(frame, start, stop, -1, null, mu); }

    /**
     * Starts a segment of data from a file.
     * @param samples number of points for one interpolation
     * @param method how attitudes are to be interpolated, or null
     */
    public void start(String frame, AbsoluteDate start, AbsoluteDate stop, long samples, String method, double mu) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment bounds = arena.allocate(48, 8), name = bytes(arena, frame), how = bytes(arena, method);
            MemorySegment.copy(new long[] {start.getSeconds(), start.getAttoSeconds(), stop.getSeconds(), stop.getAttoSeconds(), samples}, 0, bounds, JAVA_LONG, 0, 5);
            bounds.set(JAVA_DOUBLE, 40, mu);
            check((MemorySegment) START.invokeExact(handle, bounds, name, name.byteSize(), how, how.byteSize()));
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Adds states to a segment of an OEM or a trajectory of an OCM, where they are written as the elements that the template has.
     * @param points for each the date as seconds and attoseconds, position (m), velocity and acceleration, 88 bytes in all
     * @param accelerations whether an OEM gets them
     */
    public void points(long n, MemorySegment points, boolean accelerations) throws IOException {
        if (points.byteSize() < 88 * n) throw new IllegalArgumentException("buffer too small");
        try { check((MemorySegment) POINTS.invokeExact(handle, n, points, accelerations ? 1 : 0)); }
        catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Adds attitudes to a segment of an AEM.
     * @param motions 10 values per date: quaternion with the scalar first, rotation rate (rad/s) and acceleration
     */
    public void attitudes(long n, MemorySegment epochs, MemorySegment motions) throws IOException {
        if (epochs.byteSize() < 16 * n || motions.byteSize() < 80 * n) throw new IllegalArgumentException("buffer too small");
        try { check((MemorySegment) ATTITUDES.invokeExact(handle, n, epochs, motions)); }
        catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Ends the segment. */
    public void end() throws IOException {
        try { check((MemorySegment) END.invokeExact(handle)); }
        catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** What was written since the last call. */
    public byte[] take() throws IOException {
        try { return RustCcsds.take((MemorySegment) TAKE.invokeExact(handle)); }
        catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Ends the message and gives the rest of it; nothing else can be done afterwards. */
    public byte[] finish() throws IOException {
        MemorySegment stream = handle;
        handle = MemorySegment.NULL;
        try { return RustCcsds.take((MemorySegment) CLOSE.invokeExact(stream)); }
        catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * A message like the template with all data of its satellite in an OEM or AEM, those of the frames that the data have around the Earth.
     * @param mu gravitational parameter (m³/s²) for orbital elements in an OCM
     * @throws IOException if the data do not have the satellite or something is missing
     */
    public static byte[] whole(RustContext context, RustCcsds template, RustCcsds data, RustCcsds.Style style, double radius, double flattening, double mu) throws IOException {
        return whole(context, template, data.handle(), MemorySegment.NULL, style, radius, flattening, mu);
    }

    /** The same with the data of an ephemeris file. */
    public static byte[] whole(RustContext context, RustCcsds template, RustEphemerisFile data, RustCcsds.Style style, double radius, double flattening, double mu) throws IOException {
        return whole(context, template, MemorySegment.NULL, data.handle(), style, radius, flattening, mu);
    }

    private static byte[] whole(RustContext context, RustCcsds template, MemorySegment message, MemorySegment other, RustCcsds.Style style, double radius, double flattening, double mu) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            return RustCcsds.take((MemorySegment) WHOLE.invokeExact(context.handle, template.handle(), message, other, style.ordinal(), arena.allocateFrom(JAVA_DOUBLE, radius, flattening), template.mission(arena), mu));
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Gives up a message that was not finished. */
    @Override public void close() {
        if (handle.address() == 0) return;
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
        handle = MemorySegment.NULL;
    }
}
