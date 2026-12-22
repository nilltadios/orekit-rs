package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;
import java.util.List;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.frames.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Exact changes between all Earth frames, ITRF realizations and local orbital frames.
 * A change of frame is {@value #SIZE} doubles: quaternion, angular velocity, translation and its velocity.
 */
public final class RustEarthFrames {
    public static final int SIZE = 13;

    /** Earth frames; the order matches the Rust side. An ITRF realization is given by its year instead. */
    public enum Name { GCRF, EME2000, MOD, TOD, GTOD, ITRF_EQUINOX, CIRF, TIRF, ITRF, PZ90_11, ECLIPTIC, VEIS_1950 }

    private static final MethodHandle NEW = Native.bind("orekit_rs_context_for", FunctionDescriptor.of(ADDRESS, JAVA_INT, JAVA_INT,
        ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle CHANGE = Native.bind("orekit_rs_frame_transforms",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle REALIZATION = Native.bind("orekit_rs_itrf_transforms",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle LOCAL = Native.bind("orekit_rs_lof_transforms",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle MOVE = Native.bind("orekit_rs_move_states", FunctionDescriptor.ofVoid(JAVA_LONG, ADDRESS, ADDRESS));

    /** Reads the data for some conventions from an orekit-data folder; {@code tides} is Orekit's {@code simpleEOP = false}. */
    public static RustContext context(Path orekitData, IERSConventions c, boolean tides) throws IOException {
        Path eop = orekitData.resolve(c == IERSConventions.IERS_1996 ? "Earth-Orientation-Parameters/IAU-1980/finals.all" : "Earth-Orientation-Parameters/IAU-2000/finals2000A.all");
        return context(orekitData, c, tides, Files.readAllBytes(eop), eop.getFileName().toString());
    }

    /** From the text of EOP C04 files, which must not overlap. */
    public static RustContext c04(Path orekitData, IERSConventions c, boolean tides, List<byte[]> files) throws IOException {
        var all = new ByteArrayOutputStream();
        for (byte[] file : files) { if (all.size() > 0) all.write(0); all.write(file); }
        return context(orekitData, c, tides, all.toByteArray(), "eopc04");
    }

    /** Without any Earth orientation corrections. */
    public static RustContext uncorrected(Path orekitData, IERSConventions c) throws IOException { return context(orekitData, c, false, new byte[0], ""); }

    private static RustContext context(Path data, IERSConventions c, boolean tides, byte[] eop, String name) throws IOException {
        byte[] leaps = Files.readAllBytes(data.resolve("tai-utc.dat")), versions = Files.readAllBytes(data.resolve("itrf-versions.conf"));
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment n = arena.allocateFrom(name);
            MemorySegment handle = (MemorySegment) NEW.invokeExact(Integer.parseInt(c.name().substring(5)), tides ? 1 : 0,
                arena.allocateFrom(JAVA_BYTE, leaps), (long) leaps.length, arena.allocateFrom(JAVA_BYTE, eop), (long) eop.length,
                n, n.byteSize() - 1, arena.allocateFrom(JAVA_BYTE, versions), (long) versions.length);
            if (handle.address() == 0) throw new IOException("cannot parse the Earth orientation data");
            return new RustContext(handle);
        } catch (IOException | RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Changes of frame for {@code n} dates (see {@link RustTles#epochs}); frames are ordinals of {@link Name} or years of ITRF realizations. */
    public static void transforms(RustContext c, int from, int to, long n, MemorySegment epochs, MemorySegment out, int threads) {
        check(epochs, 16 * n, out, 8 * SIZE * n);
        try { ok((int) CHANGE.invokeExact(c.handle, from, to, n, epochs, out, threads)); } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Changes between ITRF realizations. */
    public static void realizations(ITRFVersion from, ITRFVersion to, long n, MemorySegment epochs, MemorySegment out) {
        check(epochs, 16 * n, out, 8 * SIZE * n);
        try { ok((int) REALIZATION.invokeExact(from.getYear(), to.getYear(), n, epochs, out)); } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Changes between local orbital frames; {@code null} is the inertial frame of the states (position, velocity, acceleration or zero). */
    public static void local(LOFType from, LOFType to, long n, MemorySegment states, MemorySegment out) {
        check(states, 72 * n, out, 8 * SIZE * n);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment f = arena.allocateFrom(from == null ? "" : from.name()), t = arena.allocateFrom(to == null ? "" : to.name());
            ok((int) LOCAL.invokeExact(f, f.byteSize() - 1, t, t.byteSize() - 1, n, states, out));
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Converts state i (position and velocity) with change of frame i, in place. */
    public static void move(MemorySegment transforms, long n, MemorySegment states) {
        check(transforms, 8 * SIZE * n, states, 48 * n);
        try { MOVE.invokeExact(n, transforms, states); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** One change of frame as an Orekit object. */
    public static Transform transform(MemorySegment transforms, long i, AbsoluteDate date) {
        double[] t = transforms.asSlice(8 * SIZE * i, 8 * SIZE).toArray(JAVA_DOUBLE);
        return new Transform(date, new Transform(date, new PVCoordinates(new Vector3D(t[7], t[8], t[9]), new Vector3D(t[10], t[11], t[12]))),
            new Transform(date, new Rotation(t[0], t[1], t[2], t[3], false), new Vector3D(t[4], t[5], t[6])));
    }

    private static void check(MemorySegment in, long inBytes, MemorySegment out, long outBytes) {
        if (in.byteSize() < inBytes || out.byteSize() < outBytes) throw new IllegalArgumentException("buffer too small");
    }
    private static void ok(int code) { if (code != 0) throw new IllegalArgumentException("unknown frame"); }
}
