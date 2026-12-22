package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;

import static java.lang.foreign.ValueLayout.*;

/** Owns the Rust-side data (leap seconds and so on); thread-safe once created. */
public final class RustContext implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_context_new", 
        FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, JAVA_INT));
    private static final MethodHandle FREE = Native.bind("orekit_rs_context_free", FunctionDescriptor.ofVoid(ADDRESS));
    final MemorySegment handle;

    /** Takes ownership of a context made elsewhere, see {@link RustEarthFrames}. */
    RustContext(MemorySegment handle) { this.handle = handle; }

    /** Reads leap seconds and Earth orientation from an orekit-data folder, without ocean tide corrections. */
    public RustContext(Path orekitData) throws IOException { this(orekitData, false); }

    /** @param tides add the IERS 2010 ocean tide corrections (Orekit's {@code simpleEOP = false}) */
    public RustContext(Path orekitData, boolean tides) throws IOException {
        byte[] leaps = Files.readAllBytes(orekitData.resolve("tai-utc.dat"));
        byte[] eop = Files.readAllBytes(orekitData.resolve("Earth-Orientation-Parameters/IAU-2000/finals2000A.all"));
        try (Arena arena = Arena.ofConfined()) {
            handle = (MemorySegment) NEW.invokeExact(arena.allocateFrom(JAVA_BYTE, leaps), (long) leaps.length,
                arena.allocateFrom(JAVA_BYTE, eop), (long) eop.length, tides ? 1 : 0);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IOException("cannot parse tai-utc.dat or finals2000A.all");
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
