package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;

import static java.lang.foreign.ValueLayout.*;

/** Owns the Rust-side data (leap seconds and so on); thread-safe once created. */
public final class RustContext implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_context_new", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle FREE = Native.bind("orekit_rs_context_free", FunctionDescriptor.ofVoid(ADDRESS));
    final MemorySegment handle;

    public RustContext(Path orekitData) throws IOException {
        byte[] text = Files.readAllBytes(orekitData.resolve("tai-utc.dat"));
        try (Arena arena = Arena.ofConfined()) {
            handle = (MemorySegment) NEW.invokeExact(arena.allocateFrom(JAVA_BYTE, text), (long) text.length);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IOException("cannot parse tai-utc.dat");
    }

    @Override public void close() {
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
