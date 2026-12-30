package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** Laser ranging data, read as by {@code CRDParser}. */
public final class RustCrd {
    private static final MethodHandle READ = Native.bind("orekit_rs_crd_weather", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_BOOLEAN));

    private RustCrd() { }

    /**
     * All values of a file as text: a line for each record with values between bars, numbers by their bits, dates as seconds and attoseconds. The weather is also given at some dates.
     * @throws IOException if the file cannot be read; other than Orekit, this does not skip records of an unknown kind or in the wrong place
     */
    public static String text(RustContext c, byte[] file, List<AbsoluteDate> dates) throws IOException {
        return text(c, file, dates, false);
    }

    static String text(RustContext c, byte[] file, List<AbsoluteDate> dates, boolean reuse) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment epochs = arena.allocate(16L * dates.size() + 8, 8);
            for (int i = 0; i < dates.size(); i++) {
                epochs.setAtIndex(JAVA_LONG, 2L * i, dates.get(i).getSeconds());
                epochs.setAtIndex(JAVA_LONG, 2L * i + 1, dates.get(i).getAttoSeconds());
            }
            MemorySegment text = (MemorySegment) READ.invokeExact(c.handle, arena.allocateFrom(JAVA_BYTE, file), (long) file.length, (long) dates.size(), epochs, reuse);
            return new String(RustCcsds.take(text), StandardCharsets.UTF_8);
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
