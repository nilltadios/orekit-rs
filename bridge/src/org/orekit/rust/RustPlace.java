package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;

/**
 * Where satellites are propagated, if that is not GCRF around the Earth: the frame of their states and those that forces and attitudes need. The tree and
 * the ephemeris must stay open as long as this, and no frame may be added to the tree while a propagation runs.
 */
public final class RustPlace implements AutoCloseable {
    private static final MethodHandle NEW = Native.bind("orekit_rs_place_new", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_DOUBLE));
    private static final MethodHandle FREE = Native.bind("orekit_rs_place_free", FunctionDescriptor.ofVoid(ADDRESS));
    /** Stands for a frame right below GCRF that turns with the Earth, by the data of the context. */
    public static final int EARTH = -1;

    final MemorySegment handle;

    /**
     * @param ephemeris where the bodies are, or null
     * @param frame that of the states
     * @param laws the inertial frame in which attitude laws are given
     * @param ground the frame that is fixed to the central body, or {@link #EARTH}
     * @param fromEarth gravitational coefficient of the Earth if it attracts the satellites without being the central body, or 0
     */
    public RustPlace(RustFrameTree tree, RustEphemeris ephemeris, int frame, int laws, int ground, double fromEarth) {
        MemorySegment bodies = ephemeris == null ? MemorySegment.NULL : ephemeris.handle;
        try { handle = (MemorySegment) NEW.invokeExact(tree.handle, bodies, frame, laws, ground, fromEarth); }
        catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
}
