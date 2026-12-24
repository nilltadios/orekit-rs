package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import org.orekit.gnss.SatelliteSystem;
import org.orekit.orbits.Orbit;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements;
import org.orekit.rust.RustConversion.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * The elements and corrections of a navigation satellite as parameters: the counterpart of {@code GNSSOrbitalElementsFactory} with a {@code GNSSPropagatorBuilder} and a
 * {@code FiniteDifferencePropagatorConverter}. The parameters are numbered as in {@link #NAMES}.
 */
public final class RustGnssFactory implements AutoCloseable {
    /** The elements, then the others in the order of {@code NonKeplerianDriversFactory}. */
    public static final List<String> NAMES = List.of("GnssSemiMajorAxis", "GnssEccentricity", "GnssInclination", "GnssPeriapsisArgument", "GnssNodeLongitude", "GnssMeanAnomaly",
        "GnssTime", "GnssADot", "GnssDeltaN0", "GnssDeltaN0Dot", "GnssInclinationRate", "GnssLongitudeRate", "GnssLatitudeCosine", "GnssLatitudeSine", "GnssRadiusCosine", "GnssRadiusSine",
        "GnssInclinationCosine", "GnssInclinationSine", "GnssClock0", "GnssClock1", "GnssClock2");
    static final int ALL = NAMES.size();

    private static final MethodHandle NEW = Native.bind("orekit_rs_gnss_factory", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, JAVA_INT));
    private static final MethodHandle FREE = Native.bind("orekit_rs_gnss_factory_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle PARAMETER = Native.bind("orekit_rs_gnss_parameter", FunctionDescriptor.of(JAVA_INT, JAVA_INT, ADDRESS, ADDRESS));
    private static final MethodHandle SET = Native.bind("orekit_rs_gnss_factory_set", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT));
    private static final MethodHandle DATE = Native.bind("orekit_rs_gnss_factory_date", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS));
    private static final MethodHandle RESET = Native.bind("orekit_rs_gnss_factory_reset", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle READ = Native.bind("orekit_rs_gnss_factory_read", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle JACOBIANS = Native.bind("orekit_rs_gnss_factory_jacobians", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FIT = Native.bind("orekit_rs_gnss_factory_fit",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle ELEMENTS = Native.bind("orekit_rs_gnss_elements", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, ADDRESS));

    private final RustContext context;
    private final MemorySegment handle;

    /**
     * The counterpart of {@code GNSSOrbitalElements.factory}, with states in EME2000 instead of GCRF if {@code eme2000}. As there, the rate of the correction of the mean motion becomes that correction.
     * @param blank whether to forget all but the system and the type, as a factory made with a constructor, which has no date
     */
    public RustGnssFactory(RustContext context, GNSSOrbitalElements<?> message, boolean eme2000, boolean blank) {
        this.context = context;
        try (Arena arena = Arena.ofConfined()) {
            handle = (MemorySegment) NEW.invokeExact(context.handle, RustGnss.messages(arena, List.of(message)), weeks(message.getTimeOfEphemeris().getSystem()), eme2000 ? 1 : 0, Integer.MIN_VALUE, blank ? 1 : 0);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (handle.address() == 0) throw new IllegalArgumentException("the message is not valid");
    }

    private static int weeks(SatelliteSystem system) { return switch (system) { case GALILEO -> 1; case BEIDOU -> 2; case NAVIC -> 3; default -> 0; }; }

    /** A parameter as Rust knows it: first value, size of a small change, and limits. */
    public record Parameter(String name, double first, double scale, double least, double most) { }

    public static Parameter parameter(int k) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment numbers = arena.allocate(32, 8), name = arena.allocate(32);
            int length = (int) PARAMETER.invokeExact(k, numbers, name);
            if (length < 0) throw new IllegalArgumentException("no parameter " + k);
            double[] x = numbers.toArray(JAVA_DOUBLE);
            return new Parameter(new String(name.asSlice(0, length).toArray(JAVA_BYTE), java.nio.charset.StandardCharsets.US_ASCII), x[0], x[1], x[2], x[3]);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Changes a parameter, and with {@code fromHere} also its reference value. */
    public void set(int parameter, double value, boolean fromHere) {
        int rc;
        try { rc = (int) SET.invokeExact(handle, parameter, value, fromHere ? 1 : 0); } catch (Throwable t) { throw new IllegalStateException(t); }
        if (rc != 0) throw new IllegalArgumentException("no parameter " + parameter);
    }

    public void setDate(AbsoluteDate date) { try (Arena arena = Arena.ofConfined()) { DATE.invokeExact(handle, RustTles.epochs(arena, List.of(date))); } catch (Throwable t) { throw new IllegalStateException(t); } }

    /** Takes the elements of an orbit in the inertial frame of this factory, as {@code reset}; false if it has none or this factory has no date. */
    public boolean reset(Orbit orbit) {
        try (Arena arena = Arena.ofConfined()) { return (int) RESET.invokeExact(context.handle, handle, RustFlights.rows(arena, List.of(new SpacecraftState(orbit)))) == 0; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Values and reference values of the parameters, the central attraction, and the message with them as in {@link RustGnss#fields}, or null if there is no date. */
    public record Content(double[] values, double[] references, double mu, long[] message) { }

    public Content content() {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment numbers = arena.allocate(8L * (2 * ALL + 1), 8), message = arena.allocate(RustGnss.BROADCAST, 8);
            boolean dated = (int) READ.invokeExact(handle, numbers, message) == 0;
            double[] x = numbers.toArray(JAVA_DOUBLE);
            return new Content(Arrays.copyOf(x, ALL), Arrays.copyOfRange(x, ALL, 2 * ALL), x[2 * ALL], dated ? message.toArray(JAVA_LONG) : null);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** {@code getJacobianWrtParameters} and then {@code getJacobianWrtCartesian} by rows, not numbers if there are none. */
    public double[] jacobians() {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(8 * 72, 8);
            int rc = (int) JACOBIANS.invokeExact(context.handle, handle, out);
            return out.toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Whether there is a fit, or no orbit for some of the parameters that were tried, or a search that does not end. */
    public enum Outcome { FITTED, NO_ORBIT, NOT_CONVERGED }

    /** With the root mean square of the residuals with their weights, and the evaluations of the last search. */
    public record Fitted(Outcome outcome, double rms, double evaluations) { }

    /**
     * Looks for the parameters whose bits are set in {@code free}, and gives them the values found; after a failure they have those tried last.
     * @param places in the inertial frame of this factory
     */
    public Fitted fit(int free, List<Place> places, Request r) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(16, 8);
            int rc = (int) FIT.invokeExact(context.handle, handle, free, r.threshold(), r.iterations(), r.onlyPositions() ? 1 : 0, (long) places.size(), RustConversion.write(arena, places), out);
            return new Fitted(Outcome.values()[rc], out.get(JAVA_DOUBLE, 0), out.get(JAVA_DOUBLE, 8));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A message and the central attraction. */
    public record Found(long[] message, double mu) { }

    /** {@code GNSSPropagator.buildOrbitalElements}: the message with elements that take the satellite to a state in GCRF or EME2000, or null. */
    public static Found elements(RustContext context, GNSSOrbitalElements<?> message, boolean eme2000, SpacecraftState state) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(RustGnss.BROADCAST, 8), mu = arena.allocate(8, 8);
            int rc = (int) ELEMENTS.invokeExact(context.handle, RustGnss.messages(arena, List.of(message)), eme2000 ? 1 : 0, RustFlights.rows(arena, List.of(state)), out, mu);
            if (rc < 0) throw new IllegalArgumentException("the message is not valid");
            return rc == 0 ? new Found(out.toArray(JAVA_LONG), mu.get(JAVA_DOUBLE, 0)) : null;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); } }
}
