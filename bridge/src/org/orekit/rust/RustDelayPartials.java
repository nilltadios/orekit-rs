package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;

import static java.lang.foreign.ValueLayout.*;
import static org.orekit.rust.RustTroposphere.*;

/**
 * Delays in the troposphere and ionosphere with derivatives, rounded as those that Orekit computes for {@code Gradient} with six derivatives. Dates, points and weather as in RustTroposphere.
 */
public final class RustDelayPartials {
    private static final MethodHandle TROPOSPHERE = Native.bind("orekit_rs_troposphere_partials",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle IONOSPHERE = Native.bind("orekit_rs_ionosphere_partials",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));

    private RustDelayPartials() { }

    /**
     * Whole delays (m) along lines of sight by the models of the whole delay.
     * @param elevations each followed by its six derivatives
     * @param out for each the delay, its six derivatives and a zero
     */
    public static void troposphere(RustContext context, Model model, double micrometres, long n, MemorySegment elevations, MemorySegment points, MemorySegment weather, MemorySegment out, int threads) {
        troposphere(context, model.ordinal(), micrometres, 0, n, MemorySegment.NULL, elevations, points, weather, MemorySegment.NULL, MemorySegment.NULL, out, threads);
    }

    /**
     * The counterpart of {@code EstimatedModel} with a modified Saastamoinen model for constant weather.
     * @param a coefficients for the Vienna functions
     * @param zenith whole delays at zenith (m)
     * @param values for each the zenith hydrostatic and wet, slant hydrostatic and wet delays, without derivatives
     * @param out for each the delay along the line of sight, its six derivatives and that with respect to the delay at zenith
     */
    public static void mapped(RustContext context, Mapping mapping, double[] a, long n, MemorySegment epochs, MemorySegment elevations, MemorySegment points, MemorySegment weather, MemorySegment zenith,
                              MemorySegment values, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, zenith, 1); check(n, values, 4);
        troposphere(context, 10 + mapping.ordinal(), a[0], a[1], n, epochs, elevations, points, weather, zenith, values, out, threads);
    }

    private static void troposphere(RustContext context, int kind, double a, double b, long n, MemorySegment epochs, MemorySegment elevations, MemorySegment points, MemorySegment weather, MemorySegment zenith,
                                    MemorySegment values, MemorySegment out, int threads) {
        check(n, elevations, 7); check(n, points, 3); check(n, weather, 6); check(n, out, 8);
        try (Arena arena = Arena.ofConfined()) {
            status((int) TROPOSPHERE.invokeExact(context.handle, kind, arena.allocateFrom(JAVA_DOUBLE, a, b), n, epochs, elevations, points, weather, zenith, values, out, threads));
        } catch (Throwable t) { throw wrap(t); }
    }

    /** What an ionosphere is given by. */
    public sealed interface Source { }
    /** The four alpha, then the four beta coefficients. */
    public record Klobuchar(double[] alphaBeta) implements Source { }
    /** The counterpart of {@code EstimatedIonosphericModel} with a {@code SingleLayerModelMappingFunction}: content (TECU) at zenith and height (m). */
    public record Layer(double content, double height) implements Source { }
    public record Maps(RustIonosphere.Maps maps, RustIonosphere.Interpolation how) implements Source { }
    /** The SSR message 201 of the IGS. */
    public record Message(byte[] bytes) implements Source { }

    static final int SOURCE_SIZE = 40;

    /** For the Rust side; what it points to lives as long as the arena, and maps until they are closed. */
    static void write(Arena arena, Source source, MemorySegment given) {
        given.set(ADDRESS, 8, switch (source) {
            case Klobuchar k -> { check(1, MemorySegment.ofArray(k.alphaBeta), 8); yield arena.allocateFrom(JAVA_DOUBLE, k.alphaBeta); }
            case Layer l -> MemorySegment.NULL;
            case Maps m -> m.maps.handle;
            case Message m -> arena.allocateFrom(JAVA_BYTE, m.bytes);
        });
        given.set(JAVA_INT, 0, switch (source) { case Klobuchar k -> 0; case Layer l -> 1; case Maps m -> 2 + m.how.ordinal(); case Message m -> 5; });
        if (source instanceof Message m) given.set(JAVA_LONG, 16, m.bytes.length);
        if (source instanceof Layer l) { given.set(JAVA_DOUBLE, 24, l.content); given.set(JAVA_DOUBLE, 32, l.height); }
    }

    /**
     * Delays (m) between satellites and places fixed to the Earth. They are not numbers outside the dates of maps.
     * @param satellites the three Earth-fixed coordinates (m), each followed by its six derivatives
     * @param places three Earth-fixed coordinates (m)
     * @param values the delays without derivatives
     * @param out for each the delay, its six derivatives and that with respect to the content of a layer
     */
    public static void ionosphere(Source source, double radius, double flattening, double frequency, long n, MemorySegment epochs, MemorySegment satellites, MemorySegment places, MemorySegment values, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, satellites, 21); check(n, places, 3); check(n, values, 1); check(n, out, 8);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment given = arena.allocate(SOURCE_SIZE, 8);
            write(arena, source, given);
            status((int) IONOSPHERE.invokeExact(given, radius, flattening, frequency, n, epochs, satellites, places, values, out, threads));
        } catch (Throwable t) { throw wrap(t); }
    }
}
