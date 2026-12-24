package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.Arrays;

import static java.lang.foreign.ValueLayout.*;
import static org.orekit.rust.RustTroposphere.*;

/**
 * Delays in the troposphere and ionosphere with derivatives, rounded as those that Orekit computes for {@code Gradient} with six derivatives. Dates, points and weather as in RustTroposphere.
 */
public final class RustDelayPartials {
    private static final MethodHandle NEQUICK = Native.bind("orekit_rs_nequick_content_partials", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle NEQUICK_DENSITY = Native.bind("orekit_rs_nequick_density_partials", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle TROPOSPHERE = Native.bind("orekit_rs_troposphere_partials",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle IONOSPHERE = Native.bind("orekit_rs_ionosphere_partials",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));

    private RustDelayPartials() { }

    /**
     * Whole delays (m) along lines of sight.
     * @param sights azimuths and elevations, each followed by its six derivatives
     * @param weather constant weather for each item in place of that in the model, or NULL
     * @param zenith whole delays at zenith (m), as in {@code EstimatedModel}: then the model only tells the hydrostatic part of them. Or NULL
     * @param values for each the zenith hydrostatic and wet, slant hydrostatic and wet delays, without derivatives
     * @param out for each the delay along the line of sight, its six derivatives and that with respect to the delay at zenith; not numbers where Orekit fails
     */
    public static void troposphere(RustContext context, RustDelayModels.Troposphere model, long n, MemorySegment epochs, MemorySegment sights, MemorySegment points, MemorySegment weather, MemorySegment zenith,
                                   MemorySegment values, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, sights, 14); check(n, points, 3); check(n, values, 4); check(n, out, 8);
        if (weather.address() != 0) check(n, weather, 6);
        if (zenith.address() != 0) check(n, zenith, 1);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment given = arena.allocate(RustDelayModels.SIZE, 8);
            RustDelayModels.write(model, given);
            status((int) TROPOSPHERE.invokeExact(context.handle, given, n, epochs, sights, points, weather, zenith, values, out, threads));
        } catch (Throwable t) { throw wrap(t); }
    }

    /**
     * Electron content (TECU) by NeQuick between receivers and satellites.
     * @param satellites latitudes, longitudes and altitudes, each followed by its six derivatives
     * @param out for each the content, its six derivatives and 0; not numbers where Orekit fails
     */
    public static void nequick(NeQuick model, long n, MemorySegment epochs, MemorySegment receivers, MemorySegment satellites, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, receivers, 3); check(n, satellites, 21); check(n, out, 8);
        try (Arena arena = Arena.ofConfined()) {
            status((int) NEQUICK.invokeExact(model.context.handle, model.version(), arena.allocateFrom(JAVA_DOUBLE, Arrays.copyOf(model.levels, 3)), n, epochs, receivers, satellites, out, threads));
        } catch (Throwable t) { throw wrap(t); }
    }

    /** The same for electron densities (per m3) at places, given by the ionization level, latitude, longitude and altitude, each followed by its six derivatives. */
    public static void nequickDensity(RustContext context, RustIonosphere.Version version, long n, MemorySegment epochs, MemorySegment places, MemorySegment out, int threads) {
        check(n, epochs, 2); check(n, places, 28); check(n, out, 8);
        try { status((int) NEQUICK_DENSITY.invokeExact(context.handle, version.ordinal(), n, epochs, places, out, threads)); } catch (Throwable t) { throw wrap(t); }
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

    /** NeQuick with the three coefficients that Galileo satellites broadcast, or as published by ITU with only the solar flux. The context must stay open. */
    public record NeQuick(RustContext context, double... levels) implements Source {
        private int version() { return (levels.length == 1 ? RustIonosphere.Version.ITU : RustIonosphere.Version.GALILEO).ordinal(); }
    }

    static final int SOURCE_SIZE = 48;

    /** For the Rust side; what it points to lives as long as the arena, and maps until they are closed. */
    static void write(Arena arena, Source source, MemorySegment given) {
        given.set(ADDRESS, 8, switch (source) {
            case Klobuchar k -> { check(1, MemorySegment.ofArray(k.alphaBeta), 8); yield arena.allocateFrom(JAVA_DOUBLE, k.alphaBeta); }
            case Layer l -> MemorySegment.NULL;
            case Maps m -> m.maps.handle;
            case Message m -> arena.allocateFrom(JAVA_BYTE, m.bytes);
            case NeQuick q -> arena.allocateFrom(JAVA_DOUBLE, Arrays.copyOf(q.levels, 3));
        });
        given.set(JAVA_INT, 0, switch (source) { case Klobuchar k -> 0; case Layer l -> 1; case Maps m -> 2 + m.how.ordinal(); case Message m -> 5; case NeQuick q -> 6 + q.version(); });
        if (source instanceof Message m) given.set(JAVA_LONG, 16, m.bytes.length);
        if (source instanceof Layer l) { given.set(JAVA_DOUBLE, 24, l.content); given.set(JAVA_DOUBLE, 32, l.height); }
        if (source instanceof NeQuick q) given.set(ADDRESS, 40, q.context.handle);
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
