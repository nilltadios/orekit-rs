package org.orekit.rust;

import java.lang.foreign.*;
import org.orekit.rust.RustTroposphere.*;

import static java.lang.foreign.ValueLayout.*;

/** Models of the delay in the troposphere with their weather, mapping functions and horizontal gradients. What is read from files must stay open while the model is used. */
public final class RustDelayModels {
    private RustDelayModels() { }

    /** Where weather comes from. */
    public sealed interface Air { }
    /** The same everywhere: altitude, pressure, temperature, water vapour pressure (SI units), and the mean temperature and decrease factor if needed. */
    public record Constant(double... weather) implements Air { }
    /** Such weather brought to the altitude of each place, as by the provider of {@code HeightDependentPressureTemperatureHumidityConverter}. */
    public record Reduced(Humidity humidity, double... weather) implements Air { }
    /** GPT2, GPT2w or GPT3. */
    public record FromGrid(Climate grid) implements Air { }
    /** {@code ITURP834WeatherParametersProvider}. */
    public record FromItu(RustEarthModels.Itu itu) implements Air { }

    /** Where mapping factors come from. */
    public sealed interface Factors { }
    /** The Vienna functions take their first coefficients from {@code a}, or from a grid if that is not null. */
    public record Function(Mapping mapping, double[] a, Climate grid) implements Factors { }
    /** {@code ITURP834MappingFunction}. */
    public record ItuFactors(RustEarthModels.Itu itu) implements Factors { }
    /** {@code MendesPavlisModel} as a mapping function. */
    public record MendesPavlis(Air air) implements Factors { }

    /** {@code DummyMappingFunction}, whose factors are 1. */
    public record One() implements Factors { }

    /** A model of delays, or of those at zenith only. */
    public sealed interface Model { }
    /** One of the models of the whole delay; the wavelength matters for Marini-Murray and Mendes-Pavlis. */
    public record Whole(RustTroposphere.Model model, double micrometres, Air air) implements Model { }
    /** {@code FixedTroposphericDelay}. */
    public record FromTable(RustEarthModels.Table table) implements Model { }
    /** {@code ConstantTroposphericModel}: hydrostatic and wet delays at zenith, then along the line of sight (m). */
    public record Fixed(double... delays) implements Model { }
    /** Delays at zenith of {@code AskneNordiusModel}. */
    public record AskneNordius(Air air) implements Model { }
    /** Delays at zenith of {@code ITURP834PathDelay}. */
    public record ItuZenith(RustEarthModels.Itu itu, Air air) implements Model { }

    /**
     * A model of the delay along the line of sight.
     * @param zenith a model that also tells this if there are no {@code factors}
     * @param factors what brings its delays at zenith to the line of sight, or null
     * @param gradients north and east hydrostatic, north and east wet, as with {@code ViennaOne} and {@code ViennaThree}; or none of these, where the Vienna functions add zeros; or null
     * @param grid where these come from instead; a grid that has none adds nothing. Or null
     */
    public record Troposphere(Model zenith, Factors factors, double[] gradients, Climate grid) {
        public Troposphere(Model model) { this(model, null, null, null); }
        public Troposphere(Model zenith, Factors factors) { this(zenith, factors, null, null); }
    }

    static final int SIZE = 248;
    static final long AIR_SIZE = 64;
    private static final int AIR = 88, FACTORS = 152;

    /** For the Rust side. */
    static void write(Troposphere t, MemorySegment o) {
        o.set(JAVA_INT, 4, t.factors == null ? -1 : t.grid != null ? 2 : t.gradients != null ? t.gradients.length == 0 ? 3 : 1 : 0);
        switch (t.zenith) {
            case Whole w -> { o.set(JAVA_INT, 0, w.model.ordinal()); o.set(JAVA_DOUBLE, 8, w.micrometres); write(w.air, o.asSlice(AIR)); }
            case AskneNordius a -> { o.set(JAVA_INT, 0, 5); write(a.air, o.asSlice(AIR)); }
            case ItuZenith i -> { o.set(JAVA_INT, 0, 6); o.set(ADDRESS, 40, i.itu.handle); write(i.air, o.asSlice(AIR)); }
            case FromTable f -> { o.set(JAVA_INT, 0, 7); o.set(ADDRESS, 40, f.table.handle); }
            case Fixed f -> { o.set(JAVA_INT, 0, 8); MemorySegment.copy(f.delays, 0, o, JAVA_DOUBLE, 8, 4); }
        }
        if (t.gradients != null) MemorySegment.copy(t.gradients, 0, o, JAVA_DOUBLE, 48, t.gradients.length);
        if (t.grid != null) o.set(ADDRESS, 80, t.grid.handle);
        MemorySegment f = o.asSlice(FACTORS);
        switch (t.factors) {
            case null -> { }
            case Function m -> {
                f.set(JAVA_INT, 0, m.mapping.ordinal());
                if (m.a != null) MemorySegment.copy(m.a, 0, f, JAVA_DOUBLE, 8, 2);
                if (m.grid != null) f.set(ADDRESS, 24, m.grid.handle);
            }
            case ItuFactors i -> { f.set(JAVA_INT, 0, 6); f.set(ADDRESS, 24, i.itu.handle); }
            case MendesPavlis m -> { f.set(JAVA_INT, 0, 7); write(m.air, f.asSlice(32)); }
            case One one -> f.set(JAVA_INT, 0, 8);
        }
    }

    static void write(Air air, MemorySegment o) {
        double[] weather = {};
        switch (air) {
            case Constant c -> weather = c.weather;
            case Reduced r -> { o.set(JAVA_INT, 0, 1); o.set(JAVA_INT, 4, r.humidity.ordinal()); weather = r.weather; }
            case FromGrid g -> { o.set(JAVA_INT, 0, 2); o.set(ADDRESS, 8, g.grid.handle); }
            case FromItu i -> { o.set(JAVA_INT, 0, 3); o.set(ADDRESS, 8, i.itu.handle); }
        }
        MemorySegment.copy(weather, 0, o, JAVA_DOUBLE, 16, weather.length);
    }
}
