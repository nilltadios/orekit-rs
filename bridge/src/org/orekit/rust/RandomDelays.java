package org.orekit.rust;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.util.MathUtils;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.models.earth.troposphere.*;
import org.orekit.models.earth.troposphere.iturp834.*;
import org.orekit.models.earth.weather.*;
import org.orekit.models.earth.weather.water.*;
import org.orekit.rust.RustDelayModels.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/** Random models of the delay in the troposphere, each for Orekit and for Rust. */
final class RandomDelays implements AutoCloseable {
    /** A model for the line of sight, or for the zenith only. */
    record Both(TroposphericModel java, Troposphere rust, TroposphericModel inner, TroposphereMappingFunction mapping) {
        Both(TroposphericModel java, Troposphere rust) { this(java, rust, null, null); }

        /** Whether Orekit fails since the model for the zenith cannot tell the delay along the line of sight, which nothing needs. */
        boolean fails(TrackingCoordinates sight, GeodeticPoint point, AbsoluteDate date) {
            if (inner == null) return false;
            try { inner.pathDelay(sight, point, new double[0], date); return false; } catch (MathRuntimeException | ArrayIndexOutOfBoundsException e) { return true; }
        }
    }
    record Weather(PressureTemperatureHumidityProvider java, Air rust) { }
    private record Function(TroposphereMappingFunction java, Factors rust) { }

    /**
     * The delays at zenith of a model. Where Orekit cannot tell its delay along the line of sight, which nothing needs, one with the same delays at zenith takes its place, towards the zenith, and is counted.
     */
    record Vertical(TroposphericModel model, TroposphericModel other, java.util.concurrent.atomic.AtomicInteger replaced) implements TroposphericModel {
        @Override public TroposphericDelay pathDelay(TrackingCoordinates sight, GeodeticPoint point, double[] parameters, AbsoluteDate date) { return model.pathDelay(sight, point, parameters, date); }

        @Override public <T extends CalculusFieldElement<T>> FieldTroposphericDelay<T> pathDelay(FieldTrackingCoordinates<T> sight, FieldGeodeticPoint<T> point, T[] parameters, FieldAbsoluteDate<T> date) {
            try { return model.pathDelay(sight, point, parameters, date); } catch (MathRuntimeException | ArrayIndexOutOfBoundsException e) {
                T up = date.getField().getZero().newInstance(MathUtils.SEMI_PI);
                var delay = other.pathDelay(new FieldTrackingCoordinates<>(sight.getAzimuth(), up, sight.getRange()), point, parameters, date);
                replaced.incrementAndGet();
                return delay;
            }
        }

        @Override public List<ParameterDriver> getParametersDrivers() { return model.getParametersDrivers(); }
    }

    /** If not null, models of delays at zenith are {@link Vertical}. */
    java.util.concurrent.atomic.AtomicInteger replaced;
    /** For models with a mapping function, which may fail, the same without. */
    private final Map<TroposphericModel, TroposphericModel> unmapped = new IdentityHashMap<>();
    private final TimeScale utc;
    private final List<AbstractGlobalPressureTemperature> javaGrids;
    private final List<RustTroposphere.Climate> grids = new ArrayList<>();
    private final RustEarthModels.Itu itu;
    private final List<TroposphericModel> javaTables = new ArrayList<>();
    private final List<RustEarthModels.Table> tables = new ArrayList<>();

    /** A table of the same delay everywhere, whose splines are constants: their derivatives are zeros, with a sign. */
    private static final String FLAT = "Table of delays\n0 10 30 60 90\n" + String.join("\n", List.of("0", "500", "1500", "3000", "5000").stream().map(h -> h + " 2.3 2.3 2.3 2.3 2.3").toList()) + "\n";

    /** A table that goes on below the horizon and the sea, so that a zero with a sign is a point in its middle. */
    private static final String THROUGH_ZERO = """
        Table of delays
        -10 -5 0 5 10 20 40 90
        -500 9.1 8.7 8.21 7.3 6.13 4.9 3.7 2.51
        -250 8.9 8.4 7.9 7.17 5.9 4.71 3.3 2.4
        0 8.6 8.13 7.7 6.9 5.7 4.3 3.17 2.3
        250 8.3 7.9 7.31 6.7 5.3 4.1 2.9 2.11
        500 8.1 7.51 7.1 6.3 5.1 3.7 2.71 2.1
        1000 7.7 7.1 6.73 5.9 4.7 3.41 2.3 1.9
        5000 5.1 4.7 4.3 3.7 3.1 2.3 1.71 1.3
        """;

    /** With so many tables of delays, of which all but the first and the last two are random and may not reach the zenith or the horizon. */
    RandomDelays(Path orekit, TimeScales scales, int count) throws IOException {
        utc = scales.getUTC();
        Path[] files = Arrays.stream(new String[] {"gpt2_5.grd", "gpt2_5w.grd", "gpt3_5.grd"}).map(f -> orekit.resolve("src/test/resources/gpt-grid").resolve(f)).toArray(Path[]::new);
        javaGrids = List.of(new GlobalPressureTemperature2(new DataSource(files[0].toFile()), scales), new GlobalPressureTemperature2w(new DataSource(files[1].toFile()), scales),
            new GlobalPressureTemperature3(new DataSource(files[2].toFile()), utc));
        for (var version : RustTroposphere.Version.values()) grids.add(new RustTroposphere.Climate(version, files[version.ordinal()]));
        itu = new RustEarthModels.Itu(EarthModelsParity.ituFiles(orekit));
        if (EarthModelsParity.c == null) EarthModelsParity.c = new EnvironmentCheck(9);
        for (int k = 0; tables.size() < count; k++) {
            byte[] text = k == 0 ? Files.readAllBytes(EarthModelsParity.table(orekit)) : (tables.size() == count - 2 ? FLAT : tables.size() == count - 1 ? THROUGH_ZERO : EarthModelsParity.randomTable()).getBytes(StandardCharsets.UTF_8);
            // some are refused, see EarthModelsParity
            RustEarthModels.Table table;
            try { table = new RustEarthModels.Table(text); } catch (IOException e) { continue; }
            tables.add(table);
            javaTables.add(new FixedTroposphericDelay("file", EarthModelsParity.files(text)));
        }
    }

    /** The table whose delays are all the same. */
    Both flat() { return table(tables.size() - 2); }

    /** The one that goes on below the horizon and the sea. */
    Both throughZero() { return table(tables.size() - 1); }

    private Both table(int k) { return new Both(javaTables.get(k), new Troposphere(new FromTable(tables.get(k)))); }

    @Override public void close() { grids.forEach(RustTroposphere.Climate::close); itu.close(); tables.forEach(RustEarthModels.Table::close); }

    private static double uniform(SplittableRandom r, double a, double b) { return a + (b - a) * r.nextDouble(); }

    /** Altitude, pressure, temperature, water vapour pressure, mean temperature and decrease factor. */
    static double[] weather(SplittableRandom r) {
        return new double[] {uniform(r, -100, 3000), uniform(r, 6e4, 1.05e5), uniform(r, 230, 315), r.nextInt(10) == 0 ? 0 : uniform(r, 0, 4000), uniform(r, 230, 300), uniform(r, 0.5, 4)};
    }

    static WaterVaporPressureProvider water(RustTroposphere.Humidity humidity) {
        return switch (humidity) { case CIPM_2007 -> new CIPM2007(); case WANG_1988 -> new Wang1988(); case NBS_NRC -> new NbsNrcSteamTable(); };
    }

    Weather air(SplittableRandom r) {
        double[] w = weather(r);
        var constant = new PressureTemperatureHumidity(w[0], w[1], w[2], w[3], w[4], w[5]);
        int grid = r.nextInt(3);
        var humidity = RustTroposphere.Humidity.values()[r.nextInt(3)];
        return switch (r.nextInt(5)) {
            case 0 -> new Weather(new ConstantPressureTemperatureHumidityProvider(constant), new Constant(w));
            case 1 -> new Weather(new HeightDependentPressureTemperatureHumidityConverter(water(humidity)).getProvider(constant),
                new Reduced(humidity, w));
            case 2 -> new Weather(new ITURP834WeatherParametersProvider(utc), new FromItu(itu));
            default -> new Weather(javaGrids.get(grid), new FromGrid(grids.get(grid)));
        };
    }

    private Function factors(SplittableRandom r) {
        var kinds = RustTroposphere.Mapping.values();
        int k = r.nextInt(kinds.length + 3);
        if (k == kinds.length) return new Function(new ITURP834MappingFunction(utc), new ItuFactors(itu));
        if (k == kinds.length + 1) return new Function(new DummyMappingFunction() { }, new One());
        if (k > kinds.length) {
            Weather air = air(r);
            return new Function(new MendesPavlisModel(air.java, 0.5, TroposphericModelUtils.MICRO_M), new MendesPavlis(air.rust));
        }
        return kinds[k].name().startsWith("VIENNA") ? vienna(r, kinds[k], new CanonicalSaastamoinenModel(), new ConstantAzimuthalGradientProvider(null))
            : new Function(DelayPartialsParity.function(kinds[k], new double[2], utc), new RustDelayModels.Function(kinds[k], null, null));
    }

    private Function vienna(SplittableRandom r, RustTroposphere.Mapping kind, TroposphericModel zenith, AzimuthalGradientProvider gradients) {
        double[] a = {uniform(r, 1.1e-3, 1.3e-3), uniform(r, 4e-4, 7e-4)};
        int grid = r.nextInt(6);
        ViennaAProvider coefficients = grid < 3 ? javaGrids.get(grid) : new ConstantViennaAProvider(new ViennaACoefficients(a[0], a[1]));
        return new Function(kind == RustTroposphere.Mapping.VIENNA_ONE ? new ViennaOne(coefficients, gradients, zenith, utc) : new ViennaThree(coefficients, gradients, zenith, utc),
            new RustDelayModels.Function(kind, a, grid < 3 ? grids.get(grid) : null));
    }

    /** ITU-R P.834 with its own weather, a table of delays from a file, and a random one that reaches the zenith, if there is one. */
    List<Both> special() {
        List<Both> all = new ArrayList<>(List.of(new Both(new ITURP834PathDelay(new ITURP834WeatherParametersProvider(utc), utc), new Troposphere(new ItuZenith(itu, new FromItu(itu)), new ItuFactors(itu)))));
        for (int k = 0; k < tables.size() && all.size() < 3; k++) try {
            javaTables.get(k).pathDelay(new TrackingCoordinates(0, 1, 1e7), new GeodeticPoint(0.5, 0, 1000), new double[0], AbsoluteDate.J2000_EPOCH);
            all.add(table(k));
        } catch (MathRuntimeException e) { }
        return all;
    }

    /** One that tells the whole delay by itself. */
    private Both whole(SplittableRandom r) {
        var kinds = RustTroposphere.Model.values();
        int k = r.nextInt(kinds.length + 2);
        if (k < kinds.length) {
            Weather air = air(r);
            double micrometres = uniform(r, 0.4, 1.2);
            return new Both(DelayPartialsParity.model(kinds[k], micrometres, air.java), new Troposphere(new Whole(kinds[k], micrometres, air.rust)));
        }
        if (k == kinds.length) return table(r.nextInt(tables.size()));
        double[] d = {uniform(r, 2, 2.4), uniform(r, 0, 0.4), uniform(r, 2, 20), uniform(r, 0, 4)};
        return new Both(new ConstantTroposphericModel(new TroposphericDelay(d[0], d[1], d[2], d[3])), new Troposphere(new Fixed(d)));
    }

    private Both mapped(SplittableRandom r) {
        Weather air = air(r);
        if (r.nextInt(3) == 0) return new Both(new ITURP834PathDelay(air.java, utc), new Troposphere(new ItuZenith(itu, air.rust), new ItuFactors(itu)), null, new ITURP834MappingFunction(utc));
        Function f = factors(r);
        var model = new AskneNordiusModel(f.java, air.java);
        if (replaced != null) unmapped.put(model, new AskneNordiusModel(new DummyMappingFunction() { }, air.java));
        return new Both(model, new Troposphere(new AskneNordius(air.rust), f.rust), null, f.java);
    }

    private Both zenith(SplittableRandom r) { return r.nextBoolean() ? whole(r) : mapped(r); }

    Both troposphere(SplittableRandom r) {
        if (r.nextInt(3) > 0) return zenith(r);
        Both zenith = zenith(r);
        double[] g = r.nextInt(3) == 0 ? null : new double[] {uniform(r, -1e-3, 1e-3), uniform(r, -1e-3, 1e-3), uniform(r, -1e-3, 1e-3), uniform(r, -1e-3, 1e-3)};
        int grid = r.nextInt(6);
        AzimuthalGradientProvider gradients = grid < 3 ? javaGrids.get(grid) : new ConstantAzimuthalGradientProvider(g == null ? null : new AzimuthalGradientCoefficients(g[0], g[1], g[2], g[3]));
        Function f = vienna(r, r.nextBoolean() ? RustTroposphere.Mapping.VIENNA_ONE : RustTroposphere.Mapping.VIENNA_THREE, vertical(zenith), gradients);
        return new Both((TroposphericModel) f.java, new Troposphere(zenith.rust.zenith(), f.rust, g == null ? new double[0] : g, grid < 3 ? grids.get(grid) : null), zenith.java, f.java);
    }

    /** A whole delay at zenith whose hydrostatic part is that of another model. */
    Both estimated(SplittableRandom r, double delay) {
        Both zenith = zenith(r);
        Function f = factors(r);
        return new Both(new EstimatedModel(vertical(zenith), f.java, delay), new Troposphere(zenith.rust.zenith(), f.rust), zenith.java, f.java);
    }

    private TroposphericModel vertical(Both zenith) { return replaced == null ? zenith.java : new Vertical(zenith.java, unmapped.getOrDefault(zenith.java, zenith.java), replaced); }

    /** The same with three delays, of which the second and the third count from two dates on. */
    Both spans(SplittableRandom r, AbsoluteDate second, AbsoluteDate third) {
        Both zenith = zenith(r);
        Function f = factors(r);
        var all = new TimeSpanEstimatedModel(new EstimatedModel(vertical(zenith), f.java, 2), utc);
        all.addTroposphericModelValidAfter(new EstimatedModel(vertical(zenith), f.java, 2), second);
        all.addTroposphericModelValidAfter(new EstimatedModel(vertical(zenith), f.java, 2), third);
        return new Both(all, new Troposphere(zenith.rust.zenith(), f.rust), zenith.java, f.java);
    }
}
