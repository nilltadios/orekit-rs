package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.MemorySegment;
import java.nio.file.*;
import java.util.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.GeodeticPoint;
import org.orekit.data.DataSource;
import org.orekit.forces.gravity.potential.*;
import org.orekit.models.earth.*;
import org.orekit.models.earth.troposphere.*;
import org.orekit.models.earth.weather.*;
import org.orekit.models.earth.weather.water.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.units.*;

/** Compares tropospheric delays, mapping functions and the weather models with Orekit, bit for bit; then their speed. */
public final class TroposphereParity {
    static final double[] NO_PARAMETERS = new double[0];

    static double[] row(TroposphericDelay d) { return new double[] {d.getZh(), d.getZw(), d.getSh(), d.getSw()}; }

    static double[] row(PressureTemperatureHumidity w) {
        return new double[] {w.getAltitude(), w.getPressure(), w.getTemperature(), w.getWaterVaporPressure(), w.getTm(), w.getLambda()};
    }

    static boolean refused(RustTroposphere.Version version, Path file) {
        try (var g = new RustTroposphere.Climate(version, file)) { return false; } catch (IOException e) { return true; }
    }

    static boolean refused(RustTroposphere.Mapping mapping, Path file) {
        try (var g = new RustTroposphere.ViennaGrid(mapping, file)) { return false; } catch (IOException e) { return true; }
    }

    public static void main(String[] args) throws Exception {
        var data = Setup.orekitData();
        Path resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        TimeScales scales = org.orekit.data.DataContext.getDefault().getTimeScales();
        TimeScale utc = scales.getUTC();
        EnvironmentCheck c = new EnvironmentCheck(31);
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20_000;
        GeodeticPoint[] points = c.points(n, -300, 6500);
        List<AbsoluteDate> dates = c.dates(n, 1995, 2030, utc);
        double[] elevations = c.elevations(n), azimuths = new double[n];
        for (int i = 0; i < n; i++) azimuths[i] = c.uniform(0, 2 * FastMath.PI);
        TrackingCoordinates[] sights = new TrackingCoordinates[n];
        for (int i = 0; i < n; i++) sights[i] = new TrackingCoordinates(azimuths[i], elevations[i], 1e6);
        PressureTemperatureHumidity[] weather = new PressureTemperatureHumidity[n];
        for (int i = 0; i < n; i++) weather[i] = new PressureTemperatureHumidity(c.uniform(0, 3000), c.uniform(6e4, 1.05e5), c.uniform(230, 320), i % 9 == 0 ? 0 : c.uniform(0, 4000), c.uniform(230, 300), c.uniform(0.5, 4));
        MemorySegment p = c.segment(points), epochs = RustTles.epochs(c.arena, dates), e = c.rows(n, i -> new double[] {elevations[i]}),
            w = c.rows(n, i -> row(weather[i])), out = c.allocate(12L * n);

        WaterVaporPressureProvider[] water = {new CIPM2007(), new Wang1988(), new NbsNrcSteamTable()};
        for (var kind : RustTroposphere.Humidity.values()) {
            WaterVaporPressureProvider java = water[kind.ordinal()];
            double[][] in = new double[n][];
            for (int i = 0; i < n; i++) in[i] = new double[] {c.uniform(5e4, 1.1e5), i % 5 == 0 ? 273.15 + c.random.nextInt(0, 99) : c.uniform(200, 372), c.random.nextDouble()};
            RustTroposphere.vaporPressure(kind, n, c.rows(n, i -> in[i]), out);
            c.compare("water vapour pressure " + kind, n, out, i -> new double[] {java.waterVaporPressure(in[i][0], in[i][1], in[i][2])});
            RustTroposphere.atAltitude(kind, n, w, c.rows(n, i -> new double[] {points[i].getAltitude()}), out);
            c.compare("weather at another altitude " + kind, n, out, i -> row(new HeightDependentPressureTemperatureHumidityConverter(java).convert(weather[i], points[i].getAltitude())));
        }

        // the weather of the point being computed, for the Java models
        PressureTemperatureHumidity[] current = new PressureTemperatureHumidity[1];
        PressureTemperatureHumidityProvider provider = new PressureTemperatureHumidityProvider() {
            public PressureTemperatureHumidity getWeatherParameters(GeodeticPoint q, AbsoluteDate d) { return current[0]; }
            public <T extends org.hipparchus.CalculusFieldElement<T>> FieldPressureTemperatureHumidity<T> getWeatherParameters(org.orekit.bodies.FieldGeodeticPoint<T> q, FieldAbsoluteDate<T> d) { throw new UnsupportedOperationException(); }
        };
        for (double nanometres : new double[] {532, 1064, 694.3}) {
            double micrometres = new UnitsConverter(TroposphericModelUtils.NANO_M, TroposphericModelUtils.MICRO_M).convert(nanometres);
            TroposphericModel[] models = {new CanonicalSaastamoinenModel(provider), new ModifiedSaastamoinenModel(provider), new MariniMurray(nanometres, TroposphericModelUtils.NANO_M, provider),
                new MendesPavlisModel(provider, nanometres, TroposphericModelUtils.NANO_M), new ModifiedHopfieldModel(provider)};
            for (var model : RustTroposphere.Model.values()) {
                boolean optical = model == RustTroposphere.Model.MARINI_MURRAY || model == RustTroposphere.Model.MENDES_PAVLIS;
                if (!optical && nanometres != 532) continue;
                TroposphericModel java = models[model.ordinal()];
                RustTroposphere.delay(model, micrometres, n, e, p, w, out, 3);
                c.compare("delay " + model + (optical ? " at " + nanometres + " nm" : ""), n, out, i -> { current[0] = weather[i]; return row(java.pathDelay(sights[i], points[i], NO_PARAMETERS, dates.get(i))); });
            }
        }

        double[][] a = new double[n][], gradients = new double[n][];
        for (int i = 0; i < n; i++) {
            a[i] = new double[] {c.uniform(0.0011, 0.0013), c.uniform(0.0003, 0.0008)};
            gradients[i] = new double[] {c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3), c.uniform(-1e-3, 1e-3)};
        }
        int[] at = new int[1];
        ViennaAProvider coefficients = new ViennaAProvider() {
            public ViennaACoefficients getA(GeodeticPoint q, AbsoluteDate d) { return new ViennaACoefficients(a[at[0]][0], a[at[0]][1]); }
            public <T extends org.hipparchus.CalculusFieldElement<T>> FieldViennaACoefficients<T> getA(org.orekit.bodies.FieldGeodeticPoint<T> q, FieldAbsoluteDate<T> d) { throw new UnsupportedOperationException(); }
        };
        AzimuthalGradientProvider slopes = new AzimuthalGradientProvider() {
            public AzimuthalGradientCoefficients getGradientCoefficients(GeodeticPoint q, AbsoluteDate d) { double[] g = gradients[at[0]]; return at[0] % 3 == 0 ? null : new AzimuthalGradientCoefficients(g[0], g[1], g[2], g[3]); }
            public <T extends org.hipparchus.CalculusFieldElement<T>> FieldAzimuthalGradientCoefficients<T> getGradientCoefficients(org.orekit.bodies.FieldGeodeticPoint<T> q, FieldAbsoluteDate<T> d) { throw new UnsupportedOperationException(); }
        };
        TroposphericModel saastamoinen = new CanonicalSaastamoinenModel(provider);
        MemorySegment as = c.rows(n, i -> a[i]), factors = c.allocate(2L * n), zenith = c.allocate(2L * n);
        MemorySegment azel = c.rows(n, i -> new double[] {azimuths[i], elevations[i]});
        // no gradient is the same as gradients of zero
        MemorySegment slope = c.rows(n, i -> i % 3 == 0 ? new double[4] : gradients[i]);
        TroposphereMappingFunction[] functions = {new NiellMappingFunctionModel(utc), new GlobalMappingFunctionModel(utc), new ChaoMappingFunction(), new RevisedChaoMappingFunction(),
            new ViennaOne(coefficients, slopes, saastamoinen, utc), new ViennaThree(coefficients, slopes, saastamoinen, utc)};
        for (var mapping : RustTroposphere.Mapping.values()) {
            boolean vienna = mapping.name().startsWith("VIENNA");
            TroposphereMappingFunction java = functions[mapping.ordinal()];
            try (RustContext context = new RustContext(data)) { RustTroposphere.mapping(context, mapping, n, epochs, e, p, vienna ? as : MemorySegment.NULL, factors, 3); }
            c.compare("mapping factors " + mapping, n, factors, i -> { at[0] = i; return java.mappingFactors(sights[i], points[i], dates.get(i)); });
            if (vienna) {
                RustTroposphere.delay(RustTroposphere.Model.CANONICAL_SAASTAMOINEN, 0, n, e, p, w, out, 1);
                for (int i = 0; i < n; i++) MemorySegment.copy(out, 32L * i, zenith, 16L * i, 16);
                RustTroposphere.slantDelay(n, azel, zenith, factors, slope, out);
                c.compare("delay with gradients " + mapping, n, out, i -> { at[0] = i; current[0] = weather[i]; return row(((TroposphericModel) java).pathDelay(sights[i], points[i], NO_PARAMETERS, dates.get(i))); });
            } else {
                AskneNordiusModel askne = new AskneNordiusModel(java, provider);
                RustTroposphere.zenithDelay(n, w, zenith);
                RustTroposphere.slantDelay(n, azel, zenith, factors, MemorySegment.NULL, out);
                c.compare("delay by Askne and Nordius, " + mapping, n, out, i -> { current[0] = weather[i]; return row(askne.pathDelay(sights[i], points[i], NO_PARAMETERS, dates.get(i))); });
            }
        }

        try (RustContext context = new RustContext(data)) {
            GravityFieldFactory.addPotentialCoefficientsReader(new ICGEMFormatReader("eigen-6s.gfc", true));
            Geoid geoid = new Geoid(GravityFieldFactory.getNormalizedProvider(6, 6), ReferenceEllipsoid.getWgs84(org.orekit.frames.FramesFactory.getGCRF()));
            GlobalPressureTemperature gpt = new GlobalPressureTemperature(geoid, utc);
            int m = n / 4;
            MemorySegment undulations = c.rows(m, i -> new double[] {geoid.getUndulation(points[i].getLatitude(), points[i].getLongitude(), dates.get(i))});
            RustTroposphere.pressureTemperature(context, m, epochs, p, undulations, out, 3);
            c.compare("GPT", m, out, i -> { PressureTemperature pt = gpt.getWeatherParameters(points[i], dates.get(i)); return new double[] {pt.getPressure(), pt.getTemperature()}; });

            for (var version : RustTroposphere.Version.values()) {
                Path file = resources.resolve("gpt-grid/" + List.of("gpt2_5.grd", "gpt2_5w.grd", "gpt3_5.grd").get(version.ordinal()));
                DataSource source = new DataSource(file.toFile());
                AbstractGlobalPressureTemperature java = switch (version) {
                    case GPT2 -> new GlobalPressureTemperature2(source, scales);
                    case GPT2W -> new GlobalPressureTemperature2w(source, scales);
                    case GPT3 -> new GlobalPressureTemperature3(source, utc);
                };
                try (var grid = new RustTroposphere.Climate(version, file)) {
                    grid.at(context, n, epochs, p, out, 3);
                    int[] outside = new int[1];
                    c.compare("weather, coefficients and gradients of " + version, n, out, i -> {
                        double[] r = new double[12];
                        Arrays.fill(r, Double.NaN);
                        PressureTemperatureHumidity pth;
                        try { pth = java.getWeatherParameters(points[i], dates.get(i)); } catch (ArrayIndexOutOfBoundsException x) { outside[0]++; return r; }
                        System.arraycopy(row(pth), 0, r, 0, 6);
                        ViennaACoefficients v = java.getA(points[i], dates.get(i));
                        r[6] = v.getAh(); r[7] = v.getAw();
                        AzimuthalGradientCoefficients g = java.getGradientCoefficients(points[i], dates.get(i));
                        if (g != null) { r[8] = g.getGnh(); r[9] = g.getGeh(); r[10] = g.getGnw(); r[11] = g.getGew(); }
                        return r;
                    });
                    System.out.println("     " + outside[0] + " places south of the grid, where Orekit fails and Rust gives NaN");
                    if (version == RustTroposphere.Version.GPT3) EnvironmentCheck.speed("GPT3 weather, coefficients and gradients", n, () -> {
                        double sum = 0;
                        for (int i = 0; i < n; i++) if (points[i].getLatitude() > -1.52) {
                            sum += java.getWeatherParameters(points[i], dates.get(i)).getPressure() + java.getA(points[i], dates.get(i)).getAh() + java.getGradientCoefficients(points[i], dates.get(i)).getGeh();
                        }
                        if (sum == 0) throw new IllegalStateException();
                    }, () -> grid.at(context, n, epochs, p, out, 1));
                }
            }

            Map<String, RustTroposphere.Mapping> grids = Map.of("vmf1-tropospheric-coefficients/VMFG_20181119.H18", RustTroposphere.Mapping.VIENNA_ONE,
                "vmf3-1x1-tropospheric-coefficients/VMF3_20181125.H00", RustTroposphere.Mapping.VIENNA_THREE, "vmf3-5x5-tropospheric-coefficients/VMF3_20181125.H00", RustTroposphere.Mapping.VIENNA_THREE);
            for (var g : grids.entrySet()) {
                int m2 = g.getKey().contains("1x1") ? 30 : 200;
                Path file = resources.resolve(g.getKey());
                try (var grid = new RustTroposphere.ViennaGrid(g.getValue(), file)) {
                    grid.at(m2, p, out);
                    c.compare("coefficients and delays of " + g.getKey(), m2, out, i -> {
                        var loader = new ViennaModelCoefficientsLoader(".*", points[i].getLatitude(), points[i].getLongitude(), ViennaModelType.values()[g.getValue().ordinal() - 4]);
                        try (var in = Files.newInputStream(file)) { loader.loadData(in, "grid"); } catch (Exception x) { throw new IllegalStateException(x); }
                        double[] v = loader.getA(), z = loader.getZenithDelay();
                        return new double[] {v[0], v[1], z[0], z[1]};
                    });
                }
            }

            EnvironmentCheck.speed("Vienna 3 mapping, a new point each time", n, () -> {
                double sum = 0;
                for (int i = 0; i < n; i++) { at[0] = i; sum += functions[5].mappingFactors(sights[i], points[i], dates.get(i))[0]; }
                if (sum == 0) throw new IllegalStateException();
            }, () -> RustTroposphere.mapping(context, RustTroposphere.Mapping.VIENNA_THREE, n, epochs, e, p, as, factors, 1));
            GeodeticPoint station = points[9];
            MemorySegment same = c.rows(n, i -> new double[] {station.getLatitude(), station.getLongitude(), station.getAltitude()});
            EnvironmentCheck.speed("Vienna 3 mapping, one station", n, () -> {
                double sum = 0;
                for (int i = 0; i < n; i++) { at[0] = i; sum += functions[5].mappingFactors(sights[i], station, dates.get(i))[0]; }
                if (sum == 0) throw new IllegalStateException();
            }, () -> RustTroposphere.mapping(context, RustTroposphere.Mapping.VIENNA_THREE, n, epochs, e, same, as, factors, 1));
        }

        try (var files = Files.list(resources.resolve("gpt-grid"))) {
            for (Path f : files.filter(f -> f.getFileName().toString().startsWith("corrupted")).sorted().toList())
                for (var version : RustTroposphere.Version.values()) c.expect("refuses " + f.getFileName() + " as " + version, refused(version, f));
        }
        for (String folder : new String[] {"vmf1-tropospheric-coefficients", "vmf3-5x5-tropospheric-coefficients"}) try (var files = Files.list(resources.resolve(folder))) {
            for (Path f : files.filter(f -> f.getFileName().toString().contains("orrupted")).sorted().toList())
                c.expect("refuses " + f.getFileName(), refused(folder.startsWith("vmf1") ? RustTroposphere.Mapping.VIENNA_ONE : RustTroposphere.Mapping.VIENNA_THREE, f));
        }
        c.expect("refuses a GPT2 grid as GPT3", refused(RustTroposphere.Version.GPT3, resources.resolve("gpt-grid/gpt2_5.grd")));
        c.finish();
    }
}
