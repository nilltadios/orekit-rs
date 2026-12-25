package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.MemorySegment;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.gnss.metric.messages.ssr.subtype.SsrIm201;
import org.orekit.gnss.metric.parser.*;
import org.orekit.models.earth.ionosphere.*;
import org.orekit.models.earth.ionosphere.nequick.*;
import org.orekit.models.earth.troposphere.*;
import org.orekit.models.earth.weather.*;
import org.orekit.propagation.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.JAVA_DOUBLE;

/** Compares delays in the troposphere and ionosphere with derivatives with Orekit, bit for bit. Arguments: [cases for each model] [seed] [rays for NeQuick]. */
public final class DelayPartialsParity {
    static final double AE = IonosphereParity.AE, F = IonosphereParity.F, L1 = IonosphereParity.L1;
    static EnvironmentCheck c;
    static RustContext context;
    static TimeScale utc;
    static OneAxisEllipsoid earth;
    static RandomDelays delays;

    /** The value, its first six derivatives and the seventh, or zero; a zero has no sign here. */
    static double[] row(Gradient g) {
        double[] out = new double[8];
        out[0] = g.getValue() + 0.0;
        if (Double.isNaN(out[0])) return nothing();
        for (int i = 0; i < g.getFreeParameters(); i++) out[1 + i] = g.getPartialDerivative(i) + 0.0;
        return out;
    }

    static double[] nothing() { double[] out = new double[8]; Arrays.fill(out, Double.NaN); return out; }

    static void compare(String name, int n, MemorySegment got, java.util.function.IntFunction<double[]> want) {
        for (long i = 0; i < 8L * n; i++) got.setAtIndex(JAVA_DOUBLE, i, got.getAtIndex(JAVA_DOUBLE, i) + 0.0);
        c.compare(name, n, got, want);
    }

    static Gradient gradient(double[] v, int from, int free) {
        double[] d = Arrays.copyOf(Arrays.copyOfRange(v, from + 1, from + 7), free);
        return new Gradient(v[from], d);
    }

    /** On all cores. */
    static void compareInParallel(String name, int n, MemorySegment got, java.util.function.IntFunction<double[]> want) {
        double[][] all = IntStream.range(0, n).parallel().mapToObj(want).toArray(double[][]::new);
        compare(name, n, got, i -> all[i]);
    }

    static double[] slopes(double size) { double[] d = new double[6]; for (int i = 0; i < 6; i++) d[i] = c.random.nextInt(9) == 0 ? 0 : c.uniform(-size, size); return d; }

    static double[] concat(double[]... all) { return Arrays.stream(all).flatMapToDouble(Arrays::stream).toArray(); }

    static void troposphere(int n) {
        GeodeticPoint[] points = c.points(n, -300, 9000);
        List<AbsoluteDate> dates = c.dates(n, 1998, 2030, utc);
        // the days where the order of adding to them matters most, for the lowest elevations
        for (int i = 2; i < n; i += 4) dates.set(i, new AbsoluteDate(1998 + c.random.nextInt(32), 9, 12, utc).shiftedBy(c.uniform(0, 86400)));
        double[] plain = c.elevations(n);
        double[][] sights = new double[n][], weather = new double[n][];
        double[] zenith = new double[n];
        for (int i = 0; i < n; i++) {
            // also below the horizon, where only some models still work, as after the first of two moments
            if (i % 12 == 6) plain[i] = c.uniform(-0.02, 0.05);
            // some are special for tables of delays
            if (i % 13 == 7) plain[i] = c.random.nextInt(8) == 0 ? FastMath.PI : FastMath.toRadians(c.random.nextInt(0, 80) * 1.25);
            sights[i] = concat(new double[] {c.uniform(0, 2 * FastMath.PI)}, slopes(FastMath.pow(10, c.uniform(-8, 0))), new double[] {plain[i]}, slopes(FastMath.pow(10, c.uniform(-8, 0))));
            weather[i] = new double[] {c.uniform(-100, 3000), c.uniform(6e4, 1.05e5), c.uniform(230, 315), i % 10 == 0 ? 0 : c.uniform(0, 4000), Double.NaN, Double.NaN};
            zenith[i] = c.uniform(1.5, 3);
        }
        MemorySegment epochs = RustTles.epochs(c.arena, dates), s = c.rows(n, i -> sights[i]), p = c.segment(points), w = c.rows(n, i -> weather[i]), z = c.rows(n, i -> new double[] {zenith[i]}),
            values = c.allocate(4L * n), out = c.allocate(8L * n);
        GradientField six = GradientField.getField(6), seven = GradientField.getField(7);
        for (var model : RustTroposphere.Model.values()) {
            double micrometres = c.uniform(0.4, 1.2);
            var rust = new RustDelayModels.Troposphere(new RustDelayModels.Whole(model, micrometres, new RustDelayModels.Constant()));
            RustDelayPartials.troposphere(context, rust, n, epochs, s, p, w, MemorySegment.NULL, values, out, 3);
            compare(model.toString(), n, out, i -> {
                TroposphericModel java = model(model, micrometres, weather(weather[i]));
                return row(java.pathDelay(sight(sights[i], 6), new FieldGeodeticPoint<>(six, points[i]), new Gradient[0], new FieldAbsoluteDate<>(six, dates.get(i))).getDelay());
            });
        }
        for (var mapping : RustTroposphere.Mapping.values()) {
            double[] a = {c.uniform(1.1e-3, 1.3e-3), c.uniform(4e-4, 7e-4)};
            TroposphereMappingFunction function = function(mapping, a, utc);
            var zeniths = new RustDelayModels.Whole(RustTroposphere.Model.MODIFIED_SAASTAMOINEN, 0, new RustDelayModels.Constant());
            RustDelayPartials.troposphere(context, new RustDelayModels.Troposphere(zeniths, new RustDelayModels.Function(mapping, a, null)), n, epochs, s, p, w, z, values, out, 3);
            c.compare("delay at zenith by " + mapping, n, values, i -> EarthModelsParity.delays(
                new EstimatedModel(new ModifiedSaastamoinenModel(weather(weather[i])), function, zenith[i]).pathDelay(new TrackingCoordinates(1, plain[i], 1e7), points[i], new double[] {zenith[i]}, dates.get(i))));
            compare("delay at zenith by " + mapping + ", with derivatives", n, out, i -> row(
                new EstimatedModel(new ModifiedSaastamoinenModel(weather(weather[i])), function, zenith[i]).pathDelay(sight(sights[i], 7), new FieldGeodeticPoint<>(seven, points[i]),
                    new Gradient[] {Gradient.variable(7, 6, zenith[i])}, new FieldAbsoluteDate<>(seven, dates.get(i))).getDelay()));
        }

        // rounding that shows in one of a thousand lines of sight, and elevations beyond the zenith
        List<RandomDelays.Both> special = delays.special();
        for (int k = 0; k < special.size(); k++) {
            var model = special.get(k);
            RustDelayPartials.troposphere(context, model.rust(), n, epochs, s, p, MemorySegment.NULL, MemorySegment.NULL, values, out, 3);
            compare(k == 0 ? "ITU-R P.834" : "table of delays " + k, n, out, i -> {
                try { return row(model.java().pathDelay(sight(sights[i], 6), new FieldGeodeticPoint<>(six, points[i]), new Gradient[0], new FieldAbsoluteDate<>(six, dates.get(i))).getDelay()); }
                catch (MathRuntimeException e) { return nothing(); }
            });
        }

        // some lines of sight for each of many models
        int m = 20;
        RandomDelays.Both[] models = new RandomDelays.Both[(n + m - 1) / m];
        for (int k = 0; k < models.length; k++) {
            int from = k * m, size = FastMath.min(m, n - from);
            boolean estimated = k % 3 == 0;
            models[k] = estimated ? delays.estimated(c.random, 0) : delays.troposphere(c.random);
            RustDelayPartials.troposphere(context, models[k].rust(), size, epochs.asSlice(16L * from), s.asSlice(112L * from), p.asSlice(24L * from), MemorySegment.NULL, estimated ? z.asSlice(8L * from) : MemorySegment.NULL,
                values.asSlice(32L * from), out.asSlice(64L * from), 1);
        }
        for (int i = 0; i < n; i++) if (models[i / m].fails(new TrackingCoordinates(sights[i][0], plain[i], 1e7), points[i], dates.get(i))) {
            MemorySegment.copy(nothing(), 0, values, JAVA_DOUBLE, 32L * i, 4);
            MemorySegment.copy(nothing(), 0, out, JAVA_DOUBLE, 64L * i, 8);
        }
        // outside of tables Orekit gives nothing, also if only the zenith is
        for (int i = 0; i < n; i++) if (Double.isNaN(IntStream.range(4 * i, 4 * i + 4).mapToDouble(j -> values.getAtIndex(JAVA_DOUBLE, j)).sum())) MemorySegment.copy(nothing(), 0, values, JAVA_DOUBLE, 32L * i, 4);
        // a wet delay of zero has the sign of a factor that is negative below the horizon, unless zero is added to it for gradients that are not there
        for (long i = 0; i < 4L * n; i++) values.setAtIndex(JAVA_DOUBLE, i, values.getAtIndex(JAVA_DOUBLE, i) + 0.0);
        c.compare("many models", n, values, i -> {
            double[] zeniths = i / m % 3 == 0 ? new double[] {zenith[i]} : new double[0];
            try {
                double[] d = EarthModelsParity.delays(models[i / m].java().pathDelay(new TrackingCoordinates(sights[i][0], plain[i], 1e7), points[i], zeniths, dates.get(i)));
                return Double.isNaN(d[0] + d[1] + d[2] + d[3]) ? Arrays.copyOf(nothing(), 4) : Arrays.stream(d).map(x -> x + 0.0).toArray();
            } catch (MathRuntimeException | ArrayIndexOutOfBoundsException e) { return Arrays.copyOf(nothing(), 4); }
        });
        compare("many models, with derivatives", n, out, i -> {
            boolean estimated = i / m % 3 == 0;
            GradientField field = estimated ? seven : six;
            Gradient[] zeniths = estimated ? new Gradient[] {Gradient.variable(7, 6, zenith[i])} : new Gradient[0];
            try { return row(models[i / m].java().pathDelay(sight(sights[i], estimated ? 7 : 6), new FieldGeodeticPoint<>(field, points[i]), zeniths, new FieldAbsoluteDate<>(field, dates.get(i))).getDelay()); }
            catch (MathRuntimeException | ArrayIndexOutOfBoundsException e) { return nothing(); }
        });
    }

    static TroposphericModel model(RustTroposphere.Model model, double micrometres, PressureTemperatureHumidityProvider constant) {
        return switch (model) {
            case CANONICAL_SAASTAMOINEN -> new CanonicalSaastamoinenModel(constant);
            case MODIFIED_SAASTAMOINEN -> new ModifiedSaastamoinenModel(constant);
            case MARINI_MURRAY -> new MariniMurray(micrometres, TroposphericModelUtils.MICRO_M, constant);
            case MENDES_PAVLIS -> new MendesPavlisModel(constant, micrometres, TroposphericModelUtils.MICRO_M);
            case MODIFIED_HOPFIELD -> new ModifiedHopfieldModel(constant);
        };
    }

    static TroposphereMappingFunction function(RustTroposphere.Mapping mapping, double[] a, TimeScale utc) {
        var coefficients = new ConstantViennaAProvider(new ViennaACoefficients(a[0], a[1]));
        var none = new ConstantAzimuthalGradientProvider(null);
        TroposphericModel unused = new CanonicalSaastamoinenModel();
        return switch (mapping) {
            case NIELL -> new NiellMappingFunctionModel(utc);
            case GLOBAL -> new GlobalMappingFunctionModel(utc);
            case CHAO -> new ChaoMappingFunction();
            case REVISED_CHAO -> new RevisedChaoMappingFunction();
            case VIENNA_ONE -> new ViennaOne(coefficients, none, unused, utc);
            case VIENNA_THREE -> new ViennaThree(coefficients, none, unused, utc);
        };
    }

    static IonosphericModel vtec(OneAxisEllipsoid earth, byte[] message) { return new SsrVtecIonosphericModel(earth, ssr(message)); }

    static SsrIm201 ssr(byte[] message) {
        TimeScales scales = DataContext.getDefault().getTimeScales();
        Frame gcrf = FramesFactory.getGCRF();
        EncodedMessage encoded = new ByteArrayEncodedMessage(message);
        encoded.start();
        return (SsrIm201) new IgsSsrMessagesParser(List.of(201), scales, gcrf, gcrf).parse(encoded, false);
    }

    static PressureTemperatureHumidityProvider weather(double[] w) {
        return new ConstantPressureTemperatureHumidityProvider(new PressureTemperatureHumidity(w[0], w[1], w[2], w[3], Double.NaN, Double.NaN));
    }

    /** From an azimuth and an elevation, each followed by its derivatives. */
    static FieldTrackingCoordinates<Gradient> sight(double[] s, int free) {
        Gradient elevation = gradient(s, 7, free);
        return new FieldTrackingCoordinates<>(gradient(s, 0, free), elevation, elevation.newInstance(1e7));
    }

    /** Always at the same place of the Earth. */
    record Fixed(Frame body, Vector3D place) implements PVCoordinatesProvider {
        @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate date, Frame frame) {
            if (frame != body) throw new IllegalStateException();
            return new TimeStampedPVCoordinates(date, place, Vector3D.ZERO, Vector3D.ZERO);
        }
    }

    static void ionosphere(int n, int rays, Path resources) throws IOException {
        GeodeticPoint[] points = c.points(n, -300, 9000);
        var signals = IonosphereParity.signals(c, earth, points);
        // due east from a pole, where rounding can leave no longitude for the content of a layer
        for (int i = 16; i < n; i += 16) signals[i] = new IonosphereParity.Signal(signals[i].frame(), new Vector3D(2e7, new Vector3D(0, c.uniform(0.1, 1.5))), Vector3D.ZERO);
        AbsoluteDate start = new AbsoluteDate(2019, 1, 15, utc);
        List<AbsoluteDate> dates = new ArrayList<>();
        double[][] satellites = new double[n][];
        Vector3D[] places = new Vector3D[n];
        SplittableRandom close = new SplittableRandom(48);
        for (int i = 0; i < n; i++) {
            // in the day of the maps, some at or halfway between their dates, a few outside
            dates.add(start.shiftedBy(i % 9 == 0 ? 1800 * c.random.nextInt(-2, 54) : i % 9 == 1 ? c.uniform(-3600, 93600) : c.uniform(0, 86400)));
            var back = signals[i].frame().getStaticTransformTo(earth.getBodyFrame(), start);
            Vector3D p = back.transformPosition(signals[i].p1());
            places[i] = back.transformPosition(signals[i].p2());
            if (i % 11 == 2 && i % 2 == 0) places[i] = p.scalarMultiply(-0.4);
            // through a layer right above a pole or the equator, so close that only some terms count
            if (i % 16 == 8 || i % 16 == 9) {
                boolean pole = i % 16 == 8;
                double side = close.nextBoolean() ? 1 : -1, turn = close.nextDouble(6);
                Vector3D up = pole ? new Vector3D(0, 0, side) : new Vector3D(FastMath.cos(turn), FastMath.sin(turn), 0);
                Vector3D off = pole ? new Vector3D(FastMath.cos(turn), FastMath.sin(turn), 0) : new Vector3D(0, 0, side);
                double away = FastMath.pow(10, close.nextDouble(-7, 3));
                places[i] = new Vector3D(pole ? 6.357e6 : AE, up, away, off);
                p = new Vector3D(2e7, up, 3 * away, off);
            }
            // like the position itself, or with derivatives of any size
            double size = FastMath.pow(10, c.uniform(-3, 3));
            double[][] d = {slopes(size), slopes(size), slopes(size)};
            if (i % 3 == 0) for (int j = 0; j < 3; j++) { d[j] = new double[6]; d[j][j] = 1; }
            satellites[i] = concat(new double[] {p.getX()}, d[0], new double[] {p.getY()}, d[1], new double[] {p.getZ()}, d[2]);
        }
        MemorySegment epochs = RustTles.epochs(c.arena, dates), s = c.rows(n, i -> satellites[i]), f = c.rows(n, i -> places[i].toArray()), values = c.allocate(n), out = c.allocate(8L * n);
        interface Run { void run(String name, RustDelayPartials.Source source, IonosphericModel java, double frequency, int first, int last); }
        Run run = (name, source, java, frequency, first, last) -> {
            int k = last - first;
            MemorySegment v = values.asSlice(8L * first, 8L * k), o = out.asSlice(64L * first, 64L * k);
            RustDelayPartials.ionosphere(source, AE, F, frequency, k, epochs.asSlice(16L * first, 16L * k), s.asSlice(168L * first, 168L * k), f.asSlice(24L * first, 24L * k), v, o, 3);
            int free = 6 + java.getParametersDrivers().size();
            double content = source instanceof RustDelayPartials.Layer l ? l.content() : 0;
            Frame body = earth.getBodyFrame();
            c.compareInParallel(name, k, v, i -> {
                double[] x = satellites[first + i];
                var pv = new AbsolutePVCoordinates(body, dates.get(first + i), new PVCoordinates(new Vector3D(x[0], x[7], x[14]), Vector3D.ZERO));
                try { return new double[] {java.pathDelay(new SpacecraftState(pv), new Fixed(body, places[first + i]), frequency, free == 6 ? new double[0] : new double[] {content})}; }
                catch (OrekitException | ArrayIndexOutOfBoundsException e) { return new double[] {Double.NaN}; }
            });
            compareInParallel(name + ", with derivatives", k, o, i -> {
                double[] x = satellites[first + i];
                var field = GradientField.getField(free);
                var p = new FieldVector3D<>(gradient(x, 0, free), gradient(x, 7, free), gradient(x, 14, free));
                var pv = new FieldAbsolutePVCoordinates<>(body, new FieldAbsoluteDate<>(field, dates.get(first + i)), new FieldPVCoordinates<>(p, FieldVector3D.getZero(field)));
                try { return row(java.pathDelay(new FieldSpacecraftState<>(pv), new Fixed(body, places[first + i]), frequency, free == 6 ? new Gradient[0] : new Gradient[] {Gradient.variable(7, 6, content)})); }
                catch (OrekitException | ArrayIndexOutOfBoundsException e) { return nothing(); }
            });
        };
        for (double[] k : new double[][] {{.1118e-07, -.7451e-08, -.5961e-07, .1192e-06, .1167e+06, -.2294e+06, -.1311e+06, .1049e+07}, {.3820e-07, .1490e-07, -.1790e-06, 0, .1430e+06, 0, -.3280e+06, .1130e+06}})
            run.run("Klobuchar", new RustDelayPartials.Klobuchar(k), new KlobucharIonoModel(earth, Arrays.copyOf(k, 4), Arrays.copyOfRange(k, 4, 8)), L1, 0, n);
        for (double height : new double[] {450e3, c.uniform(3e5, 6e5)}) {
            double content = c.uniform(0, 100);
            run.run("one layer", new RustDelayPartials.Layer(content, height), new EstimatedIonosphericModel(earth, new SingleLayerModelMappingFunction(height), content), 1176.45e6, 0, n);
        }
        Path file = resources.resolve("ionex/gpsg0150.19i");
        try (var maps = new RustIonosphere.Maps(context, file)) {
            for (var how : RustIonosphere.Interpolation.values())
                run.run("maps, " + how, new RustDelayPartials.Maps(maps, how), new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.valueOf(how.name()), new DataSource(file.toFile())), L1, 0, n);
        }
        // the same again for contents along the line of sight
        Path slanted = Files.createTempFile("slanted", ".19i");
        try {
            Files.writeString(slanted, Files.readString(file).replace("  COSZ ", "  NONE ").replace("  NONE                                                      MAPPING", "  COSZ                                                      MAPPING"));
            try (var maps = new RustIonosphere.Maps(context, slanted)) {
                var how = RustIonosphere.Interpolation.SIMPLE_LINEAR;
                run.run("maps with the other mapping", new RustDelayPartials.Maps(maps, how), new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.SIMPLE_LINEAR, new DataSource(slanted.toFile())), L1, 0, n);
            }
        } finally { Files.delete(slanted); }
        for (int k = 0, m = FastMath.max(1, n / 8); k < 8 && k * m < n; k++) {
            byte[] bytes = EarthModelsParity.message(c.random);
            run.run("SSR message " + k, new RustDelayPartials.Message(bytes), vtec(earth, bytes), L1, k * m, FastMath.min(n, (k + 1) * m));
        }
        for (int k = 0, m = FastMath.max(1, rays / NEQUICK.length); k < NEQUICK.length && k * m < rays; k++)
            run.run("NeQuick " + Arrays.toString(NEQUICK[k]), new RustDelayPartials.NeQuick(context, NEQUICK[k]), nequick(earth, NEQUICK[k], utc), 1e6 * c.uniform(100, 3000), k * m, FastMath.min(rays, (k + 1) * m));
    }

    /** The solar flux for the version of ITU, or what Galileo satellites broadcast. */
    static final double[][] NEQUICK = {{63.7}, {121.5}, {193}, {250.5}, {2.580271, 0.127628236, 0.0252748384}, {236.831641, -0.39362878, 0.00402826613}, {0, 0, 0}, {500, 0, 0}, {80, 1.5, 0}};

    /** Ready for several threads: it reads files when it first needs a month, which only one thread can do. */
    static NeQuickModel nequick(OneAxisEllipsoid earth, double[] levels, TimeScale utc) {
        NeQuickModel model = levels.length == 1 ? new NeQuickItu(earth, levels[0], utc) : new NeQuickGalileo(earth, levels, utc);
        for (int month = 1; month <= 12; month++) model.computeFourierTimeSeries(new DateTimeComponents(2024, month, 1), 100.0);
        return model;
    }

    static void nequick(int n, int rays) throws ReflectiveOperationException {
        GeodeticPoint[] points = c.points(n, -300, 9000);
        List<AbsoluteDate> dates = c.dates(n, 1998, 2030, utc);
        var field = GradientField.getField(6);
        var awkward = IonosphereParity.places(c, dates, utc);
        double[][] places = new double[n][];
        for (int i = 0; i < n; i++) {
            GeodeticPoint p = awkward.points()[i];
            // around the changes from one formula to another
            double altitude = i % 11 == 3 ? 1e3 * (new double[] {90, 100, 120}[c.random.nextInt(3)] + c.random.nextInt(-1, 2) * 1e-9) : p.getAltitude();
            // angles beyond a pole, or that need two turns
            double latitude = i % 40 == 9 ? (c.random.nextBoolean() ? 1 : -1) * c.uniform(FastMath.PI / 2, 1.7) : p.getLatitude();
            double longitude = i % 40 == 17 ? (c.random.nextBoolean() ? 1 : -1) * c.uniform(9.45, 9.99) : awkward.longitudes()[i];
            places[i] = concat(new double[] {awkward.levels()[i]}, slopes(10), new double[] {latitude}, slopes(1), new double[] {longitude}, slopes(1), new double[] {altitude}, slopes(1e4));
            if (i % 5 == 0) Arrays.fill(places[i], 1, 7, 0);
        }
        MemorySegment epochs = RustTles.epochs(c.arena, dates), p = c.rows(n, i -> places[i]), out = c.allocate(8L * n);
        for (var version : RustIonosphere.Version.values()) {
            NeQuickModel java = nequick(earth, new double[version == RustIonosphere.Version.ITU ? 1 : 3], utc);
            RustDelayPartials.nequickDensity(context, version, n, epochs, p, out, 3);
            compareInParallel("NeQuick density " + version, n, out, i -> {
                double[] x = places[i];
                return row(java.electronDensity(dates.get(i).getComponents(utc), gradient(x, 0, 6), gradient(x, 7, 6), gradient(x, 14, 6), gradient(x, 21, 6)));
            });
        }
        for (int k = 0, m = FastMath.max(1, rays / NEQUICK.length); k < NEQUICK.length && k * m < rays; k++) {
            int from = k * m, size = FastMath.min(m, rays - from);
            GeodeticPoint[][] pairs = IonosphereParity.pairs(c, Arrays.copyOfRange(points, from, from + size), size - size % 15, 1, 15, 1e5);
            // a satellite straight below a pole, where the closest point has a latitude beyond it
            if (size > 28) pairs[28] = new GeodeticPoint[] {new GeodeticPoint(FastMath.PI / 2, c.uniform(-3, 3), 2.5e6), new GeodeticPoint(FastMath.PI / 2, 0, 1.5e6)};
            double[][] satellites = new double[size][];
            for (int i = 0; i < size; i++) {
                GeodeticPoint s = pairs[i][1];
                satellites[i] = concat(new double[] {s.getLatitude()}, slopes(1), new double[] {s.getLongitude()}, slopes(1), new double[] {s.getAltitude()}, slopes(1e6));
            }
            NeQuickModel java = nequick(earth, NEQUICK[k], utc);
            var rust = new RustDelayPartials.NeQuick(context, NEQUICK[k]);
            MemorySegment receivers = c.rows(size, i -> new double[] {pairs[i][0].getLatitude(), pairs[i][0].getLongitude(), pairs[i][0].getAltitude()}), s = c.rows(size, i -> satellites[i]);
            RustDelayPartials.nequick(rust, size, epochs.asSlice(16L * from), receivers, s, out, 8);
            java.util.function.IntFunction<Gradient> content = i -> {
                double[] x = satellites[i];
                return java.stec(new FieldAbsoluteDate<>(field, dates.get(from + i)), new FieldGeodeticPoint<>(field, pairs[i][0]), new FieldGeodeticPoint<>(gradient(x, 0, 6), gradient(x, 7, 6), gradient(x, 14, 6)));
            };
            compareInParallel("NeQuick content " + Arrays.toString(NEQUICK[k]), size, out, i -> {
                try { return row(content.apply(i)); } catch (OrekitException | ArrayIndexOutOfBoundsException e) { return nothing(); }
            });
            int some = FastMath.min(size, 30);
            if (some == 30 && (NEQUICK[k][0] == 193 || NEQUICK[k][0] == 236.831641)) EnvironmentCheck.speed("NeQuick content with derivatives " + Arrays.toString(NEQUICK[k]), some, () -> {
                for (int i = 0; i < some; i++) try { content.apply(i); } catch (ArrayIndexOutOfBoundsException e) { }
            }, () -> RustDelayPartials.nequick(rust, some, epochs.asSlice(16L * from), receivers, s, out, 1));
        }
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20_000;
        long seed = args.length > 1 ? Long.parseLong(args[1]) : 47;
        var data = Setup.orekitData();
        utc = TimeScalesFactory.getUTC();
        earth = new OneAxisEllipsoid(AE, F, new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF"));
        c = EarthModelsParity.c = new EnvironmentCheck(seed);
        Path orekit = Path.of(System.getProperty("orekit.repo"));
        try (RustContext made = new RustContext(data); RandomDelays random = new RandomDelays(orekit, DataContext.getDefault().getTimeScales(), 9)) {
            context = made;
            delays = random;
            troposphere(n);
            // Orekit takes a tenth of a second for some of them; 30 for each model have all kinds of places, and 20000 47 450 as arguments give more
            int rays = args.length > 2 ? Integer.parseInt(args[2]) : FastMath.min(n, 30 * NEQUICK.length);
            nequick(n, rays);
            ionosphere(n, rays, orekit.resolve("src/test/resources"));
        }
        System.out.println(c.failures == 0 ? "ALL BIT-IDENTICAL" : c.failures + " VALUES DIFFER");
        System.exit(c.failures == 0 ? 0 : 1);
    }
}
