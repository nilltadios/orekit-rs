package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.frames.*;
import org.orekit.models.earth.atmosphere.*;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;
import static org.orekit.rust.DensityGradientParity.*;

/**
 * Compares NRLMSISE-00 with other settings than the usual ones with Orekit bit for bit, with four derivatives and without: variations that are switched off, only count in others or go by the magnetic
 * activity of the last days (withSwitch), and the solar time by the hour angle of the Sun (withLocalSolarTimeMode); with measured and with predicted activity. Argument: settings, 100 if there is none.
 */
public final class MsisSettingsParity {
    private static final MethodHandle DENSITY = Native.bind("orekit_rs_msis_density", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE,
        JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final double[] LIMITS = {0, 10, 15, 20, 32.5, 45, 55, 62.5, 72.5, 90, 100, 110, 120, 123.435, 160, 200, 240, 250, 300, 320, 450, 500};

    public static void main(String[] args) throws Exception {
        int settings = args.length > 0 ? Integer.parseInt(args[0]) : 100, n = 200;
        Path data = Setup.orekitData();
        Frame gcrf = FramesFactory.getGCRF(), body = new Frame(gcrf, new ExactEarth(false), "exact ITRF");
        var earth = new OneAxisEllipsoid(AE, F, body);
        UTCScale utc = TimeScalesFactory.getUTC();
        var c = new EnvironmentCheck(210);
        SplittableRandom r = c.random;
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, utc), to = new AbsoluteDate(2028, 1, 1, utc);
        Path marshall = Path.of(System.getProperty("orekit.repo"), "src/test/resources/atmosphere/Jan2011F10.txt");
        try (RustContext context = new RustContext(data); RustWeather weather = new RustWeather(context, Setup.weather(data));
             RustEphemeris bodies = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), from, to);
             var forecast = new RustEarthModels.Forecast(context, RustEarthModels.Forecast.Strength.STRONG, Files.readAllBytes(marshall))) {
            var cssi = new CssiSpaceWeatherData(new DataSource(Setup.weather(data).toFile()), utc);
            var predictions = new MarshallSolarActivityFutureEstimation(new DataSource(marshall.toFile()), MarshallSolarActivityFutureEstimation.StrengthLevel.STRONG, utc);
            for (int k = 0; k < settings; k++) {
                boolean predicted = k % 5 == 4, apparent = k % 3 == 1;
                var points = c.points(n, 0, 1.1e6);
                List<AbsoluteDate> dates = c.dates(n, 1996, 2027, utc);
                for (int i = 0; i < n; i++) {
                    double h = switch (i % 4) { case 0 -> 1e3 * LIMITS[r.nextInt(LIMITS.length)] + r.nextInt(-3, 4) * 1e-9; case 1 -> c.uniform(-200, 130e3); case 2 -> c.uniform(60e3, 520e3); default -> points[i].getAltitude(); };
                    points[i] = new GeodeticPoint(points[i].getLatitude(), points[i].getLongitude(), h);
                    if (predicted) dates.set(i, predictions.getMinDate().shiftedBy(c.uniform(-0.01, 1.01) * predictions.getMaxDate().durationFrom(predictions.getMinDate())));
                    // around the dates at which the observations and the daily predictions end, where the kinds of indices change
                    else if (i % 3 == 0) dates.set(i, cssi.getMaxDate().shiftedBy(-c.uniform(0, 60 * 365.25 * 86400)));
                    else if (i % 3 == 1) dates.set(i, last(cssi, i % 2 == 0).shiftedBy(c.uniform(-4, 4) * 86400));
                    // the Sun is known for these years only
                    if (apparent && !dates.get(i).isBetween(from, to)) dates.set(i, from.shiftedBy((predicted ? 17 : 1 + c.uniform(0, 31)) * 365.25 * 86400));
                }
                var model = new NRLMSISE00(predicted ? predictions : cssi, CelestialBodyFactory.getSun(), earth);
                if (apparent) model = model.withLocalSolarTimeMode(NRLMSISE00.LocalSolarTimeMode.APPARENT);
                // one switch, some, or all; every second time the activity of the last days counts
                int count = k % 4 == 0 ? 1 : k % 4 == 1 ? 23 : r.nextInt(2, 8);
                int[] switches = new int[2 * count + 2];
                for (int j = 0; j < count; j++) { switches[2 * j] = count == 1 ? k / 4 % 23 + 1 : count == 23 ? j + 1 : r.nextInt(1, 24); switches[2 * j + 1] = r.nextInt(-2, 3); }
                switches[2 * count] = 9;
                switches[2 * count + 1] = k % 2 == 0 ? -1 : r.nextInt(-2, 3);
                for (int j = 0; j <= count; j++) model = model.withSwitch(switches[2 * j], switches[2 * j + 1]);
                Batch b = batch(c, dates, points, earth, gcrf, false);
                MemorySegment out = c.allocate(6L * n);
                try (Arena arena = Arena.ofConfined()) {
                    var p = b.places();
                    MemorySegment sun = apparent ? bodies.handle : MemorySegment.NULL, future = predicted ? forecast.handle : MemorySegment.NULL;
                    RustTroposphere.status((int) DENSITY.invokeExact(context.handle, sun, weather.handle, future, (long) count + 1, arena.allocateFrom(JAVA_INT, switches),
                        p.radius(), p.flattening(), p.n(), p.epochs(), p.slopes(), p.positions(), out, 2));
                } catch (Throwable t) { throw RustTroposphere.wrap(t); }
                NRLMSISE00 java = model;
                double[][] want = IntStream.range(0, n).parallel().mapToObj(i -> DoubleStream.concat(Arrays.stream(java(java, b.inputs().get(i), body)),
                    Arrays.stream(AirDensityParity.orNaN(1, () -> new double[] {java.getDensity(b.inputs().get(i).date(), b.inputs().get(i).where().toVector3D(), body)}))).toArray()).toArray(double[][]::new);
                c.compare("settings %d: %s%s%s".formatted(k, Arrays.toString(switches), apparent ? ", hour angle of the Sun" : "", predicted ? ", predicted activity" : ""), n, out, i -> want[i]);
                c.expect("settings %d: there were densities".formatted(k), Arrays.stream(want).filter(w -> w[0] > 0 && w[5] > 0).count() > n / 3);
            }
        }
        c.finish();
    }

    /** The last date with observations, or with daily predictions, by how the daily index goes on. */
    private static AbsoluteDate last(CssiSpaceWeatherData cssi, boolean observed) {
        try {
            var field = CssiSpaceWeatherData.class.getDeclaredField(observed ? "lastObservedDate" : "lastDailyPredictedDate");
            field.setAccessible(true);
            return (AbsoluteDate) field.get(cssi);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }
}
