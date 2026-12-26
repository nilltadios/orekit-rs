package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.orekit.bodies.*;
import org.orekit.models.earth.troposphere.*;
import org.orekit.models.earth.weather.*;
import org.orekit.models.earth.weather.water.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.RustDelayModels.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares weather with derivatives with Orekit bit for bit, for all types of numbers: from constant values, brought to an altitude, from the grids of GPT2, GPT2w and GPT3 with
 * their coefficients and gradients, and from ITU-R P.834; and the pressure of water vapour by the three formulas. Then the speed. Arguments: [cases for each type].
 */
public final class FieldWeatherParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_weather_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle WEATHER = Native.bind("orekit_rs_field_weather",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** A place and a date, weather and a relative humidity; where weather comes from, and a formula. */
    record Case(double[] x, AbsoluteDate date, RandomDelays.Weather air, RustTroposphere.Humidity humidity) { }

    private static <T extends CalculusFieldElement<T>> void put(Results<T> r, FieldPressureTemperatureHumidity<T> w) {
        for (T v : List.of(w.getAltitude(), w.getPressure(), w.getTemperature(), w.getWaterVaporPressure(), w.getTm(), w.getLambda())) r.put(v);
    }

    static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Case a) {
        Numbers<T> in = new Numbers<>(kind, a.x);
        FieldGeodeticPoint<T> point = FieldEarthCases.point(in);
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, in.next());
        Results<T> r = new Results<>(kind);
        PressureTemperatureHumidityProvider air = a.air.java();
        FieldEarthCases.perhaps(r, 6, () -> put(r, air.getWeatherParameters(point, date)));
        FieldEarthCases.perhaps(r, 2, () -> {
            FieldViennaACoefficients<T> first = air instanceof ViennaAProvider v ? v.getA(point, date) : null;
            for (int i = 0; i < 2; i++) r.put(first == null ? kind.field.getZero().newInstance(Double.NaN) : i == 0 ? first.getAh() : first.getAw());
        });
        FieldEarthCases.perhaps(r, 4, () -> {
            FieldAzimuthalGradientCoefficients<T> g = air instanceof AzimuthalGradientProvider v ? v.getGradientCoefficients(point, date) : null;
            if (g == null) for (int i = 0; i < 4; i++) r.put(Double.NaN);
            else for (T v : List.of(g.getGnh(), g.getGeh(), g.getGnw(), g.getGew())) r.put(v);
        });
        var given = new FieldPressureTemperatureHumidity<>(in.next(), in.next(), in.next(), in.next(), in.next(), in.next());
        T relative = in.next();
        WaterVaporPressureProvider water = RandomDelays.water(a.humidity);
        FieldEarthCases.perhaps(r, 1, () -> r.put(water.waterVaporPressure(given.getPressure(), given.getTemperature(), relative)));
        FieldEarthCases.perhaps(r, 6, () -> put(r, new HeightDependentPressureTemperatureHumidityConverter(water).convert(given, point.getAltitude())));
        return r.row(count(1));
    }

    private static double[][] rust(RustContext context, FieldKind<?> kind, List<Case> all) {
        int n = all.size();
        return FieldEarthCases.run(n, count(1) * kind.size, (arena, out) -> {
            MemorySegment sources = arena.allocate(RustDelayModels.AIR_SIZE * n, 8);
            for (int i = 0; i < n; i++) {
                MemorySegment s = sources.asSlice(RustDelayModels.AIR_SIZE * i, RustDelayModels.AIR_SIZE);
                RustDelayModels.write(all.get(i).air.rust(), s);
                s.set(JAVA_INT, 4, all.get(i).humidity.ordinal());
            }
            MemorySegment x = FieldEarthCases.rows(arena, all.stream().map(Case::x).toList()), dates = FieldEarthCases.dates(arena, all.stream().map(Case::date).toList());
            try { RustTroposphere.status((int) WEATHER.invokeExact(context.handle, kind.code, (long) n, x, dates, sources, out)); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        var data = Setup.orekitData();
        TimeScales scales = TimeScalesFactory.getTimeScales();
        FieldEarthCases p = new FieldEarthCases(140);
        try (RustContext context = new RustContext(data); RandomDelays models = new RandomDelays(Path.of(System.getProperty("orekit.repo")), scales, 0)) {
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) {
                GeodeticPoint[] points = p.c.points(n, -400, 9000);
                List<AbsoluteDate> dates = p.c.dates(n, 1998, 2030, scales.getUTC());
                p.compare("weather", kind, IntStream.range(0, n).mapToObj(i -> {
                    double[] x = new double[count(0) * kind.size];
                    p.place(kind, x, points[i]);
                    double[] w = RandomDelays.weather(p.r);
                    // the steam table begins at 0.01 degrees Celsius and ends at 99, which may also be passed on the way to another altitude
                    switch (i % 8) {
                        case 0 -> w[2] = 273.15 + p.c.uniform(-1, 100.5);
                        case 1 -> w[2] = 273.15 + 0.01;
                        case 2 -> w[2] = 273.15 + p.r.nextInt(0, 101);
                        case 3 -> w[2] = 273.15 + p.c.uniform(85, 99);
                        default -> { }
                    }
                    p.put(kind, x, 4, 1e3, w[0]); p.put(kind, x, 5, 1e4, w[1]); p.put(kind, x, 6, 10, w[2]); p.put(kind, x, 7, 1e3, w[3]); p.put(kind, x, 8, 10, w[4]); p.put(kind, x, 9, 1, w[5]);
                    p.put(kind, x, 10, 1, p.r.nextInt(9) == 0 ? 0 : p.c.uniform(0, 1));
                    RandomDelays.Weather air = models.air(p.r);
                    return new Case(x, dates.get(i), air, air.rust() instanceof Reduced q ? q.humidity() : RustTroposphere.Humidity.values()[p.r.nextInt(3)]);
                }).toList(), a -> rust(context, kind, a), a -> orekit(kind, a));
            }
        }
        p.c.finish();
    }
}
