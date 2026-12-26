package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.util.MathArrays;
import org.orekit.bodies.*;
import org.orekit.models.earth.troposphere.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.RandomDelays.Both;
import org.orekit.time.*;
import org.orekit.utils.FieldTrackingCoordinates;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares delays in the troposphere with derivatives with Orekit bit for bit, for all types of numbers: all models of the whole delay, all mapping functions with delays at zenith and horizontal gradients, and
 * delays at zenith that may be unknown, also several that follow each other; hydrostatic and wet, at zenith and along the line of sight, and the mapping factors. Then the speed. Arguments: [cases for each type].
 */
public final class FieldTroposphereParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_troposphere_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle DELAY = Native.bind("orekit_rs_field_troposphere",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** A place, a direction and three delays at zenith; a date and a model, which takes the second and third delay from two dates on, or none if there are no dates. */
    record Case(double[] x, AbsoluteDate date, Both model, AbsoluteDate[] since) { }

    static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Case a) {
        Numbers<T> in = new Numbers<>(kind, a.x);
        FieldGeodeticPoint<T> point = FieldEarthCases.point(in);
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, in.next());
        var sight = new FieldTrackingCoordinates<>(in.next(), in.next(), kind.field.getZero().newInstance(1e7));
        T[] delays = MathArrays.buildArray(kind.field, a.since == null ? 0 : 3);
        for (int i = 0; i < delays.length; i++) delays[i] = in.next();
        Results<T> r = new Results<>(kind);
        FieldEarthCases.perhaps(r, 4, () -> {
            var d = a.model.java().pathDelay(sight, point, delays, date);
            for (T v : List.of(d.getZh(), d.getZw(), d.getSh(), d.getSw())) r.put(v);
        });
        FieldEarthCases.perhaps(r, 2, () -> {
            T[] factors = a.model.mapping() == null ? null : a.model.mapping().mappingFactors(sight, point, date);
            for (int i = 0; i < 2; i++) if (factors == null) r.put(Double.NaN); else r.put(factors[i]);
        });
        return r.row(count(1));
    }

    private static double[][] rust(RustContext context, FieldKind<?> kind, List<Case> all) {
        int n = all.size();
        return FieldEarthCases.run(n, count(1) * kind.size, (arena, out) -> {
            MemorySegment models = arena.allocate((long) RustDelayModels.SIZE * n, 8), spans = arena.allocate(JAVA_INT, n), since = arena.allocate(JAVA_LONG, 4L * n);
            for (int i = 0; i < n; i++) {
                Case a = all.get(i);
                RustDelayModels.write(a.model.rust(), models.asSlice((long) RustDelayModels.SIZE * i, RustDelayModels.SIZE));
                if (a.since == null) continue;
                spans.setAtIndex(JAVA_INT, i, 1);
                for (int k = 0; k < 2; k++) FieldCoordinateCases.write(since, 4L * i + 2 * k, a.since[k]);
            }
            MemorySegment x = FieldEarthCases.rows(arena, all.stream().map(Case::x).toList()), dates = FieldEarthCases.dates(arena, all.stream().map(Case::date).toList());
            try { RustTroposphere.status((int) DELAY.invokeExact(context.handle, kind.code, (long) n, x, dates, models, spans, since, out)); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    /** Where models change: at the horizon and the zenith, at and beyond the ends of tables, and at their points; and zeros with a sign. */
    private static final double[] ELEVATIONS = {0, -0.0, -0.0, -0.1, 0.05, Math.PI / 2, Math.PI, 3.2, 1.7, 3.1}, ALTITUDES = {0, -0.0, 5000, 6000, 500, 1000, 3000, 9000, -400};

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 3000;
        var data = Setup.orekitData();
        TimeScales scales = TimeScalesFactory.getTimeScales();
        FieldEarthCases p = new FieldEarthCases(141);
        try (RustContext context = new RustContext(data); RandomDelays models = new RandomDelays(Path.of(System.getProperty("orekit.repo")), scales, 40)) {
            models.replaced = new AtomicInteger();
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) {
                GeodeticPoint[] points = p.c.points(n, -400, 9000);
                List<AbsoluteDate> dates = p.c.dates(n, 1998, 2030, scales.getUTC());
                double[] elevations = p.c.elevations(n);
                List<Case> cases = IntStream.range(0, n).mapToObj(i -> {
                    double[] x = new double[count(0) * kind.size];
                    GeodeticPoint point = points[i];
                    if (p.r.nextInt(8) == 0) point = new GeodeticPoint(point.getLatitude(), point.getLongitude(), ALTITUDES[p.r.nextInt(ALTITUDES.length)]);
                    p.place(kind, x, point);
                    p.put(kind, x, 4, 1, p.c.uniform(0, 2 * Math.PI), p.r.nextInt(5) == 0 ? ELEVATIONS[p.r.nextInt(ELEVATIONS.length)] : elevations[i]);
                    p.put(kind, x, 6, 1, p.c.uniform(2, 2.6), p.c.uniform(2, 2.6), p.c.uniform(2, 2.6));
                    int special = p.r.nextInt(50);
                    // a polynomial whose last coefficients are 0 is a shorter one, which only a derivative without end shows
                    if (special == 0 && kind.size > 1) { x[(p.r.nextBoolean() ? 2 : 5) * kind.size + 1] = Double.POSITIVE_INFINITY; return new Case(x, dates.get(i), models.flat(), null); }
                    if (special == 1) {
                        x[(p.r.nextBoolean() ? 2 : 5) * kind.size] = -0.0;
                        return new Case(x, dates.get(i), models.throughZero(), null);
                    }
                    if (p.r.nextInt(3) > 0) return new Case(x, dates.get(i), models.troposphere(p.r), null);
                    AbsoluteDate second = dates.get(i).shiftedBy(p.c.uniform(-2e4, 1e4));
                    AbsoluteDate[] since = {second, p.r.nextInt(8) == 0 ? dates.get(i) : second.shiftedBy(p.c.uniform(1, 2e4))};
                    if (since[1].isBeforeOrEqualTo(second)) since[0] = since[1].shiftedBy(-10);
                    return new Case(x, dates.get(i), models.spans(p.r, since[0], since[1]), since);
                }).toList();
                p.compare("delays in the troposphere", kind, cases, a -> rust(context, kind, a), a -> orekit(kind, a));
            }
            System.out.println("for " + models.replaced.get() + " delays at zenith Orekit was asked towards the zenith, since its model for these cannot tell the delay along the line of sight, which nothing needs");
        }
        p.c.finish();
    }
}
