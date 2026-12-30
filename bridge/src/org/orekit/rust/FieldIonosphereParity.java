package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;
import java.util.*;
import java.util.function.DoubleSupplier;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.*;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.frames.*;
import org.orekit.models.earth.ionosphere.*;
import org.orekit.models.earth.ionosphere.nequick.NeQuickModel;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares delays in the ionosphere with derivatives with Orekit bit for bit, for all types of numbers: Klobuchar's model, layers whose content has derivatives too, maps with all interpolations, SSR messages and
 * NeQuick, each between a position and a fixed place at two frequencies and between both ends of a signal seen from its base; and what the models tell at a place itself. Then the speed.
 * Arguments: [cases for each type].
 */
public final class FieldIonosphereParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_ionosphere_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle DELAY = Native.bind("orekit_rs_field_ionosphere",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS, ADDRESS));
    private static final double AE = IonosphereParity.AE, F = IonosphereParity.F;

    private static OneAxisEllipsoid earth;
    private static TimeScale utc;

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** The same model on both sides. */
    record Model(RustDelayPartials.Source rust, IonosphericModel java) { }

    /** A place and what the date is shifted by, azimuth and elevation, the content of a layer, a position, both ends of a signal, a second place, and an ionization level with a third place; then what has no
     * derivatives: the other position, the base of the signal and two frequencies. */
    record Case(double[] x, AbsoluteDate date, Model model, double[] fixed) { }

    static <T extends CalculusFieldElement<T>> double[] orekit(FieldKind<T> kind, Case a) {
        Numbers<T> in = new Numbers<>(kind, a.x);
        FieldGeodeticPoint<T> point = FieldEarthCases.point(in);
        FieldAbsoluteDate<T> date = FieldCoordinateCases.at(kind, a.date, in.next());
        T azimuth = in.next(), elevation = in.next(), content = in.next();
        FieldVector3D<T> moving = vector(in), p1 = vector(in), p2 = vector(in);
        FieldGeodeticPoint<T> satellite = FieldEarthCases.point(in);
        T level = in.next(), latitude = in.next(), longitude = in.next(), altitude = in.next(), none = kind.field.getZero().newInstance(Double.NaN);
        IonosphericModel model = a.model.java;
        T[] parameters = MathArrays.buildArray(kind.field, model.getParametersDrivers().size());
        if (parameters.length > 0) parameters[0] = content;
        double[] f = a.fixed;
        Frame body = earth.getBodyFrame();
        Results<T> r = new Results<>(kind);
        FieldEarthCases.perhaps(r, 2, () -> {
            var state = new FieldSpacecraftState<>(new FieldAbsolutePVCoordinates<>(body, date, new FieldPVCoordinates<>(moving, FieldVector3D.getZero(kind.field))));
            var place = new DelayPartialsParity.Fixed(body, new Vector3D(f[0], f[1], f[2]));
            r.put(model.pathDelay(state, place, f[6], parameters));
            r.put(model instanceof NeQuickModel ? none : model.pathDelay(state, place, f[7], parameters));
        });
        FieldEarthCases.perhaps(r, 1, () -> r.put(model.pathDelay(p1, p2, new TopocentricFrame(earth, new GeodeticPoint(f[3], f[4], f[5]), "base"), date, f[6], parameters)));
        FieldEarthCases.perhaps(r, 1, () -> r.put(switch (model) {
            case KlobucharIonoModel k -> k.pathDelay(date, point, elevation, azimuth, f[6], parameters);
            case EstimatedIonosphericModel e -> new SingleLayerModelMappingFunction(((RustDelayPartials.Layer) a.model.rust).height()).mappingFactor(elevation);
            case NeQuickModel q -> q.stec(date, point, satellite);
            default -> none;
        }));
        FieldEarthCases.perhaps(r, 1, () -> r.put(model instanceof NeQuickModel q ? q.electronDensity(date.getComponents(utc), level, latitude, longitude, altitude) : none));
        return r.row(count(1));
    }

    private static <T extends CalculusFieldElement<T>> FieldVector3D<T> vector(Numbers<T> in) { return new FieldVector3D<>(in.next(), in.next(), in.next()); }

    private static double[][] rust(RustContext context, FieldKind<?> kind, List<Case> all) {
        int n = all.size();
        return FieldEarthCases.run(n, count(1) * kind.size, (arena, out) -> {
            MemorySegment sources = arena.allocate((long) RustDelayPartials.SOURCE_SIZE * n, 8);
            for (int i = 0; i < n; i++) RustDelayPartials.write(arena, all.get(i).model.rust, sources.asSlice((long) RustDelayPartials.SOURCE_SIZE * i, RustDelayPartials.SOURCE_SIZE));
            MemorySegment x = FieldEarthCases.rows(arena, all.stream().map(Case::x).toList()), dates = FieldEarthCases.dates(arena, all.stream().map(Case::date).toList()),
                fixed = FieldEarthCases.rows(arena, all.stream().map(Case::fixed).toList());
            try { RustTroposphere.status((int) DELAY.invokeExact(context.handle, kind.code, (long) n, x, dates, sources, AE, F, fixed, out)); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        });
    }

    /** Models of all kinds: `quick` ones, and those that take long. The maps begin at a date, or some hours later. */
    private static void models(RustContext context, EnvironmentCheck c, Path orekit, Path folder, AbsoluteDate start, List<List<Model>> quick, List<Model> slow, List<AutoCloseable> open) throws Exception {
        SplittableRandom r = c.random;
        List<Model> klobuchar = new ArrayList<>(), layers = new ArrayList<>(), maps = new ArrayList<>(), messages = new ArrayList<>();
        for (int i = 0; i < 30; i++) {
            double[] k = i % 2 == 0 ? new double[] {.1118e-07, -.7451e-08, -.5961e-07, .1192e-06, .1167e+06, -.2294e+06, -.1311e+06, .1049e+07} : new double[] {.3820e-07, .1490e-07, -.1790e-06, 0, .1430e+06, 0, -.3280e+06, .1130e+06};
            if (i > 1) for (int j = 0; j < 8; j++) k[j] *= c.uniform(-0.3, 1.5);
            klobuchar.add(new Model(new RustDelayPartials.Klobuchar(k), new KlobucharIonoModel(earth, Arrays.copyOf(k, 4), Arrays.copyOfRange(k, 4, 8))));
            double height = i % 3 == 0 ? 450e3 : c.uniform(1e5, 1e6), content = c.uniform(0, 100);
            layers.add(new Model(new RustDelayPartials.Layer(content, height), new EstimatedIonosphericModel(earth, new SingleLayerModelMappingFunction(height), content)));
            byte[] bytes = EarthModelsParity.readable(r);
            messages.add(new Model(new RustDelayPartials.Message(bytes), DelayPartialsParity.vtec(earth, bytes)));
        }
        String published = Files.readString(orekit.resolve("src/test/resources/ionex/gpsg0150.19i"));
        for (int i = 0; i < 24; i++) {
            // the published one, the same for contents along the line of sight, and others with any grid
            String text = i < 3 ? published : i < 6 ? published.replace("  COSZ ", "  NONE ").replace("  NONE                                                      MAPPING", "  COSZ                                                      MAPPING")
                : IonosphereParity.madeUpMaps(c, start.shiftedBy(3600 * r.nextInt(0, 6)), 0, utc);
            Path file = Files.writeString(folder.resolve("maps-" + i), text);
            var how = RustIonosphere.Interpolation.values()[i % 3];
            var all = new RustIonosphere.Maps(context, file);
            open.add(all);
            maps.add(new Model(new RustDelayPartials.Maps(all, how), new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.valueOf(how.name()), new DataSource(file.toFile()))));
        }
        quick.addAll(List.of(klobuchar, layers, maps, messages));
        for (double[] levels : DelayPartialsParity.NEQUICK) slow.add(new Model(new RustDelayPartials.NeQuick(context, levels), DelayPartialsParity.nequick(earth, levels, utc)));
    }

    /** The point turned to a longitude of 180 degrees. */
    private static Vector3D opposite(Vector3D p) { return new Vector3D(-FastMath.hypot(p.getX(), p.getY()), 0, p.getZ()); }

    /** The latitude from which a signal goes through the ionosphere exactly at the limit of Klobuchar's model, 0.416 half turns; or another one if there is none. */
    private static double atLimit(double azimuth, double elevation, double other) {
        double psi = 1 / ((elevation / FastMath.PI + 0.11) / 0.0137) - 0.022, off = psi * FastMath.cos(azimuth);
        double latitude = (0.416 - off) * FastMath.PI;
        for (int k = -20; k <= 20; k++) {
            double near = latitude + k * FastMath.ulp(latitude);
            if (near * (1 / FastMath.PI) + off == 0.416 && FastMath.abs(near) < FastMath.PI / 2) return near;
        }
        return other;
    }

    private static List<Case> cases(FieldEarthCases p, FieldKind<?> kind, int n, AbsoluteDate start, List<List<Model>> quick, List<Model> slow) throws ReflectiveOperationException {
        EnvironmentCheck c = p.c;
        SplittableRandom r = p.r;
        GeodeticPoint[] points = c.points(n, -300, 9000);
        var signals = IonosphereParity.signals(c, earth, points);
        List<AbsoluteDate> dates = new ArrayList<>();
        // in the day of the maps, some at or halfway between their dates, a few outside
        for (int i = 0; i < n; i++) dates.add(start.shiftedBy(i % 9 == 0 ? 1800 * r.nextInt(-2, 54) : i % 9 == 1 ? c.uniform(-3600, 93600) : c.uniform(0, 86400)));
        var places = IonosphereParity.places(c, dates, utc);
        GeodeticPoint[][] pairs = IonosphereParity.pairs(c, points, n - n % 15, 1, 15, 1e4);
        int rare = 0;
        List<Case> all = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            // NeQuick takes a thousand times as long as the others
            boolean slowly = i % 25 == 24;
            List<Model> of = slowly ? slow : quick.get(r.nextInt(quick.size()));
            Model model = of.get(slowly ? rare++ % slow.size() : r.nextInt(of.size()));
            var signal = signals[i];
            var down = signal.frame().getStaticTransformTo(earth.getBodyFrame(), start);
            Vector3D q1 = down.transformPosition(signal.p1()), q2 = down.transformPosition(signal.p2());
            if (i % 22 == 2) q2 = q1.scalarMultiply(-0.4);
            // above the meridian at 180 degrees, where the longitude may come out as half a turn on either side
            if (i % 13 == 5) { q1 = opposite(q1); q2 = opposite(q2); }
            if (i % 16 == 8 || i % 16 == 9) {
                // right above a pole or the equator, so close that only some terms count
                double side = r.nextBoolean() ? 1 : -1, turn = c.uniform(0, 6), away = FastMath.pow(10, c.uniform(-7, 3));
                Vector3D round = new Vector3D(FastMath.cos(turn), FastMath.sin(turn), 0), axis = new Vector3D(0, 0, side), up = i % 16 == 8 ? axis : round, off = i % 16 == 8 ? round : axis;
                q2 = new Vector3D(i % 16 == 8 ? 6.357e6 : AE, up, away, off);
                q1 = new Vector3D(2e7, up, 3 * away, off);
            }
            double[] x = new double[count(0) * kind.size];
            GeodeticPoint[] pair = slowly ? pairs[r.nextInt(n)] : new GeodeticPoint[] {points[i], points[i]};
            p.place(kind, x, pair[0]);
            p.put(kind, x, 4, 1, c.uniform(-1, 7), r.nextInt(12) == 0 ? new double[] {0, -0.0, FastMath.PI / 2, -0.11 * FastMath.PI, 1.6}[r.nextInt(5)] : c.uniform(-0.1, 1.57));
            p.put(kind, x, 6, 10, c.uniform(0, 100));
            if (i % 5 == 3 && model.java instanceof KlobucharIonoModel) x[0] = atLimit(x[4 * kind.size], x[5 * kind.size], x[0]);
            p.put(kind, x, 7, r.nextInt(4) == 0 ? 1e6 : 1, q1.toArray());
            p.put(kind, x, 10, r.nextInt(4) == 0 ? 1e6 : 1, signal.p1().getX(), signal.p1().getY(), signal.p1().getZ(), signal.p2().getX(), signal.p2().getY(), signal.p2().getZ());
            p.put(kind, x, 16, 1, pair[1].getLatitude(), pair[1].getLongitude());
            p.put(kind, x, 18, 1e4, pair[1].getAltitude());
            int k = slowly ? r.nextInt(n) : i;
            p.put(kind, x, 19, 10, places.levels()[k]);
            // some depend on the last parameter alone
            if (slowly && i % 4 == 0) Arrays.fill(x, 19 * kind.size + 1, FastMath.max(20 * kind.size - 1, 19 * kind.size + 1), 0);
            // around the changes from one formula to another, and angles beyond a pole
            p.put(kind, x, 20, 1, r.nextInt(20) == 0 ? c.uniform(FastMath.PI / 2, 1.7) : places.points()[k].getLatitude(), places.longitudes()[k]);
            // no angle at all, which Orekit refuses
            if (slowly && i % 4 == 1) x[(i % 8 == 1 ? 20 : 21) * kind.size] = Double.NaN;
            p.put(kind, x, 22, 1e4, r.nextInt(6) == 0 ? 1e3 * (new double[] {90, 100, 120}[r.nextInt(3)] + r.nextInt(-1, 2) * 1e-9) : places.points()[k].getAltitude());
            DoubleSupplier frequency = () -> r.nextBoolean() ? new double[] {1575.42e6, 1227.6e6, 1176.45e6}[r.nextInt(3)] : c.uniform(1e8, 1e10);
            GeodeticPoint base = signal.frame().getPoint();
            all.add(new Case(x, dates.get(i), model, new double[] {q2.getX(), q2.getY(), q2.getZ(), base.getLatitude(), base.getLongitude(), base.getAltitude(), frequency.getAsDouble(), frequency.getAsDouble()}));
        }
        return all;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        var data = Setup.orekitData();
        utc = TimeScalesFactory.getUTC();
        earth = new OneAxisEllipsoid(AE, F, new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF"));
        AbsoluteDate start = new AbsoluteDate(2019, 1, 15, utc);
        FieldEarthCases p = new FieldEarthCases(142);
        List<AutoCloseable> open = new ArrayList<>();
        Path folder = Files.createTempDirectory("maps");
        try (RustContext context = new RustContext(data)) {
            List<List<Model>> quick = new ArrayList<>();
            List<Model> slow = new ArrayList<>();
            models(context, p.c, Path.of(System.getProperty("orekit.repo")), folder, start, quick, slow, open);
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) {
                List<Case> cases = cases(p, kind, n, start, quick, slow);
                // one kind of model, or all quick ones: then not every number is there, which many cases would ask for
                if (args.length > 1) cases = cases.stream().filter(a -> args[1].equals("quick") ? !(a.model.rust instanceof RustDelayPartials.NeQuick) : a.model.rust.getClass().getSimpleName().equals(args[1])).limit(499).toList();
                if (cases.isEmpty()) throw new IllegalArgumentException("no model " + args[1]);
                List<Case> some = cases;
                if (args.length < 2 && cases.size() >= 500) for (var type : List.of(RustDelayPartials.Klobuchar.class, RustDelayPartials.Layer.class, RustDelayPartials.Maps.class, RustDelayPartials.Message.class, RustDelayPartials.NeQuick.class))
                    p.c.expect(type.getSimpleName() + " occurs", some.stream().filter(a -> type.isInstance(a.model.rust)).count() >= 20);
                p.compare("delays in the ionosphere", kind, cases, a -> rust(context, kind, a), a -> orekit(kind, a));
            }
        } finally {
            for (var o : open) o.close();
            try (var files = Files.list(folder)) { for (Path f : files.toList()) Files.delete(f); }
            Files.delete(folder);
        }
        p.c.finish();
    }
}
