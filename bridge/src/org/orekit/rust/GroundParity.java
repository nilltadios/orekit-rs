package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.reflect.Method;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.events.Action;
import org.orekit.bodies.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.events.*;
import org.orekit.propagation.events.handlers.EventHandler;
import org.orekit.rust.RustGround.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares station geometry, passes, shadows and node crossings with Orekit, bit for bit. */
public final class GroundParity {
    static long failures = 0;
    static final double MU = Constants.EIGEN5C_EARTH_MU;
    /** Exact frames, in Orekit's own tree. */
    static Frame gcrf, itrf, teme;
    static OneAxisEllipsoid earth;

    /** Remembers the transforms for positions at recent dates, separately for each thread. They are pure functions of the date. */
    record Memo(TransformProvider raw, ThreadLocal<Map<AbsoluteDate, StaticTransform>> recent) implements TransformProvider {
        Memo(TransformProvider raw) {
            this(raw, ThreadLocal.withInitial(() -> new LinkedHashMap<>() {
                @Override protected boolean removeEldestEntry(Map.Entry<AbsoluteDate, StaticTransform> e) { return size() > 3000; }
            }));
        }
        @Override public StaticTransform getStaticTransform(AbsoluteDate d) { return recent.get().computeIfAbsent(d, raw::getStaticTransform); }
        @Override public KinematicTransform getKinematicTransform(AbsoluteDate d) { return raw.getKinematicTransform(d); }
        @Override public Transform getTransform(AbsoluteDate d) { return raw.getTransform(d); }
        @Override public <T extends CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> d) { throw new UnsupportedOperationException(); }
    }

    static void frames() throws Exception {
        gcrf = FramesFactory.getGCRF();
        itrf = new Frame(gcrf, new Memo(new ExactEarth(false)), "exact ITRF");
        Method peel = FramesFactory.class.getDeclaredMethod("peel", TransformProvider.class);
        peel.setAccessible(true);
        Frame usual = FramesFactory.getTEME(), tod = usual.getParent(), mod = tod.getParent();
        Frame f = mod.getParent();
        for (Frame g : new Frame[] {mod, tod, usual}) f = new Frame(f, new Memo((TransformProvider) peel.invoke(null, g.getTransformProvider())), "exact " + g.getName(), true);
        teme = f;
        earth = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
    }

    static void report(String name, long bad, long n, String what, String first) {
        failures += bad;
        System.out.printf("%-4s %s: %,d %s, %,d differ%s%n", bad == 0 ? "PASS" : "FAIL", name, n, what, bad, bad == 0 ? "" : "\n first: " + first);
    }

    static GeodeticPoint point(double latitude, double longitude, double altitude) { return new GeodeticPoint(Math.toRadians(latitude), Math.toRadians(longitude), altitude); }

    static void geometry(RustContext ctx, int n) {
        SplittableRandom r = new SplittableRandom(11);
        List<GeodeticPoint> stations = new ArrayList<>(List.of(point(48.1, 11.3, 600), point(0, 0, 0), point(90, 20, 2800), point(89.9999999, -70, 10), point(-89.99, 139, 2835),
            point(97, 30, 100), point(-33.4, 400, -50)));
        while (stations.size() < 12) stations.add(point(180 * r.nextDouble() - 90, 360 * r.nextDouble() - 180, 5000 * r.nextDouble()));
        List<TopocentricFrame> topo = stations.stream().map(p -> new TopocentricFrame(earth, p, "station")).toList();
        int g = stations.size(), sats = 6;
        AbsoluteDate start = new AbsoluteDate(1974, 1, 1, TimeScalesFactory.getUTC());
        List<AbsoluteDate> dates = Stream.generate(() -> start.shiftedBy(r.nextDouble() * 52 * 365.25 * 86400)).limit(n).toList();
        try (Arena arena = Arena.ofShared()) {
            MemorySegment epochs = RustTles.epochs(arena, dates), states = arena.allocate(48L * sats * n, 8), out = arena.allocate(32L * sats * n * g, 8);
            for (Source source : Source.values()) {
                Frame frame = switch (source) { case ITRF -> itrf; case GCRF -> gcrf; case TEME -> teme; };
                double[][] in = new double[sats * n][];
                for (int i = 0; i < sats; i++) for (int k = 0; k < n; k++) {
                    double a = i < 2 ? 3e5 + 2e6 * r.nextDouble() : i == 2 ? 3.6e7 : 1e8 * r.nextDouble();
                    Vector3D v = new Vector3D(8000 * r.nextDouble(), new Vector3D(6.28 * r.nextDouble(), 3 * r.nextDouble() - 1.5)), p;
                    if (i % 2 == 0) p = new Vector3D(6.378e6 + a, new Vector3D(6.28 * r.nextDouble(), Math.asin(2 * r.nextDouble() - 1)));
                    else {
                        // above a station, up to a few micrometres to a few kilometres from its zenith
                        GeodeticPoint s = stations.get(r.nextInt(g));
                        p = new Vector3D(1, earth.transform(s), a, s.getZenith(), k % 5 == 0 ? 0 : Math.pow(10, 10 * r.nextDouble() - 6), s.getNorth());
                        p = itrf.getStaticTransformTo(frame, dates.get(k)).transformPosition(p);
                    }
                    in[i * n + k] = KeplerParity.state(new PVCoordinates(p, v));
                    MemorySegment.copy(in[i * n + k], 0, states, JAVA_DOUBLE, 48L * (i * n + k), 6);
                }
                RustGround.looks(ctx, earth, source, stations, n, epochs, sats, states, out, 4);
                long[] bad = new long[4];
                String[] first = new String[4];
                double[] highest = {0};
                IntStream.range(0, n).parallel().forEach(k -> {
                    for (int s = 0; s < g; s++) for (int i = 0; i < sats; i++) {
                        double[] x = in[i * n + k];
                        PVCoordinates pv = new PVCoordinates(new Vector3D(x[0], x[1], x[2]), new Vector3D(x[3], x[4], x[5]));
                        TrackingCoordinates t = topo.get(s).getTrackingCoordinates(pv.getPosition(), frame, dates.get(k));
                        double[] want = {t.getAzimuth(), t.getElevation(), t.getRange(), topo.get(s).getRangeRate(pv, frame, dates.get(k))};
                        synchronized (bad) {
                            highest[0] = Math.max(highest[0], t.getElevation());
                            for (int j = 0; j < 4; j++) {
                                double got = out.getAtIndex(JAVA_DOUBLE, 4 * ((k * (long) g + s) * sats + i) + j);
                                if (!MathParity.same(want[j], got) && bad[j]++ == 0) first[j] = dates.get(k) + " station " + s + " java=" + want[j] + " rust=" + got;
                            }
                        }
                    }
                });
                String[] names = {"azimuth", "elevation", "range", "range rate"};
                for (int j = 0; j < 4; j++) report(names[j] + " from " + source, bad[j], (long) n * g * sats, "values", first[j]);
                System.out.printf("INFO highest elevation %.9f deg%n", Math.toDegrees(highest[0]));
            }
        }
    }

    /** The detector for a watch, adding its events to a list. */
    static EventDetector detector(Watch w, int satellite, int index, boolean kepler, List<Event> log) {
        EventHandler handler = (s, d, increasing) -> { log.add(new Event(satellite, index, s.getDate(), increasing ? Change.INCREASING : Change.DECREASING)); return Action.CONTINUE; };
        var settings = new EventDetectionSettings(w.maxCheck(), w.threshold(), w.maxIter());
        return switch (w.kind()) {
            case ELEVATION -> new ElevationDetector(new TopocentricFrame(earth, w.station(), "station")).withConstantElevation(w.level()).withDetectionSettings(settings).withHandler(handler);
            case UMBRA -> new EclipseDetector(CelestialBodyFactory.getSun(), Constants.SUN_RADIUS, earth).withUmbra().withMargin(w.level()).withDetectionSettings(settings).withHandler(handler);
            case PENUMBRA -> new EclipseDetector(CelestialBodyFactory.getSun(), Constants.SUN_RADIUS, earth).withPenumbra().withMargin(w.level()).withDetectionSettings(settings).withHandler(handler);
            case NODE -> new NodeDetector(kepler ? gcrf : teme).withDetectionSettings(settings).withHandler(handler);
            case NODE_GCRF -> new NodeDetector(gcrf).withDetectionSettings(settings).withHandler(handler);
            case NODE_ITRF -> new NodeDetector(itrf).withDetectionSettings(settings).withHandler(handler);
        };
    }

    /** One propagation; the events, or a single one that marks a failure. */
    static List<Event> follow(AbstractAnalyticalPropagator p, int satellite, List<Watch> watches, int first, int last, AbsoluteDate from, AbsoluteDate to) {
        List<Event> log = new ArrayList<>();
        for (int i = first; i < last; i++) p.addEventDetector(detector(watches.get(i), satellite, i, p instanceof KeplerianPropagator, log));
        try { p.propagate(from, to); return log; } catch (OrekitException | OrekitInternalError e) { return List.of(new Event(satellite, first, null, Change.FAILED)); }
    }

    /** Orders events at the same instant by watch: Orekit's order then depends on the insides of its queue. */
    static List<Event> settle(List<Event> events) {
        List<Event> out = new ArrayList<>(events);
        for (int i = 1; i < out.size(); i++) for (int j = i; j > 0 && out.get(j).date() != null && out.get(j).date().equals(out.get(j - 1).date()) && out.get(j).watch() < out.get(j - 1).watch(); j--)
            Collections.swap(out, j, j - 1);
        return out;
    }

    interface Maker { AbstractAnalyticalPropagator make(int satellite); }
    interface Finder { List<Event> find(AbsoluteDate from, AbsoluteDate to, boolean together); }

    /** Compares all events, forward and backward, with the detectors on one propagator or on one each. Without a name, only counts. */
    static long[] compare(String name, int satellites, Maker java, List<Watch> watches, AbsoluteDate from, AbsoluteDate to, Finder rust) {
        int w = watches.size();
        long[] sum = new long[3];
        for (boolean backward : new boolean[] {false, true}) for (boolean together : new boolean[] {false, true}) {
            AbsoluteDate a = backward ? to : from, b = backward ? from : to;
            Map<Integer, List<Event>> got = rust.find(a, b, together).stream().collect(Collectors.groupingBy(e -> e.satellite() * w + (together ? 0 : e.watch())));
            List<List<Event>> want = IntStream.range(0, together ? satellites : satellites * w).parallel()
                .mapToObj(i -> together ? follow(java.make(i), i, watches, 0, w, a, b) : follow(java.make(i / w), i / w, watches, i % w, i % w + 1, a, b)).toList();
            long bad = 0, total = 0, failed = 0;
            String first = "";
            long[] kinds = new long[Kind.values().length];
            for (int i = 0; i < want.size(); i++) {
                List<Event> x = settle(want.get(i)), y = settle(got.getOrDefault(together ? i * w : i, List.of()));
                total += x.size();
                for (Event e : x) kinds[watches.get(e.watch()).kind().ordinal()]++;
                failed += x.stream().filter(e -> e.change() == Change.FAILED).count();
                for (int k = 0; k < Math.max(x.size(), y.size()); k++) {
                    Event e = k < x.size() ? x.get(k) : null, f = k < y.size() ? y.get(k) : null;
                    // the date of a failure is not part of Java's exception
                    boolean same = e != null && f != null && (e.change() == Change.FAILED ? f.change() == e.change() && f.watch() == e.watch() : e.equals(f));
                    if (!same && bad++ == 0) first = "event " + k + " java=" + e + " rust=" + f;
                }
            }
            if (name == null) { sum[0] += bad; sum[1] += total; sum[2] += failed; if (bad > 0) System.out.println(first); } else
            report(name + (backward ? ", backward" : ", forward") + (together ? ", one propagation" : ", separately"), bad, total, "events " + Arrays.toString(kinds) + ", " + failed + " failed", first);
        }
        return sum;
    }

    public static void main(String[] args) throws Exception {
        int scale = args.length > 0 ? Integer.parseInt(args[0]) : 1;
        Path data = Setup.orekitData();
        frames();
        UTCScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate from = new AbsoluteDate(2023, 3, 17, 4, 11, 7.25, utc), to = from.shiftedBy(3 * 86400 + 1234.5);
        List<Watch> passes = List.of(Watch.elevation(point(48.1, 11.3, 600), Math.toRadians(5)), Watch.elevation(point(-0.2, -78.5, 2800), 0),
            new Watch(Kind.ELEVATION, point(89.99, 0, 0), Math.toRadians(-1), 180, 1e-3, 100), Watch.elevation(point(-77.8, 166.7, 10), Math.toRadians(10)),
            new Watch(Kind.ELEVATION, point(28.5, -80.6, 3), Math.toRadians(60), 60, 1e-9, 100));
        List<Watch> others = List.of(new Watch(Kind.UMBRA, null, 0, 600, 1e-6, 100), new Watch(Kind.PENUMBRA, null, 0, 600, 1e-6, 100),
            new Watch(Kind.PENUMBRA, null, 1e-3, 300, 1e-4, 100), new Watch(Kind.NODE, null, 0, 1800, 1e-3, 100),
            new Watch(Kind.NODE_GCRF, null, 0, 1800, 1e-3, 100), new Watch(Kind.NODE_ITRF, null, 0, 900, 1e-6, 100));
        List<Watch> all = Stream.concat(passes.stream(), others.stream()).toList();
        try (RustContext ctx = new RustContext(data); Arena arena = Arena.ofShared();
            RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), from.shiftedBy(-86400), to.shiftedBy(86400))) {
            geometry(ctx, 400 * scale);

            SplittableRandom r = new SplittableRandom(5);
            List<TLE> tles = new ArrayList<>();
            for (int kind : new int[] {1, 2, 3, 4, 5, 5, 6, 7}) for (int i = 0; i < scale; i++) tles.add(Satellites.random(kind, r, utc, from.shiftedBy((r.nextDouble() * 9 - 4) * 86400)));
            try (RustTles rust = new RustTles(ctx, tles)) {
                compare("two-line elements", tles.size(), i -> TLEPropagator.selectExtrapolator(tles.get(i), teme), all, from, to,
                    (a, b, together) -> RustGround.events(ctx, earth, planets, rust, all, a, b, together, false, 4));
                List<Event> exact = RustGround.events(ctx, earth, planets, rust, all, from, to, true, false, 4), fast = RustGround.events(ctx, earth, planets, rust, all, from, to, true, true, 4);
                double apart = 0;
                boolean same = exact.size() == fast.size();
                for (int i = 0; same && i < exact.size(); i++) {
                    Event a = exact.get(i), b = fast.get(i);
                    same = a.satellite() == b.satellite() && a.watch() == b.watch() && a.change() == b.change();
                    if (a.date() != null && b.date() != null) apart = Math.max(apart, Math.abs(a.date().durationFrom(b.date())));
                }
                boolean close = same && apart < 1e-3;
                if (!close) failures++;
                System.out.printf("%s fast mode: the same %,d events, at most %.1e s apart%n", close ? "PASS" : "FAIL", exact.size(), apart);
            }

            // real and test elements of all ages; two decay, giving positions that are not numbers or an error
            record Span(TLE tle, int before, int after) { }
            List<Span> spans = new ArrayList<>();
            for (TLE tle : Satellites.bundled(utc)) {
                spans.add(new Span(tle, 1, 3));
                if (tle.getSatelliteNumber() == 22312) spans.addAll(List.of(new Span(tle, 0, 21), new Span(tle, 15, 0)));
            }
            List<Watch> few = List.of(new Watch(Kind.ELEVATION, point(48.1, 11.3, 600), Math.toRadians(5), 900, 1e-6, 100), new Watch(Kind.NODE_ITRF, null, 0, 1800, 1e-3, 100));
            long[] sum = new long[3];
            spans.parallelStream().forEach(x -> { try (RustTles rust = new RustTles(ctx, List.of(x.tle))) {
                long[] one = compare(null, 1, i -> TLEPropagator.selectExtrapolator(x.tle, teme), few, x.tle.getDate().shiftedBy(-86400 * x.before), x.tle.getDate().shiftedBy(86400 * x.after),
                    (a, b, together) -> RustGround.events(ctx, earth, null, rust, few, a, b, together, false, 1));
                synchronized (sum) { for (int i = 0; i < 3; i++) sum[i] += one[i]; }
            } });
            report(spans.size() + " spans of bundled element sets", sum[0], sum[1], "events, " + sum[2] + " failed", "above");

            int orbits = 8 * scale;
            double[][] k = Stream.generate(() -> KeplerParity.elements(r)).filter(x -> x[1] < 0.95).limit(orbits).toArray(double[][]::new);
            // one flies by
            k[0] = new double[] {-2e7, 1.4, 1.1, 0.3, 2, -3};
            List<AbsoluteDate> starts = IntStream.range(0, orbits).mapToObj(i -> from.shiftedBy(3e5 * r.nextDouble())).toList();
            MemorySegment elements = arena.allocate(48L * orbits, 8), epochs = RustTles.epochs(arena, starts);
            for (int i = 0; i < orbits; i++) MemorySegment.copy(k[i], 0, elements, JAVA_DOUBLE, 48L * i, 6);
            compare("Keplerian orbits", orbits, i -> new KeplerianPropagator(new KeplerianOrbit(k[i][0], k[i][1], k[i][2], k[i][3], k[i][4], k[i][5], PositionAngleType.MEAN, gcrf, starts.get(i), MU)),
                all, from, to, (a, b, together) -> RustGround.events(ctx, earth, planets, MU, orbits, elements, epochs, all, a, b, together, false, 4));
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
