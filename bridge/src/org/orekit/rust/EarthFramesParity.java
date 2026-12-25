package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodType;
import java.lang.reflect.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.frames.*;
import org.orekit.rust.RustEarthFrames.Name;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares all Earth frames of the three IERS conventions and all ITRF realizations with Orekit, bit for bit. */
public final class EarthFramesParity {
    /** Orekit's frames with every interpolating layer and every cache of tidal corrections removed. */
    static final class Exact {
        private final Map<Frame, TransformProvider> providers = new HashMap<>();
        private final TimeScalarFunction era, gast;

        Exact(IERSConventions c, boolean tides, EOPHistory h) {
            EOPHistory history = tides ? h.getEOPHistoryWithoutCachedTidalCorrection() : h;
            UTCScale utc = TimeScalesFactory.getUTC();
            TimeScale ut1 = new TimeScale() {
                public TimeOffset offsetFromTAI(AbsoluteDate d) { return utc.offsetFromTAI(d).add(new TimeOffset(history.getUT1MinusUTC(d))); }
                public <T extends CalculusFieldElement<T>> T offsetFromTAI(FieldAbsoluteDate<T> d) { throw new UnsupportedOperationException(); }
                public String getName() { return "UT1"; }
            };
            era = c.getEarthOrientationAngleFunction(ut1, TimeScalesFactory.getTAI());
            gast = c.getGASTFunction(ut1, history, org.orekit.data.DataContext.getDefault().getTimeScales());
        }

        TransformProvider provider(Frame f) {
            return providers.computeIfAbsent(f, k -> {
                TransformProvider p;
                try {
                    Method m = FramesFactory.class.getDeclaredMethod("peel", TransformProvider.class);
                    m.setAccessible(true);
                    p = (TransformProvider) m.invoke(null, f.getTransformProvider());
                } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
                // these two keep UT1 with its cached tidal corrections
                String kind = p.getClass().getSimpleName();
                boolean corrected = p instanceof EOPBasedTransformProvider e && e.getEOPHistory() != null;
                return corrected && kind.equals("TIRFProvider") ? turning(era, p) : corrected && kind.equals("GTODProvider") ? turning(gast, p) : p;
            });
        }

        private static TransformProvider turning(TimeScalarFunction angle, TransformProvider p) {
            return new TransformProvider() {
                public Transform getTransform(AbsoluteDate d) {
                    return new Transform(d, new Rotation(Vector3D.PLUS_K, angle.value(d), RotationConvention.FRAME_TRANSFORM), p.getTransform(d).getRotationRate());
                }
                public <T extends CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> d) {
                    return new FieldTransform<>(d, new FieldRotation<>(FieldVector3D.getPlusK(d.getField()), angle.value(d), RotationConvention.FRAME_TRANSFORM), p.getTransform(d).getRotationRate());
                }
            };
        }

        /** As FramesFactory.getNonInterpolatingTransform. */
        Transform transform(Frame from, Frame to, AbsoluteDate d) {
            Frame common = from;
            while (common != to && !to.isChildOf(common)) common = common.getParent();
            return new Transform(d, down(common, from, d).getInverse(), down(common, to, d));
        }

        private Transform down(Frame common, Frame f, AbsoluteDate d) {
            Transform t = Transform.IDENTITY;
            for (; f != common; f = f.getParent()) t = new Transform(d, provider(f).getTransform(d), t);
            return t;
        }

        /** Fills the map, so that it can then be read from many threads. */
        void prepare(Frame f) { for (; f.getParent() != null; f = f.getParent()) provider(f); }
    }

    static double[] flat(Transform t) {
        Rotation q = t.getRotation();
        Vector3D w = t.getRotationRate(), p = t.getTranslation(), v = t.getVelocity();
        return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), w.getX(), w.getY(), w.getZ(), p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ()};
    }

    interface Reference { Transform at(int i); }

    /** Compares transforms and a state moved by them; prints one line and returns how many values differ. Where Orekit throws, NaN is expected. */
    static long compare(String what, int n, MemorySegment got, Reference reference, java.util.function.IntFunction<String> name) {
        final int size = RustEarthFrames.SIZE;
        PVCoordinates state = new PVCoordinates(new Vector3D(7123456.7, -1234567.8, 3456789.1), new Vector3D(-1234.5, 6789.1, 2345.6));
        double[] s = {7123456.7, -1234567.8, 3456789.1, -1234.5, 6789.1, 2345.6};
        try (Arena arena = Arena.ofShared()) {
            MemorySegment moved = arena.allocate(JAVA_DOUBLE, 6L * n);
            for (int i = 0; i < 6 * n; i++) moved.setAtIndex(JAVA_DOUBLE, i, s[i % 6]);
            RustEarthFrames.move(got, n, moved);
            long[] bad = new long[3], undefined = new long[1];
            String[] first = {null};
            IntStream.range(0, n).parallel().forEach(i -> {
                Transform t;
                try { t = reference.at(i); } catch (org.hipparchus.exception.MathRuntimeException e) {
                    synchronized (bad) {
                        undefined[0]++;
                        if (!Double.isNaN(got.getAtIndex(JAVA_DOUBLE, (long) size * i))) { bad[0]++; first[0] = "  not NaN, but Orekit: " + e.getMessage() + " for " + name.apply(i); }
                    }
                    return;
                }
                double[] want = flat(t);
                PVCoordinates pv = t.transformPVCoordinates(state);
                double[] p = pv.getPosition().toArray(), v = pv.getVelocity().toArray();
                synchronized (bad) {
                    for (int j = 0; j < size + 6; j++) {
                        double w = j < size ? want[j] : j < size + 3 ? p[j - size] : v[j - size - 3];
                        double g = j < size ? got.getAtIndex(JAVA_DOUBLE, (long) size * i + j) : moved.getAtIndex(JAVA_DOUBLE, 6L * i + j - size);
                        if (Double.doubleToLongBits(w) == Double.doubleToLongBits(g)) continue;
                        bad[j < 7 ? 0 : j < size ? 1 : 2]++;
                        if (first[0] == null) first[0] = "  first: " + name.apply(i) + " value " + j + " java=" + w + " rust=" + g;
                    }
                }
            });
            long total = bad[0] + bad[1] + bad[2];
            System.out.printf("%-4s %-52s %,6d cases: %d rotation and rate, %d translation, %d state values differ%s%s%n", total == 0 ? "PASS" : "FAIL", what, n, bad[0], bad[1], bad[2], undefined[0] == 0 ? "" : ", " + undefined[0] + " undefined in both", first[0] == null ? "" : first[0]);
            return total;
        }
    }

    /** Dates from 1965 to 2040, and those where data or formulas change. */
    static List<AbsoluteDate> dates(int n, long seed, EOPHistory h) {
        UTCScale utc = TimeScalesFactory.getUTC();
        SplittableRandom r = new SplittableRandom(seed);
        AbsoluteDate start = new AbsoluteDate(1965, 1, 1, utc), end = new AbsoluteDate(2040, 1, 1, utc);
        List<AbsoluteDate> special = new ArrayList<>(List.of(AbsoluteDate.J2000_EPOCH, h.getStartDate(), h.getEndDate(), new AbsoluteDate(1997, 2, 27, utc), new AbsoluteDate(1997, 2, 27, 0, 0, 30, TimeScalesFactory.getTAI())));
        // the angle of Veis counts days from 1950
        for (int[] d : new int[][] {{1950, 1, 1}, {2011, 2, 1}, {2017, 4, 2}, {2026, 6, 2}}) special.add(new AbsoluteDate(d[0], d[1], d[2], utc));
        for (UTCTAIOffset o : utc.getUTCTAIOffsets()) special.add(o.getDate());
        List<AbsoluteDate> dates = new ArrayList<>();
        for (AbsoluteDate d : special) for (double dt : new double[] {-86400, -1, -1e-9, 0, 1e-9, 1, 43200}) dates.add(d.shiftedBy(dt));
        while (dates.size() < n) dates.add(switch (dates.size() % 3) {
            case 0 -> new AbsoluteDate(new DateComponents(DateComponents.MODIFIED_JULIAN_EPOCH, 41680 + r.nextInt(20120)), utc);
            case 1 -> h.getStartDate().shiftedBy(r.nextDouble() * h.getEndDate().durationFrom(h.getStartDate()));
            default -> start.shiftedBy(r.nextDouble() * end.durationFrom(start));
        });
        return dates.subList(0, n);
    }

    /** By the only constructor that takes these, as Java lists constructors in any order. */
    private static TransformProvider make(String kind, Object... args) throws Exception {
        List<Constructor<?>> fit = Arrays.stream(Class.forName("org.orekit.frames." + kind).getDeclaredConstructors()).filter(c -> takes(c.getParameterTypes(), args)).toList();
        if (fit.size() != 1) throw new IllegalStateException(kind + ": " + fit.size() + " constructors take " + Arrays.toString(args) + ": " + fit);
        fit.getFirst().setAccessible(true);
        return (TransformProvider) fit.getFirst().newInstance(args);
    }

    private static boolean takes(Class<?>[] types, Object[] args) {
        return types.length == args.length && IntStream.range(0, args.length).allMatch(i -> args[i] == null ? !types[i].isPrimitive() : MethodType.methodType(types[i]).wrap().returnType().isInstance(args[i]));
    }

    /** Orekit offers frames without corrections for 1996 only, but has the parts for the others. */
    static Map<Integer, Frame> uncorrected(IERSConventions c) throws Exception {
        Map<Integer, Frame> frames = new LinkedHashMap<>();
        boolean old = c == IERSConventions.IERS_1996;
        TimeScales ts = org.orekit.data.DataContext.getDefault().getTimeScales();
        Frame mod = old ? FramesFactory.getMOD(false) : FramesFactory.getMOD(c);
        Frame tod = old ? FramesFactory.getTOD(false) : new Frame(mod, make("TODProvider", c, null, ts), "TOD");
        Frame gtod = old ? FramesFactory.getGTOD(false) : new Frame(tod, make("GTODProvider", c, null, ts), "GTOD");
        frames.put(Name.MOD.ordinal(), mod);
        frames.put(Name.TOD.ordinal(), tod);
        frames.put(Name.GTOD.ordinal(), gtod);
        if (old) frames.put(Name.VEIS_1950.ordinal(), FramesFactory.getVeis1950());
        return frames;
    }

    static Map<Integer, Frame> corrected(IERSConventions c, boolean simple) {
        Map<Integer, Frame> frames = new LinkedHashMap<>();
        frames.put(Name.EME2000.ordinal(), FramesFactory.getEME2000());
        frames.put(Name.MOD.ordinal(), FramesFactory.getMOD(c));
        frames.put(Name.TOD.ordinal(), FramesFactory.getTOD(c, simple));
        frames.put(Name.GTOD.ordinal(), FramesFactory.getGTOD(c, simple));
        frames.put(Name.ITRF_EQUINOX.ordinal(), FramesFactory.getITRFEquinox(c, simple));
        frames.put(Name.CIRF.ordinal(), FramesFactory.getCIRF(c, simple));
        frames.put(Name.TIRF.ordinal(), FramesFactory.getTIRF(c, simple));
        frames.put(Name.ITRF.ordinal(), FramesFactory.getITRF(c, simple));
        // getPZ9011 returns the frame of its first call whatever the conventions, so only its last step can be used
        frames.put(Name.PZ90_11.ordinal(), new Frame(FramesFactory.getITRF(ITRFVersion.ITRF_2008, c, simple), FramesFactory.getPZ9011(c, simple).getTransformProvider(), "PZ-90.11"));
        frames.put(Name.ECLIPTIC.ordinal(), FramesFactory.getEcliptic(c));
        for (ITRFVersion v : new ITRFVersion[] {ITRFVersion.ITRF_2020, ITRFVersion.ITRF_2014, ITRFVersion.ITRF_1993}) frames.put(v.getYear(), FramesFactory.getITRF(v, c, simple));
        return frames;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        Path data = Setup.orekitData();
        Frame gcrf = FramesFactory.getGCRF();
        long failures = 0;
        for (IERSConventions c : IERSConventions.values()) for (String mode : new String[] {"no corrections", "corrections", "corrections and tides"}) {
            boolean tides = mode.endsWith("tides"), none = mode.startsWith("no");
            Map<Integer, Frame> frames = none ? uncorrected(c) : corrected(c, !tides);
            Exact exact = new Exact(c, tides, FramesFactory.getEOPHistory(c, !tides));
            frames.values().forEach(exact::prepare);
            List<AbsoluteDate> dates = dates(n, 7 * c.ordinal() + mode.length(), FramesFactory.getEOPHistory(c, !tides));
            List<int[]> pairs = new ArrayList<>();
            for (int f : frames.keySet()) pairs.add(new int[] {0, f});
            pairs.add(new int[] {Name.GTOD.ordinal(), Name.MOD.ordinal()});
            if (!none) for (Name[] p : new Name[][] {{Name.ITRF, Name.EME2000}, {Name.ITRF, Name.ITRF_EQUINOX}, {Name.TOD, Name.ITRF}, {Name.PZ90_11, Name.TIRF}, {Name.CIRF, Name.CIRF}}) pairs.add(new int[] {p[0].ordinal(), p[1].ordinal()});
            try (RustContext ctx = none ? RustEarthFrames.uncorrected(data, c) : RustEarthFrames.context(data, c, tides); Arena arena = Arena.ofShared()) {
                MemorySegment e = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_DOUBLE, (long) RustEarthFrames.SIZE * n);
                for (int[] p : pairs) {
                    RustEarthFrames.transforms(ctx, p[0], p[1], n, e, out, 4);
                    Frame from = p[0] == 0 ? gcrf : frames.get(p[0]), to = frames.get(p[1]);
                    failures += compare(c + ", " + mode + ": " + name(p[0]) + " to " + name(p[1]), n, out, i -> exact.transform(from, to, dates.get(i)), i -> dates.get(i).toString());
                }
            }
        }
        failures += c04(data, n);
        try (Arena arena = Arena.ofShared()) {
            List<AbsoluteDate> dates = new ArrayList<>(dates(400, 5, FramesFactory.getEOPHistory(IERSConventions.IERS_2010, true)));
            // close to the epochs of the transformations, and to the dates at which their angles pass through zero
            for (int i = 16 * 17; i < 20 * 17; i++) {
                int k = i / 17 % 4;
                AbsoluteDate epoch = new AbsoluteDate(k % 2 == 0 ? 2015 : 2010, 1, 1, TimeScalesFactory.getTT()), reference = epoch.shiftedBy(List.of(-18, -13, 0, 0).get(k) * Constants.JULIAN_YEAR);
                dates.set(i, i % 3 == 0 ? reference : reference.shiftedBy(43200 * Math.sin(i)));
            }
            MemorySegment e = RustTles.epochs(arena, dates), one = arena.allocate(JAVA_DOUBLE, (long) RustEarthFrames.SIZE * 400);
            ITRFVersion[] all = ITRFVersion.values();
            int count = all.length * all.length, each = 20;
            MemorySegment out = arena.allocate(JAVA_DOUBLE, (long) RustEarthFrames.SIZE * count * each);
            for (int k = 0; k < count; k++) {
                RustEarthFrames.realizations(all[k / all.length], all[k % all.length], 400, e, one);
                for (int i = 0; i < each; i++) MemorySegment.copy(one, 104L * (i * 17 + k % 17), out, 104L * (k * each + i), 104);
            }
            failures += compare("every ITRF realization to every other", count * each, out, i -> {
                AbsoluteDate d = dates.get(i % each * 17 + i / each % 17);
                return ITRFVersion.getConverter(all[i / each / all.length], all[i / each % all.length]).getTransform(d);
            }, i -> all[i / each / all.length] + " to " + all[i / each % all.length] + " at " + dates.get(i % each * 17 + i / each % 17));
        }
        System.out.println(failures == 0 ? "ALL IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }

    /** EOP C04 files of 2011 to 2015 from Orekit's tests: old and new layouts, both kinds of nutation corrections, days from 0h and from 12h. */
    static long c04(Path data, int n) throws Exception {
        TimeScales ts = org.orekit.data.DataContext.getDefault().getTimeScales();
        List<Path> files = new ArrayList<>();
        for (int year = 11; year < 16; year++) files.add(Path.of(System.getProperty("orekit.repo"), "src/test/resources/eopc04/eopc04." + year));
        List<byte[]> texts = new ArrayList<>();
        for (Path f : files) texts.add(java.nio.file.Files.readAllBytes(f));
        long failures = 0;
        for (IERSConventions c : IERSConventions.values()) for (boolean tides : new boolean[] {false, true}) {
            List<EOPEntry> entries = new ArrayList<>();
            for (Path f : files) entries.addAll(EopHistoryLoader.Parser.newEopC04Parser(c, ts).parse(new org.orekit.data.DataSource(f.toFile())));
            EOPHistory h = new EOPHistory(c, 3, entries, !tides, ts);
            Frame tod = new Frame(FramesFactory.getMOD(c), make("TODProvider", c, h, ts), "TOD"), gtod = new Frame(tod, make("GTODProvider", c, h, ts), "GTOD");
            Frame itrf = FramesFactory.buildUncachedITRF(h, ts.getUTC()), gcrf = FramesFactory.getGCRF();
            // the files refer to several realizations
            Constructor<?> versioned = VersionedITRF.class.getDeclaredConstructors()[0];
            versioned.setAccessible(true);
            Frame latest = (Frame) versioned.newInstance(itrf.getParent(), ITRFVersion.ITRF_2020, itrf.getTransformProvider(), "ITRF 2020 of C04", ts.getTT());
            Exact exact = new Exact(c, tides, h);
            for (Frame f : new Frame[] {gtod, itrf, latest}) exact.prepare(f);
            List<AbsoluteDate> dates = dates(n, 11, h);
            try (RustContext ctx = RustEarthFrames.c04(data, c, tides, texts); Arena arena = Arena.ofShared()) {
                MemorySegment e = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_DOUBLE, (long) RustEarthFrames.SIZE * n);
                for (Map.Entry<Integer, Frame> to : new TreeMap<>(Map.of(Name.GTOD.ordinal(), gtod, Name.ITRF.ordinal(), itrf, 2020, latest)).entrySet()) {
                    RustEarthFrames.transforms(ctx, 0, to.getKey(), n, e, out, 4);
                    failures += compare(c + ", EOP C04" + (tides ? " and tides" : "") + ": GCRF to " + name(to.getKey()), n, out, i -> exact.transform(gcrf, to.getValue(), dates.get(i)), i -> dates.get(i).toString());
                }
            }
        }
        return failures;
    }

    private static String name(int id) { return id < Name.values().length ? Name.values()[id].name() : "ITRF " + id; }
}
